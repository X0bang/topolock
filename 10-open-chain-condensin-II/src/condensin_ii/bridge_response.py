"""Bounded response probes for an energy-limited slip-link microstep."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import logging
import math
import time
from typing import Literal

import numpy as np
import openmm

from .config import SimulationConfig
from .crossing import detect_crossings
from .polymer import create_polychrom_simulation, geometry_from_config, model_from_config


MOLAR_GAS_CONSTANT_KJ_PER_MOL_K = 0.00831446261815324


@dataclass(frozen=True)
class BridgeCandidate:
    """Physical parameters and bounded ramp schedule for one microstep."""

    candidate_id: str
    equilibrium_length_nm: float
    stiffness_kj_per_mol_nm2: float
    capture_radius_nm: float = 14.0
    pre_equilibration_blocks: int = 1
    activation_ramp_blocks: int = 10
    crossfade_ramp_blocks: int = 10
    hold_blocks: int = 320
    md_steps_per_block: int = 100
    timestep_femtoseconds: float = 10.0
    collision_rate_per_picosecond: float = 0.01
    work_budget_kbt: float = 40.0

    def validate(self) -> None:
        positive = (
            "equilibrium_length_nm",
            "stiffness_kj_per_mol_nm2",
            "capture_radius_nm",
            "timestep_femtoseconds",
            "collision_rate_per_picosecond",
            "work_budget_kbt",
        )
        for name in positive:
            value = getattr(self, name)
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not math.isfinite(value)
                or value <= 0
            ):
                raise ValueError(f"{name} must be finite and positive")
        for name in (
            "pre_equilibration_blocks",
            "activation_ramp_blocks",
            "crossfade_ramp_blocks",
            "hold_blocks",
            "md_steps_per_block",
        ):
            value = getattr(self, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        if not self.candidate_id:
            raise ValueError("candidate_id must not be empty")


def bridge_energy_kbt(
    distance_nm: float,
    *,
    equilibrium_length_nm: float,
    stiffness_kj_per_mol_nm2: float,
    temperature_kelvin: float,
) -> float:
    """Harmonic bridge energy in thermal units."""

    values = (
        distance_nm,
        equilibrium_length_nm,
        stiffness_kj_per_mol_nm2,
        temperature_kelvin,
    )
    if any(not math.isfinite(value) or value <= 0 for value in values):
        raise ValueError("bridge energy inputs must be finite and positive")
    energy = 0.5 * stiffness_kj_per_mol_nm2 * (
        distance_nm - equilibrium_length_nm
    ) ** 2
    return energy / (MOLAR_GAS_CONSTANT_KJ_PER_MOL_K * temperature_kelvin)


def _ramped_force(
    old_pair: tuple[int, int],
    new_pair: tuple[int, int],
    candidate: BridgeCandidate,
) -> openmm.CustomBondForce:
    force = openmm.CustomBondForce("0.5*k*(r-r0)^2")
    force.setName("energy_limited_slip_link_microstep")
    force.addPerBondParameter("k")
    force.addPerBondParameter("r0")
    force.addBond(*old_pair, (0.0, candidate.equilibrium_length_nm))
    force.addBond(*new_pair, (0.0, candidate.equilibrium_length_nm))
    return force


def run_bridge_microstep_probe(
    positions_nm: np.ndarray,
    config: SimulationConfig,
    candidate: BridgeCandidate,
    *,
    integrator_seed: int,
    old_pair: tuple[int, int] = (1200, 1225),
    new_pair: tuple[int, int] = (1199, 1225),
    platform_name: Literal["Reference", "CPU", "CUDA"] = "CPU",
    device_index: int = 0,
    precision: Literal["single", "mixed", "double"] = "mixed",
) -> dict[str, object]:
    """Precheck capture, ramp activation, crossfade one bead, and hold."""

    candidate.validate()
    config.validate()
    model = model_from_config(config)
    positions = np.asarray(positions_nm, dtype=np.float64)
    if positions.shape != (model.n_beads, 3) or not np.isfinite(positions).all():
        raise ValueError("positions_nm has incompatible shape or non-finite values")
    for pair in (old_pair, new_pair):
        if not (0 <= pair[0] < pair[1] < model.n_beads):
            raise ValueError("bridge pair is outside the polymer or not canonical")
    if not isinstance(integrator_seed, int) or integrator_seed < 1:
        raise ValueError("integrator_seed must be positive")

    force = _ramped_force(old_pair, new_pair, candidate)
    prior_logging_disable = logging.root.manager.disable
    logging.disable(logging.INFO)
    simulation = create_polychrom_simulation(
        model,
        positions,
        geometry=geometry_from_config(config),
        extra_forces=(force,),
        platform_name=platform_name,
        device_index=device_index,
        precision=precision,
        collision_rate_per_picosecond=candidate.collision_rate_per_picosecond,
        timestep_femtoseconds=candidate.timestep_femtoseconds,
        integrator_seed=integrator_seed,
        reporters=(),
    )
    # polychrom configures logging while constructing Simulation.  Restore the
    # probe's quiet worker policy after construction as well, otherwise every
    # block from every process is emitted at INFO level.
    logging.disable(logging.INFO)
    previous = positions.copy()
    observations: list[dict[str, int | float | str]] = []
    crossings = 0
    maximum_bond = 0.0
    net_parameter_work_kj_per_mol = 0.0
    positive_parameter_work_kj_per_mol = 0.0
    terminated = False
    wall_start = time.perf_counter()

    def distance(pair: tuple[int, int]) -> float:
        return float(np.linalg.norm(previous[pair[1]] - previous[pair[0]]))

    def advance(stage: str, stage_block: int, old_k: float, new_k: float) -> None:
        nonlocal previous, crossings, maximum_bond, terminated
        nonlocal net_parameter_work_kj_per_mol
        nonlocal positive_parameter_work_kj_per_mol
        old_distance = distance(old_pair)
        new_distance = distance(new_pair)
        prior_old_k = float(force.getBondParameters(0)[2][0])
        prior_new_k = float(force.getBondParameters(1)[2][0])
        old_work = 0.5 * (old_k - prior_old_k) * (
            old_distance - candidate.equilibrium_length_nm
        ) ** 2
        new_work = 0.5 * (new_k - prior_new_k) * (
            new_distance - candidate.equilibrium_length_nm
        ) ** 2
        net_parameter_work_kj_per_mol += old_work + new_work
        # Count energy inserted into either bridge independently.  Energy
        # released while weakening the old bridge cannot conceal a shock from
        # strengthening the new bridge in the safety gate.
        positive_parameter_work_kj_per_mol += max(old_work, 0.0) + max(
            new_work, 0.0
        )
        force.setBondParameters(
            0, *old_pair, (old_k, candidate.equilibrium_length_nm)
        )
        force.setBondParameters(
            1, *new_pair, (new_k, candidate.equilibrium_length_nm)
        )
        force.updateParametersInContext(simulation.context)
        current = np.asarray(
            simulation.do_block(candidate.md_steps_per_block, save=False)["pos"],
            dtype=np.float64,
        )
        events, diagnostics = detect_crossings(
            previous,
            current,
            interval_index=len(observations),
            cell_size_nm=model.excluded_diameter_nm,
        )
        crossings += len(events)
        maximum_bond = max(maximum_bond, diagnostics.max_bond_length_nm)
        previous = current
        left, right = new_pair
        loop = current[left : right + 1]
        center = loop.mean(axis=0)
        loop_rg = float(np.sqrt(np.mean(np.sum((loop - center) ** 2, axis=1))))
        observations.append(
            {
                "absolute_block": len(observations) + 1,
                "stage": stage,
                "stage_block": stage_block,
                "old_anchor_distance_nm": distance(old_pair),
                "new_anchor_distance_nm": distance(new_pair),
                "loop_radius_of_gyration_nm": loop_rg,
                "minimum_segment_distance_nm": diagnostics.minimum_distance_nm,
                "maximum_bond_length_nm": diagnostics.max_bond_length_nm,
            }
        )
        terminated = terminated or bool(events)

    for block in range(1, candidate.pre_equilibration_blocks + 1):
        advance("pre_equilibration", block, 0.0, 0.0)
        if terminated:
            break
    capture_distance = distance(old_pair)
    capture_recheck_passed = capture_distance <= candidate.capture_radius_nm
    if not terminated and capture_recheck_passed:
        for block in range(1, candidate.activation_ramp_blocks + 1):
            fraction = block / candidate.activation_ramp_blocks
            advance(
                "activation_ramp",
                block,
                candidate.stiffness_kj_per_mol_nm2 * fraction,
                0.0,
            )
            if terminated:
                break
    if not terminated and capture_recheck_passed:
        for block in range(1, candidate.crossfade_ramp_blocks + 1):
            fraction = block / candidate.crossfade_ramp_blocks
            advance(
                "microstep_crossfade",
                block,
                candidate.stiffness_kj_per_mol_nm2 * (1.0 - fraction),
                candidate.stiffness_kj_per_mol_nm2 * fraction,
            )
            if terminated:
                break
    if not terminated and capture_recheck_passed:
        for block in range(1, candidate.hold_blocks + 1):
            advance(
                "hold",
                block,
                0.0,
                candidate.stiffness_kj_per_mol_nm2,
            )
            if terminated:
                break

    thermal_energy = (
        MOLAR_GAS_CONSTANT_KJ_PER_MOL_K * config.dynamics.temperature_kelvin
    )
    net_work_kbt = net_parameter_work_kj_per_mol / thermal_energy
    positive_work_kbt = positive_parameter_work_kj_per_mol / thermal_energy
    passed = (
        capture_recheck_passed
        and crossings == 0
        and maximum_bond < model.maximum_bond_length_nm
        and positive_work_kbt <= candidate.work_budget_kbt
        and len([row for row in observations if row["stage"] == "hold"])
        == candidate.hold_blocks
    )
    result = {
        "schema_version": 2,
        "candidate": asdict(candidate),
        "integrator_seed": integrator_seed,
        "old_pair": list(old_pair),
        "new_pair": list(new_pair),
        "requested_platform": platform_name,
        "actual_platform": simulation.context.getPlatform().getName(),
        "initial_old_anchor_distance_nm": float(
            np.linalg.norm(positions[old_pair[1]] - positions[old_pair[0]])
        ),
        "capture_recheck_distance_nm": capture_distance,
        "capture_recheck_passed": capture_recheck_passed,
        "parameter_work_kj_per_mol": positive_parameter_work_kj_per_mol,
        "parameter_work_kbt": positive_work_kbt,
        "net_parameter_work_kj_per_mol": net_parameter_work_kj_per_mol,
        "net_parameter_work_kbt": net_work_kbt,
        "parameter_work_accounting": "cumulative_componentwise_positive",
        "crossing_count": crossings,
        "maximum_bond_length_nm": maximum_bond,
        "terminated_fail_closed": terminated,
        "observations": observations,
        "wall_seconds": time.perf_counter() - wall_start,
        "passed": passed,
        "coupled_readiness": False,
    }
    del simulation
    logging.disable(prior_logging_disable)
    return result
