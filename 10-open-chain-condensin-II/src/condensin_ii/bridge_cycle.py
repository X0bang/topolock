"""Bounded full motor-cycle probe using energy-limited one-bead crossfades."""

from __future__ import annotations

from dataclasses import asdict
import logging
import time
from typing import Literal, Sequence

import numpy as np
import openmm

from .bridge_response import BridgeCandidate, MOLAR_GAS_CONSTANT_KJ_PER_MOL_K
from .config import SimulationConfig
from .crossing import detect_crossings
from .motor import EventType, MotorEvent
from .polymer import create_polychrom_simulation, geometry_from_config, model_from_config


BondPair = tuple[int, int]
ProtocolMode = Literal["active", "static_bridge", "passive"]


def one_sided_left_microsteps(
    initial_pair: BondPair, total_step_beads: int
) -> tuple[BondPair, ...]:
    """Expand one motor update into adjacent-contour left-anchor microsteps."""

    left, right = initial_pair
    if not isinstance(total_step_beads, int) or isinstance(total_step_beads, bool):
        raise ValueError("total_step_beads must be a positive integer")
    if total_step_beads < 1:
        raise ValueError("total_step_beads must be a positive integer")
    if left - total_step_beads < 0 or left >= right:
        raise ValueError("microstep sequence lies outside the polymer")
    return tuple((left - offset, right) for offset in range(1, total_step_beads + 1))


def expand_step_event(event: MotorEvent) -> tuple[BondPair, ...]:
    """Expand one committed motor event into adjacent-contour bond pairs.

    Two-sided odd steps begin on the side receiving the event's extra bead and
    then alternate sides.  This makes the within-event ordering deterministic
    without changing the already tested 1D motor endpoint.
    """

    if event.event_type is not EventType.STEP:
        return ()
    left = event.old_left
    right = event.old_right
    left_remaining = event.left_intake
    right_remaining = event.right_intake
    if left_remaining > right_remaining:
        next_side = "left"
    elif right_remaining > left_remaining:
        next_side = "right"
    else:
        next_side = "left"
    pairs: list[BondPair] = []
    while left_remaining or right_remaining:
        if next_side == "left" and left_remaining:
            left -= 1
            left_remaining -= 1
            next_side = "right"
        elif next_side == "right" and right_remaining:
            right += 1
            right_remaining -= 1
            next_side = "left"
        elif left_remaining:
            left -= 1
            left_remaining -= 1
        else:
            right += 1
            right_remaining -= 1
        pairs.append((left, right))
    if (left, right) != (event.new_left, event.new_right):
        raise ValueError("expanded microsteps do not reach the motor event endpoint")
    if len(pairs) != event.total_intake:
        raise ValueError("expanded microstep count differs from motor total_intake")
    return tuple(pairs)


def _candidate_force(
    pairs: Sequence[BondPair], candidate: BridgeCandidate
) -> openmm.CustomBondForce:
    force = openmm.CustomBondForce("0.5*k*(r-r0)^2")
    force.setName("energy_limited_slip_link_cycle")
    force.addPerBondParameter("k")
    force.addPerBondParameter("r0")
    for pair in pairs:
        force.addBond(*pair, (0.0, candidate.equilibrium_length_nm))
    return force


def run_bridge_cycle_probe(
    positions_nm: np.ndarray,
    config: SimulationConfig,
    candidate: BridgeCandidate,
    *,
    integrator_seed: int,
    initial_pair: BondPair = (1200, 1225),
    target_pairs: Sequence[BondPair] | None = None,
    protocol_mode: ProtocolMode = "active",
    platform_name: Literal["Reference", "CPU", "CUDA"] = "CPU",
    device_index: int = 0,
    precision: Literal["single", "mixed", "double"] = "mixed",
) -> dict[str, object]:
    """Run initial loading and a complete adjacent-contour motor cycle.

    Capture is checked only for initial loading.  Subsequent adjacent-contour
    updates are guarded by the positive-work budget, CCD, and bond-extension
    gates rather than being misinterpreted as independent binding events.
    """

    candidate.validate()
    config.validate()
    if protocol_mode not in ("active", "static_bridge", "passive"):
        raise ValueError("unsupported protocol_mode")
    model = model_from_config(config)
    positions = np.asarray(positions_nm, dtype=np.float64)
    if positions.shape != (model.n_beads, 3) or not np.isfinite(positions).all():
        raise ValueError("positions_nm has incompatible shape or non-finite values")
    if target_pairs is None:
        target_pairs = one_sided_left_microsteps(initial_pair, config.motor_step_beads)
    pairs = (initial_pair, *tuple(target_pairs))
    if len(set(pairs)) != len(pairs):
        raise ValueError("cycle bridge pairs must be unique")
    for left, right in pairs:
        if not 0 <= left < right < model.n_beads:
            raise ValueError("cycle bridge pair is outside the polymer")
    if not isinstance(integrator_seed, int) or integrator_seed < 1:
        raise ValueError("integrator_seed must be positive")

    force = _candidate_force(pairs, candidate)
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
    logging.disable(logging.INFO)
    previous = positions.copy()
    observations: list[dict[str, object]] = []
    crossings = 0
    maximum_bond = 0.0
    terminated = False
    active_index: int | None = None
    net_work_by_microstep = [0.0 for _ in pairs]
    positive_work_by_microstep = [0.0 for _ in pairs]
    wall_start = time.perf_counter()

    def pair_distance(pair: BondPair) -> float:
        return float(np.linalg.norm(previous[pair[1]] - previous[pair[0]]))

    def set_k(bond_index: int, value: float) -> tuple[float, float]:
        left, right, parameters = force.getBondParameters(bond_index)
        prior = float(parameters[0])
        distance_nm = pair_distance((left, right))
        work = 0.5 * (value - prior) * (
            distance_nm - candidate.equilibrium_length_nm
        ) ** 2
        force.setBondParameters(
            bond_index,
            left,
            right,
            (value, candidate.equilibrium_length_nm),
        )
        return work, max(work, 0.0)

    def advance(
        stage: str,
        stage_block: int,
        microstep: int,
        changes: Sequence[tuple[int, float]],
    ) -> None:
        nonlocal previous, crossings, maximum_bond, terminated
        net_work = 0.0
        positive_work = 0.0
        for bond_index, value in changes:
            net, positive = set_k(bond_index, value)
            net_work += net
            positive_work += positive
        net_work_by_microstep[microstep] += net_work
        positive_work_by_microstep[microstep] += positive_work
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
        current_pair = pairs[microstep]
        left, right = current_pair
        loop = current[left : right + 1]
        center = loop.mean(axis=0)
        observations.append(
            {
                "absolute_block": len(observations) + 1,
                "stage": stage,
                "stage_block": stage_block,
                "microstep": microstep,
                "active_pair": list(current_pair),
                "active_anchor_distance_nm": pair_distance(current_pair),
                "loop_radius_of_gyration_nm": float(
                    np.sqrt(np.mean(np.sum((loop - center) ** 2, axis=1)))
                ),
                "minimum_segment_distance_nm": diagnostics.minimum_distance_nm,
                "maximum_bond_length_nm": diagnostics.max_bond_length_nm,
            }
        )
        terminated = terminated or bool(events)

    for block in range(1, candidate.pre_equilibration_blocks + 1):
        advance("pre_equilibration", block, 0, ())
        if terminated:
            break
    capture_distance = pair_distance(initial_pair)
    capture_passed = (
        capture_distance <= candidate.capture_radius_nm
        if protocol_mode != "passive"
        else True
    )
    if not terminated and capture_passed:
        for block in range(1, candidate.activation_ramp_blocks + 1):
            fraction = block / candidate.activation_ramp_blocks
            advance(
                "activation_ramp",
                block,
                0,
                (
                    (
                        0,
                        candidate.stiffness_kj_per_mol_nm2 * fraction
                        if protocol_mode != "passive"
                        else 0.0,
                    ),
                ),
            )
            if terminated:
                break
        active_index = 0 if protocol_mode != "passive" else None

    if not terminated and capture_passed:
        for microstep in range(1, len(pairs)):
            if protocol_mode == "active":
                old_index = microstep - 1
                new_index = microstep
                for block in range(1, candidate.crossfade_ramp_blocks + 1):
                    fraction = block / candidate.crossfade_ramp_blocks
                    advance(
                        "microstep_crossfade",
                        block,
                        microstep,
                        (
                            (
                                old_index,
                                candidate.stiffness_kj_per_mol_nm2
                                * (1.0 - fraction),
                            ),
                            (
                                new_index,
                                candidate.stiffness_kj_per_mol_nm2 * fraction,
                            ),
                        ),
                    )
                    if terminated:
                        break
            else:
                for block in range(1, candidate.crossfade_ramp_blocks + 1):
                    advance("virtual_crossfade", block, microstep, ())
                    if terminated:
                        break
            if terminated:
                break
            if protocol_mode == "active":
                active_index = new_index
            for block in range(1, candidate.hold_blocks + 1):
                advance(
                    (
                        "microstep_hold"
                        if protocol_mode == "active"
                        else "virtual_hold"
                    ),
                    block,
                    microstep,
                    (
                        ((new_index, candidate.stiffness_kj_per_mol_nm2),)
                        if protocol_mode == "active"
                        else ()
                    ),
                )
                if terminated:
                    break
            if terminated:
                break

    thermal_energy = (
        MOLAR_GAS_CONSTANT_KJ_PER_MOL_K * config.dynamics.temperature_kelvin
    )
    positive_kbt = [value / thermal_energy for value in positive_work_by_microstep]
    net_kbt = [value / thermal_energy for value in net_work_by_microstep]
    completed_microsteps = sum(
        any(
            str(row["stage"]).endswith("hold")
            and row["microstep"] == microstep
            and row["stage_block"] == candidate.hold_blocks
            for row in observations
        )
        for microstep in range(1, len(pairs))
    )
    work_passed = all(
        value <= candidate.work_budget_kbt for value in positive_kbt
    )
    passed = (
        capture_passed
        and crossings == 0
        and maximum_bond < model.maximum_bond_length_nm
        and work_passed
        and completed_microsteps == len(pairs) - 1
        and active_index
        == (
            len(pairs) - 1
            if protocol_mode == "active"
            else (0 if protocol_mode == "static_bridge" else None)
        )
    )
    result: dict[str, object] = {
        "schema_version": 1,
        "candidate": asdict(candidate),
        "protocol_mode": protocol_mode,
        "integrator_seed": integrator_seed,
        "requested_platform": platform_name,
        "actual_platform": simulation.context.getPlatform().getName(),
        "pairs": [list(pair) for pair in pairs],
        "initial_capture_distance_nm": capture_distance,
        "initial_capture_passed": capture_passed,
        "initial_capture_gate_applicable": protocol_mode != "passive",
        "completed_microsteps": completed_microsteps,
        "positive_parameter_work_kbt_by_stage": positive_kbt,
        "net_parameter_work_kbt_by_stage": net_kbt,
        "parameter_work_accounting": "cumulative_componentwise_positive",
        "work_budget_kbt_per_stage": candidate.work_budget_kbt,
        "work_gate_passed": work_passed,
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
