"""Targeted two-segment OpenMM challenges for numerical uncrossability.

The full-chain relaxation time is irrelevant to this gate.  Each trial drives
one bonded segment towards a fixed bonded segment while retaining the exact
production FENE and WCA parameters.  CCD is evaluated after every integration
step, so a zero-failure matrix measures the numerical collision outcome rather
than passive whole-chain exposure.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import math
import time
from typing import Literal, Sequence

import numpy as np
import openmm
from openmm import unit

from .crossing import detect_crossings
from .polymer import PolymerModel, create_context, make_integrator, positions_from_context


PlatformName = Literal["Reference", "CPU", "CUDA"]


@dataclass(frozen=True)
class CollisionChallengeSpec:
    """One independently seeded, deliberately directed segment collision."""

    angle_degrees: float
    impact_speed_nm_per_ps: float
    timestep_femtoseconds: float
    seed: int
    initial_center_height_nm: float = 12.0
    collision_rate_per_picosecond: float = 0.01
    temperature_kelvin: float = 300.0

    def validate(self) -> None:
        numeric = {
            "angle_degrees": self.angle_degrees,
            "impact_speed_nm_per_ps": self.impact_speed_nm_per_ps,
            "timestep_femtoseconds": self.timestep_femtoseconds,
            "initial_center_height_nm": self.initial_center_height_nm,
            "collision_rate_per_picosecond": self.collision_rate_per_picosecond,
            "temperature_kelvin": self.temperature_kelvin,
        }
        for name, value in numeric.items():
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not math.isfinite(value)
            ):
                raise ValueError(f"{name} must be a finite number")
        if not 0.0 < self.angle_degrees <= 90.0:
            raise ValueError("angle_degrees must lie in (0, 90]")
        for name in numeric.keys() - {"angle_degrees"}:
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive")
        if not isinstance(self.seed, int) or isinstance(self.seed, bool) or self.seed < 1:
            raise ValueError("seed must be a positive integer")


@dataclass(frozen=True)
class CollisionChallengeResult:
    """Auditable result from one physical two-segment collision."""

    spec: dict[str, int | float]
    requested_platform: str
    actual_platform: str
    integrated_steps: int
    simulated_picoseconds: float
    elapsed_seconds: float
    contact_engaged: bool
    rebounded: bool
    crossing_count: int
    finite: bool
    maximum_bond_length_nm: float
    minimum_intersegment_bead_distance_nm: float
    minimum_segment_distance_nm: float
    maximum_potential_energy_kj_per_mol: float
    passed: bool
    error: str | None


@dataclass(frozen=True)
class CollisionMatrixGate:
    """Zero-failure gate stratified by timestep."""

    trial_count: int
    crossing_count: int
    failed_trial_count: int
    timestep_groups: dict[str, dict[str, int | float | bool]]
    required_trials_per_timestep: int
    target_upper_failure_probability: float
    passed: bool


def production_collision_model() -> PolymerModel:
    """Return the Phase-1 G00-C0 force parameters used by the stress gate."""

    return PolymerModel(
        n_beads=4,
        bond_length_nm=6.8,
        maximum_bond_extension_nm=0.3,
        bond_stiffness_kj_per_mol_nm2=2000.0,
        excluded_diameter_nm=7.3,
        excluded_epsilon_kj_per_mol=4.0,
        persistence_length_nm=50.0,
        temperature_kelvin=300.0,
        particle_mass_dalton=100.0,
    )


def _fene_segments(model: PolymerModel) -> openmm.CustomBondForce:
    force = openmm.CustomBondForce(
        "-0.5*bond_k*bond_delta^2*log(1-((r-bond_r0)/bond_delta)^2)"
    )
    force.setName("collision_challenge_fene_segments")
    force.addGlobalParameter("bond_k", model.bond_stiffness_kj_per_mol_nm2)
    force.addGlobalParameter("bond_delta", model.maximum_bond_extension_nm)
    force.addGlobalParameter("bond_r0", model.bond_length_nm)
    force.addBond(0, 1)
    force.addBond(2, 3)
    return force


def _wca_segments(model: PolymerModel) -> openmm.CustomNonbondedForce:
    force = openmm.CustomNonbondedForce(
        "step(rc-r)*(4*epsilon*((sigma/r)^12-(sigma/r)^6)+epsilon);"
        "rc=1.122462048309373*sigma"
    )
    force.setName("collision_challenge_wca")
    force.addGlobalParameter("sigma", model.excluded_diameter_nm)
    force.addGlobalParameter("epsilon", model.excluded_epsilon_kj_per_mol)
    for _ in range(4):
        force.addParticle(())
    force.addExclusion(0, 1)
    force.addExclusion(2, 3)
    force.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffNonPeriodic)
    force.setCutoffDistance((2.0 ** (1.0 / 6.0)) * model.excluded_diameter_nm)
    return force


def build_collision_system(model: PolymerModel) -> openmm.System:
    """Build two independent bonds; beads 0--1 are an immobile obstacle."""

    model.validate()
    if model.n_beads != 4:
        raise ValueError("collision challenge requires a four-bead parameter model")
    system = openmm.System()
    system.addParticle(0.0 * unit.dalton)
    system.addParticle(0.0 * unit.dalton)
    system.addParticle(model.particle_mass_dalton * unit.dalton)
    system.addParticle(model.particle_mass_dalton * unit.dalton)
    system.addForce(_fene_segments(model))
    system.addForce(_wca_segments(model))
    return system


def initial_collision_positions(
    model: PolymerModel,
    spec: CollisionChallengeSpec,
) -> np.ndarray:
    """Place two centered segments at the requested crossing angle."""

    model.validate()
    spec.validate()
    half = 0.5 * model.bond_length_nm
    angle = math.radians(spec.angle_degrees)
    direction = np.array((math.cos(angle), math.sin(angle), 0.0))
    positions = np.array(
        (
            (-half, 0.0, 0.0),
            (half, 0.0, 0.0),
            *(tuple(sign * half * direction + (0.0, 0.0, spec.initial_center_height_nm))
              for sign in (-1.0, 1.0)),
        ),
        dtype=np.float64,
    )
    return positions


def _actual_bond_lengths(positions: np.ndarray) -> tuple[float, float]:
    return (
        float(np.linalg.norm(positions[1] - positions[0])),
        float(np.linalg.norm(positions[3] - positions[2])),
    )


def _cross_bead_minimum(positions: np.ndarray) -> float:
    differences = positions[:2, None, :] - positions[None, 2:, :]
    return float(np.linalg.norm(differences, axis=2).min())


def run_collision_challenge(
    spec: CollisionChallengeSpec,
    *,
    model: PolymerModel | None = None,
    platform_name: PlatformName = "Reference",
    device_index: int = 0,
    precision: Literal["single", "mixed", "double"] = "mixed",
) -> CollisionChallengeResult:
    """Run one challenge with CCD after every integration step."""

    spec.validate()
    challenge_model = model or production_collision_model()
    challenge_model.validate()
    initial = initial_collision_positions(challenge_model, spec)
    system = build_collision_system(challenge_model)
    integrator = make_integrator(
        temperature_kelvin=spec.temperature_kelvin,
        collision_rate_per_picosecond=spec.collision_rate_per_picosecond,
        timestep_femtoseconds=spec.timestep_femtoseconds,
        seed=spec.seed,
    )
    start = time.perf_counter()
    context = None
    crossings = 0
    integrated = 0
    finite = True
    error = None
    contact = False
    rebound = False
    maximum_bond = max(_actual_bond_lengths(initial))
    minimum_bead = _cross_bead_minimum(initial)
    minimum_segment = math.inf
    maximum_energy = -math.inf
    minimum_center_z = spec.initial_center_height_nm
    previous = initial
    actual_platform = platform_name
    try:
        context = create_context(
            system,
            integrator,
            platform_name=platform_name,
            device_index=device_index,
            precision=precision,
        )
        actual_platform = context.getPlatform().getName()
        context.setPositions(initial * unit.nanometer)
        velocities = np.zeros((4, 3), dtype=np.float64)
        velocities[2:, 2] = -spec.impact_speed_nm_per_ps
        context.setVelocities(velocities * unit.nanometer / unit.picosecond)
        # Reach the obstacle, then leave enough time to resolve a rebound.
        duration_ps = (
            2.5 * spec.initial_center_height_nm / spec.impact_speed_nm_per_ps + 5.0
        )
        maximum_steps = math.ceil(
            duration_ps * 1000.0 / spec.timestep_femtoseconds
        )
        cutoff = (2.0 ** (1.0 / 6.0)) * challenge_model.excluded_diameter_nm
        rebound_distance = max(0.25 * challenge_model.excluded_diameter_nm, 1.0)
        for step in range(1, maximum_steps + 1):
            integrator.step(1)
            integrated = step
            state = context.getState(getPositions=True, getEnergy=True)
            current = np.asarray(
                state.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
                dtype=np.float64,
            )
            energy = float(
                state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            )
            if not np.isfinite(current).all() or not math.isfinite(energy):
                finite = False
                error = "OpenMM produced non-finite coordinates or potential energy"
                break
            events, diagnostics = detect_crossings(
                previous,
                current,
                interval_index=step - 1,
                cell_size_nm=challenge_model.excluded_diameter_nm,
            )
            crossings += len(events)
            minimum_segment = min(minimum_segment, diagnostics.minimum_distance_nm)
            maximum_bond = max(maximum_bond, *_actual_bond_lengths(current))
            minimum_bead = min(minimum_bead, _cross_bead_minimum(current))
            maximum_energy = max(maximum_energy, energy)
            contact = contact or minimum_bead <= cutoff
            center_z = float(current[2:, 2].mean())
            minimum_center_z = min(minimum_center_z, center_z)
            rebound = rebound or (
                contact and center_z >= minimum_center_z + rebound_distance
            )
            previous = current
            if crossings:
                break
            if rebound:
                break
    except Exception as exc:  # OpenMM exposes platform-specific exception classes.
        finite = False
        error = f"{type(exc).__name__}: {exc}"
    finally:
        if context is not None:
            del context
        del integrator

    if not math.isfinite(minimum_segment):
        minimum_segment = float("nan")
    if not math.isfinite(maximum_energy):
        maximum_energy = float("nan")
    passed = (
        finite
        and contact
        and rebound
        and crossings == 0
        and maximum_bond < challenge_model.maximum_bond_length_nm
    )
    return CollisionChallengeResult(
        spec=asdict(spec),
        requested_platform=platform_name,
        actual_platform=actual_platform,
        integrated_steps=integrated,
        simulated_picoseconds=(
            integrated * spec.timestep_femtoseconds / 1000.0
        ),
        elapsed_seconds=time.perf_counter() - start,
        contact_engaged=contact,
        rebounded=rebound,
        crossing_count=crossings,
        finite=finite,
        maximum_bond_length_nm=maximum_bond,
        minimum_intersegment_bead_distance_nm=minimum_bead,
        minimum_segment_distance_nm=minimum_segment,
        maximum_potential_energy_kj_per_mol=maximum_energy,
        passed=passed,
        error=error,
    )


def zero_failure_upper_probability(trials: int, confidence: float = 0.95) -> float:
    """Exact one-sided Bernoulli upper probability after zero failures."""

    if not isinstance(trials, int) or isinstance(trials, bool) or trials < 1:
        raise ValueError("trials must be a positive integer")
    if not math.isfinite(confidence) or not 0.0 < confidence < 1.0:
        raise ValueError("confidence must lie in (0, 1)")
    return 1.0 - (1.0 - confidence) ** (1.0 / trials)


def collision_matrix_gate(
    results: Sequence[CollisionChallengeResult],
    *,
    required_trials_per_timestep: int = 299,
    target_upper_failure_probability: float = 0.01,
) -> CollisionMatrixGate:
    """Require zero failures and the target bound separately at each timestep."""

    if not results:
        raise ValueError("at least one collision result is required")
    if required_trials_per_timestep < 1:
        raise ValueError("required_trials_per_timestep must be positive")
    if not 0.0 < target_upper_failure_probability < 1.0:
        raise ValueError("target upper failure probability must lie in (0, 1)")
    groups: dict[str, list[CollisionChallengeResult]] = {}
    for result in results:
        key = f"{float(result.spec['timestep_femtoseconds']):g}"
        groups.setdefault(key, []).append(result)
    summaries: dict[str, dict[str, int | float | bool]] = {}
    for key, group in sorted(groups.items(), key=lambda item: float(item[0])):
        failures = sum(not result.passed for result in group)
        crossings = sum(result.crossing_count for result in group)
        upper = zero_failure_upper_probability(len(group)) if failures == 0 else 1.0
        summaries[key] = {
            "trials": len(group),
            "failed_trials": failures,
            "crossings": crossings,
            "zero_failure_upper95": upper,
            "passed": (
                len(group) >= required_trials_per_timestep
                and failures == 0
                and upper < target_upper_failure_probability
            ),
        }
    failed = sum(not result.passed for result in results)
    crossings = sum(result.crossing_count for result in results)
    return CollisionMatrixGate(
        trial_count=len(results),
        crossing_count=crossings,
        failed_trial_count=failed,
        timestep_groups=summaries,
        required_trials_per_timestep=required_trials_per_timestep,
        target_upper_failure_probability=target_upper_failure_probability,
        passed=all(bool(group["passed"]) for group in summaries.values()),
    )
