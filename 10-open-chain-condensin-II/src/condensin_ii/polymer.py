"""OpenMM construction primitives for the topology-safe open-chain baseline."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import TYPE_CHECKING, Literal, Sequence

import numpy as np
import openmm
from openmm import unit

if TYPE_CHECKING:
    from .config import SimulationConfig


KJ_PER_MOL_PER_PN_NM = 0.602214076
_OPENMM_MAX_SEED = 2_147_483_646


def derived_velocity_seed(integrator_seed: int) -> int:
    """Domain-separate a deterministic nonzero OpenMM velocity seed."""

    if (
        not isinstance(integrator_seed, int)
        or isinstance(integrator_seed, bool)
        or integrator_seed < 0
    ):
        raise ValueError("integrator_seed must be a non-negative integer")
    return ((integrator_seed + 0x9E3779B9) % _OPENMM_MAX_SEED) + 1


@dataclass(frozen=True)
class PolymerModel:
    """Explicit-unit parameters for one open bead-spring chain."""

    n_beads: int
    bond_length_nm: float
    maximum_bond_extension_nm: float
    bond_stiffness_kj_per_mol_nm2: float
    excluded_diameter_nm: float
    excluded_epsilon_kj_per_mol: float
    persistence_length_nm: float
    temperature_kelvin: float = 300.0
    particle_mass_dalton: float = 100.0

    @property
    def maximum_bond_length_nm(self) -> float:
        return self.bond_length_nm + self.maximum_bond_extension_nm

    @property
    def bending_kj_per_mol(self) -> float:
        thermal_energy = unit.MOLAR_GAS_CONSTANT_R.value_in_unit(
            unit.kilojoule_per_mole / unit.kelvin
        ) * self.temperature_kelvin
        return thermal_energy * self.persistence_length_nm / self.bond_length_nm

    def validate(self) -> None:
        if not isinstance(self.n_beads, int) or isinstance(self.n_beads, bool) or self.n_beads < 4:
            raise ValueError("n_beads must be an integer >= 4")
        numeric = {
            "bond_length_nm": self.bond_length_nm,
            "maximum_bond_extension_nm": self.maximum_bond_extension_nm,
            "bond_stiffness_kj_per_mol_nm2": self.bond_stiffness_kj_per_mol_nm2,
            "excluded_diameter_nm": self.excluded_diameter_nm,
            "excluded_epsilon_kj_per_mol": self.excluded_epsilon_kj_per_mol,
            "persistence_length_nm": self.persistence_length_nm,
            "temperature_kelvin": self.temperature_kelvin,
            "particle_mass_dalton": self.particle_mass_dalton,
        }
        for name, value in numeric.items():
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not math.isfinite(value)
                or value <= 0
            ):
                raise ValueError(f"{name} must be finite and positive")
        if self.maximum_bond_length_nm >= self.excluded_diameter_nm:
            raise ValueError(
                "maximum bond length must be smaller than excluded diameter for the "
                "topology-preserving baseline gate"
            )


@dataclass(frozen=True)
class GeometryForces:
    """Optional tether, surface, curtain-field, and endpoint-force geometry."""

    endpoint_tether_k_kj_per_mol_nm2: float = 0.0
    plane_z_nm: float | None = None
    plane_k_kj_per_mol_nm2: float = 0.0
    body_force_pn: tuple[float, float, float] = (0.0, 0.0, 0.0)
    endpoint_constant_force_pn: float = 0.0

    def validate(self) -> None:
        values = (
            self.endpoint_tether_k_kj_per_mol_nm2,
            self.plane_k_kj_per_mol_nm2,
            *self.body_force_pn,
            self.endpoint_constant_force_pn,
        )
        if any(not isinstance(value, (int, float)) or not math.isfinite(value) for value in values):
            raise ValueError("geometry force values must be finite numbers")
        if self.endpoint_tether_k_kj_per_mol_nm2 < 0 or self.plane_k_kj_per_mol_nm2 < 0:
            raise ValueError("geometry stiffnesses must be non-negative")
        if self.endpoint_constant_force_pn < 0:
            raise ValueError("endpoint_constant_force_pn must be non-negative")
        if self.plane_z_nm is not None and not math.isfinite(self.plane_z_nm):
            raise ValueError("plane_z_nm must be finite or None")
        if self.plane_z_nm is not None and self.plane_k_kj_per_mol_nm2 <= 0:
            raise ValueError("an enabled plane requires positive plane stiffness")
        if self.plane_z_nm is not None and self.plane_z_nm != 0.0:
            raise ValueError("the U-shape observation plane must be located at z=0")


def model_from_config(config: "SimulationConfig") -> PolymerModel:
    """Convert a validated schema-v2 config without hidden physical defaults."""

    config.validate()
    settings = config.polymer
    return PolymerModel(
        n_beads=settings.n_beads,
        bond_length_nm=settings.bond_length_nm,
        maximum_bond_extension_nm=settings.maximum_bond_extension_nm,
        bond_stiffness_kj_per_mol_nm2=settings.bond_stiffness_kj_per_mol_nm2,
        excluded_diameter_nm=settings.excluded_diameter_nm,
        excluded_epsilon_kj_per_mol=settings.excluded_epsilon_kj_per_mol,
        persistence_length_nm=settings.persistence_length_nm,
        temperature_kelvin=config.dynamics.temperature_kelvin,
        particle_mass_dalton=settings.particle_mass_dalton,
    )


def geometry_from_config(config: "SimulationConfig") -> GeometryForces:
    """Convert the validated G00–G11 config to OpenMM force parameters."""

    config.validate()
    settings = config.geometry
    return GeometryForces(
        endpoint_tether_k_kj_per_mol_nm2=settings.endpoint_tether_k_kj_per_mol_nm2,
        plane_z_nm=settings.plane_z_nm if settings.plane_enabled else None,
        plane_k_kj_per_mol_nm2=settings.plane_k_kj_per_mol_nm2,
        body_force_pn=tuple(float(value) for value in settings.body_force_pn),
        endpoint_constant_force_pn=settings.endpoint_constant_force_pn,
    )


def straight_chain(model: PolymerModel) -> np.ndarray:
    """Return a centered straight chain with the requested bond length."""

    model.validate()
    x = np.arange(model.n_beads, dtype=np.float64) * model.bond_length_nm
    x -= x.mean()
    return np.column_stack((x, np.zeros_like(x), np.zeros_like(x)))


def u_shaped_chain(model: PolymerModel, *, endpoint_separation_nm: float) -> np.ndarray:
    """Construct a double-tether U curve above a ``z=0`` repulsive plane.

    Both endpoints lie on the surface at ``z=0``.  The two arms and the U-turn
    extend into positive ``z``, so the initializer never starts the midpoint on
    the repelled ``z < 0`` side of the observation plane.
    """

    model.validate()
    if not math.isfinite(endpoint_separation_nm) or endpoint_separation_nm <= 0:
        raise ValueError("endpoint_separation_nm must be finite and positive")
    radius = endpoint_separation_nm / 2
    total = (model.n_beads - 1) * model.bond_length_nm
    arc = math.pi * radius
    if arc >= total:
        raise ValueError("endpoint separation leaves no contour for the two U arms")
    arm = (total - arc) / 2
    contour = np.linspace(0.0, total, model.n_beads)
    coordinates = np.empty((model.n_beads, 3), dtype=np.float64)
    for index, distance in enumerate(contour):
        if distance <= arm:
            coordinates[index] = (-radius, 0.0, distance)
        elif distance <= arm + arc:
            angle = math.pi - (distance - arm) / radius
            coordinates[index] = (
                radius * math.cos(angle),
                0.0,
                arm + radius * math.sin(angle),
            )
        else:
            coordinates[index] = (radius, 0.0, total - distance)
    coordinates[[0, -1], 2] = 0.0
    return coordinates


def _fene_backbone(model: PolymerModel) -> openmm.CustomBondForce:
    force = openmm.CustomBondForce(
        "-0.5*bond_k*bond_delta^2*log(1-((r-bond_r0)/bond_delta)^2)"
    )
    force.setName("open_chain_fene_backbone")
    force.name = force.getName()
    force.addGlobalParameter("bond_k", model.bond_stiffness_kj_per_mol_nm2)
    force.addGlobalParameter("bond_delta", model.maximum_bond_extension_nm)
    force.addGlobalParameter("bond_r0", model.bond_length_nm)
    for bead in range(model.n_beads - 1):
        force.addBond(bead, bead + 1)
    return force


def _wlc_bending(model: PolymerModel) -> openmm.CustomAngleForce:
    # OpenMM theta uses vectors center->outer, hence a straight contour has theta=pi.
    force = openmm.CustomAngleForce("kappa*(1+cos(theta))")
    force.setName("open_chain_wlc_bending")
    force.name = force.getName()
    force.addGlobalParameter("kappa", model.bending_kj_per_mol)
    for center in range(1, model.n_beads - 1):
        force.addAngle(center - 1, center, center + 1)
    return force


def _wca_excluded_volume(model: PolymerModel) -> openmm.CustomNonbondedForce:
    expression = (
        "step(rc-r)*(4*epsilon*((sigma/r)^12-(sigma/r)^6)+epsilon);"
        "rc=1.122462048309373*sigma"
    )
    force = openmm.CustomNonbondedForce(expression)
    force.setName("open_chain_wca_excluded_volume")
    force.name = force.getName()
    force.addGlobalParameter("sigma", model.excluded_diameter_nm)
    force.addGlobalParameter("epsilon", model.excluded_epsilon_kj_per_mol)
    for _ in range(model.n_beads):
        force.addParticle(())
    for bead in range(model.n_beads - 1):
        force.addExclusion(bead, bead + 1)
    cutoff = 2 ** (1 / 6) * model.excluded_diameter_nm
    force.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffNonPeriodic)
    force.setCutoffDistance(cutoff)
    return force


def _geometry_forces(
    positions_nm: np.ndarray,
    geometry: GeometryForces,
) -> list[openmm.Force]:
    geometry.validate()
    forces: list[openmm.Force] = []
    if geometry.endpoint_tether_k_kj_per_mol_nm2 > 0:
        tether = openmm.CustomExternalForce(
            "0.5*tether_k*((x-x0)^2+(y-y0)^2+(z-z0)^2)"
        )
        tether.setName("endpoint_tethers")
        tether.name = tether.getName()
        tether.addGlobalParameter(
            "tether_k", geometry.endpoint_tether_k_kj_per_mol_nm2
        )
        for name in ("x0", "y0", "z0"):
            tether.addPerParticleParameter(name)
        for bead in (0, positions_nm.shape[0] - 1):
            tether.addParticle(bead, tuple(float(value) for value in positions_nm[bead]))
        forces.append(tether)

    if geometry.plane_z_nm is not None:
        plane = openmm.CustomExternalForce("step(z0-z)*0.5*kplane*(z-z0)^2")
        plane.setName("repulsive_observation_plane")
        plane.name = plane.getName()
        plane.addGlobalParameter("z0", geometry.plane_z_nm)
        plane.addGlobalParameter("kplane", geometry.plane_k_kj_per_mol_nm2)
        for bead in range(positions_nm.shape[0]):
            plane.addParticle(bead)
        forces.append(plane)

    force_vector = np.asarray(geometry.body_force_pn, dtype=float) * KJ_PER_MOL_PER_PN_NM
    if np.any(force_vector):
        body = openmm.CustomExternalForce("-(fx*x+fy*y+fz*z)")
        body.setName("internal_curtain_body_force")
        body.name = body.getName()
        for name, value in zip(("fx", "fy", "fz"), force_vector, strict=True):
            body.addGlobalParameter(name, float(value))
        for bead in range(1, positions_nm.shape[0] - 1):
            body.addParticle(bead)
        forces.append(body)

    if geometry.endpoint_constant_force_pn > 0:
        endpoint_force = openmm.CustomExternalForce(
            "-direction*endpoint_force*x"
        )
        endpoint_force.setName("endpoint_constant_force")
        endpoint_force.name = endpoint_force.getName()
        endpoint_force.addGlobalParameter(
            "endpoint_force",
            geometry.endpoint_constant_force_pn * KJ_PER_MOL_PER_PN_NM,
        )
        endpoint_force.addPerParticleParameter("direction")
        endpoint_force.addParticle(0, (-1.0,))
        endpoint_force.addParticle(positions_nm.shape[0] - 1, (1.0,))
        forces.append(endpoint_force)
    return forces


def build_open_chain_forces(
    model: PolymerModel,
    positions_nm: np.ndarray,
    *,
    geometry: GeometryForces | None = None,
    extra_forces: Sequence[openmm.Force] = (),
) -> tuple[openmm.Force, ...]:
    """Build forces once for either native OpenMM or polychrom lifecycle use."""

    model.validate()
    positions = np.asarray(positions_nm, dtype=np.float64)
    if positions.shape != (model.n_beads, 3) or not np.isfinite(positions).all():
        raise ValueError(f"positions_nm must be finite with shape ({model.n_beads}, 3)")
    forces: list[openmm.Force] = [
        _fene_backbone(model),
        _wlc_bending(model),
        _wca_excluded_volume(model),
    ]
    forces.extend(_geometry_forces(positions, geometry or GeometryForces()))
    for force in extra_forces:
        if not hasattr(force, "name"):
            force.name = force.getName()
        forces.append(force)
    return tuple(forces)


def build_open_chain_system(
    model: PolymerModel,
    positions_nm: np.ndarray,
    *,
    geometry: GeometryForces | None = None,
    extra_forces: Sequence[openmm.Force] = (),
) -> openmm.System:
    """Build a nonperiodic topology-preserving baseline system."""

    system = openmm.System()
    for _ in range(model.n_beads):
        system.addParticle(model.particle_mass_dalton * unit.dalton)
    for force in build_open_chain_forces(
        model,
        positions_nm,
        geometry=geometry,
        extra_forces=extra_forces,
    ):
        system.addForce(force)
    return system


def create_polychrom_simulation(
    model: PolymerModel,
    positions_nm: np.ndarray,
    *,
    geometry: GeometryForces | None = None,
    extra_forces: Sequence[openmm.Force] = (),
    platform_name: Literal["Reference", "CPU", "CUDA"] = "Reference",
    device_index: int = 0,
    precision: Literal["single", "mixed", "double"] = "mixed",
    collision_rate_per_picosecond: float = 1.0,
    timestep_femtoseconds: float = 1.0,
    integrator_seed: int = 1,
    reporters: Sequence[object] = (),
):
    """Create a polychrom ``Simulation`` around the project-owned forces."""

    from polychrom.simulation import Simulation

    model.validate()
    if (
        not isinstance(integrator_seed, int)
        or isinstance(integrator_seed, bool)
        or integrator_seed < 1
    ):
        raise ValueError("integrator_seed must be a positive integer for exact replay")
    simulation = Simulation(
        N=model.n_beads,
        platform=platform_name,
        GPU=str(device_index),
        precision=precision,
        integrator="langevinmiddle",
        temperature=model.temperature_kelvin,
        collision_rate=collision_rate_per_picosecond,
        timestep=timestep_femtoseconds,
        PBCbox=False,
        mass=model.particle_mass_dalton,
        reporters=list(reporters),
        save_decimals=False,
        verbose=False,
    )
    if platform_name == "CPU":
        simulation.properties["Threads"] = "1"
    simulation.integrator.setRandomNumberSeed(integrator_seed)
    simulation.set_data(positions_nm, random_offset=None)
    simulation.add_force(
        build_open_chain_forces(
            model,
            positions_nm,
            geometry=geometry,
            extra_forces=extra_forces,
        )
    )
    # polychrom's lazy ``init_velocities()`` omits OpenMM's randomSeed and
    # therefore draws from ``osrngseed()``.  Eagerly create the Context, then
    # overwrite those unused velocities with a domain-separated deterministic
    # stream before any integration.  Binary resume later restores velocities
    # and RNG state over this freshly built, Hamiltonian-identical Context.
    simulation._apply_forces()
    simulation.forces_applied = True
    simulation.context.setVelocitiesToTemperature(
        model.temperature_kelvin * unit.kelvin,
        derived_velocity_seed(integrator_seed),
    )
    return simulation


def make_integrator(
    *,
    temperature_kelvin: float,
    collision_rate_per_picosecond: float,
    timestep_femtoseconds: float,
    seed: int,
) -> openmm.LangevinMiddleIntegrator:
    """Create a seeded Langevin integrator with explicit units."""

    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 1:
        raise ValueError("seed must be a positive integer for exact replay")
    integrator = openmm.LangevinMiddleIntegrator(
        temperature_kelvin * unit.kelvin,
        collision_rate_per_picosecond / unit.picosecond,
        timestep_femtoseconds * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(seed)
    return integrator


def create_context(
    system: openmm.System,
    integrator: openmm.Integrator,
    *,
    platform_name: Literal["Reference", "CPU", "CUDA"] = "Reference",
    device_index: int = 0,
    precision: Literal["single", "mixed", "double"] = "mixed",
) -> openmm.Context:
    """Create one explicit OpenMM Context without hidden platform fallback."""

    platform = openmm.Platform.getPlatformByName(platform_name)
    properties: dict[str, str] = {}
    if platform_name == "CUDA":
        properties = {"DeviceIndex": str(device_index), "Precision": precision}
    elif platform_name == "CPU":
        properties = {"Threads": "1"}
    return openmm.Context(system, integrator, platform, properties)


def positions_from_context(context: openmm.Context) -> np.ndarray:
    """Read unwrapped nonperiodic positions in nanometres."""

    state = context.getState(getPositions=True)
    return np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
