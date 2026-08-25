"""Versioned YAML configuration for the condensin-II prototype.

Physical quantities carry their units in the field name.  This makes a copied
configuration self-describing and prevents OpenMM's implicit unit conventions
from leaking into the input schema.  Runtime modules may convert these plain
values to ``openmm.unit.Quantity`` objects at their boundary.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, fields
import math
from pathlib import Path, PurePosixPath
from typing import Any, Mapping, TypeVar

import yaml


SCHEMA_VERSION = 2
MOTOR_MODES = {"one_sided_left", "one_sided_right", "two_sided", "mixed"}
PLATFORMS = {"auto", "cpu", "cuda", "opencl", "reference"}
PRECISIONS = {"single", "mixed", "double"}
CONDITION_IDS = {"C0", "C1", "C2", "E1", "E2", "E3"}
_CONDITION_SEMANTICS = {
    "C0": ("none", False),
    "C1": ("frozen", True),
    "C2": ("atp_off", True),
    "E1": ("one_sided", True),
    "E2": ("two_sided", True),
    "E3": ("mixed", True),
}
_CONDITION_ROLES = {
    "C0": "polymer_geometry_baseline",
    "C1": "bridge_only_control",
    "C2": "atp_off_control",
    "E1": "active_one_sided_extrusion",
    "E2": "active_two_sided_extrusion",
    "E3": "active_mixed_extrusion",
}


class ConfigError(ValueError):
    """Raised when a configuration is malformed or internally inconsistent."""


@dataclass(frozen=True)
class ConditionSettings:
    """Scientific condition semantics kept distinct from numerical switches."""

    condition_id: str
    motor_activity: str
    bridge_present: bool

    @property
    def active_extrusion(self) -> bool:
        return self.condition_id in {"E1", "E2", "E3"}

    @property
    def scientific_role(self) -> str:
        return _CONDITION_ROLES[self.condition_id]

    def validate(self) -> None:
        if self.condition_id not in CONDITION_IDS:
            raise ConfigError(
                f"condition.condition_id must be one of {sorted(CONDITION_IDS)}"
            )
        if not isinstance(self.motor_activity, str):
            raise ConfigError("condition.motor_activity must be a string")
        if not isinstance(self.bridge_present, bool):
            raise ConfigError("condition.bridge_present must be a boolean")
        expected = _CONDITION_SEMANTICS[self.condition_id]
        if (self.motor_activity, self.bridge_present) != expected:
            raise ConfigError(
                "condition fields do not match condition_id; expected "
                f"motor_activity={expected[0]!r}, bridge_present={expected[1]!r}"
            )


def _require_int(name: str, value: object, *, minimum: int | None = None) -> None:
    if not isinstance(value, int) or isinstance(value, bool):
        raise ConfigError(f"{name} must be an integer")
    if minimum is not None and value < minimum:
        raise ConfigError(f"{name} must be >= {minimum}")


def _require_number(name: str, value: object, *, positive: bool = False) -> None:
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise ConfigError(f"{name} must be a number")
    if not math.isfinite(value):
        raise ConfigError(f"{name} must be finite")
    if positive and value <= 0:
        raise ConfigError(f"{name} must be > 0")


@dataclass(frozen=True)
class PolymerSettings:
    """Open-chain discretization and endpoint geometry."""

    dna_length_bp: int
    bp_per_bead: int
    bond_length_nm: float
    persistence_length_nm: float
    excluded_diameter_nm: float
    maximum_bond_extension_nm: float
    bond_stiffness_kj_per_mol_nm2: float
    excluded_epsilon_kj_per_mol: float
    particle_mass_dalton: float
    endpoint_guard_beads: int = 1
    initialization_method: str = "u_shape"
    initialization_max_attempts: int = 64

    @property
    def n_beads(self) -> int:
        """Number of beads implied by the contour-length discretization."""

        return self.dna_length_bp // self.bp_per_bead

    def validate(self) -> None:
        _require_int("polymer.dna_length_bp", self.dna_length_bp, minimum=2)
        _require_int("polymer.bp_per_bead", self.bp_per_bead, minimum=1)
        _require_number("polymer.bond_length_nm", self.bond_length_nm, positive=True)
        _require_number(
            "polymer.persistence_length_nm", self.persistence_length_nm, positive=True
        )
        _require_number(
            "polymer.excluded_diameter_nm", self.excluded_diameter_nm, positive=True
        )
        _require_number(
            "polymer.maximum_bond_extension_nm",
            self.maximum_bond_extension_nm,
            positive=True,
        )
        _require_number(
            "polymer.bond_stiffness_kj_per_mol_nm2",
            self.bond_stiffness_kj_per_mol_nm2,
            positive=True,
        )
        _require_number(
            "polymer.excluded_epsilon_kj_per_mol",
            self.excluded_epsilon_kj_per_mol,
            positive=True,
        )
        _require_number(
            "polymer.particle_mass_dalton", self.particle_mass_dalton, positive=True
        )
        _require_int("polymer.endpoint_guard_beads", self.endpoint_guard_beads, minimum=0)
        if self.initialization_method not in {"u_shape", "self_avoiding_wlc"}:
            raise ConfigError(
                "polymer.initialization_method must be u_shape or self_avoiding_wlc"
            )
        _require_int(
            "polymer.initialization_max_attempts",
            self.initialization_max_attempts,
            minimum=1,
        )
        if self.dna_length_bp % self.bp_per_bead:
            raise ConfigError("polymer.dna_length_bp must be divisible by polymer.bp_per_bead")
        if self.n_beads < 2 * self.endpoint_guard_beads + 2:
            raise ConfigError("polymer endpoint guards leave fewer than two usable beads")
        if self.bond_length_nm + self.maximum_bond_extension_nm >= self.excluded_diameter_nm:
            raise ConfigError(
                "polymer maximum bond length must be smaller than excluded diameter"
            )


@dataclass(frozen=True)
class DynamicsSettings:
    """Integrator cadence, with every physical unit explicit in the key."""

    temperature_kelvin: float
    timestep_femtoseconds: float
    collision_rate_per_picosecond: float
    md_steps_per_block: int
    blocks_per_motor_update: int
    total_blocks: int
    save_every_blocks: int
    crossing_check_every_blocks: int = 1

    def validate(self) -> None:
        _require_number(
            "dynamics.temperature_kelvin", self.temperature_kelvin, positive=True
        )
        _require_number(
            "dynamics.timestep_femtoseconds", self.timestep_femtoseconds, positive=True
        )
        _require_number(
            "dynamics.collision_rate_per_picosecond",
            self.collision_rate_per_picosecond,
            positive=True,
        )
        _require_int("dynamics.md_steps_per_block", self.md_steps_per_block, minimum=1)
        _require_int(
            "dynamics.blocks_per_motor_update", self.blocks_per_motor_update, minimum=1
        )
        _require_int("dynamics.total_blocks", self.total_blocks, minimum=1)
        _require_int("dynamics.save_every_blocks", self.save_every_blocks, minimum=1)
        _require_int(
            "dynamics.crossing_check_every_blocks",
            self.crossing_check_every_blocks,
            minimum=1,
        )
        if self.crossing_check_every_blocks != 1:
            raise ConfigError(
                "dynamics.crossing_check_every_blocks must be 1 until the baseline "
                "no-crossing gate has been established"
            )
        for name, cadence in (
            ("save_every_blocks", self.save_every_blocks),
            ("blocks_per_motor_update", self.blocks_per_motor_update),
        ):
            if self.total_blocks % cadence:
                raise ConfigError(f"dynamics.total_blocks must be divisible by dynamics.{name}")


@dataclass(frozen=True)
class MotorSettings:
    """Serializable inputs for the pure-Python motor state machine.

    The runtime motor module deliberately owns its own ``MotorConfig``.  Keeping
    this class named ``MotorSettings`` avoids a circular dependency between YAML
    parsing and motor execution.
    """

    enabled: bool
    mode: str
    initial_left_bead: int
    initial_right_bead: int
    step_size_bp: int
    max_updates: int
    two_sided_fraction: float | None = None
    unbind_after_updates: int | None = None

    @property
    def uses_mixture(self) -> bool:
        return self.mode == "mixed"

    def validate(self) -> None:
        if not isinstance(self.enabled, bool):
            raise ConfigError("motor.enabled must be a boolean")
        if self.mode not in MOTOR_MODES:
            raise ConfigError(f"motor.mode must be one of {sorted(MOTOR_MODES)}")
        _require_int("motor.initial_left_bead", self.initial_left_bead, minimum=0)
        _require_int("motor.initial_right_bead", self.initial_right_bead, minimum=0)
        _require_int("motor.step_size_bp", self.step_size_bp, minimum=1)
        _require_int("motor.max_updates", self.max_updates, minimum=1)
        if self.unbind_after_updates is not None:
            _require_int(
                "motor.unbind_after_updates", self.unbind_after_updates, minimum=1
            )
            if self.unbind_after_updates > self.max_updates:
                raise ConfigError(
                    "motor.unbind_after_updates cannot exceed motor.max_updates"
                )

        if self.uses_mixture:
            _require_number("motor.two_sided_fraction", self.two_sided_fraction)
            assert self.two_sided_fraction is not None
            if not 0.0 <= self.two_sided_fraction <= 1.0:
                raise ConfigError("motor.two_sided_fraction must be between 0 and 1")
        elif self.two_sided_fraction is not None:
            raise ConfigError("motor.two_sided_fraction is only valid for motor.mode=mixed")


@dataclass(frozen=True)
class SlipLinkSettings:
    """Independent dynamic-bond switch, including bridge-only controls."""

    enabled: bool
    equilibrium_length_nm: float
    stiffness_kj_per_mol_nm2: float
    pre_equilibration_blocks: int
    capture_radius_nm: float
    activation_ramp_blocks: int

    def validate(self) -> None:
        if not isinstance(self.enabled, bool):
            raise ConfigError("slip_link.enabled must be a boolean")
        _require_number(
            "slip_link.equilibrium_length_nm", self.equilibrium_length_nm, positive=True
        )
        _require_number(
            "slip_link.stiffness_kj_per_mol_nm2",
            self.stiffness_kj_per_mol_nm2,
            positive=True,
        )
        _require_int(
            "slip_link.pre_equilibration_blocks",
            self.pre_equilibration_blocks,
            minimum=0,
        )
        _require_number(
            "slip_link.capture_radius_nm", self.capture_radius_nm, positive=True
        )
        _require_int(
            "slip_link.activation_ramp_blocks",
            self.activation_ramp_blocks,
            minimum=0,
        )
        if self.capture_radius_nm < self.equilibrium_length_nm:
            raise ConfigError(
                "slip_link.capture_radius_nm must be at least the equilibrium length"
            )
        if self.enabled:
            if self.pre_equilibration_blocks < 1 or self.activation_ramp_blocks < 1:
                raise ConfigError(
                    "enabled slip_link requires positive pre-equilibration and "
                    "activation-ramp blocks"
                )
        elif self.pre_equilibration_blocks != 0 or self.activation_ramp_blocks != 0:
            raise ConfigError(
                "disabled slip_link requires zero pre-equilibration and activation-ramp blocks"
            )


@dataclass(frozen=True)
class GeometrySettings:
    """Double-tether and G00–G11 observation geometry."""

    geometry_id: str
    endpoint_separation_nm: float
    endpoint_tether_k_kj_per_mol_nm2: float
    plane_enabled: bool
    plane_z_nm: float | None
    plane_k_kj_per_mol_nm2: float
    body_force_pn: tuple[float, float, float] | list[float]
    endpoint_constant_force_pn: float

    def validate(self) -> None:
        if self.geometry_id not in {"G00", "G10", "G01", "G11"}:
            raise ConfigError("geometry.geometry_id must be one of G00/G10/G01/G11")
        _require_number(
            "geometry.endpoint_separation_nm", self.endpoint_separation_nm, positive=True
        )
        _require_number(
            "geometry.endpoint_tether_k_kj_per_mol_nm2",
            self.endpoint_tether_k_kj_per_mol_nm2,
            positive=True,
        )
        if not isinstance(self.plane_enabled, bool):
            raise ConfigError("geometry.plane_enabled must be a boolean")
        _require_number(
            "geometry.plane_k_kj_per_mol_nm2", self.plane_k_kj_per_mol_nm2
        )
        if self.plane_k_kj_per_mol_nm2 < 0:
            raise ConfigError("geometry.plane_k_kj_per_mol_nm2 must be non-negative")
        if self.plane_z_nm is not None:
            _require_number("geometry.plane_z_nm", self.plane_z_nm)
        if not isinstance(self.body_force_pn, (tuple, list)) or len(self.body_force_pn) != 3:
            raise ConfigError("geometry.body_force_pn must contain three components")
        for value in self.body_force_pn:
            _require_number("geometry.body_force_pn component", value)
        _require_number(
            "geometry.endpoint_constant_force_pn", self.endpoint_constant_force_pn
        )
        if self.endpoint_constant_force_pn < 0:
            raise ConfigError(
                "geometry.endpoint_constant_force_pn must be non-negative"
            )

        has_body_force = any(value != 0 for value in self.body_force_pn)
        expected_plane = self.geometry_id in {"G10", "G11"}
        expected_body = self.geometry_id in {"G01", "G11"}
        if self.plane_enabled != expected_plane or has_body_force != expected_body:
            raise ConfigError("geometry_id does not match plane/body-force enablement")
        if self.plane_enabled:
            if self.plane_z_nm is None or self.plane_k_kj_per_mol_nm2 <= 0:
                raise ConfigError("enabled plane requires plane_z_nm and positive stiffness")
            if self.plane_z_nm != 0.0:
                raise ConfigError(
                    "the U-shape observation plane must be located at plane_z_nm=0"
                )
        elif self.plane_z_nm is not None or self.plane_k_kj_per_mol_nm2 != 0:
            raise ConfigError("disabled plane requires plane_z_nm=null and zero stiffness")


@dataclass(frozen=True)
class PlatformSettings:
    """OpenMM platform selection without machine-specific paths."""

    name: str = "auto"
    precision: str = "mixed"
    device_index: int | None = None

    def validate(self) -> None:
        if self.name not in PLATFORMS:
            raise ConfigError(f"platform.name must be one of {sorted(PLATFORMS)}")
        if self.precision not in PRECISIONS:
            raise ConfigError(f"platform.precision must be one of {sorted(PRECISIONS)}")
        if self.device_index is not None:
            _require_int("platform.device_index", self.device_index, minimum=0)
            if self.name not in {"cuda", "opencl"}:
                raise ConfigError(
                    "platform.device_index is only valid for platform.name=cuda or opencl"
                )


@dataclass(frozen=True)
class SeedSettings:
    """Independent and replayable random streams."""

    initialization_seed: int
    integrator_seed: int
    motor_seed: int

    def validate(self) -> None:
        names = ("initialization_seed", "integrator_seed", "motor_seed")
        values = tuple(getattr(self, name) for name in names)
        for name, value in zip(names, values, strict=True):
            minimum = 1 if name == "integrator_seed" else 0
            _require_int(f"seeds.{name}", value, minimum=minimum)
        if len(set(values)) != len(values):
            raise ConfigError("seeds must use distinct values for independent random streams")


@dataclass(frozen=True)
class OutputSettings:
    """Portable run-output location and checkpoint cadence."""

    run_name: str
    directory: str
    checkpoint_every_blocks: int

    def validate(self) -> None:
        if not isinstance(self.run_name, str) or not self.run_name.strip():
            raise ConfigError("output.run_name must be a non-empty string")
        if "/" in self.run_name or "\\" in self.run_name or self.run_name in {".", ".."}:
            raise ConfigError("output.run_name must be one portable path component")
        if not isinstance(self.directory, str) or not self.directory:
            raise ConfigError("output.directory must be a non-empty relative path")
        path = PurePosixPath(self.directory.replace("\\", "/"))
        if path.is_absolute() or ".." in path.parts:
            raise ConfigError("output.directory must be relative and cannot contain '..'")
        _require_int(
            "output.checkpoint_every_blocks", self.checkpoint_every_blocks, minimum=1
        )


@dataclass(frozen=True)
class SimulationConfig:
    """Complete schema-version-2 simulation configuration."""

    schema_version: int
    condition: ConditionSettings
    polymer: PolymerSettings
    dynamics: DynamicsSettings
    motor: MotorSettings
    slip_link: SlipLinkSettings
    geometry: GeometrySettings
    platform: PlatformSettings
    seeds: SeedSettings
    output: OutputSettings

    @property
    def motor_step_beads(self) -> int:
        return self.motor.step_size_bp // self.polymer.bp_per_bead

    def validate(self) -> None:
        _require_int("schema_version", self.schema_version, minimum=1)
        if self.schema_version != SCHEMA_VERSION:
            raise ConfigError(
                f"unsupported schema_version {self.schema_version}; expected {SCHEMA_VERSION}"
            )
        for section in (
            self.condition,
            self.polymer,
            self.dynamics,
            self.motor,
            self.slip_link,
            self.geometry,
            self.platform,
            self.seeds,
            self.output,
        ):
            section.validate()

        if (
            self.polymer.initialization_method == "self_avoiding_wlc"
            and self.geometry.plane_enabled
        ):
            raise ConfigError(
                "self_avoiding_wlc initialization currently supports plane-disabled "
                "geometries only"
            )

        if self.motor.step_size_bp % self.polymer.bp_per_bead:
            raise ConfigError("motor.step_size_bp must be divisible by polymer.bp_per_bead")

        lower = self.polymer.endpoint_guard_beads
        upper = self.polymer.n_beads - self.polymer.endpoint_guard_beads - 1
        left = self.motor.initial_left_bead
        right = self.motor.initial_right_bead
        if not lower <= left <= upper or not lower <= right <= upper:
            raise ConfigError("motor initial bead indices must lie inside the endpoint guards")
        if left >= right:
            raise ConfigError("motor.initial_left_bead must be less than initial_right_bead")
        if self.motor.enabled and not self.slip_link.enabled:
            raise ConfigError("an enabled motor requires slip_link.enabled=true")
        self._validate_condition_switches()
        if self.output.checkpoint_every_blocks % self.dynamics.save_every_blocks:
            raise ConfigError(
                "output.checkpoint_every_blocks must be divisible by "
                "dynamics.save_every_blocks"
            )
        if (
            self.slip_link.enabled
            and self.slip_link.pre_equilibration_blocks
            + self.slip_link.activation_ramp_blocks
            > self.dynamics.total_blocks
        ):
            raise ConfigError(
                "slip_link pre-equilibration plus activation ramp cannot exceed "
                "dynamics.total_blocks"
            )

    def _validate_condition_switches(self) -> None:
        """Prevent scientific labels from drifting away from runtime switches."""

        condition_id = self.condition.condition_id
        active = condition_id in {"E1", "E2", "E3"}
        if self.motor.enabled != active:
            raise ConfigError(
                f"condition {condition_id} requires motor.enabled={str(active).lower()}"
            )
        if self.slip_link.enabled != self.condition.bridge_present:
            raise ConfigError(
                f"condition {condition_id} requires slip_link.enabled="
                f"{str(self.condition.bridge_present).lower()}"
            )

        allowed_modes = {
            "C0": {"two_sided"},
            "C1": {"two_sided"},
            "C2": {"two_sided"},
            "E1": {"one_sided_left", "one_sided_right"},
            "E2": {"two_sided"},
            "E3": {"mixed"},
        }[condition_id]
        if self.motor.mode not in allowed_modes:
            raise ConfigError(
                f"condition {condition_id} is incompatible with motor.mode="
                f"{self.motor.mode!r}; expected one of {sorted(allowed_modes)}"
            )
        if not active and self.motor.unbind_after_updates is not None:
            raise ConfigError(
                f"condition {condition_id} requires motor.unbind_after_updates=null"
            )


_T = TypeVar("_T")


def _section(cls: type[_T], value: object, name: str) -> _T:
    if not isinstance(value, Mapping):
        raise ConfigError(f"{name} must be a mapping")
    allowed = {field.name for field in fields(cls)}
    unknown = set(value) - allowed
    if unknown:
        raise ConfigError(f"unknown {name} keys: {', '.join(sorted(map(str, unknown)))}")
    try:
        return cls(**dict(value))
    except TypeError as exc:
        raise ConfigError(f"invalid {name}: {exc}") from exc


def _migrate_schema_v1(raw: Mapping[str, Any]) -> dict[str, Any]:
    """Migrate unambiguous legacy switches to schema v2 condition semantics."""

    if "condition" in raw:
        raise ConfigError(
            "schema_version 1 cannot contain condition; set schema_version: 2"
        )
    motor = raw.get("motor")
    slip_link = raw.get("slip_link")
    if not isinstance(motor, Mapping) or not isinstance(slip_link, Mapping):
        raise ConfigError("legacy schema v1 requires motor and slip_link mappings")
    enabled = motor.get("enabled")
    bridge = slip_link.get("enabled")
    mode = motor.get("mode")
    if enabled is True:
        condition_id = {
            "one_sided_left": "E1",
            "one_sided_right": "E1",
            "two_sided": "E2",
            "mixed": "E3",
        }.get(mode)
        if condition_id is None:
            raise ConfigError("legacy schema v1 has an unsupported active motor mode")
    elif enabled is False and bridge is False:
        condition_id = "C0"
    elif enabled is False and bridge is True:
        raise ConfigError(
            "legacy schema v1 bridge control is ambiguous between C1 and C2; "
            "add condition semantics and set schema_version: 2"
        )
    else:
        raise ConfigError("legacy schema v1 motor/slip_link switches are invalid")
    migrated = dict(raw)
    migrated["schema_version"] = SCHEMA_VERSION
    migrated_slip_link = dict(slip_link)
    migrated_slip_link.setdefault(
        "pre_equilibration_blocks", 1 if bridge is True else 0
    )
    equilibrium_length = migrated_slip_link.get("equilibrium_length_nm")
    if isinstance(equilibrium_length, (int, float)) and not isinstance(
        equilibrium_length, bool
    ):
        migrated_slip_link.setdefault("capture_radius_nm", 2.0 * equilibrium_length)
    migrated_slip_link.setdefault("activation_ramp_blocks", 1 if bridge is True else 0)
    migrated["slip_link"] = migrated_slip_link
    geometry = raw.get("geometry")
    if isinstance(geometry, Mapping):
        migrated_geometry = dict(geometry)
        migrated_geometry.setdefault("endpoint_constant_force_pn", 0.0)
        migrated["geometry"] = migrated_geometry
    motor_activity, bridge_present = _CONDITION_SEMANTICS[condition_id]
    migrated["condition"] = {
        "condition_id": condition_id,
        "motor_activity": motor_activity,
        "bridge_present": bridge_present,
    }
    return migrated


def config_from_dict(raw: Mapping[str, Any]) -> SimulationConfig:
    """Construct and validate a configuration from a plain mapping."""

    if not isinstance(raw, Mapping):
        raise ConfigError("configuration root must be a mapping")
    if raw.get("schema_version") == 1:
        raw = _migrate_schema_v1(raw)
    allowed = {field.name for field in fields(SimulationConfig)}
    unknown = set(raw) - allowed
    if unknown:
        raise ConfigError(f"unknown top-level keys: {', '.join(sorted(map(str, unknown)))}")

    required = allowed
    missing = required - set(raw)
    if missing:
        raise ConfigError(f"missing top-level keys: {', '.join(sorted(missing))}")

    config = SimulationConfig(
        schema_version=raw["schema_version"],
        condition=_section(ConditionSettings, raw["condition"], "condition"),
        polymer=_section(PolymerSettings, raw["polymer"], "polymer"),
        dynamics=_section(DynamicsSettings, raw["dynamics"], "dynamics"),
        motor=_section(MotorSettings, raw["motor"], "motor"),
        slip_link=_section(SlipLinkSettings, raw["slip_link"], "slip_link"),
        geometry=_section(GeometrySettings, raw["geometry"], "geometry"),
        platform=_section(PlatformSettings, raw["platform"], "platform"),
        seeds=_section(SeedSettings, raw["seeds"], "seeds"),
        output=_section(OutputSettings, raw["output"], "output"),
    )
    config.validate()
    return config


def load_config(path: str | Path) -> SimulationConfig:
    """Load UTF-8 YAML, migrate unambiguous v1 inputs, and validate schema v2."""

    source = Path(path)
    try:
        raw = yaml.safe_load(source.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise ConfigError(f"cannot load config {source}: {exc}") from exc
    return config_from_dict(raw)


def dump_config(config: SimulationConfig, path: str | Path) -> Path:
    """Validate and write a canonical, safe YAML representation."""

    config.validate()
    destination = Path(path)
    try:
        destination.write_text(
            yaml.safe_dump(asdict(config), sort_keys=False),
            encoding="utf-8",
        )
    except OSError as exc:
        raise ConfigError(f"cannot write config {destination}: {exc}") from exc
    return destination
