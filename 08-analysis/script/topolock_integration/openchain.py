"""Fail-closed, read-only admission of a Stage-10 coupled run bundle."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
import json
import math
from pathlib import Path
from types import MappingProxyType
from typing import Any, Mapping

from .alignment import align_motor_events_to_frames
from .contracts import ADMISSION_SCHEMA, EVENT_TIMING_SCHEMA, FEATURE_SCHEMA, TIME_MAPPING_SCHEMA, validate_feature_record
from .errors import GateError, ProvenanceError
from .provenance import canonical_json, load_provenance, sha256_bytes, sha256_file, verify_artifacts


PHASE0_SCHEMA = "urn:topolock:stage10:evidence:phase0:v1"
PHASE1_SCHEMA = "urn:topolock:stage10:evidence:phase1:v1"
PHASE3_SCHEMA = "urn:topolock:stage10:evidence:phase3:v1"
POLYMER_SCHEMA = "urn:topolock:stage10:polymer-contract:v1"
PHASE1_MAX_RELATIVE_MEAN_TOLERANCE = 0.05

REQUIRED_COUPLED_ARTIFACTS = frozenset({
    "admission-gates.json", "config.resolved.yaml", "config.semantic.json",
    "phase1-config.semantic.json",
    "polymer_trajectory.h5", "lef_trajectory.h5", "motor_events.tsv",
    "local_features.jsonl", "event_timing.json", "metadata.json",
    "source-manifest.json", "provenance-source-manifest.json", "polymer-contract.json", "phase0-evidence.json",
    "phase1-evidence.json", "phase3-evidence.json", "time-mapping-evidence.json",
    "phase1-raw-diagnostics.json", "phase1-convergence-windows.json",
    "phase1-source-manifest.json",
    "phase0-device-report.json", "phase0-device-smoke.log",
    "phase3-block-receipts.json",
    "provenance.json",
})

REQUIRED_ROLES = {
    "canonical_config": "config.semantic.json", "resolved_config": "config.resolved.yaml",
    "phase1_canonical_config": "phase1-config.semantic.json",
    "source_manifest": "provenance-source-manifest.json", "stage10_source_manifest": "source-manifest.json",
    "polymer_contract": "polymer-contract.json",
    "polymer_trajectory": "polymer_trajectory.h5", "lef_trajectory": "lef_trajectory.h5",
    "feature_stream": "local_features.jsonl", "motor_events": "motor_events.tsv",
    "event_timing": "event_timing.json", "admission_gates": "admission-gates.json",
    "metadata": "metadata.json", "phase0_evidence": "phase0-evidence.json",
    "phase1_evidence": "phase1-evidence.json", "phase3_evidence": "phase3-evidence.json",
    "phase1_raw_diagnostics": "phase1-raw-diagnostics.json",
    "phase1_convergence_windows": "phase1-convergence-windows.json",
    "phase1_source_manifest": "phase1-source-manifest.json",
    "phase0_device_report": "phase0-device-report.json",
    "phase0_device_smoke_log": "phase0-device-smoke.log",
    "phase3_block_receipts": "phase3-block-receipts.json",
    "time_mapping": "time-mapping-evidence.json",
}

_ATTESTATION_ISSUANCE_TOKEN = object()


@dataclass(frozen=True, init=False)
class Stage10AdmissionAttestation:
    """Immutable result of internal validation plus an external trust decision."""

    run_id: str
    config_sha256: str
    polymer_contract_sha256: str
    chain_id: str
    source_tree_sha256: str
    feature_source_tree_sha256: str
    producer_identity: str
    trusted_output_root: str
    run_root: str
    manifest_sha256: str
    provenance_sha256: str
    feature_stream_sha256: str
    feature_provenance_sha256: str
    time_basis_id: str
    nominal_integrator_seconds_per_block: float
    cross_engine_rate_allowed: bool
    force_protocol: str
    trust_policy_sha256: str
    evidence_sha256: Mapping[str, str]
    _issuance_seal: object = field(repr=False, compare=False)

    @classmethod
    def _issue(cls, *, _token: object, **values: Any) -> "Stage10AdmissionAttestation":
        """Issue only after a complete audit and an external trust-policy decision."""

        if _token is not _ATTESTATION_ISSUANCE_TOKEN:
            raise GateError("Stage-10 attestations can only be issued by the admission audit")
        expected = set(cls.__annotations__) - {"_issuance_seal"}
        if set(values) != expected:
            raise GateError(f"Stage-10 attestation fields mismatch: {sorted(set(values) ^ expected)}")
        instance = object.__new__(cls)
        for name, value in values.items():
            if name == "evidence_sha256":
                value = MappingProxyType(dict(value))
            object.__setattr__(instance, name, value)
        object.__setattr__(instance, "_issuance_seal", _ATTESTATION_ISSUANCE_TOKEN)
        return instance

    def validate_issuance_and_current_bytes(self) -> None:
        """Reject fabricated attestations and any post-audit mutation of admitted bytes."""

        if getattr(self, "_issuance_seal", None) is not _ATTESTATION_ISSUANCE_TOKEN:
            raise GateError("Stage-10 admission attestation was not issued by the admission audit")
        try:
            trusted = Path(self.trusted_output_root).resolve(strict=True)
            run = Path(self.run_root).resolve(strict=True)
        except (OSError, RuntimeError) as exc:
            raise GateError(f"admitted Stage-10 roots are no longer resolvable: {exc}") from exc
        if not trusted.is_dir() or run == trusted or not run.is_relative_to(trusted) or Path(self.run_root).is_symlink():
            raise GateError("admitted Stage-10 root no longer satisfies the external trust boundary")
        expected_policy = sha256_bytes(canonical_json({
            "schema_version": 1, "trusted_output_root": str(trusted),
            "expected_source_tree_sha256": self.source_tree_sha256,
            "expected_producer_identity": self.producer_identity,
        }).encode("utf-8"))
        if self.trust_policy_sha256 != expected_policy:
            raise GateError("Stage-10 attestation trust-policy digest is not derivable")
        # Rehash every file named by the admitted manifest, not just the small
        # evidence subset duplicated in this capability object.
        verify_stage10_manifest(run)
        current = {
            "manifest.json": self.manifest_sha256,
            "provenance.json": self.provenance_sha256,
            "local_features.jsonl": self.feature_stream_sha256,
            **dict(self.evidence_sha256),
        }
        for relative, expected_sha256 in current.items():
            path = run / relative
            if not path.is_file() or path.is_symlink() or sha256_file(path) != expected_sha256:
                raise GateError(f"admitted Stage-10 artifact changed after audit: {relative}")

    def validate_for_features(
        self, *, run_id: str, config_sha256: str, chain_id: str,
        feature_stream_sha256: str, feature_provenance_sha256: str,
        polymer_contract_sha256: str, source_tree_sha256: str,
        feature_source_tree_sha256: str, time_basis_id: str,
    ) -> None:
        """Reject a replay input whose lineage differs from this admission decision."""
        expected = {
            "run_id": self.run_id, "config_sha256": self.config_sha256,
            "chain_id": self.chain_id,
            "feature_stream_sha256": self.feature_stream_sha256,
            "feature_provenance_sha256": self.feature_provenance_sha256,
            "polymer_contract_sha256": self.polymer_contract_sha256,
            "source_tree_sha256": self.source_tree_sha256,
            "feature_source_tree_sha256": self.feature_source_tree_sha256,
            "time_basis_id": self.time_basis_id,
        }
        actual = {
            "run_id": run_id, "config_sha256": config_sha256,
            "chain_id": chain_id, "feature_stream_sha256": feature_stream_sha256,
            "feature_provenance_sha256": feature_provenance_sha256,
            "polymer_contract_sha256": polymer_contract_sha256,
            "source_tree_sha256": source_tree_sha256,
            "feature_source_tree_sha256": feature_source_tree_sha256,
            "time_basis_id": time_basis_id,
        }
        mismatches = sorted(name for name in expected if actual[name] != expected[name])
        if mismatches:
            raise GateError(f"Stage-10 admission attestation lineage mismatch: {mismatches}")


def _digest(value: Any, name: str) -> str:
    if not isinstance(value, str) or len(value) != 64 or any(char not in "0123456789abcdef" for char in value):
        raise GateError(f"{name} must be a lowercase SHA-256 digest")
    return value


def _json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ProvenanceError(f"cannot read {path.name}: {exc}") from exc
    if not isinstance(value, dict):
        raise ProvenanceError(f"{path.name} must contain an object")
    return value


def _keys(value: Any, expected: set[str], name: str) -> Mapping[str, Any]:
    if not isinstance(value, Mapping) or set(value) != expected:
        actual = set(value) if isinstance(value, Mapping) else set()
        raise GateError(f"{name} fields mismatch: {sorted(actual ^ expected)}")
    return value


def _integer(value: Any, name: str, minimum: int = 0) -> int:
    if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
        raise GateError(f"{name} must be an integer >= {minimum}")
    return value


def _number(value: Any, name: str, *, positive: bool = False, minimum: float | None = None) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
        raise GateError(f"{name} must be finite")
    result = float(value)
    if positive and result <= 0:
        raise GateError(f"{name} must be > 0")
    if minimum is not None and result < minimum:
        raise GateError(f"{name} must be >= {minimum}")
    return result


def _safe_file(root: Path, relative: str) -> Path:
    if not isinstance(relative, str) or not relative:
        raise ProvenanceError("manifest paths must be non-empty strings")
    path = Path(relative)
    if path.is_absolute() or path.as_posix() != relative or any(part in {"", ".", ".."} for part in path.parts):
        raise ProvenanceError(f"unsafe manifest path: {relative!r}")
    candidate = root / path
    if candidate.is_symlink() or any(parent.is_symlink() for parent in candidate.parents if parent != root.parent):
        raise ProvenanceError(f"manifest artifact path contains a symlink: {relative}")
    try:
        resolved, base = candidate.resolve(strict=True), root.resolve(strict=True)
    except FileNotFoundError as exc:
        raise ProvenanceError(f"stage-10 artifact missing: {relative}") from exc
    if not resolved.is_relative_to(base) or not resolved.is_file():
        raise ProvenanceError(f"manifest artifact escapes run directory: {relative}")
    return resolved


def verify_stage10_manifest(run_dir: str | Path) -> dict[str, Any]:
    root = Path(run_dir)
    manifest = _json(root / "manifest.json")
    _keys(manifest, {"schema_version", "files"}, "Stage-10 manifest")
    if manifest["schema_version"] != 1 or not isinstance(manifest["files"], dict):
        raise ProvenanceError("stage-10 manifest schema v1 is required")
    for relative, expected in manifest["files"].items():
        path = _safe_file(root, relative)
        _keys(expected, {"bytes", "sha256"}, f"manifest entry {relative}")
        if not isinstance(expected["bytes"], int) or isinstance(expected["bytes"], bool) or expected["bytes"] < 0:
            raise ProvenanceError(f"invalid manifest size: {relative}")
        _digest(expected["sha256"], f"manifest {relative} sha256")
        if path.stat().st_size != expected["bytes"] or sha256_file(path) != expected["sha256"]:
            raise ProvenanceError(f"stage-10 artifact integrity mismatch: {relative}")
    return manifest


def _load_config(path: Path) -> tuple[dict[str, Any], str, int]:
    """Mirror Stage-10 schema-v2 validation and its asdict-equivalent hash."""
    try:
        import yaml
    except ImportError as exc:
        raise GateError("Stage-10 YAML admission requires PyYAML") from exc
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError) as exc:
        raise GateError(f"cannot load resolved Stage-10 config: {exc}") from exc
    top = {"schema_version", "condition", "polymer", "dynamics", "motor", "slip_link", "geometry", "platform", "seeds", "output"}
    config = dict(_keys(raw, top, "Stage-10 config"))
    if config["schema_version"] != 2 or isinstance(config["schema_version"], bool):
        raise GateError("strict Stage-10 config schema_version 2 is required")

    condition = _keys(config["condition"], {"condition_id", "motor_activity", "bridge_present"}, "condition")
    semantics = {"C0": ("none", False), "C1": ("frozen", True), "C2": ("atp_off", True), "E1": ("one_sided", True), "E2": ("two_sided", True), "E3": ("mixed", True)}
    cid = condition["condition_id"]
    if cid not in semantics or (condition["motor_activity"], condition["bridge_present"]) != semantics[cid]:
        raise GateError("condition semantics do not match condition_id")

    pfields = {"dna_length_bp", "bp_per_bead", "bond_length_nm", "persistence_length_nm", "excluded_diameter_nm", "maximum_bond_extension_nm", "bond_stiffness_kj_per_mol_nm2", "excluded_epsilon_kj_per_mol", "particle_mass_dalton", "endpoint_guard_beads", "initialization_method", "initialization_max_attempts"}
    polymer = _keys(config["polymer"], pfields, "polymer")
    dna, bp = _integer(polymer["dna_length_bp"], "dna_length_bp", 2), _integer(polymer["bp_per_bead"], "bp_per_bead", 1)
    if dna % bp:
        raise GateError("dna_length_bp must be divisible by bp_per_bead")
    n_beads = dna // bp
    for name in ("bond_length_nm", "persistence_length_nm", "excluded_diameter_nm", "maximum_bond_extension_nm", "bond_stiffness_kj_per_mol_nm2", "excluded_epsilon_kj_per_mol", "particle_mass_dalton"):
        _number(polymer[name], f"polymer.{name}", positive=True)
    guard = _integer(polymer["endpoint_guard_beads"], "endpoint_guard_beads")
    _integer(polymer["initialization_max_attempts"], "initialization_max_attempts", 1)
    if polymer["initialization_method"] not in {"u_shape", "self_avoiding_wlc"} or n_beads < 2 * guard + 2:
        raise GateError("invalid polymer initialization/endpoint guards")
    if polymer["bond_length_nm"] + polymer["maximum_bond_extension_nm"] >= polymer["excluded_diameter_nm"]:
        raise GateError("polymer maximum bond length must be smaller than excluded diameter")

    dfields = {"temperature_kelvin", "timestep_femtoseconds", "collision_rate_per_picosecond", "md_steps_per_block", "blocks_per_motor_update", "total_blocks", "save_every_blocks", "crossing_check_every_blocks"}
    dynamics = _keys(config["dynamics"], dfields, "dynamics")
    for name in ("temperature_kelvin", "timestep_femtoseconds", "collision_rate_per_picosecond"):
        _number(dynamics[name], f"dynamics.{name}", positive=True)
    for name in ("md_steps_per_block", "blocks_per_motor_update", "total_blocks", "save_every_blocks"):
        _integer(dynamics[name], f"dynamics.{name}", 1)
    if dynamics["crossing_check_every_blocks"] != 1:
        raise GateError("crossing_check_every_blocks must be 1")
    if any(dynamics["total_blocks"] % dynamics[name] for name in ("blocks_per_motor_update", "save_every_blocks")):
        raise GateError("total_blocks must be divisible by motor/save cadence")

    mfields = {"enabled", "mode", "initial_left_bead", "initial_right_bead", "step_size_bp", "max_updates", "two_sided_fraction", "unbind_after_updates"}
    motor = _keys(config["motor"], mfields, "motor")
    if not isinstance(motor["enabled"], bool) or motor["mode"] not in {"one_sided_left", "one_sided_right", "two_sided", "mixed"}:
        raise GateError("invalid motor enabled/mode")
    left, right = _integer(motor["initial_left_bead"], "initial_left_bead"), _integer(motor["initial_right_bead"], "initial_right_bead")
    step, updates = _integer(motor["step_size_bp"], "step_size_bp", 1), _integer(motor["max_updates"], "max_updates", 1)
    if step % bp or not guard <= left < right <= n_beads - guard - 1:
        raise GateError("motor discretization/anchors violate polymer contract")
    if motor["mode"] == "mixed":
        fraction = _number(motor["two_sided_fraction"], "two_sided_fraction")
        if not 0 <= fraction <= 1:
            raise GateError("two_sided_fraction must lie in [0,1]")
    elif motor["two_sided_fraction"] is not None:
        raise GateError("two_sided_fraction is only valid for mixed mode")
    if motor["unbind_after_updates"] is not None and _integer(motor["unbind_after_updates"], "unbind_after_updates", 1) > updates:
        raise GateError("unbind_after_updates exceeds max_updates")

    sfields = {"enabled", "equilibrium_length_nm", "stiffness_kj_per_mol_nm2", "pre_equilibration_blocks", "capture_radius_nm", "activation_ramp_blocks"}
    slip = _keys(config["slip_link"], sfields, "slip_link")
    if not isinstance(slip["enabled"], bool):
        raise GateError("slip_link.enabled must be boolean")
    for name in ("equilibrium_length_nm", "stiffness_kj_per_mol_nm2", "capture_radius_nm"):
        _number(slip[name], f"slip_link.{name}", positive=True)
    pre, ramp = _integer(slip["pre_equilibration_blocks"], "pre_equilibration_blocks"), _integer(slip["activation_ramp_blocks"], "activation_ramp_blocks")
    if slip["capture_radius_nm"] < slip["equilibrium_length_nm"] or (slip["enabled"] and (not pre or not ramp)) or (not slip["enabled"] and (pre or ramp)) or pre + ramp > dynamics["total_blocks"]:
        raise GateError("invalid slip-link capture/activation schedule")
    if dynamics["blocks_per_motor_update"] % dynamics["save_every_blocks"] or (pre + ramp) % dynamics["save_every_blocks"]:
        raise GateError("Stage-10 v1 requires motor cadence and activation to align to saved feature boundaries")

    gfields = {"geometry_id", "endpoint_separation_nm", "endpoint_tether_k_kj_per_mol_nm2", "plane_enabled", "plane_z_nm", "plane_k_kj_per_mol_nm2", "body_force_pn", "endpoint_constant_force_pn"}
    geometry = _keys(config["geometry"], gfields, "geometry")
    if geometry["geometry_id"] not in {"G00", "G10", "G01", "G11"} or not isinstance(geometry["plane_enabled"], bool):
        raise GateError("invalid geometry id/plane switch")
    _number(geometry["endpoint_separation_nm"], "endpoint_separation_nm", positive=True)
    endpoint_tether = _number(geometry["endpoint_tether_k_kj_per_mol_nm2"], "endpoint_tether_k", minimum=0)
    plane_k = _number(geometry["plane_k_kj_per_mol_nm2"], "plane_k", minimum=0)
    endpoint_force = _number(geometry["endpoint_constant_force_pn"], "endpoint_constant_force", minimum=0)
    if endpoint_force > 0 and endpoint_tether > 0:
        raise GateError("pure constant-force protocol unavailable: Stage-10 also applies endpoint tethers")
    body = geometry["body_force_pn"]
    if not isinstance(body, list) or len(body) != 3:
        raise GateError("body_force_pn must contain three components")
    has_body = any(_number(value, "body force") != 0 for value in body)
    if has_body and endpoint_force > 0:
        raise GateError("body force and endpoint constant force cannot be active together")
    expected_plane, expected_body = geometry["geometry_id"] in {"G10", "G11"}, geometry["geometry_id"] in {"G01", "G11"}
    if geometry["plane_enabled"] != expected_plane or has_body != expected_body:
        raise GateError("geometry_id does not match plane/body-force switches")
    if expected_plane and (geometry["plane_z_nm"] != 0.0 or plane_k <= 0):
        raise GateError("enabled plane requires z=0 and positive stiffness")
    if not expected_plane and (geometry["plane_z_nm"] is not None or plane_k != 0):
        raise GateError("disabled plane requires null z and zero stiffness")

    platform = _keys(config["platform"], {"name", "precision", "device_index"}, "platform")
    if platform["name"] not in {"auto", "cpu", "cuda", "opencl", "reference"} or platform["precision"] not in {"single", "mixed", "double"}:
        raise GateError("invalid platform")
    if platform["device_index"] is not None and (platform["name"] not in {"cuda", "opencl"} or _integer(platform["device_index"], "device_index") < 0):
        raise GateError("device_index requires cuda/opencl")
    seeds = _keys(config["seeds"], {"initialization_seed", "integrator_seed", "motor_seed"}, "seeds")
    seed_values = [_integer(value, "seed") for value in seeds.values()]
    if len(set(seed_values)) != 3:
        raise GateError("seeds must be distinct")
    output = _keys(config["output"], {"run_name", "directory", "checkpoint_every_blocks"}, "output")
    if not isinstance(output["run_name"], str) or not output["run_name"] or any(char in output["run_name"] for char in "/\\"):
        raise GateError("invalid output.run_name")
    directory = output["directory"]
    if not isinstance(directory, str) or not directory or Path(directory).is_absolute() or ".." in Path(directory).parts:
        raise GateError("output.directory must be relative")
    if _integer(output["checkpoint_every_blocks"], "checkpoint cadence", 1) % dynamics["save_every_blocks"]:
        raise GateError("checkpoint cadence must be divisible by save cadence")

    active = cid in {"E1", "E2", "E3"}
    allowed_modes = {"C0": {"two_sided"}, "C1": {"two_sided"}, "C2": {"two_sided"}, "E1": {"one_sided_left", "one_sided_right"}, "E2": {"two_sided"}, "E3": {"mixed"}}
    if motor["enabled"] != active or slip["enabled"] != condition["bridge_present"] or motor["mode"] not in allowed_modes[cid]:
        raise GateError("condition label disagrees with runtime switches")
    if not active and motor["unbind_after_updates"] is not None:
        raise GateError("inactive condition cannot unbind after updates")
    if polymer["initialization_method"] == "self_avoiding_wlc" and geometry["plane_enabled"]:
        raise GateError("self_avoiding_wlc requires plane-disabled geometry")
    semantic_sha = sha256_bytes(canonical_json(config).encode("utf-8"))
    return config, semantic_sha, n_beads


def _polymer_physics_sha(config: Mapping[str, Any]) -> str:
    dynamics = config["dynamics"]
    value = {
        "schema_version": 1,
        "polymer": config["polymer"],
        "dynamics": {
            name: dynamics[name] for name in (
                "temperature_kelvin", "timestep_femtoseconds",
                "collision_rate_per_picosecond", "md_steps_per_block",
                "crossing_check_every_blocks",
            )
        },
        "geometry": config["geometry"],
    }
    return sha256_bytes(canonical_json(value).encode("utf-8"))


def _polymer_contract(path: Path, config: Mapping[str, Any], config_sha: str) -> tuple[str, str]:
    value = _json(path)
    expected = {"$schema", "schema_version", "config_sha256", "polymer_physics_sha256", "chain_form", "chain_id", "n_beads", "dna_length_bp", "bp_per_bead", "bond_length_nm", "persistence_length_nm", "excluded_diameter_nm", "maximum_bond_extension_nm", "endpoint_guard_beads", "crossing_policy"}
    _keys(value, expected, "polymer contract")
    if value["$schema"] != POLYMER_SCHEMA or value["schema_version"] != 1 or value["chain_form"] != "open_chain" or not isinstance(value["chain_id"], str) or not value["chain_id"] or value["config_sha256"] != config_sha:
        raise GateError("polymer contract schema/config/chain mismatch")
    polymer = config["polymer"]
    bindings = {"n_beads": polymer["dna_length_bp"] // polymer["bp_per_bead"], "dna_length_bp": polymer["dna_length_bp"], "bp_per_bead": polymer["bp_per_bead"], "bond_length_nm": polymer["bond_length_nm"], "persistence_length_nm": polymer["persistence_length_nm"], "excluded_diameter_nm": polymer["excluded_diameter_nm"], "maximum_bond_extension_nm": polymer["maximum_bond_extension_nm"], "endpoint_guard_beads": polymer["endpoint_guard_beads"]}
    if any(value[name] != expected_value for name, expected_value in bindings.items()):
        raise GateError("polymer contract does not match resolved config")
    if value["crossing_policy"] != {"execution": "disabled", "ccd_check_every_blocks": 1, "bond_limit_checked": True}:
        raise GateError("polymer crossing policy mismatch")
    physics_sha = _polymer_physics_sha(config)
    if value["polymer_physics_sha256"] != physics_sha:
        raise GateError("polymer contract physics digest mismatch")
    semantic = canonical_json(value).encode("utf-8")
    if path.read_bytes() != semantic:
        raise GateError("polymer contract must use canonical JSON bytes")
    return sha256_bytes(semantic), physics_sha


def _provenance(root: Path, manifest_files: Mapping[str, Any]) -> dict[str, Any]:
    provenance = load_provenance(root / "provenance.json")
    verify_artifacts(root, provenance)
    if provenance["data_class"] != "real" or provenance["source_stage"] != "10-open-chain-condensin-II":
        raise GateError("Stage-10 provenance class/source mismatch")
    for role, relative in REQUIRED_ROLES.items():
        if provenance["artifact_roles"].get(role) != relative:
            raise GateError(f"Stage-10 provenance role mismatch: {role}")
        if provenance["artifacts"].get(relative) != manifest_files.get(relative):
            raise GateError(f"artifact lacks identical provenance/manifest coverage: {relative}")
    return provenance


def _bound_dynamic_artifact(
    root: Path, manifest_files: Mapping[str, Any], provenance: Mapping[str, Any],
    relative: Any, digest: Any, *, label: str,
) -> Path:
    if not isinstance(relative, str) or not relative:
        raise GateError(f"{label} artifact path is required")
    expected = manifest_files.get(relative)
    if expected is None or provenance["artifacts"].get(relative) != expected:
        raise GateError(f"{label} artifact is not identically manifest/provenance-covered")
    path = _safe_file(root, relative)
    if _digest(digest, f"{label} digest") != expected["sha256"] or sha256_file(path) != digest:
        raise GateError(f"{label} digest mismatch")
    return path


def _integrated_tau_blocks(records: list[Mapping[str, Any]]) -> float:
    blocks = [int(record["md_block"]) for record in records]
    if len(blocks) < 6:
        raise GateError("Phase-1 trajectory requires at least six observable samples")
    cadence = blocks[1] - blocks[0]
    if cadence < 1 or blocks != list(range(blocks[0], blocks[-1] + cadence, cadence)):
        raise GateError("Phase-1 trajectory observable cadence is not uniform")
    tau_values: list[float] = []
    for name in ("q1", "q2", "q3", "rg"):
        series = [_number(record[name], f"Phase-1 {name}") for record in records]
        mean = sum(series) / len(series)
        centered = [value - mean for value in series]
        variance = sum(value * value for value in centered) / len(centered)
        if variance <= 1e-24:
            tau_values.append(0.5 * cadence)
            continue
        tau_samples = 0.5
        for lag in range(1, len(series) // 2 + 1):
            covariance = sum(
                centered[index] * centered[index + lag]
                for index in range(len(series) - lag)
            ) / (len(series) - lag)
            rho = covariance / variance
            if rho <= 0:
                break
            tau_samples += rho
        tau_values.append(max(0.5, tau_samples) * cadence)
    return max(tau_values)


def _validate_phase1_replica(
    root: Path, manifest_files: Mapping[str, Any], provenance: Mapping[str, Any],
    record: Mapping[str, Any], *, base_config: Mapping[str, Any], polymer_physics_sha: str,
) -> dict[str, Any]:
    fields = {
        "replica_id", "run_id", "config_artifact", "config_sha256",
        "initialization_seed", "integrator_seed", "trajectory_artifact",
        "trajectory_sha256", "ccd_artifact", "ccd_sha256",
        "convergence_artifact", "convergence_sha256",
    }
    item = _keys(record, fields, "Phase-1 raw replica record")
    replica_id, run_id = item["replica_id"], item["run_id"]
    if not isinstance(replica_id, str) or not replica_id or not isinstance(run_id, str) or not run_id:
        raise GateError("Phase-1 replica/run identity is invalid")
    config_path = _bound_dynamic_artifact(
        root, manifest_files, provenance, item["config_artifact"], item["config_sha256"],
        label=f"Phase-1 {replica_id} config",
    )
    replica_config, config_sha, _ = _load_config(config_path)
    if config_sha != item["config_sha256"] or replica_config["output"]["run_name"] != run_id:
        raise GateError("Phase-1 replica config/run digest mismatch")
    if replica_config["condition"]["condition_id"] != "C0" or replica_config["motor"]["enabled"] or replica_config["slip_link"]["enabled"]:
        raise GateError("Phase-1 replica config is not a polymer-only C0 run")
    invariant_sections = {
        "schema_version", "condition", "polymer", "dynamics", "motor",
        "slip_link", "geometry", "platform",
    }
    if any(replica_config[name] != base_config[name] for name in invariant_sections):
        raise GateError("Phase-1 replica differs from the base plan outside run/seeds")
    if any(
        replica_config["output"][name] != base_config["output"][name]
        for name in ("directory", "checkpoint_every_blocks")
    ):
        raise GateError("Phase-1 replica output cadence/directory differs from the base plan")
    if _polymer_physics_sha(replica_config) != polymer_physics_sha:
        raise GateError("Phase-1 replica polymer physics differs from coupled run")
    init_seed = _integer(item["initialization_seed"], "Phase-1 initialization_seed")
    integrator_seed = _integer(item["integrator_seed"], "Phase-1 integrator_seed")
    if (replica_config["seeds"]["initialization_seed"], replica_config["seeds"]["integrator_seed"]) != (init_seed, integrator_seed):
        raise GateError("Phase-1 replica seeds disagree with its canonical config")

    trajectory_path = _bound_dynamic_artifact(
        root, manifest_files, provenance, item["trajectory_artifact"], item["trajectory_sha256"],
        label=f"Phase-1 {replica_id} trajectory",
    )
    trajectory = _json(trajectory_path)
    _keys(trajectory, {"$schema", "replica_id", "run_id", "config_sha256", "initialization_seed", "integrator_seed", "records"}, "Phase-1 replica trajectory")
    if (
        trajectory["$schema"] != "urn:topolock:stage10:phase1-observable-trajectory:v1"
        or trajectory["replica_id"] != replica_id or trajectory["run_id"] != run_id
        or trajectory["config_sha256"] != config_sha
        or trajectory["initialization_seed"] != init_seed
        or trajectory["integrator_seed"] != integrator_seed
        or not isinstance(trajectory["records"], list)
    ):
        raise GateError("Phase-1 replica trajectory identity mismatch")
    observations: list[Mapping[str, Any]] = []
    for raw_observation in trajectory["records"]:
        observation = _keys(raw_observation, {"md_block", "q1", "q2", "q3", "rg"}, "Phase-1 observable sample")
        _integer(observation["md_block"], "Phase-1 observable md_block")
        for name in ("q1", "q2", "q3", "rg"):
            _number(observation[name], f"Phase-1 observable {name}")
        observations.append(observation)
    if not observations or observations[0]["md_block"] != 0 or observations[-1]["md_block"] != replica_config["dynamics"]["total_blocks"]:
        raise GateError("Phase-1 observable trajectory does not span the configured run")

    ccd_path = _bound_dynamic_artifact(
        root, manifest_files, provenance, item["ccd_artifact"], item["ccd_sha256"],
        label=f"Phase-1 {replica_id} CCD",
    )
    ccd = _json(ccd_path)
    _keys(ccd, {"$schema", "replica_id", "run_id", "config_sha256", "records"}, "Phase-1 CCD receipts")
    if ccd["$schema"] != "urn:topolock:stage10:phase1-ccd-receipts:v1" or (ccd["replica_id"], ccd["run_id"], ccd["config_sha256"]) != (replica_id, run_id, config_sha) or not isinstance(ccd["records"], list):
        raise GateError("Phase-1 CCD receipt identity mismatch")
    expected_blocks = list(range(1, replica_config["dynamics"]["total_blocks"] + 1))
    crossing_count = bond_violations = 0
    if len(ccd["records"]) != len(expected_blocks):
        raise GateError("Phase-1 CCD receipts do not cover every simulation block")
    for expected_block, raw_receipt in zip(expected_blocks, ccd["records"], strict=True):
        receipt = _keys(raw_receipt, {"md_block", "ccd_checked", "crossing_detected", "bond_limit_violation"}, "Phase-1 CCD receipt")
        if receipt["md_block"] != expected_block or receipt["ccd_checked"] is not True or not isinstance(receipt["crossing_detected"], bool) or not isinstance(receipt["bond_limit_violation"], bool):
            raise GateError("Phase-1 CCD receipt sequence/payload is invalid")
        crossing_count += int(receipt["crossing_detected"])
        bond_violations += int(receipt["bond_limit_violation"])

    convergence_path = _bound_dynamic_artifact(
        root, manifest_files, provenance, item["convergence_artifact"], item["convergence_sha256"],
        label=f"Phase-1 {replica_id} convergence",
    )
    convergence = _json(convergence_path)
    _keys(convergence, {"$schema", "replica_id", "trajectory_sha256", "relative_mean_tolerance", "windows"}, "Phase-1 convergence artifact")
    tolerance = _number(convergence["relative_mean_tolerance"], "relative_mean_tolerance", positive=True)
    if tolerance > PHASE1_MAX_RELATIVE_MEAN_TOLERANCE:
        raise GateError("Phase-1 relative mean tolerance exceeds the fail-closed policy maximum")
    if convergence["$schema"] != "urn:topolock:stage10:phase1-convergence-replica:v1" or convergence["replica_id"] != replica_id or convergence["trajectory_sha256"] != item["trajectory_sha256"] or not isinstance(convergence["windows"], list) or len(convergence["windows"]) < 3:
        raise GateError("Phase-1 convergence artifact identity/window coverage mismatch")
    covered: list[int] = []
    means_by_name: dict[str, list[float]] = {name: [] for name in ("q1", "q2", "q3", "rg")}
    for raw_window in convergence["windows"]:
        window = _keys(raw_window, {"start_index", "end_index", "means"}, "Phase-1 convergence window")
        start = _integer(window["start_index"], "window start_index")
        end = _integer(window["end_index"], "window end_index", 1)
        if start >= end or end > len(observations):
            raise GateError("Phase-1 convergence window range is invalid")
        covered.extend(range(start, end))
        means = _keys(window["means"], {"q1", "q2", "q3", "rg"}, "Phase-1 convergence window means")
        for name in means_by_name:
            recomputed = sum(float(observations[index][name]) for index in range(start, end)) / (end - start)
            if not math.isclose(float(means[name]), recomputed, rel_tol=1e-12, abs_tol=1e-12):
                raise GateError("Phase-1 convergence window mean is not trajectory-derived")
            means_by_name[name].append(recomputed)
    if covered != list(range(len(observations))):
        raise GateError("Phase-1 convergence windows must partition the complete trajectory")
    stationarity_passed = True
    observable_means: dict[str, float] = {}
    for name, window_means in means_by_name.items():
        overall = sum(float(record[name]) for record in observations) / len(observations)
        observable_means[name] = overall
        scale = max(abs(overall), 1e-12)
        if (max(window_means) - min(window_means)) / scale > tolerance:
            stationarity_passed = False
    return {
        "replica_id": replica_id, "run_id": run_id, "config_sha256": config_sha,
        "initialization_seed": init_seed, "integrator_seed": integrator_seed,
        "observed_chain_time_blocks": replica_config["dynamics"]["total_blocks"],
        "crossing_count": crossing_count, "bond_limit_violation_intervals": bond_violations,
        "ccd_checked_intervals": len(ccd["records"]),
        "tau_blocks": _integrated_tau_blocks(observations),
        "independent_windows": len(convergence["windows"]),
        "stationarity_passed": stationarity_passed,
        "relative_mean_tolerance": tolerance,
        "observable_means": observable_means,
        "trajectory_sha256": item["trajectory_sha256"],
        "convergence_sha256": item["convergence_sha256"],
    }


def _evidence(
    root: Path, gate: Mapping[str, Any], metadata: Mapping[str, Any],
    contract_sha: str, polymer_physics_sha: str, config: Mapping[str, Any],
    phase1_source_tree_sha256: str, manifest_files: Mapping[str, Any],
    provenance: Mapping[str, Any],
) -> dict[str, Any]:
    p0 = _json(root / gate["phase0"]["evidence_artifact"])
    _keys(p0, {"$schema", "schema_version", "phase0_gate", "software_gate", "cuda_phase3_device_gate", "required_status", "device_report_sha256"}, "Phase-0 evidence")
    if p0["$schema"] != PHASE0_SCHEMA or p0["schema_version"] != 1:
        raise GateError("Phase-0 evidence schema mismatch")
    if p0["phase0_gate"] != {"status": "pass", "complete": True} or p0["software_gate"] != {"status": "pass"} or p0["cuda_phase3_device_gate"] != {"status": "pass", "phase3_cuda_authorized": True} or p0["required_status"] != "pass":
        raise GateError("Phase-0 full/software/real-device CUDA gate did not pass")
    device_report_path = _bound_dynamic_artifact(
        root, manifest_files, provenance, "phase0-device-report.json",
        p0["device_report_sha256"], label="Phase-0 device report",
    )
    device = _json(device_report_path)
    _keys(device, {"$schema", "producer_identity", "source_tree_sha256", "platform", "device_uuid", "device_name", "driver_version", "openmm_version", "visible_device_count", "smoke_test_passed", "smoke_log_sha256"}, "Phase-0 device report")
    if (
        device["$schema"] != "urn:topolock:stage10:phase0-device-report:v1"
        or device["producer_identity"] != metadata["producer_identity"]
        or device["source_tree_sha256"] != metadata["source_tree"]["tree_sha256"]
        or device["platform"] != "CUDA" or _integer(device["visible_device_count"], "visible_device_count", 1) < 1
        or not all(isinstance(device[name], str) and device[name] for name in ("device_uuid", "device_name", "driver_version", "openmm_version"))
        or device["smoke_test_passed"] is not True
    ):
        raise GateError("Phase-0 raw real-device report did not pass")
    smoke_path = _bound_dynamic_artifact(
        root, manifest_files, provenance, "phase0-device-smoke.log",
        device["smoke_log_sha256"], label="Phase-0 device smoke log",
    )
    if smoke_path.stat().st_size == 0:
        raise GateError("Phase-0 device smoke log is empty")

    phase1_config_path = root / "phase1-config.semantic.json"
    phase1_config, phase1_config_sha, _ = _load_config(phase1_config_path)
    if phase1_config_path.read_bytes() != canonical_json(phase1_config).encode("utf-8"):
        raise GateError("Phase-1 semantic config must use canonical JSON bytes")
    if phase1_config["condition"]["condition_id"] != "C0" or phase1_config["motor"]["enabled"] or phase1_config["slip_link"]["enabled"]:
        raise GateError("Phase-1 polymer calibration config must be motor/slip-link-free C0")
    if _polymer_physics_sha(phase1_config) != polymer_physics_sha:
        raise GateError("Phase-1/Phase-3 polymer physics contracts differ")
    p1 = _json(root / gate["phase1"]["evidence_artifact"])
    _keys(p1, {"$schema", "schema_version", "kind", "config_sha256", "polymer_physics_sha256", "phase1_source_tree_sha256", "raw_diagnostics_sha256", "convergence_windows_sha256", "production_gate_evaluated", "production_gate_passed", "convergence_passed", "relaxation_exposure_selection", "aggregate", "ccd_validation"}, "Phase-1 evidence")
    if p1["$schema"] != PHASE1_SCHEMA or p1["schema_version"] != 1 or p1["kind"] != "phase1_polymer_production_gate":
        raise GateError("Phase-1 evidence schema/kind mismatch")
    if p1["config_sha256"] != phase1_config_sha or p1["polymer_physics_sha256"] != polymer_physics_sha:
        raise GateError("Phase-1 config/polymer physics contract mismatch")
    if p1["phase1_source_tree_sha256"] != phase1_source_tree_sha256:
        raise GateError("Phase-1 source tree digest mismatch")
    if p1["raw_diagnostics_sha256"] != sha256_file(root / "phase1-raw-diagnostics.json") or p1["convergence_windows_sha256"] != sha256_file(root / "phase1-convergence-windows.json"):
        raise GateError("Phase-1 evidence does not bind raw diagnostics/convergence artifacts")
    if p1["production_gate_evaluated"] is not True or p1["production_gate_passed"] is not True or p1["convergence_passed"] is not True:
        raise GateError("Phase-1 production/convergence gate was not evaluated and passed")
    selection = _keys(p1["relaxation_exposure_selection"], {"status", "selected_tau_blocks"}, "Phase-1 selection")
    tau = _number(selection["selected_tau_blocks"], "selected_tau_blocks", positive=True)
    if selection["status"] != "sufficient":
        raise GateError("Phase-1 relaxation selection is insufficient")
    aggregate = _keys(p1["aggregate"], {"observed_chain_time_blocks", "selected_exposure_chain_tau", "crossing_count", "bond_limit_violation_intervals"}, "Phase-1 aggregate")
    observed = _integer(aggregate["observed_chain_time_blocks"], "observed_chain_time_blocks", 1)
    exposure = _number(aggregate["selected_exposure_chain_tau"], "selected_exposure_chain_tau", positive=True)
    if not math.isclose(exposure, observed / tau, rel_tol=1e-12, abs_tol=1e-12) or exposure < 300:
        raise GateError("Phase-1 exposure is below/inconsistent with 300 tau_R")
    if aggregate["crossing_count"] != 0 or aggregate["bond_limit_violation_intervals"] != 0:
        raise GateError("Phase-1 crossing/bond-limit gate failed")
    raw = _json(root / "phase1-raw-diagnostics.json")
    _keys(raw, {"$schema", "config_sha256", "records"}, "Phase-1 raw diagnostics")
    if raw["$schema"] != "urn:topolock:stage10:phase1-raw-diagnostics:v1" or raw["config_sha256"] != phase1_config_sha or not isinstance(raw["records"], list) or len(raw["records"]) < 3:
        raise GateError("Phase-1 raw diagnostics schema/config/replicate coverage mismatch")
    raw_by_replica: dict[str, Mapping[str, Any]] = {}
    for record in raw["records"]:
        item = _validate_phase1_replica(
            root, manifest_files, provenance, record,
            base_config=phase1_config, polymer_physics_sha=polymer_physics_sha,
        )
        replica_id = item["replica_id"]
        if replica_id in raw_by_replica:
            raise GateError("Phase-1 raw diagnostic replica identity is invalid")
        if item["crossing_count"] != 0 or item["bond_limit_violation_intervals"] != 0 or item["ccd_checked_intervals"] != item["observed_chain_time_blocks"]:
            raise GateError("Phase-1 raw crossing/bond/CCD record failed")
        if item["stationarity_passed"] is not True or item["independent_windows"] < 3:
            raise GateError("Phase-1 trajectory-derived stationarity/window gate failed")
        raw_by_replica[replica_id] = item
    if (
        len({item["run_id"] for item in raw_by_replica.values()}) != len(raw_by_replica)
        or len({item["config_sha256"] for item in raw_by_replica.values()}) != len(raw_by_replica)
        or len({item["initialization_seed"] for item in raw_by_replica.values()}) != len(raw_by_replica)
        or len({item["integrator_seed"] for item in raw_by_replica.values()}) != len(raw_by_replica)
        or len({item["trajectory_sha256"] for item in raw_by_replica.values()}) != len(raw_by_replica)
    ):
        raise GateError("Phase-1 replicas must have distinct run/config/seeds/trajectory identities")
    tolerances = {float(item["relative_mean_tolerance"]) for item in raw_by_replica.values()}
    if len(tolerances) != 1:
        raise GateError("Phase-1 replicas must use one cross-replica convergence tolerance")
    tolerance = tolerances.pop()
    for name in ("q1", "q2", "q3", "rg"):
        replica_means = [float(item["observable_means"][name]) for item in raw_by_replica.values()]
        pooled_mean = sum(replica_means) / len(replica_means)
        scale = max(abs(pooled_mean), 1e-12)
        if (max(replica_means) - min(replica_means)) / scale > tolerance:
            raise GateError(f"Phase-1 replicas fail cross-replica mean convergence for {name}")
    convergence = _json(root / "phase1-convergence-windows.json")
    _keys(convergence, {"$schema", "config_sha256", "window_definition", "records"}, "Phase-1 convergence windows")
    if convergence["$schema"] != "urn:topolock:stage10:phase1-convergence-windows:v1" or convergence["config_sha256"] != phase1_config_sha or convergence["window_definition"] != "trajectory_derived_autocorrelation_and_window_means_v1" or not isinstance(convergence["records"], list):
        raise GateError("Phase-1 convergence window schema/config mismatch")
    convergence_by_replica: dict[str, Mapping[str, Any]] = {}
    for record in convergence["records"]:
        item = _keys(record, {"replica_id", "trajectory_sha256", "convergence_sha256"}, "Phase-1 convergence record")
        replica_id = item["replica_id"]
        if replica_id in convergence_by_replica or replica_id not in raw_by_replica:
            raise GateError("Phase-1 convergence record failed")
        if item["trajectory_sha256"] != raw_by_replica[replica_id]["trajectory_sha256"] or item["convergence_sha256"] != raw_by_replica[replica_id]["convergence_sha256"]:
            raise GateError("Phase-1 convergence index digest mismatch")
        convergence_by_replica[replica_id] = item
    if set(convergence_by_replica) != set(raw_by_replica):
        raise GateError("Phase-1 raw/convergence replica sets differ")
    computed_observed = sum(int(item["observed_chain_time_blocks"]) for item in raw_by_replica.values())
    computed_tau = max(float(item["tau_blocks"]) for item in raw_by_replica.values())
    if observed != computed_observed or not math.isclose(tau, computed_tau, rel_tol=1e-12, abs_tol=1e-12) or not math.isclose(exposure, computed_observed / computed_tau, rel_tol=1e-12, abs_tol=1e-12):
        raise GateError("Phase-1 aggregate/tau/exposure is not raw-evidence-derived")
    ccd = _keys(p1["ccd_validation"], {"evaluated", "passed", "check_every_blocks", "sensitivity_passed"}, "Phase-1 CCD")
    if dict(ccd) != {"evaluated": True, "passed": True, "check_every_blocks": 1, "sensitivity_passed": True}:
        raise GateError("Phase-1 CCD cadence/sensitivity gate failed")
    if gate["phase1"]["convergence_passed"] is not True or not math.isclose(float(gate["phase1"]["no_crossing_exposure_tau_r"]), exposure):
        raise GateError("Phase-1 gate summary disagrees with evidence")

    p3 = _json(root / gate["phase3"]["evidence_artifact"])
    _keys(p3, {"$schema", "schema_version", "kind", "run_id", "config_sha256", "coupled_runtime_executed", "activation_safety", "aggregate", "ccd_validation", "completed_md_block", "block_receipts_sha256"}, "Phase-3 evidence")
    if p3["$schema"] != PHASE3_SCHEMA or p3["schema_version"] != 1 or p3["kind"] != "phase3_coupled_runtime_gate" or p3["run_id"] != metadata["run_id"] or p3["config_sha256"] != metadata["config_sha256"] or p3["coupled_runtime_executed"] is not True:
        raise GateError("Phase-3 schema/run/config/runtime mismatch")
    completed = _integer(p3["completed_md_block"], "Phase-3 completed_md_block", 1)
    if completed != metadata["completed_md_block"]:
        raise GateError("Phase-3 completed_md_block disagrees with metadata")
    receipts_path = _bound_dynamic_artifact(
        root, manifest_files, provenance, "phase3-block-receipts.json",
        p3["block_receipts_sha256"], label="Phase-3 block receipts",
    )
    receipts = _json(receipts_path)
    _keys(receipts, {"$schema", "run_id", "config_sha256", "producer_identity", "source_tree_sha256", "records"}, "Phase-3 block receipts")
    if (
        receipts["$schema"] != "urn:topolock:stage10:phase3-block-receipts:v1"
        or receipts["run_id"] != metadata["run_id"]
        or receipts["config_sha256"] != metadata["config_sha256"]
        or receipts["producer_identity"] != metadata["producer_identity"]
        or receipts["source_tree_sha256"] != metadata["source_tree"]["tree_sha256"]
        or not isinstance(receipts["records"], list)
        or len(receipts["records"]) != completed
    ):
        raise GateError("Phase-3 block receipt identity/coverage mismatch")
    slip = config["slip_link"]
    pre = int(slip["pre_equilibration_blocks"])
    ramp = int(slip["activation_ramp_blocks"])
    crossing_count = bond_violations = checked_intervals = 0
    capture_rechecks = 0
    for expected_block, raw_receipt in enumerate(receipts["records"], 1):
        receipt = _keys(
            raw_receipt,
            {"md_block", "ccd_checked", "crossing_detected", "bond_limit_violation", "activation_phase", "capture_recheck_passed", "stiffness_fraction"},
            "Phase-3 block receipt",
        )
        if (
            receipt["md_block"] != expected_block
            or receipt["ccd_checked"] is not True
            or not isinstance(receipt["crossing_detected"], bool)
            or not isinstance(receipt["bond_limit_violation"], bool)
            or not isinstance(receipt["capture_recheck_passed"], bool)
        ):
            raise GateError("Phase-3 block receipt sequence/payload is invalid")
        if not slip["enabled"]:
            expected_phase, expected_fraction, expected_capture = "inactive", 0.0, False
        elif expected_block <= pre:
            expected_phase, expected_fraction = "pre_equilibration", 0.0
            expected_capture = expected_block == pre
        elif expected_block <= pre + ramp:
            expected_phase = "ramp"
            expected_fraction = (expected_block - pre) / ramp
            expected_capture = False
        else:
            expected_phase, expected_fraction, expected_capture = "active", 1.0, False
        if (
            receipt["activation_phase"] != expected_phase
            or receipt["capture_recheck_passed"] is not expected_capture
            or not math.isclose(
                _number(receipt["stiffness_fraction"], "Phase-3 stiffness_fraction", minimum=0),
                expected_fraction, rel_tol=1e-12, abs_tol=1e-12,
            )
        ):
            raise GateError("Phase-3 activation receipt disagrees with configured schedule")
        checked_intervals += 1
        crossing_count += int(receipt["crossing_detected"])
        bond_violations += int(receipt["bond_limit_violation"])
        capture_rechecks += int(receipt["capture_recheck_passed"])
    derived_activation = {
        "evaluated": True,
        "passed": True,
        "pre_equilibration_completed": completed >= pre,
        "capture_recheck_passed": (capture_rechecks == 1) if slip["enabled"] else True,
        "stiffness_ramp_completed": completed >= pre + ramp,
    }
    activation = _keys(p3["activation_safety"], set(derived_activation), "Phase-3 activation")
    if dict(activation) != derived_activation or not all(derived_activation.values()) or gate["phase3"]["activation_safety_passed"] is not True:
        raise GateError("Phase-3 activation safety is not raw-receipt-derived")
    aggregate3 = _keys(p3["aggregate"], {"trajectory_frame_count", "crossing_count", "bond_limit_violation_intervals", "maximum_adjacent_bond_nm"}, "Phase-3 aggregate")
    frame_count = _integer(aggregate3["trajectory_frame_count"], "Phase-3 trajectory_frame_count", 2)
    maximum_bond = _number(aggregate3["maximum_adjacent_bond_nm"], "Phase-3 maximum_adjacent_bond_nm", positive=True)
    if aggregate3["crossing_count"] != crossing_count or aggregate3["bond_limit_violation_intervals"] != bond_violations:
        raise GateError("Phase-3 aggregate crossing/bond counts are not raw-receipt-derived")
    if crossing_count != 0 or bond_violations != 0:
        raise GateError("Phase-3 crossing/bond-limit gate failed")
    ccd3 = _keys(p3["ccd_validation"], {"evaluated", "passed", "check_every_blocks", "checked_intervals"}, "Phase-3 CCD")
    if dict(ccd3) != {"evaluated": True, "passed": True, "check_every_blocks": 1, "checked_intervals": checked_intervals}:
        raise GateError("Phase-3 CCD cadence/coverage gate failed")
    if gate["phase3"]["crossing_gate_passed"] is not True or gate["phase3"]["bond_limit_gate_passed"] is not True:
        raise GateError("Phase-3 gate summary omits crossing/bond-limit success")

    mapping = _json(root / gate["time_mapping"]["evidence_artifact"])
    _keys(mapping, {"$schema", "provenance_ref", "status", "evaluated", "passed", "time_basis", "calibration_method", "derivation", "standard_error_seconds_per_block", "cross_engine_rate_allowed"}, "time mapping evidence")
    if mapping["$schema"] != TIME_MAPPING_SCHEMA or mapping["provenance_ref"] != metadata["provenance_id"] or mapping["status"] != "nominal_integrator_time" or mapping["evaluated"] is not True or mapping["passed"] is not True or mapping["cross_engine_rate_allowed"] is not False:
        raise GateError("time mapping evidence did not pass")
    if mapping["calibration_method"] != "integrator_timestep_times_md_steps_per_block":
        raise GateError("Stage-10 time mapping must be derived from the integrator timestep")
    mapping_error = _number(mapping["standard_error_seconds_per_block"], "time mapping standard error", minimum=0)
    basis = _keys(mapping["time_basis"], {"basis_id", "engine", "coordinate", "block_definition", "physical_seconds_per_block", "mapping_provenance_ref"}, "time basis")
    seconds = _number(basis["physical_seconds_per_block"], "physical_seconds_per_block", positive=True)
    expected_seconds = float(config["dynamics"]["timestep_femtoseconds"]) * int(config["dynamics"]["md_steps_per_block"]) * 1e-15
    derivation = _keys(mapping["derivation"], {"kind", "timestep_seconds", "steps_per_block"}, "time mapping derivation")
    expected_timestep_seconds = float(config["dynamics"]["timestep_femtoseconds"]) * 1e-15
    if derivation["kind"] != "integrator_product" or derivation["steps_per_block"] != config["dynamics"]["md_steps_per_block"] or not math.isclose(float(derivation["timestep_seconds"]), expected_timestep_seconds, rel_tol=1e-12, abs_tol=0.0):
        raise GateError("Stage-10 time mapping derivation inputs disagree with config")
    if mapping_error != 0.0 or not math.isclose(seconds, expected_seconds, rel_tol=1e-12, abs_tol=0.0):
        raise GateError("Stage-10 physical block duration disagrees with timestep × MD steps")
    if basis["engine"] != "openmm" or basis["coordinate"] != "simulation_block" or basis["mapping_provenance_ref"] != metadata["provenance_id"]:
        raise GateError("time mapping is not an admitted OpenMM basis")
    if gate["time_mapping"]["status"] != "nominal_integrator_time" or gate["time_mapping"]["cross_engine_rate_allowed"] is not False or not math.isclose(float(gate["time_mapping"]["nominal_integrator_seconds_per_block"]), seconds):
        raise GateError("time mapping gate summary disagrees with evidence")
    return {
        "time_basis": dict(basis), "trajectory_end_md_block": completed,
        "phase3_frame_count": frame_count, "phase3_maximum_adjacent_bond_nm": maximum_bond,
    }


def _gate(
    root: Path, manifest_files: Mapping[str, Any], metadata: Mapping[str, Any],
    contract_sha: str, polymer_physics_sha: str, config: Mapping[str, Any],
    phase1_source_tree_sha256: str, provenance: Mapping[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    gate = _json(root / "admission-gates.json")
    _keys(gate, {"$schema", "run_id", "config_sha256", "source_tree_sha256", "producer_identity", "polymer_contract_sha256", "phase0", "phase1", "phase3", "time_mapping"}, "admission gate")
    if gate["$schema"] != ADMISSION_SCHEMA:
        raise GateError("stage-10 admission gate schema mismatch")
    expected = {"run_id": metadata["run_id"], "config_sha256": metadata["config_sha256"], "source_tree_sha256": metadata["source_tree"]["tree_sha256"], "producer_identity": metadata["producer_identity"], "polymer_contract_sha256": contract_sha}
    if any(gate[name] != value for name, value in expected.items()):
        raise GateError("admission gate metadata binding mismatch")
    for phase in ("phase0", "phase1", "phase3"):
        fields = {"evaluated", "passed", "evidence_artifact"}
        if phase == "phase1":
            fields |= {"phase1_config_sha256", "polymer_physics_sha256", "convergence_passed", "no_crossing_exposure_tau_r"}
        if phase == "phase3":
            fields |= {"activation_safety_passed", "crossing_gate_passed", "bond_limit_gate_passed"}
        record = _keys(gate[phase], fields, f"{phase} gate")
        if record["evaluated"] is not True or record["passed"] is not True:
            raise GateError(f"{phase} gate did not pass")
        if record["evidence_artifact"] not in manifest_files:
            raise GateError(f"{phase} evidence is not manifest-covered")
    if gate["phase1"]["polymer_physics_sha256"] != polymer_physics_sha:
        raise GateError("Phase-1 polymer physics contract mismatch")
    if gate["phase1"]["phase1_config_sha256"] != sha256_file(root / "phase1-config.semantic.json"):
        raise GateError("Phase-1 config digest mismatch")
    mapping = _keys(gate["time_mapping"], {"status", "nominal_integrator_seconds_per_block", "cross_engine_rate_allowed", "evidence_artifact"}, "time mapping gate")
    if mapping["status"] != "nominal_integrator_time" or mapping["cross_engine_rate_allowed"] is not False or _number(mapping["nominal_integrator_seconds_per_block"], "nominal_integrator_seconds_per_block", positive=True) <= 0 or mapping["evidence_artifact"] not in manifest_files:
        raise GateError("nominal integrator time mapping gate failed")
    return gate, _evidence(
        root, gate, metadata, contract_sha, polymer_physics_sha, config,
        phase1_source_tree_sha256, manifest_files, provenance,
    )


def _hdf5(path: Path, expected_format: str, config_sha: str) -> tuple[list[int], dict[str, Any]]:
    try:
        import h5py
        import numpy as np
    except ImportError as exc:
        raise GateError("h5py/numpy are required for real coupled admission") from exc
    dtypes = {"positions_nm": np.dtype("<f4"), "md_block": np.dtype("<i8"), "anchors_bead": np.dtype("<i4"), "bound": np.dtype("bool"), "update_id": np.dtype("<i8")}
    units = {"positions_nm": "nanometer", "md_block": "simulation_block", "anchors_bead": "zero_based_bead_index", "bound": "boolean", "update_id": "motor_update"}
    try:
        with h5py.File(path, "r") as handle:
            if set(handle.attrs) != {"format", "schema_version", "config_sha256"} or handle.attrs["format"] != expected_format or not isinstance(handle.attrs["schema_version"], np.integer) or int(handle.attrs["schema_version"]) != 1 or handle.attrs["config_sha256"] != config_sha:
                raise GateError(f"{path.name} HDF5 header mismatch")
            required = {"positions_nm", "md_block"} if expected_format.endswith("polymer_trajectory") else {"anchors_bead", "bound", "update_id", "md_block"}
            if set(handle) != required:
                raise GateError(f"{path.name} HDF5 datasets mismatch")
            arrays = {}
            for name in required:
                dataset = handle[name]
                if not isinstance(dataset, h5py.Dataset) or dataset.dtype != dtypes[name] or set(dataset.attrs) != {"unit"} or dataset.attrs["unit"] != units[name]:
                    raise GateError(f"{path.name} dataset {name} dtype/unit mismatch")
                arrays[name] = np.asarray(dataset)
            blocks = arrays["md_block"]
            if blocks.ndim != 1 or len(blocks) < 1 or np.any(blocks < 0) or (len(blocks) > 1 and np.any(np.diff(blocks) <= 0)):
                raise GateError(f"{path.name} md_block invalid")
            if "positions_nm" in arrays:
                positions = arrays["positions_nm"]
                if positions.ndim != 3 or positions.shape[0] != len(blocks) or positions.shape[1] < 2 or positions.shape[2] != 3 or not np.all(np.isfinite(positions)):
                    raise GateError("polymer positions invalid")
                maximum_adjacent_bond_nm = float(np.max(np.linalg.norm(np.diff(positions.astype(np.float64), axis=1), axis=2)))
                payload = {
                    "n_beads": int(positions.shape[1]),
                    "maximum_adjacent_bond_nm": maximum_adjacent_bond_nm,
                }
            else:
                anchors, bound, updates = arrays["anchors_bead"], arrays["bound"], arrays["update_id"]
                if anchors.shape != (len(blocks), 2) or np.any(anchors < 0) or np.any(anchors[:, 0] >= anchors[:, 1]) or bound.shape != (len(blocks),) or updates.shape != (len(blocks),) or np.any(updates < 0) or (len(updates) > 1 and np.any(np.diff(updates) < 0)):
                    raise GateError("LEF trajectory invalid")
                payload = {"anchors": anchors.astype(int).tolist(), "bound": bound.astype(bool).tolist(), "update_id": updates.astype(int).tolist()}
            return blocks.astype(int).tolist(), payload
    except OSError as exc:
        raise GateError(f"cannot read {path.name}: {exc}") from exc


def _features(
    path: Path, run_id: str, config_sha: str, provenance_id: str, n_beads: int,
    *, chain_id: str, segment_id: str,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        try:
            record = validate_feature_record(json.loads(line))
        except (json.JSONDecodeError, ValueError) as exc:
            raise GateError(f"invalid local feature line {line_number}: {exc}") from exc
        if record["$schema"] != FEATURE_SCHEMA or record["data_class"] != "real" or record["run_id"] != run_id or record["config_sha256"] != config_sha or record["provenance_ref"] != provenance_id:
            raise GateError("local feature class/run/config/provenance mismatch")
        if (
            record["source_stage"] != "10-open-chain-condensin-II"
            or record["chain_form"] != "open_chain"
            or record["partition_role"] != "held_out"
            or record["segment_id"] != segment_id
            or record["loop_geometry"]["chain_id"] != chain_id
        ):
            raise GateError("local feature stage/chain/partition/segment identity mismatch")
        if record["ctd_state"]["mode"] != "off":
            raise GateError("raw stage-10 v0 features must keep CTD off")
        indices = [*record["local"]["contour_indices"], record["loop_geometry"]["left_anchor"], record["loop_geometry"]["right_anchor"]]
        if any(index >= n_beads for index in indices):
            raise GateError("feature index lies outside n_beads")
        records.append(record)
    if not records:
        raise GateError("local feature stream is empty")
    identities = {(canonical_json(item["time_basis"]), canonical_json(item["observable_definition"]), canonical_json(item["units"]), canonical_json(item["force_protocol"]), item["partition_role"], item["segment_id"]) for item in records}
    if len(identities) != 1:
        raise GateError("local feature stream mixes semantic identities")
    blocks = [item["md_block"] for item in records]
    if [item["frame_index"] for item in records] != list(range(len(records))):
        raise GateError("local feature frame_index is not contiguous")
    if any(right != left + records[index]["dt_blocks"] for index, (left, right) in enumerate(zip(blocks, blocks[1:]))):
        raise GateError("local feature blocks contain overlap/gap")
    return records, records[0]["time_basis"]


MOTOR_EVENT_FIELDS = (
    "schema_version", "event_id", "event_type", "selected_mode", "old_left",
    "old_right", "new_left", "new_right", "left_intake", "right_intake",
    "total_intake", "loop_length", "bound", "status", "remainder_side",
    "reason", "rng_state",
)


def _splitmix64_random(state: int) -> tuple[int, float]:
    mask = (1 << 64) - 1
    state = (state + 0x9E3779B97F4A7C15) & mask
    value = state
    value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & mask
    value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & mask
    value = (value ^ (value >> 31)) & mask
    return state, value / float(1 << 64)


def _selected_motor_mode(config: Mapping[str, Any]) -> tuple[str, int]:
    mode = config["motor"]["mode"]
    state = int(config["seeds"]["motor_seed"])
    if mode != "mixed":
        return mode, state
    state, draw = _splitmix64_random(state)
    if draw < float(config["motor"]["two_sided_fraction"]):
        return "two_sided", state
    state, draw = _splitmix64_random(state)
    return ("one_sided_left" if draw < 0.5 else "one_sided_right"), state


def _verify_motor_rows(rows: list[dict[str, Any]], config: Mapping[str, Any]) -> None:
    motor, polymer = config["motor"], config["polymer"]
    if len(rows) > motor["max_updates"]:
        raise GateError("motor event count exceeds config.max_updates")
    selected, rng_state = _selected_motor_mode(config)
    left, right = motor["initial_left_bead"], motor["initial_right_bead"]
    update_id = age_updates = 0
    remainder = "left"
    terminal = False
    step_beads = motor["step_size_bp"] // polymer["bp_per_bead"]
    minimum_left = polymer["endpoint_guard_beads"]
    maximum_right = polymer["dna_length_bp"] // polymer["bp_per_bead"] - 1 - minimum_left
    for index, row in enumerate(rows):
        if terminal:
            raise GateError("motor event log continues after terminal state")
        if motor["unbind_after_updates"] is not None and age_updates >= motor["unbind_after_updates"]:
            event_type, status, bound, reason = "unbind", "unbound", False, "scheduled_unbind"
            left_intake = right_intake = 0
            new_left, new_right, next_remainder = left, right, remainder
            terminal = True
        else:
            if selected == "one_sided_left":
                left_intake, right_intake, next_remainder = step_beads, 0, remainder
            elif selected == "one_sided_right":
                left_intake, right_intake, next_remainder = 0, step_beads, remainder
            else:
                each, odd = divmod(step_beads, 2)
                left_intake = right_intake = each
                next_remainder = remainder
                if odd:
                    if remainder == "left":
                        left_intake += 1
                        next_remainder = "right"
                    else:
                        right_intake += 1
                        next_remainder = "left"
            proposed_left, proposed_right = left - left_intake, right + right_intake
            if proposed_left < minimum_left or proposed_right > maximum_right:
                event_type, status, bound, reason = "endpoint_stop", "endpoint_stopped", True, "endpoint_guard"
                left_intake = right_intake = 0
                new_left, new_right, next_remainder = left, right, remainder
                terminal = True
            else:
                event_type, status, bound, reason = "step", "active", True, None
                new_left, new_right = proposed_left, proposed_right
                age_updates += 1
        expected = {
            "schema_version": 1, "event_id": update_id, "event_type": event_type,
            "selected_mode": selected, "old_left": left, "old_right": right,
            "new_left": new_left, "new_right": new_right,
            "left_intake": left_intake, "right_intake": right_intake,
            "total_intake": left_intake + right_intake,
            "loop_length": new_right - new_left, "bound": bound, "status": status,
            "remainder_side": next_remainder, "reason": reason, "rng_state": rng_state,
        }
        if row != expected:
            mismatch = sorted(name for name in MOTOR_EVENT_FIELDS if row.get(name) != expected[name])
            raise GateError(f"motor event diverges from Stage-10 state machine at row {index}: {mismatch}")
        left, right, remainder = new_left, new_right, next_remainder
        update_id += 1


def _events(
    root: Path, run_id: str, config_sha: str, config: Mapping[str, Any],
) -> list[dict[str, Any]]:
    timing = _json(root / "event_timing.json")
    _keys(timing, {"$schema", "run_id", "config_sha256", "semantics", "records"}, "event timing")
    if timing["$schema"] != EVENT_TIMING_SCHEMA or timing["run_id"] != run_id or timing["config_sha256"] != config_sha or timing["semantics"] != "event_effective_before_frame_at_same_md_block" or not isinstance(timing["records"], list):
        raise GateError("event timing schema/run/config/semantics mismatch")
    previous = -1
    cadence = config["dynamics"]["blocks_per_motor_update"]
    activation = (
        config["slip_link"]["pre_equilibration_blocks"]
        + config["slip_link"]["activation_ramp_blocks"]
        if config["condition"]["bridge_present"] else 0
    )
    for expected_id, record in enumerate(timing["records"]):
        _keys(record, {"event_id", "event_effective_md_block"}, "event timing record")
        block = record["event_effective_md_block"]
        if record["event_id"] != expected_id or not isinstance(block, int) or isinstance(block, bool) or block <= previous:
            raise GateError("event timing ids/blocks invalid")
        expected_block = activation + (expected_id + 1) * cadence
        if block != expected_block or (previous >= 0 and block - previous != cadence):
            raise GateError("motor event timing violates activation/cadence contract")
        if block > config["dynamics"]["total_blocks"]:
            raise GateError("motor event timing exceeds configured trajectory")
        previous = block
    with (root / "motor_events.tsv").open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows, fields = list(reader), reader.fieldnames
    if tuple(fields or ()) != MOTOR_EVENT_FIELDS or len(rows) != len(timing["records"]):
        raise GateError("motor event columns/count mismatch")
    parsed: list[dict[str, Any]] = []
    try:
        for index, row in enumerate(rows):
            value: dict[str, Any] = dict(row)
            for name in {
                "schema_version", "event_id", "old_left", "old_right", "new_left",
                "new_right", "left_intake", "right_intake", "total_intake",
                "loop_length", "rng_state",
            }:
                value[name] = int(value[name])
            if value["bound"] not in {"0", "1"}:
                raise GateError("motor event bound must be encoded as 0/1")
            value["bound"] = value["bound"] == "1"
            value["reason"] = value["reason"] or None
            parsed.append(value)
    except (KeyError, ValueError) as exc:
        raise GateError(f"malformed motor event stream: {exc}") from exc
    _verify_motor_rows(parsed, config)
    active = config["condition"]["condition_id"] in {"E1", "E2", "E3"}
    scheduled = min(
        (config["dynamics"]["total_blocks"] - activation) // cadence,
        config["motor"]["max_updates"],
    ) if active else 0
    terminal = bool(parsed and parsed[-1]["event_type"] in {"unbind", "endpoint_stop"})
    if (not terminal and len(parsed) != scheduled) or (terminal and not 1 <= len(parsed) <= scheduled):
        raise GateError("motor event stream does not consume every scheduled update slot through terminal/end")
    active_state = {
        "E1": "active_one_sided", "E2": "active_two_sided", "E3": "active_mixed",
    }.get(config["condition"]["condition_id"])
    result = []
    for index, value in enumerate(parsed):
        if value["status"] == "endpoint_stopped":
            raise GateError("endpoint-stopped coupled features require a future versioned motor-state contract")
        state = "unbound" if value["status"] == "unbound" else active_state
        if state is None:
            raise GateError("inactive condition cannot contain Stage-10 motor events")
        result.append({
            "event_id": index,
            "event_effective_md_block": timing["records"][index]["event_effective_md_block"],
            "run_id": run_id, "config_sha256": config_sha,
            "state_after": {"state": state, "bound": value["bound"], "update_id": index + 1},
            "motor_event": value,
        })
    return result


def _motor_condition_gate(
    config: Mapping[str, Any],
    features: list[dict[str, Any]],
    events: list[dict[str, Any]],
    lef: Mapping[str, Any],
) -> None:
    """Bind scientific condition labels to observed motor activity.

    Active conditions may begin with a motionless frozen pre-equilibration
    prefix.  Admission nevertheless requires a recorded activation event, a
    growing update counter, and mode-compatible outward anchor displacement.
    Inactive controls must remain motionless and cannot contain active states.
    """

    condition_id = config["condition"]["condition_id"]
    mode = config["motor"]["mode"]
    bridge_present = config["condition"]["bridge_present"]
    feature_states = [feature["motor_state"]["state"] for feature in features]
    event_states = [event["state_after"]["state"] for event in events]
    anchors = lef["anchors"]
    updates = lef["update_id"]
    bounds = lef["bound"]

    expected_initial = [
        config["motor"]["initial_left_bead"], config["motor"]["initial_right_bead"],
    ]
    if anchors[0] != expected_initial or updates[0] != 0:
        raise GateError("initial LEF anchors/update_id do not match Stage-10 motor config")

    active_state = {
        "E1": "active_one_sided", "E2": "active_two_sided", "E3": "active_mixed",
    }.get(condition_id)
    if active_state is None:
        if any(bound is not bridge_present for bound in bounds) or any(
            feature["motor_state"]["bound"] is not bridge_present for feature in features
        ):
            raise GateError("motor bound state disagrees with condition bridge semantics")
        allowed = {
            "C0": {"motor_off", "unbound"}, "C1": {"frozen"}, "C2": {"atp_off"},
        }[condition_id]
        if any(state not in allowed for state in feature_states + event_states):
            raise GateError(f"inactive condition {condition_id} contains active/incompatible motor state")
        if any(anchor != anchors[0] for anchor in anchors[1:]) or any(update != updates[0] for update in updates[1:]):
            raise GateError(f"inactive condition {condition_id} contains motor movement/update growth")
        return

    if not bounds[0] or not features[0]["motor_state"]["bound"]:
        raise GateError("active condition must begin with a bound bridge")
    if any(bounds[index] is False and any(bounds[index + 1:]) for index in range(len(bounds))):
        raise GateError("active motor bound state cannot recover after unbinding")
    if any(state not in {"frozen", active_state, "unbound"} for state in feature_states):
        raise GateError(f"active condition {condition_id} contains incompatible feature state")
    if any((state == "unbound") == bool(feature["motor_state"]["bound"]) for state, feature in zip(feature_states, features)) or any((state == "unbound") == bool(event["state_after"]["bound"]) for state, event in zip(event_states, events)):
        raise GateError("active motor state label disagrees with bound flag")
    try:
        first_active = feature_states.index(active_state)
    except ValueError as exc:
        raise GateError(f"active condition {condition_id} never enters its active motor state") from exc
    first_unbound = feature_states.index("unbound") if "unbound" in feature_states else len(feature_states)
    if any(state != "frozen" for state in feature_states[:first_active]) or any(
        state != active_state for state in feature_states[first_active:first_unbound]
    ) or any(state != "unbound" for state in feature_states[first_unbound:]):
        raise GateError("active motor has a non-prefix frozen/inconsistent state sequence")
    if active_state not in event_states:
        raise GateError(f"active condition {condition_id} lacks a provenance-covered active event")
    first_active_event = event_states.index(active_state)
    first_unbound_event = event_states.index("unbound") if "unbound" in event_states else len(event_states)
    if any(state != "frozen" for state in event_states[:first_active_event]) or any(
        state != active_state for state in event_states[first_active_event:first_unbound_event]
    ) or any(state != "unbound" for state in event_states[first_unbound_event:]):
        raise GateError(f"active condition {condition_id} contains incompatible motor event sequence")
    if max(updates) <= min(updates):
        raise GateError(f"active condition {condition_id} lacks update_id growth")

    observed_movement = False
    for index in range(1, len(features)):
        delta_left = anchors[index][0] - anchors[index - 1][0]
        delta_right = anchors[index][1] - anchors[index - 1][1]
        delta_update = updates[index] - updates[index - 1]
        if delta_update < 0:
            raise GateError("motor update_id decreases")
        if index < first_active:
            if delta_update or delta_left or delta_right:
                raise GateError("frozen pre-equilibration prefix contains motor movement")
            continue
        if delta_left > 0 or delta_right < 0:
            raise GateError("active motor anchors move inward")
        if delta_update == 0 and (delta_left or delta_right):
            raise GateError("motor anchors move without update_id growth")
        if not delta_left and not delta_right:
            continue
        if delta_update <= 0:
            raise GateError("motor displacement lacks update_id growth")
        observed_movement = True
        if condition_id == "E1":
            if mode == "one_sided_left" and not (delta_left < 0 and delta_right == 0):
                raise GateError("E1 left mode has incompatible anchor displacement")
            if mode == "one_sided_right" and not (delta_left == 0 and delta_right > 0):
                raise GateError("E1 right mode has incompatible anchor displacement")
        elif condition_id == "E2" and not (delta_left < 0 and delta_right > 0):
            raise GateError("E2 requires two-sided outward anchor displacement")
        elif condition_id == "E3" and not (
            (delta_left < 0 and delta_right == 0)
            or (delta_left == 0 and delta_right > 0)
            or (delta_left < 0 and delta_right > 0)
        ):
            raise GateError("E3 has incompatible mixed-mode anchor displacement")
    if not observed_movement:
        raise GateError(f"active condition {condition_id} lacks mode-compatible anchor displacement")


def _trusted_attestation(
    root: Path, *, trusted_output_root: str | Path | None,
    expected_source_tree_sha256: str | None, expected_producer_identity: str | None,
    metadata: Mapping[str, Any], manifest: Mapping[str, Any], provenance: Mapping[str, Any], config_sha: str,
    contract_sha: str, force_protocol: str, nominal_seconds_per_block: float,
    time_basis_id: str,
) -> Stage10AdmissionAttestation:
    if trusted_output_root is None or expected_source_tree_sha256 is None or expected_producer_identity is None:
        raise GateError(
            "scientific admission requires external trusted_output_root, "
            "expected_source_tree_sha256, and expected_producer_identity"
        )
    try:
        trusted = Path(trusted_output_root).resolve(strict=True)
        resolved_run = root.resolve(strict=True)
    except (OSError, RuntimeError) as exc:
        raise GateError(f"external trust root/run cannot be resolved: {exc}") from exc
    if not trusted.is_dir() or resolved_run == trusted or not resolved_run.is_relative_to(trusted):
        raise GateError("Stage-10 run is not a child of the external trusted_output_root")
    if root.is_symlink():
        raise GateError("trusted Stage-10 run root cannot be a symlink")
    expected_source = _digest(expected_source_tree_sha256, "expected source tree")
    if metadata["source_tree"]["tree_sha256"] != expected_source:
        raise GateError("Stage-10 source tree does not match external trust policy")
    if not isinstance(expected_producer_identity, str) or not expected_producer_identity:
        raise GateError("expected producer identity must be a non-empty external policy value")
    if metadata["producer_identity"] != expected_producer_identity:
        raise GateError("Stage-10 producer identity does not match external trust policy")
    evidence_names = (
        "phase0-evidence.json", "phase0-device-report.json", "phase0-device-smoke.log",
        "phase1-evidence.json", "phase1-raw-diagnostics.json",
        "phase1-convergence-windows.json", "phase3-evidence.json",
        "phase3-block-receipts.json", "time-mapping-evidence.json",
    )
    return Stage10AdmissionAttestation._issue(
        _token=_ATTESTATION_ISSUANCE_TOKEN,
        run_id=metadata["run_id"], config_sha256=config_sha,
        polymer_contract_sha256=contract_sha,
        chain_id=metadata["chain_id"],
        source_tree_sha256=expected_source,
        feature_source_tree_sha256=provenance["source_tree_sha256"],
        producer_identity=expected_producer_identity,
        trusted_output_root=str(trusted), run_root=str(resolved_run),
        manifest_sha256=sha256_file(root / "manifest.json"),
        provenance_sha256=sha256_file(root / "provenance.json"),
        feature_stream_sha256=manifest["files"]["local_features.jsonl"]["sha256"],
        feature_provenance_sha256=manifest["files"]["provenance.json"]["sha256"],
        time_basis_id=time_basis_id,
        nominal_integrator_seconds_per_block=nominal_seconds_per_block,
        cross_engine_rate_allowed=False, force_protocol=force_protocol,
        trust_policy_sha256=sha256_bytes(canonical_json({
            "schema_version": 1, "trusted_output_root": str(trusted),
            "expected_source_tree_sha256": expected_source,
            "expected_producer_identity": expected_producer_identity,
        }).encode("utf-8")),
        evidence_sha256={name: manifest["files"][name]["sha256"] for name in evidence_names},
    )


def audit_stage10_run(
    run_dir: str | Path, *, trusted_output_root: str | Path | None = None,
    expected_source_tree_sha256: str | None = None,
    expected_producer_identity: str | None = None,
) -> dict[str, Any]:
    root = Path(run_dir)
    try:
        manifest = verify_stage10_manifest(root)
    except (GateError, ProvenanceError, OSError, ValueError) as exc:
        return {"contract_valid": False, "admissible": False, "attestation": None, "missing_artifacts": sorted(REQUIRED_COUPLED_ARTIFACTS), "manifest_file_count": 0, "reasons": [str(exc)]}
    files = manifest["files"]
    missing = sorted(REQUIRED_COUPLED_ARTIFACTS - set(files))
    report: dict[str, Any] = {"contract_valid": False, "admissible": False, "attestation": None, "missing_artifacts": missing, "manifest_file_count": len(files), "reasons": []}
    if missing:
        report["reasons"].append("required coupled artifacts are absent or unmanifested")
        return report
    try:
        provenance = _provenance(root, files)
        metadata = _json(root / "metadata.json")
        mfields = {"schema_version", "config_schema_version", "kind", "data_class", "run_id", "provenance_id", "producer_identity", "config_sha256", "canonical_config_sha256", "polymer_contract_sha256", "chain_id", "source_tree", "n_beads", "completed_md_block"}
        _keys(metadata, mfields, "coupled metadata")
        if metadata["schema_version"] != 1 or metadata["config_schema_version"] != 2 or metadata["kind"] != "phase3_coupled" or metadata["data_class"] != "real":
            raise GateError("coupled metadata kind/class/schema mismatch")
        if metadata["run_id"] != provenance["run_id"] or metadata["provenance_id"] != provenance["provenance_id"]:
            raise GateError("metadata run/provenance mismatch")
        config_path = _safe_file(root, "config.resolved.yaml")
        config, config_sha, n_beads = _load_config(config_path)
        if metadata["config_sha256"] != config_sha or provenance["config_sha256"] != config_sha:
            raise GateError("semantic config_sha256 mismatch")
        if provenance["seeds"] != config["seeds"]:
            raise GateError("Stage-10 provenance seeds disagree with resolved config")
        if metadata["canonical_config_sha256"] != sha256_file(config_path):
            raise GateError("canonical_config_sha256 does not match YAML bytes")
        if (root / "config.semantic.json").read_bytes() != canonical_json(config).encode("utf-8") or sha256_file(root / "config.semantic.json") != config_sha:
            raise GateError("canonical semantic config artifact mismatch")
        if config["output"]["run_name"] != metadata["run_id"] or metadata["n_beads"] != n_beads:
            raise GateError("config run_name/n_beads disagrees with metadata")
        source = _keys(metadata["source_tree"], {"tree_sha256", "manifest_artifact"}, "metadata source tree")
        if source["manifest_artifact"] != "source-manifest.json":
            raise GateError("metadata source tree manifest artifact mismatch")
        source_manifest = _json(root / "source-manifest.json")
        _keys(source_manifest, {"schema_version", "file_count", "files", "tree_sha256"}, "Stage-10 source manifest")
        source_digest = sha256_bytes(canonical_json(source_manifest["files"]).encode("utf-8")) if isinstance(source_manifest["files"], Mapping) and source_manifest["files"] else None
        if source_manifest["schema_version"] != 1 or source_manifest["file_count"] != len(source_manifest["files"]) or source_manifest["tree_sha256"] != source_digest or source["tree_sha256"] != source_digest:
            raise GateError("source manifest/tree digest mismatch")
        for relative, expected_record in source_manifest["files"].items():
            bundled_relative = f"source_snapshot/{relative}"
            bundled = _safe_file(root, bundled_relative)
            _keys(expected_record, {"bytes", "sha256"}, f"source snapshot entry {relative}")
            if (
                bundled.stat().st_size != expected_record["bytes"]
                or sha256_file(bundled) != expected_record["sha256"]
                or files.get(bundled_relative) != expected_record
                or provenance["artifacts"].get(bundled_relative) != expected_record
            ):
                raise GateError(f"Stage-10 source snapshot is missing/uncovered/tampered: {relative}")
        provenance_source = _json(root / "provenance-source-manifest.json")
        normalized_files = {
            f"source_snapshot/{relative}": record
            for relative, record in source_manifest["files"].items()
        }
        normalized_digest = sha256_bytes(canonical_json(normalized_files).encode("utf-8"))
        if provenance_source != {"schema_version": 1, "files": normalized_files, "tree_sha256": normalized_digest} or provenance["source_tree_sha256"] != normalized_digest:
            raise GateError("provenance source manifest is not an exact Stage-10 normalization")
        phase1_source = _json(root / "phase1-source-manifest.json")
        _keys(phase1_source, {"schema_version", "file_count", "files", "tree_sha256"}, "Phase-1 source manifest")
        phase1_source_digest = sha256_bytes(canonical_json(phase1_source["files"]).encode("utf-8")) if isinstance(phase1_source["files"], Mapping) and phase1_source["files"] else None
        if phase1_source["schema_version"] != 1 or phase1_source["file_count"] != len(phase1_source["files"]) or phase1_source["tree_sha256"] != phase1_source_digest:
            raise GateError("Phase-1 source manifest/tree digest mismatch")
        for relative, expected_record in phase1_source["files"].items():
            bundled_relative = f"phase1_source_snapshot/{relative}"
            bundled = _safe_file(root, bundled_relative)
            _keys(expected_record, {"bytes", "sha256"}, f"Phase-1 source entry {relative}")
            if bundled.stat().st_size != expected_record["bytes"] or sha256_file(bundled) != expected_record["sha256"] or files.get(bundled_relative) != expected_record or provenance["artifacts"].get(bundled_relative) != expected_record:
                raise GateError(f"Phase-1 source snapshot is missing/uncovered/tampered: {relative}")
        contract_sha, polymer_physics_sha = _polymer_contract(root / "polymer-contract.json", config, config_sha)
        contract = _json(root / "polymer-contract.json")
        if metadata["polymer_contract_sha256"] != contract_sha or metadata["chain_id"] != contract["chain_id"]:
            raise GateError("metadata polymer contract digest mismatch")
        gate, evidence = _gate(
            root, files, metadata, contract_sha, polymer_physics_sha, config,
            phase1_source_digest, provenance,
        )
        pblocks, polymer = _hdf5(root / "polymer_trajectory.h5", "condensin_ii.polymer_trajectory", config_sha)
        lblocks, lef = _hdf5(root / "lef_trajectory.h5", "condensin_ii.lef_trajectory", config_sha)
        expected_blocks = list(range(0, config["dynamics"]["total_blocks"] + 1, config["dynamics"]["save_every_blocks"]))
        if pblocks != lblocks or pblocks != expected_blocks or pblocks[-1] != metadata["completed_md_block"] or polymer["n_beads"] != n_beads or any(anchor >= n_beads for pair in lef["anchors"] for anchor in pair):
            raise GateError("HDF5 frame/n_beads/LEF anchor contract mismatch")
        if evidence["phase3_frame_count"] != len(pblocks) or not math.isclose(evidence["phase3_maximum_adjacent_bond_nm"], polymer["maximum_adjacent_bond_nm"], rel_tol=1e-6, abs_tol=1e-8):
            raise GateError("Phase-3 diagnostics disagree with HDF5 trajectory")
        maximum_allowed_bond = float(config["polymer"]["bond_length_nm"]) + float(config["polymer"]["maximum_bond_extension_nm"])
        if polymer["maximum_adjacent_bond_nm"] > maximum_allowed_bond:
            raise GateError("Phase-3 HDF5 trajectory violates the maximum adjacent bond length")
        features, time_basis = _features(
            root / "local_features.jsonl", metadata["run_id"], config_sha,
            metadata["provenance_id"], n_beads, chain_id=metadata["chain_id"],
            segment_id=provenance["lineage"]["segment_id"],
        )
        if [feature["md_block"] for feature in features] != pblocks[:-1] or [feature["dt_blocks"] for feature in features] != [right - left for left, right in zip(pblocks, pblocks[1:])]:
            raise GateError("feature intervals do not match consecutive trajectory boundaries")
        if canonical_json(time_basis) != canonical_json(evidence["time_basis"]):
            raise GateError("feature time basis disagrees with nominal integrator-time evidence")
        interval_end = features[-1]["md_block"] + features[-1]["dt_blocks"]
        if interval_end > evidence["trajectory_end_md_block"] or interval_end > metadata["completed_md_block"] or interval_end > config["dynamics"]["total_blocks"]:
            raise GateError("last feature interval exceeds admitted trajectory evidence")
        events = _events(root, metadata["run_id"], config_sha, config)
        if any(event["event_effective_md_block"] <= pblocks[0] or event["event_effective_md_block"] > pblocks[-1] for event in events):
            raise GateError("motor event lies outside trajectory frames")
        alignment_events = [
            {name: event[name] for name in (
                "event_id", "event_effective_md_block", "run_id", "config_sha256", "state_after",
            )}
            for event in events if event["event_effective_md_block"] <= features[-1]["md_block"]
        ]
        align_motor_events_to_frames(
            features, alignment_events, initial_motor_state=features[0]["motor_state"],
        )
        if any(feature["motor_state"]["bound"] != lef["bound"][index] or feature["motor_state"]["update_id"] != lef["update_id"][index] or [feature["loop_geometry"]["left_anchor"], feature["loop_geometry"]["right_anchor"]] != lef["anchors"][index] for index, feature in enumerate(features)):
            raise GateError("feature motor/loop anchors disagree with LEF trajectory")
        for event in events:
            raw = event["motor_event"]
            block = event["event_effective_md_block"]
            boundary_index = pblocks.index(block)
            if lef["anchors"][boundary_index] != [raw["new_left"], raw["new_right"]] or lef["bound"][boundary_index] is not raw["bound"] or lef["update_id"][boundary_index] != event["state_after"]["update_id"]:
                raise GateError("motor event does not match the effective LEF boundary state")
            matching = next((feature for feature in features if feature["md_block"] == block), None)
            if matching is not None and (
                [matching["loop_geometry"]["left_anchor"], matching["loop_geometry"]["right_anchor"]] != [raw["new_left"], raw["new_right"]]
                or matching["loop_geometry"]["left_intake"] != raw["left_intake"]
                or matching["loop_geometry"]["right_intake"] != raw["right_intake"]
                or matching["loop_geometry"]["loop_length_beads"] != raw["loop_length"]
            ):
                raise GateError("motor event anchors do not match the effective feature frame")
        event_by_block = {event["event_effective_md_block"]: event for event in events}
        for feature in features:
            if feature["md_block"] not in event_by_block and (feature["loop_geometry"]["left_intake"] != 0 or feature["loop_geometry"]["right_intake"] != 0):
                raise GateError("feature intake is nonzero without an effective motor event")
        _motor_condition_gate(config, features, events, lef)
        force_kind = features[0]["force_protocol"]["kind"]
        geometry = config["geometry"]
        has_body_force = any(float(value) != 0.0 for value in geometry["body_force_pn"])
        endpoint_tether = float(geometry["endpoint_tether_k_kj_per_mol_nm2"])
        if geometry["endpoint_constant_force_pn"] > 0:
            expected_force = "constant_force"
        elif has_body_force:
            expected_force = "curtain_field"
        elif endpoint_tether > 0:
            expected_force = "harmonic_endpoint_tethers"
        else:
            expected_force = "fixed_separation"
        if force_kind != expected_force:
            raise GateError("feature force protocol disagrees with config")
        expected_force_fields = {
            "constant_force": {"endpoint_force_pn": geometry["endpoint_constant_force_pn"]},
            "curtain_field": {"body_force_pn": geometry["body_force_pn"]},
            "fixed_separation": {"endpoint_separation_nm": geometry["endpoint_separation_nm"]},
            "harmonic_endpoint_tethers": {
                "trap_separation_nm": geometry["endpoint_separation_nm"],
                "tether_stiffness_kj_per_mol_nm2": geometry["endpoint_tether_k_kj_per_mol_nm2"],
            },
        }[force_kind]
        if any(features[0]["force_protocol"][name] != value for name, value in expected_force_fields.items()):
            raise GateError("feature force magnitude disagrees with config")
        nominal_seconds = float(gate["time_mapping"]["nominal_integrator_seconds_per_block"])
        report.update({"contract_valid": True, "run_id": metadata["run_id"], "config_sha256": config_sha, "canonical_config_sha256": metadata["canonical_config_sha256"], "polymer_contract_sha256": contract_sha, "feature_count": len(features), "motor_event_count": len(events), "polymer_frames": len(pblocks), "lef_frames": len(lblocks), "schema_versions": {"config": 2, "metadata": 1, "polymer_hdf5": 1, "lef_hdf5": 1, "feature": 1, "event_timing": 1, "polymer_contract": 1}, "time_basis_id": time_basis["basis_id"], "nominal_integrator_seconds_per_block": nominal_seconds, "cross_engine_rate_allowed": False, "force_protocol": force_kind})
        try:
            attestation = _trusted_attestation(
                root, trusted_output_root=trusted_output_root,
                expected_source_tree_sha256=expected_source_tree_sha256,
                expected_producer_identity=expected_producer_identity,
                metadata=metadata, manifest=manifest, provenance=provenance, config_sha=config_sha,
                contract_sha=contract_sha, force_protocol=force_kind,
                nominal_seconds_per_block=nominal_seconds,
                time_basis_id=time_basis["basis_id"],
            )
        except GateError as exc:
            report["reasons"].append(str(exc))
        else:
            report.update({"admissible": True, "attestation": attestation})
    except (GateError, ProvenanceError, OSError, ValueError, KeyError, TypeError) as exc:
        report["reasons"].append(str(exc))
    return report


def require_admissible_stage10_run(
    run_dir: str | Path, *, trusted_output_root: str | Path | None = None,
    expected_source_tree_sha256: str | None = None,
    expected_producer_identity: str | None = None,
) -> Stage10AdmissionAttestation:
    audit = audit_stage10_run(
        run_dir, trusted_output_root=trusted_output_root,
        expected_source_tree_sha256=expected_source_tree_sha256,
        expected_producer_identity=expected_producer_identity,
    )
    if not audit["admissible"]:
        raise GateError("stage-10 coupled admission failed: " + "; ".join(audit["reasons"]))
    return audit["attestation"]
