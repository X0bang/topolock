"""Fail-closed schemas and deterministic planning for stage 06.

This module is deliberately simulation-free.  It does not import LAMMPS,
OpenMM, polychrom, or the shared TopoLock driver.  Its only responsibilities
are validating declarative contracts and producing auditable dry-run plans.
"""

from __future__ import annotations

from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import subprocess
from typing import Any, Iterable, Mapping

import yaml
from yaml.constructor import ConstructorError
from yaml.resolver import BaseResolver


SCHEMA_VERSION = 1
STAGE_ROOT = Path(__file__).resolve().parents[1]
REPOSITORY_ROOT = STAGE_ROOT.parent
INFILE_ROOT = STAGE_ROOT / "infile"
CONDITION_ROOT = INFILE_ROOT / "conditions"

CONDITION_ORDER = (
    "wt_wt",
    "wt_catalytic_dead",
    "wt_delta_ctd",
    "eq_wt",
)

EXPECTED_SEED_STREAMS = [
    "initialization",
    "motor",
    "passage",
    "ctd",
    "analysis",
    "release",
]

EXPECTED_FORCE_POINTS = [
    {"force_id": "f007", "value_pn": 0.07},
    {"force_id": "f020", "value_pn": 0.20},
    {"force_id": "f050", "value_pn": 0.50},
    {"force_id": "f120", "value_pn": 1.20},
]

EXPECTED_SHARED_INVARIANTS = {
    "substrate_contract": "lambda_dna_open_chain_v1",
    "upstream_model_version": "integrated_symmetric_v1",
    "force_protocol_id": "topolock_constant_force_v1",
    "analysis_window": {
        "time_coordinate": "upstream_frame",
        "start": "upstream_frozen",
        "stop": "upstream_frozen",
        "persistence_definition": "upstream_frozen",
    },
    "passage_rule": "symmetric",
    "ctd_realization": "upstream_frozen",
    "ctd_residence_parameter": "ctd_k_off",
    "validation_split": "held_out_06",
    "topology_endpoint_required": True,
}

EXPECTED_CONDITIONS: dict[str, dict[str, Any]] = {
    "wt_wt": {
        "motor": {
            "state": "active_extrusion",
            "speed": "upstream_frozen",
            "passive_clamp": True,
        },
        "passage": {
            "state": "on",
            "implementation": "explicit_symmetric",
            "barrier_high_sensitivity": False,
        },
        "ctd_bridge": {
            "state": "on",
            "realization": "upstream_frozen",
            "residence_parameter": "ctd_k_off",
            "ctd_k_off": "upstream_frozen",
            "residual_function_sensitivity": "none",
        },
    },
    "wt_catalytic_dead": {
        "motor": {
            "state": "active_extrusion",
            "speed": "upstream_frozen",
            "passive_clamp": True,
        },
        "passage": {
            "state": "off",
            "implementation": "disabled",
            "barrier_high_sensitivity": False,
        },
        "ctd_bridge": {
            "state": "on",
            "realization": "upstream_frozen",
            "residence_parameter": "ctd_k_off",
            "ctd_k_off": "upstream_frozen",
            "residual_function_sensitivity": "none",
        },
    },
    "wt_delta_ctd": {
        "motor": {
            "state": "active_extrusion",
            "speed": "upstream_frozen",
            "passive_clamp": True,
        },
        "passage": {
            "state": "on",
            "implementation": "explicit_symmetric",
            "barrier_high_sensitivity": False,
        },
        "ctd_bridge": {
            "state": "off",
            "realization": "upstream_frozen",
            "residence_parameter": "ctd_k_off",
            "ctd_k_off": None,
            "residual_function_sensitivity": "none",
        },
    },
    "eq_wt": {
        "motor": {
            "state": "frozen_zero_speed",
            "speed": 0,
            "passive_clamp": True,
        },
        "passage": {
            "state": "on",
            "implementation": "explicit_symmetric",
            "barrier_high_sensitivity": False,
        },
        "ctd_bridge": {
            "state": "on",
            "realization": "upstream_frozen",
            "residence_parameter": "ctd_k_off",
            "ctd_k_off": "upstream_frozen",
            "residual_function_sensitivity": "none",
        },
    },
}

EXPECTED_RELEASE_BRANCHES: dict[str, dict[str, Any]] = {
    "retain_all": {
        "motor_action": "retain",
        "passive_clamp_action": "retain",
        "passage_action": "retain",
        "ctd_action": "retain",
    },
    "motor_off": {
        "motor_action": "force_frozen_zero_speed",
        "passive_clamp_action": "retain",
        "passage_action": "retain",
        "ctd_action": "retain",
    },
    "passage_off": {
        "motor_action": "retain",
        "passive_clamp_action": "retain",
        "passage_action": "force_off",
        "ctd_action": "retain",
    },
    "ctd_binding_off": {
        "motor_action": "retain",
        "passive_clamp_action": "retain",
        "passage_action": "retain",
        "ctd_action": "disable_new_binding",
    },
    "ctd_remove": {
        "motor_action": "retain",
        "passive_clamp_action": "retain",
        "passage_action": "retain",
        "ctd_action": "remove_all",
    },
    "fully_inactivated": {
        "motor_action": "force_frozen_zero_speed",
        "passive_clamp_action": "retain",
        "passage_action": "force_off",
        "ctd_action": "disable_new_binding",
    },
    "protease_like": {
        "motor_action": "remove",
        "passive_clamp_action": "remove",
        "passage_action": "force_off",
        "ctd_action": "remove_all",
    },
}

FORBIDDEN_PRIMARY_KEYS = {
    "sphere_radius",
    "topo_rate",
    "k_knot",
    "hooked_preference",
    "chirality_preference",
    "supercoiling",
    "delta_lk",
}

EXPECTED_RELEASE_READOUTS = {
    "geometry": ["R_g", "extension", "ctd_contacts", "relaxation_time"],
    "topology": ["topology_persistence", "durable_endpoint", "closure_disagreement"],
}

EXPECTED_UPSTREAM_REQUIREMENTS = {
    "stage10": {
        "key": "stage10",
        "producer": "10-open-chain-condensin-II",
        "contract_name": "extrusion_trajectory",
        "contract_version": 1,
        "fixture_filename": "stage10_contract.json",
        "repository_relative_path": (
            "10-open-chain-condensin-II/outfile/contracts/extrusion_trajectory.json"
        ),
        "input_contracts": [],
        "schema_versions": {
            "config": 2,
            "polymer_hdf5": 1,
            "lef_hdf5": 1,
            "metadata": 1,
            "manifest": 1,
        },
        "required_gates": {
            "software": "pass",
            "phase0": "pass",
            "phase1_calibration": "pass",
            "no_crossing": "pass",
            "phase3_coupled": "pass",
            "active_trajectory": "pass",
            "frozen_trajectory": "pass",
            "nonzero_constant_force_scan": "pass",
            "endpoint_tether_nuisance_reported": "pass",
            "curtain_force_separated": "pass",
        },
    },
    "stage05": {
        "key": "stage05",
        "producer": "05-exp3-conformation",
        "contract_name": "geometry_features",
        "contract_version": 1,
        "fixture_filename": "stage05_contract.json",
        "repository_relative_path": (
            "05-exp3-conformation/outfile/contracts/geometry_features.json"
        ),
        "input_contracts": ["stage10"],
        "schema_versions": {"feature_table": 1, "provenance": 1},
        "required_gates": {
            "feature_contract_frozen": "pass",
            "time_alignment": "pass",
            "active_frozen_coverage": "pass",
            "domain_mask": "pass",
        },
    },
    "stage08": {
        "key": "stage08",
        "producer": "08-analysis",
        "contract_name": "passage_topology_integration",
        "contract_version": 1,
        "fixture_filename": "stage08_contract.json",
        "repository_relative_path": (
            "08-analysis/outfile/contracts/passage_topology_integration.json"
        ),
        "input_contracts": ["stage10", "stage05"],
        "schema_versions": {
            "local_hazard": 1,
            "event_stream": 1,
            "global_topology": 1,
            "provenance": 1,
        },
        "required_gates": {
            "integration_contract_frozen": "pass",
            "symmetric_passage_rule": "pass",
            "explicit_passage_execution": "pass",
            "global_topology_tracking": "pass",
        },
    },
}

EXPECTED_TOPOLOGY_GATE = {
    "contract_key": "stage08",
    "required_methods": [
        "direct_bridging",
        "stochastic_infinity",
        "minimally_interfering",
    ],
    "unavailable_reason_code": "open_chain_topology_gate_unmet",
}


class ValidationError(ValueError):
    """Raised when a stage-06 schema or upstream contract is invalid."""


class StrictSafeLoader(yaml.SafeLoader):
    """Safe YAML loader that rejects duplicate mapping keys."""


def _construct_unique_mapping(
    loader: StrictSafeLoader, node: yaml.MappingNode, deep: bool = False
) -> dict[Any, Any]:
    mapping: dict[Any, Any] = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if key in mapping:
            raise ConstructorError(
                "while constructing a mapping",
                node.start_mark,
                f"found duplicate key {key!r}",
                key_node.start_mark,
            )
        mapping[key] = loader.construct_object(value_node, deep=deep)
    return mapping


StrictSafeLoader.add_constructor(
    BaseResolver.DEFAULT_MAPPING_TAG,
    _construct_unique_mapping,
)


def canonical_json(value: Any) -> str:
    """Return a deterministic JSON representation used for all hashes."""

    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def content_sha256(value: Any) -> str:
    return sha256_bytes(canonical_json(value).encode("utf-8"))


def _is_sha256(value: object) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(character in "0123456789abcdef" for character in value)
    )


def _mapping(value: object, name: str) -> dict[str, Any]:
    if not isinstance(value, Mapping):
        raise ValidationError(f"{name} must be a mapping")
    return dict(value)


def _exact_keys(
    value: Mapping[str, Any],
    name: str,
    required: Iterable[str],
    optional: Iterable[str] = (),
) -> None:
    required_set = set(required)
    allowed = required_set | set(optional)
    missing = required_set - set(value)
    unknown = set(value) - allowed
    if missing:
        raise ValidationError(f"{name} missing keys: {', '.join(sorted(missing))}")
    if unknown:
        raise ValidationError(f"{name} unknown keys: {', '.join(sorted(unknown))}")


def _positive_int(value: object, name: str) -> int:
    if not isinstance(value, int) or isinstance(value, bool) or value < 1:
        raise ValidationError(f"{name} must be a positive integer")
    return value


def _exact_version(value: object, expected: int, name: str) -> None:
    if isinstance(value, bool) or not isinstance(value, int) or value != expected:
        raise ValidationError(f"{name} must be integer {expected}")


def _finite_number(value: object, name: str, *, positive: bool = False) -> float:
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise ValidationError(f"{name} must be a number")
    result = float(value)
    if not math.isfinite(result) or (positive and result <= 0):
        suffix = " and positive" if positive else ""
        raise ValidationError(f"{name} must be finite{suffix}")
    return result


def _walk_keys(value: Any) -> Iterable[str]:
    if isinstance(value, Mapping):
        for key, child in value.items():
            yield str(key).lower()
            yield from _walk_keys(child)
    elif isinstance(value, list):
        for child in value:
            yield from _walk_keys(child)


def _reject_forbidden_primary_keys(value: Mapping[str, Any], name: str) -> None:
    present = FORBIDDEN_PRIMARY_KEYS & set(_walk_keys(value))
    if present:
        raise ValidationError(
            f"{name} contains forbidden primary-model keys: {', '.join(sorted(present))}"
        )


def load_yaml(path: str | Path) -> dict[str, Any]:
    source = Path(path)
    try:
        raw = yaml.load(source.read_text(encoding="utf-8"), Loader=StrictSafeLoader)
    except (OSError, yaml.YAMLError) as exc:
        raise ValidationError(f"cannot load YAML {source}: {exc}") from exc
    return _mapping(raw, str(source))


def parse_json_mapping(text: str, name: str) -> dict[str, Any]:
    def unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key {key!r}")
            result[key] = value
        return result

    try:
        raw = json.loads(text, object_pairs_hook=unique_object)
    except (json.JSONDecodeError, ValueError) as exc:
        raise ValidationError(f"cannot parse JSON {name}: {exc}") from exc
    return _mapping(raw, name)


def load_json(path: str | Path) -> dict[str, Any]:
    source = Path(path)
    try:
        text = source.read_text(encoding="utf-8")
    except OSError as exc:
        raise ValidationError(f"cannot load JSON {source}: {exc}") from exc
    return parse_json_mapping(text, str(source))


def validate_base(raw: Mapping[str, Any]) -> dict[str, Any]:
    data = _mapping(raw, "base")
    _exact_keys(
        data,
        "base",
        {
            "schema_version",
            "experiment_id",
            "run_mode",
            "replicas",
            "matrix_order",
            "shared",
            "seed_policy",
            "upstream_requirements",
            "force_protocol",
            "release_protocol",
        },
    )
    _exact_version(data["schema_version"], SCHEMA_VERSION, "base.schema_version")
    if data["experiment_id"] != "exp4_mutants":
        raise ValidationError("base.experiment_id must be exp4_mutants")
    if data["run_mode"] != "dry_run_only":
        raise ValidationError("base.run_mode is locked to dry_run_only")
    if _positive_int(data["replicas"], "base.replicas") != 4:
        raise ValidationError("base.replicas is locked to four dry-run fixtures")
    if tuple(data["matrix_order"]) != CONDITION_ORDER:
        raise ValidationError("base.matrix_order must equal the preregistered condition order")

    shared = _mapping(data["shared"], "base.shared")
    _exact_keys(
        shared,
        "base.shared",
        {
            "substrate_contract",
            "upstream_model_version",
            "force_protocol_id",
            "analysis_window",
            "passage_rule",
            "ctd_realization",
            "ctd_residence_parameter",
            "validation_split",
            "topology_endpoint_required",
        },
    )
    if shared != EXPECTED_SHARED_INVARIANTS:
        raise ValidationError("base.shared moved a preregistered invariant")
    if shared["passage_rule"] != "symmetric":
        raise ValidationError("base.shared.passage_rule must be symmetric")
    if shared["ctd_residence_parameter"] != "ctd_k_off":
        raise ValidationError("CTD residence must use ctd_k_off")
    if shared["validation_split"] != "held_out_06":
        raise ValidationError("stage 06 must remain a held-out validation split")
    if shared["topology_endpoint_required"] is not True:
        raise ValidationError("the preregistered stage-06 endpoint requires topology")
    analysis_window = _mapping(shared["analysis_window"], "base.shared.analysis_window")
    _exact_keys(
        analysis_window,
        "base.shared.analysis_window",
        {"time_coordinate", "start", "stop", "persistence_definition"},
    )

    policy = _mapping(data["seed_policy"], "base.seed_policy")
    _exact_keys(
        policy,
        "base.seed_policy",
        {"schema_version", "algorithm", "master_seed", "streams"},
    )
    _exact_version(policy["schema_version"], 1, "base.seed_policy.schema_version")
    if policy["algorithm"] != "sha256_31bit_v1":
        raise ValidationError("unsupported seed policy")
    _positive_int(policy["master_seed"], "base.seed_policy.master_seed")
    streams = policy["streams"]
    if not isinstance(streams, list) or not streams or len(streams) != len(set(streams)):
        raise ValidationError("base.seed_policy.streams must be a non-empty unique list")
    if any(not isinstance(stream, str) or not stream for stream in streams):
        raise ValidationError("every seed stream must be a non-empty string")
    if streams != EXPECTED_SEED_STREAMS:
        raise ValidationError("base seed streams must equal the preregistered order")

    for field in ("upstream_requirements", "force_protocol", "release_protocol"):
        value = data[field]
        if not isinstance(value, str) or PurePosixPath(value).name != value:
            raise ValidationError(f"base.{field} must be one portable filename")
    _reject_forbidden_primary_keys(data, "base")
    return data


def validate_condition(raw: Mapping[str, Any]) -> dict[str, Any]:
    data = _mapping(raw, "condition")
    _exact_keys(
        data,
        "condition",
        {"schema_version", "condition_id", "display_name", "factors"},
    )
    _exact_version(data["schema_version"], 1, "condition.schema_version")
    condition_id = data["condition_id"]
    if condition_id not in EXPECTED_CONDITIONS:
        raise ValidationError(f"unknown primary condition_id {condition_id!r}")
    factors = _mapping(data["factors"], f"condition {condition_id}.factors")
    if factors != EXPECTED_CONDITIONS[condition_id]:
        raise ValidationError(
            f"condition {condition_id} factors do not match the preregistered mechanism tuple"
        )
    _reject_forbidden_primary_keys(data, f"condition {condition_id}")
    return data


def validate_force_protocol(raw: Mapping[str, Any]) -> dict[str, Any]:
    data = _mapping(raw, "force protocol")
    _exact_keys(
        data,
        "force protocol",
        {
            "schema_version",
            "protocol_id",
            "protocol_kind",
            "force_unit",
            "application",
            "primary_force_points",
            "expected_direction",
            "nuisance_controls",
        },
    )
    _exact_version(data["schema_version"], 1, "force protocol schema_version")
    if data["protocol_id"] != "topolock_constant_force_v1":
        raise ValidationError("unexpected force protocol_id")
    if data["protocol_kind"] != "constant_force":
        raise ValidationError("primary force protocol must be constant_force")
    if data["force_unit"] != "pN":
        raise ValidationError("force protocol unit must be pN")
    if data["application"] != "equal_and_opposite_endpoint_load":
        raise ValidationError("force must use equal-and-opposite endpoint loading")
    if data["expected_direction"] != "locking_decreases_with_force":
        raise ValidationError("force direction prediction must be preregistered")

    points = data["primary_force_points"]
    if not isinstance(points, list) or len(points) < 2:
        raise ValidationError("force protocol requires at least two primary points")
    force_ids: list[str] = []
    values: list[float] = []
    for index, point_raw in enumerate(points):
        point = _mapping(point_raw, f"force point {index}")
        _exact_keys(point, f"force point {index}", {"force_id", "value_pn"})
        if not isinstance(point["force_id"], str) or not point["force_id"]:
            raise ValidationError("force_id must be a non-empty string")
        force_ids.append(point["force_id"])
        values.append(_finite_number(point["value_pn"], "value_pn", positive=True))
    if len(force_ids) != len(set(force_ids)) or values != sorted(set(values)):
        raise ValidationError("force ids and strictly increasing force values must be unique")
    if points != EXPECTED_FORCE_POINTS:
        raise ValidationError("primary force grid moved after preregistration")

    controls = data["nuisance_controls"]
    if not isinstance(controls, list):
        raise ValidationError("nuisance_controls must be a list")
    seen: set[str] = set()
    for control_raw in controls:
        control = _mapping(control_raw, "nuisance control")
        _exact_keys(
            control,
            "nuisance control",
            {"control_id", "protocol_kind", "included_in_primary_scan"},
        )
        if control["protocol_kind"] not in {"fixed_endpoint_distance", "curtain_field"}:
            raise ValidationError("unsupported nuisance control")
        if control["control_id"] != control["protocol_kind"]:
            raise ValidationError("nuisance control_id must equal its protocol_kind")
        if control["included_in_primary_scan"] is not False:
            raise ValidationError("nuisance controls cannot enter the primary force scan")
        seen.add(control["control_id"])
    if seen != {"fixed_endpoint_distance", "curtain_field"}:
        raise ValidationError("force protocol must keep fixed-distance and curtain controls separate")
    return data


def validate_release_protocol(raw: Mapping[str, Any]) -> dict[str, Any]:
    data = _mapping(raw, "release protocol")
    _exact_keys(
        data,
        "release protocol",
        {
            "schema_version",
            "protocol_id",
            "source_force_id",
            "matched_parent_contract",
            "branches",
            "readouts",
        },
    )
    _exact_version(data["schema_version"], 1, "release protocol schema_version")
    if data["protocol_id"] != "matched_protein_removal_v1":
        raise ValidationError("unsupported release protocol")
    parent = _mapping(data["matched_parent_contract"], "matched_parent_contract")
    _exact_keys(
        parent,
        "matched_parent_contract",
        {"required_fields", "require_identical_across_branches"},
    )
    required_parent_fields = {
        "pre_release_state_id",
        "checkpoint_sha256",
        "fork_time",
        "coordinate_sha256",
        "motor_state_sha256",
        "ctd_state_sha256",
        "passage_state_sha256",
        "topology_state_sha256",
        "rng_state_sha256",
        "topology_status",
    }
    if set(parent["required_fields"]) != required_parent_fields:
        raise ValidationError("matched release parent fields are incomplete")
    if parent["require_identical_across_branches"] is not True:
        raise ValidationError("release branches must share an exact parent state")

    branches = data["branches"]
    if not isinstance(branches, list):
        raise ValidationError("release branches must be a list")
    seen: dict[str, dict[str, Any]] = {}
    for branch_raw in branches:
        branch = _mapping(branch_raw, "release branch")
        _exact_keys(
            branch,
            "release branch",
            {
                "branch_id",
                "motor_action",
                "passive_clamp_action",
                "passage_action",
                "ctd_action",
            },
        )
        branch_id = branch.pop("branch_id")
        if branch_id in seen:
            raise ValidationError(f"duplicate release branch {branch_id}")
        seen[branch_id] = branch
    if seen != EXPECTED_RELEASE_BRANCHES:
        raise ValidationError("release branch semantics do not match the preregistered branches")

    readouts = _mapping(data["readouts"], "release readouts")
    _exact_keys(readouts, "release readouts", {"geometry", "topology"})
    if readouts != EXPECTED_RELEASE_READOUTS:
        raise ValidationError("release readouts do not match the preregistered typed lists")
    return data


def validate_requirements(raw: Mapping[str, Any]) -> dict[str, Any]:
    data = _mapping(raw, "upstream requirements")
    _exact_keys(data, "upstream requirements", {"schema_version", "model_version", "contracts", "topology_gate"})
    _exact_version(data["schema_version"], 1, "upstream requirements schema_version")
    if data["model_version"] != "integrated_symmetric_v1":
        raise ValidationError("upstream requirements model_version is not preregistered")
    contracts = data["contracts"]
    if not isinstance(contracts, list) or len(contracts) != 3:
        raise ValidationError("exactly three upstream contracts are required")
    if [item.get("key") if isinstance(item, Mapping) else None for item in contracts] != [
        "stage10",
        "stage05",
        "stage08",
    ]:
        raise ValidationError("upstream contracts must use the preregistered order")
    for requirement_raw in contracts:
        requirement = _mapping(requirement_raw, "contract requirement")
        _exact_keys(
            requirement,
            "contract requirement",
            {
                "key",
                "producer",
                "contract_name",
                "contract_version",
                "fixture_filename",
                "repository_relative_path",
                "input_contracts",
                "schema_versions",
                "required_gates",
            },
        )
        key = requirement["key"]
        _exact_version(requirement["contract_version"], 1, "contract_version")
        for field in ("fixture_filename", "repository_relative_path"):
            value = requirement[field]
            if not isinstance(value, str) or PurePosixPath(value).is_absolute() or ".." in PurePosixPath(value).parts:
                raise ValidationError(f"contract {key} has a non-portable {field}")
        versions = _mapping(requirement["schema_versions"], f"contract {key} schema_versions")
        gates = _mapping(requirement["required_gates"], f"contract {key} required_gates")
        if any(
            isinstance(value, bool) or not isinstance(value, int) or value < 1
            for value in versions.values()
        ):
            raise ValidationError(f"contract {key} schema versions must be positive integers")
        if not versions or not gates or any(value != "pass" for value in gates.values()):
            raise ValidationError(f"contract {key} requirements are incomplete")
        if requirement != EXPECTED_UPSTREAM_REQUIREMENTS[key]:
            raise ValidationError(f"contract requirement {key} moved a preregistered gate")
    topology = _mapping(data["topology_gate"], "topology gate")
    if topology != EXPECTED_TOPOLOGY_GATE:
        raise ValidationError("topology gate moved a preregistered identifier")
    return data


def load_bundle(stage_root: str | Path = STAGE_ROOT) -> dict[str, Any]:
    root = Path(stage_root)
    infile = root / "infile"
    base = validate_base(load_yaml(infile / "base.yaml"))
    conditions = []
    for condition_id in CONDITION_ORDER:
        condition = validate_condition(load_yaml(infile / "conditions" / f"{condition_id}.yaml"))
        conditions.append(condition)
    force = validate_force_protocol(load_yaml(infile / base["force_protocol"]))
    release = validate_release_protocol(load_yaml(infile / base["release_protocol"]))
    requirements = validate_requirements(load_yaml(infile / base["upstream_requirements"]))
    if base["shared"]["force_protocol_id"] != force["protocol_id"]:
        raise ValidationError("base and force protocol ids disagree")
    if release["source_force_id"] not in {
        point["force_id"] for point in force["primary_force_points"]
    }:
        raise ValidationError("release source_force_id is not in the primary force grid")
    if base["shared"]["upstream_model_version"] != requirements["model_version"]:
        raise ValidationError("base and upstream required model versions disagree")
    return {
        "base": base,
        "conditions": conditions,
        "force_protocol": force,
        "release_protocol": release,
        "upstream_requirements": requirements,
    }


def _contract_path(
    requirement: Mapping[str, Any],
    contracts_dir: str | Path | None,
    repository_root: Path,
) -> Path:
    if contracts_dir is None:
        root = repository_root.resolve()
        candidate = (root / requirement["repository_relative_path"]).resolve()
        try:
            candidate.relative_to(root)
        except ValueError as exc:
            raise ValidationError("canonical contract resolves outside repository root") from exc
        return candidate
    return Path(contracts_dir) / requirement["fixture_filename"]


def _validate_artifacts(contract: Mapping[str, Any], contract_path: Path) -> list[dict[str, Any]]:
    artifacts = contract["artifacts"]
    if not isinstance(artifacts, list) or not artifacts:
        raise ValidationError("contract artifacts must be a non-empty list")
    records: list[dict[str, Any]] = []
    seen_artifact_paths: set[str] = set()
    for item_raw in artifacts:
        item = _mapping(item_raw, "contract artifact")
        _exact_keys(item, "contract artifact", {"path", "sha256", "role"})
        relative = PurePosixPath(item["path"])
        if relative.is_absolute() or ".." in relative.parts:
            raise ValidationError("contract artifact path must be relative and contained")
        if relative.as_posix() in seen_artifact_paths:
            raise ValidationError("contract artifact paths must be unique")
        seen_artifact_paths.add(relative.as_posix())
        expected = item["sha256"]
        if not isinstance(expected, str) or len(expected) != 64 or any(
            character not in "0123456789abcdef" for character in expected
        ):
            raise ValidationError("contract artifact sha256 must be lowercase hex")
        contract_root = contract_path.parent.resolve()
        artifact_path = (contract_root / Path(*relative.parts)).resolve()
        try:
            artifact_path.relative_to(contract_root)
        except ValueError as exc:
            raise ValidationError("contract artifact resolves outside its contract directory") from exc
        if not artifact_path.is_file():
            raise ValidationError(f"missing contract artifact {relative.as_posix()}")
        actual = sha256_file(artifact_path)
        if actual != expected:
            raise ValidationError(f"contract artifact hash mismatch: {relative.as_posix()}")
        if item["role"] not in {"contract_attestation", "data"}:
            raise ValidationError("contract artifact role is invalid")
        records.append(
            {"path": relative.as_posix(), "sha256": actual, "role": item["role"]}
        )
    attestations = [item for item in records if item["role"] == "contract_attestation"]
    if len(attestations) != 1:
        raise ValidationError("contract requires exactly one contract_attestation artifact")
    attestation_path = contract_root / attestations[0]["path"]
    attestation = load_json(attestation_path)
    required_attestation_fields = {
        "payload_schema_version",
        "producer",
        "contract_name",
        "model_version",
        "synthetic",
        "production_eligible",
        "shared_invariants_sha256",
        "force_protocol_sha256",
        "force_coverage_pn",
        "input_contract_sha256",
        "schema_versions",
        "gates",
    }
    if "topology_gate" in contract:
        required_attestation_fields.add("topology_gate")
    missing = required_attestation_fields - set(attestation)
    if missing:
        raise ValidationError(
            "contract attestation missing fields: " + ", ".join(sorted(missing))
        )
    _exact_version(
        attestation["payload_schema_version"],
        1,
        "contract attestation payload_schema_version",
    )
    for field in required_attestation_fields - {"payload_schema_version"}:
        if attestation[field] != contract[field]:
            raise ValidationError(f"contract attestation {field} mismatch")
    if "topology_gate" in contract:
        expected_availability = (
            "available" if contract["topology_gate"]["status"] == "pass" else "unavailable"
        )
        if attestation.get("topology_availability") != expected_availability:
            raise ValidationError(
                "contract attestation topology_availability disagrees with topology_gate"
            )
    if "topology_gate" not in contract and "topology_gate" in attestation:
        raise ValidationError("only a topology contract may attest a topology gate")
    return records


def validate_contract(
    raw: Mapping[str, Any],
    requirement: Mapping[str, Any],
    contract_path: Path,
    *,
    allow_synthetic: bool,
    expected_shared_invariants_sha256: str,
    expected_force_protocol_sha256: str,
    expected_force_coverage_pn: list[float],
    expected_input_contract_sha256: Mapping[str, str],
) -> dict[str, Any]:
    contract = _mapping(raw, f"contract {requirement['key']}")
    _exact_keys(
        contract,
        f"contract {requirement['key']}",
        {
            "producer",
            "contract_name",
            "contract_version",
            "model_version",
            "synthetic",
            "schema_versions",
            "gates",
            "artifacts",
            "production_eligible",
            "shared_invariants_sha256",
            "force_protocol_sha256",
            "force_coverage_pn",
            "input_contract_sha256",
        },
        {
            "topology_gate",
            "evidence",
            "fixture_id",
            "fixture_schema_version",
        },
    )
    for field in ("producer", "contract_name"):
        if contract[field] != requirement[field]:
            raise ValidationError(
                f"contract {requirement['key']} {field} mismatch: "
                f"{contract[field]!r} != {requirement[field]!r}"
            )
    _exact_version(
        contract["contract_version"],
        requirement["contract_version"],
        f"contract {requirement['key']} contract_version",
    )
    if contract["model_version"] != requirement.get("model_version", contract["model_version"]):
        raise ValidationError(f"contract {requirement['key']} model version mismatch")
    if contract["shared_invariants_sha256"] != expected_shared_invariants_sha256:
        raise ValidationError(f"contract {requirement['key']} shared invariants mismatch")
    if contract["force_protocol_sha256"] != expected_force_protocol_sha256:
        raise ValidationError(f"contract {requirement['key']} force protocol mismatch")
    if contract["force_coverage_pn"] != expected_force_coverage_pn:
        raise ValidationError(f"contract {requirement['key']} force coverage mismatch")
    if contract["input_contract_sha256"] != dict(expected_input_contract_sha256):
        raise ValidationError(f"contract {requirement['key']} input contract lineage mismatch")
    if not isinstance(contract["synthetic"], bool):
        raise ValidationError("contract synthetic flag must be boolean")
    if not isinstance(contract["production_eligible"], bool):
        raise ValidationError("contract production_eligible flag must be boolean")
    if contract["synthetic"]:
        if (
            isinstance(contract.get("fixture_schema_version"), bool)
            or contract.get("fixture_schema_version") != 1
            or not isinstance(contract.get("fixture_id"), str)
            or not contract.get("fixture_id")
            or contract.get("production_eligible") is not False
        ):
            raise ValidationError(
                "synthetic contracts require fixture schema/id and production_eligible=false"
            )
    if contract["synthetic"] and not allow_synthetic:
        raise ValidationError("synthetic upstream contracts require --allow-synthetic")
    if contract["schema_versions"] != requirement["schema_versions"]:
        raise ValidationError(f"contract {requirement['key']} schema versions mismatch")
    gates = _mapping(contract["gates"], f"contract {requirement['key']} gates")
    missing_gates = set(requirement["required_gates"]) - set(gates)
    if missing_gates:
        raise ValidationError(
            f"contract {requirement['key']} missing gates: {', '.join(sorted(missing_gates))}"
        )
    extra_gates = set(gates) - set(requirement["required_gates"])
    if extra_gates:
        raise ValidationError(
            f"contract {requirement['key']} has unregistered gates: "
            + ", ".join(sorted(extra_gates))
        )
    failed = [name for name, expected in requirement["required_gates"].items() if gates[name] != expected]
    if failed:
        raise ValidationError(
            f"contract {requirement['key']} failed required gates: {', '.join(sorted(failed))}"
        )
    if requirement["key"] == "stage08":
        topology = _mapping(contract.get("topology_gate"), "stage08 topology gate")
        _exact_keys(topology, "stage08 topology gate", {"status", "methods"})
        if topology["status"] not in {"pass", "fail"}:
            raise ValidationError("stage08 topology gate status must be pass or fail")
        if topology["methods"] != EXPECTED_TOPOLOGY_GATE["required_methods"]:
            raise ValidationError("stage08 topology gate methods must be the exact registered set")
    elif "topology_gate" in contract:
        raise ValidationError("only stage08 may provide a topology gate")
    artifacts = _validate_artifacts(contract, contract_path)
    return {
        "key": requirement["key"],
        "status": "pass",
        "synthetic": contract["synthetic"],
        "production_eligible": contract.get("production_eligible", True),
        "contract_sha256": sha256_file(contract_path),
        "schema_versions": deepcopy(contract["schema_versions"]),
        "artifacts": artifacts,
        "topology_gate": deepcopy(contract.get("topology_gate")),
    }


def _validate_gate_contract_results(
    requirements: Mapping[str, Any], results: object
) -> list[dict[str, Any]]:
    if not isinstance(results, list) or len(results) != 3:
        raise ValidationError("gate report must contain exactly three contract results")
    validated: list[dict[str, Any]] = []
    for requirement_raw, result_raw in zip(requirements["contracts"], results):
        requirement = _mapping(requirement_raw, "gate requirement")
        result = _mapping(result_raw, f"gate result {requirement['key']}")
        if result.get("key") != requirement["key"]:
            raise ValidationError("gate contract results are out of order")
        status = result.get("status")
        if status == "fail":
            reason = result.get("reason_code")
            key_sets = {
                "missing_upstream_contract": {"key", "status", "reason_code", "path"},
                "input_contract_lineage_unavailable": {"key", "status", "reason_code"},
                "invalid_contract_path": {"key", "status", "reason_code", "detail"},
                "invalid_upstream_contract": {"key", "status", "reason_code", "detail"},
            }
            if reason not in key_sets:
                raise ValidationError(f"unknown gate failure reason {reason!r}")
            _exact_keys(result, f"gate result {requirement['key']}", key_sets[reason])
            if "path" in result and (
                not isinstance(result["path"], str) or not result["path"]
            ):
                raise ValidationError("gate failure path must be a non-empty string")
            if "detail" in result and (
                not isinstance(result["detail"], str) or not result["detail"]
            ):
                raise ValidationError("gate failure detail must be a non-empty string")
        elif status == "pass":
            _exact_keys(
                result,
                f"gate result {requirement['key']}",
                {
                    "key",
                    "status",
                    "synthetic",
                    "production_eligible",
                    "contract_sha256",
                    "schema_versions",
                    "artifacts",
                    "topology_gate",
                },
            )
            if not isinstance(result["synthetic"], bool) or not isinstance(
                result["production_eligible"], bool
            ):
                raise ValidationError("gate result flags must be boolean")
            if not _is_sha256(result["contract_sha256"]):
                raise ValidationError("gate result contract hash is invalid")
            if result["schema_versions"] != requirement["schema_versions"]:
                raise ValidationError("gate result schema versions moved")
            artifacts = result["artifacts"]
            if not isinstance(artifacts, list) or not artifacts:
                raise ValidationError("gate result artifacts must be non-empty")
            for artifact_raw in artifacts:
                artifact = _mapping(artifact_raw, "gate result artifact")
                _exact_keys(artifact, "gate result artifact", {"path", "sha256", "role"})
                if not isinstance(artifact["path"], str) or not artifact["path"]:
                    raise ValidationError("gate result artifact path is invalid")
                if not _is_sha256(artifact["sha256"]):
                    raise ValidationError("gate result artifact hash is invalid")
                if artifact["role"] not in {"contract_attestation", "data"}:
                    raise ValidationError("gate result artifact role is invalid")
            if sum(item["role"] == "contract_attestation" for item in artifacts) != 1:
                raise ValidationError("gate result requires one contract attestation")
            if requirement["key"] == "stage08":
                topology = _mapping(result["topology_gate"], "gate result topology gate")
                _exact_keys(topology, "gate result topology gate", {"status", "methods"})
                if topology["status"] not in {"pass", "fail"}:
                    raise ValidationError("gate result topology status is invalid")
                if topology["methods"] != EXPECTED_TOPOLOGY_GATE["required_methods"]:
                    raise ValidationError("gate result topology methods moved")
            elif result["topology_gate"] is not None:
                raise ValidationError("only stage08 may carry a topology gate result")
        else:
            raise ValidationError("gate contract status must be pass or fail")
        validated.append(result)
    return validated


def _assemble_gate_report(
    requirements: Mapping[str, Any],
    results: object,
    *,
    override_used: bool,
    shared_invariants_sha256: str,
    force_protocol_sha256: str,
) -> dict[str, Any]:
    records = _validate_gate_contract_results(requirements, results)
    structural_ready = all(result["status"] == "pass" for result in records)
    by_key = {result["key"]: result for result in records}
    stage08 = by_key["stage08"]
    topology = stage08.get("topology_gate") if stage08["status"] == "pass" else None
    topology_available = bool(
        isinstance(topology, Mapping)
        and topology.get("status") == "pass"
        and topology.get("methods") == requirements["topology_gate"]["required_methods"]
    )
    topology_reason = (
        None
        if topology_available
        else requirements["topology_gate"]["unavailable_reason_code"]
    )
    synthetic_used = any(result.get("synthetic") is True for result in records)
    production_eligible = structural_ready and all(
        result.get("production_eligible") is True for result in records
    )
    required_endpoint_ready = (
        structural_ready
        and topology_available
        and production_eligible
        and not synthetic_used
        and not override_used
    )
    if required_endpoint_ready:
        endpoint_status = {"status": "available", "reason_code": None}
    elif not topology_available:
        endpoint_status = {"status": "unavailable", "reason_code": topology_reason}
    elif not structural_ready:
        endpoint_status = {
            "status": "unavailable",
            "reason_code": "upstream_contracts_not_ready",
        }
    elif synthetic_used:
        endpoint_status = {
            "status": "unavailable",
            "reason_code": "synthetic_upstream_contracts",
        }
    elif override_used:
        endpoint_status = {
            "status": "unavailable",
            "reason_code": "contract_path_override_test_only",
        }
    else:
        endpoint_status = {
            "status": "unavailable",
            "reason_code": "upstream_contracts_not_production_eligible",
        }
    reasons: list[str] = []
    if not structural_ready:
        reasons.append("upstream_contracts_not_ready")
    if not topology_available:
        reasons.append(topology_reason)
    if synthetic_used:
        reasons.append("synthetic_contracts_cannot_authorize_production")
    if structural_ready and not production_eligible and not synthetic_used:
        reasons.append("upstream_contracts_not_production_eligible")
    if override_used:
        reasons.append("contract_path_override_cannot_authorize_production")
    return {
        "schema_version": 1,
        "contracts": records,
        "structural_contracts_ready": structural_ready,
        "contract_path_mode": "override_test_only" if override_used else "canonical_repository",
        "shared_invariants_sha256": shared_invariants_sha256,
        "force_protocol_sha256": force_protocol_sha256,
        "topology_gate_structurally_ready": topology_available,
        "topology_endpoint": endpoint_status,
        "required_endpoints_ready": required_endpoint_ready,
        "synthetic_contracts_used": synthetic_used,
        "production_contract_gate": "pass" if required_endpoint_ready else "fail",
        "production_block_reasons": reasons,
    }


def evaluate_upstream_contracts(
    requirements: Mapping[str, Any],
    *,
    contracts_dir: str | Path | None = None,
    allow_synthetic: bool = False,
    repository_root: str | Path = REPOSITORY_ROOT,
    shared_invariants: Mapping[str, Any],
    force_protocol: Mapping[str, Any],
) -> dict[str, Any]:
    root = Path(repository_root)
    override_used = contracts_dir is not None
    expected_shared_sha256 = content_sha256(shared_invariants)
    expected_force_sha256 = content_sha256(force_protocol)
    expected_force_coverage = [
        float(point["value_pn"]) for point in force_protocol["primary_force_points"]
    ]
    results: list[dict[str, Any]] = []
    by_key: dict[str, dict[str, Any]] = {}
    for requirement_raw in requirements["contracts"]:
        requirement = deepcopy(requirement_raw)
        requirement["model_version"] = requirements["model_version"]
        try:
            path = _contract_path(requirement, contracts_dir, root)
        except ValidationError as exc:
            result = {
                "key": requirement["key"],
                "status": "fail",
                "reason_code": "invalid_contract_path",
                "detail": str(exc),
            }
            results.append(result)
            by_key[result["key"]] = result
            continue
        if not path.is_file():
            result = {
                "key": requirement["key"],
                "status": "fail",
                "reason_code": "missing_upstream_contract",
                "path": requirement["repository_relative_path"] if contracts_dir is None else requirement["fixture_filename"],
            }
        elif any(
            by_key.get(key, {}).get("status") != "pass"
            for key in requirement["input_contracts"]
        ):
            result = {
                "key": requirement["key"],
                "status": "fail",
                "reason_code": "input_contract_lineage_unavailable",
            }
        else:
            expected_lineage = {
                key: by_key[key]["contract_sha256"]
                for key in requirement["input_contracts"]
            }
            try:
                result = validate_contract(
                    load_json(path),
                    requirement,
                    path,
                    allow_synthetic=allow_synthetic,
                    expected_shared_invariants_sha256=expected_shared_sha256,
                    expected_force_protocol_sha256=expected_force_sha256,
                    expected_force_coverage_pn=expected_force_coverage,
                    expected_input_contract_sha256=expected_lineage,
                )
            except ValidationError as exc:
                result = {
                    "key": requirement["key"],
                    "status": "fail",
                    "reason_code": "invalid_upstream_contract",
                    "detail": str(exc),
                }
        results.append(result)
        by_key[result["key"]] = result

    return _assemble_gate_report(
        requirements,
        results,
        override_used=override_used,
        shared_invariants_sha256=expected_shared_sha256,
        force_protocol_sha256=expected_force_sha256,
    )


def derive_seed(master_seed: int, run_key: str, stream: str) -> int:
    payload = f"sha256_31bit_v1\0{master_seed}\0{run_key}\0{stream}".encode("utf-8")
    value = int.from_bytes(hashlib.sha256(payload).digest()[:8], "big") % (2**31 - 1)
    return value or 1


def _seed_map(master_seed: int, run_key: str, streams: Iterable[str]) -> dict[str, int]:
    return {stream: derive_seed(master_seed, run_key, stream) for stream in streams}


def _assert_unique_run_seeds(jobs: Iterable[Mapping[str, Any]]) -> None:
    seen: dict[int, str] = {}
    for job in jobs:
        for stream, seed in job["seeds"].items():
            identity = f"{job['run_key']}:{stream}"
            if seed in seen:
                raise ValidationError(
                    f"seed collision between {seen[seed]} and {identity}: {seed}"
                )
            seen[seed] = identity


def resolve_release_factors(
    parent_factors: Mapping[str, Any], branch: Mapping[str, Any]
) -> dict[str, Any]:
    """Apply a release action without ever re-enabling a parent-disabled factor."""

    resolved = deepcopy(parent_factors)
    motor_action = branch["motor_action"]
    if motor_action == "force_frozen_zero_speed":
        resolved["motor"]["state"] = "frozen_zero_speed"
        resolved["motor"]["speed"] = 0
    elif motor_action == "remove":
        resolved["motor"]["state"] = "removed"
        resolved["motor"]["speed"] = 0
    elif motor_action != "retain":
        raise ValidationError(f"unsupported release motor action {motor_action!r}")

    clamp_action = branch["passive_clamp_action"]
    if clamp_action == "remove":
        resolved["motor"]["passive_clamp"] = False
    elif clamp_action != "retain":
        raise ValidationError(f"unsupported passive clamp action {clamp_action!r}")

    passage_action = branch["passage_action"]
    if passage_action == "force_off":
        resolved["passage"] = {
            "state": "off",
            "implementation": "disabled",
            "barrier_high_sensitivity": False,
        }
    elif passage_action != "retain":
        raise ValidationError(f"unsupported release passage action {passage_action!r}")

    ctd_action = branch["ctd_action"]
    if ctd_action == "disable_new_binding":
        if resolved["ctd_bridge"]["state"] == "on":
            resolved["ctd_bridge"]["state"] = "binding_off_existing_decay"
    elif ctd_action == "remove_all":
        resolved["ctd_bridge"]["state"] = "off"
        resolved["ctd_bridge"]["ctd_k_off"] = None
    elif ctd_action != "retain":
        raise ValidationError(f"unsupported release CTD action {ctd_action!r}")
    return resolved


def expand_plan(bundle: Mapping[str, Any], gate_report: Mapping[str, Any]) -> dict[str, Any]:
    base = bundle["base"]
    force = bundle["force_protocol"]
    release = bundle["release_protocol"]
    conditions = {condition["condition_id"]: condition for condition in bundle["conditions"]}
    master_seed = base["seed_policy"]["master_seed"]
    shared_invariants_sha256 = content_sha256(base["shared"])
    force_streams = tuple(stream for stream in base["seed_policy"]["streams"] if stream != "release")
    release_streams = ("motor", "passage", "ctd", "analysis", "release")
    jobs: list[dict[str, Any]] = []

    topology_endpoint = deepcopy(gate_report["topology_endpoint"])
    for condition_id in CONDITION_ORDER:
        condition = conditions[condition_id]
        for point in force["primary_force_points"]:
            for replica_id in range(base["replicas"]):
                run_key = f"force::{condition_id}::{point['force_id']}::rep{replica_id:02d}"
                jobs.append(
                    {
                        "job_kind": "constant_force",
                        "run_key": run_key,
                        "condition_id": condition_id,
                        "factors": deepcopy(condition["factors"]),
                        "force_id": point["force_id"],
                        "force_pn": point["value_pn"],
                        "replica_id": replica_id,
                        "shared_invariants_sha256": shared_invariants_sha256,
                        "condition_sha256": content_sha256(condition),
                        "seeds": _seed_map(master_seed, run_key, force_streams),
                        "topology_endpoint": deepcopy(topology_endpoint),
                        "execution_status": "planned_dry_run_only",
                    }
                )

    source_force_id = release["source_force_id"]
    source_force_pn = next(
        point["value_pn"]
        for point in force["primary_force_points"]
        if point["force_id"] == source_force_id
    )
    for condition_id in CONDITION_ORDER:
        parent_factors = conditions[condition_id]["factors"]
        for replica_id in range(base["replicas"]):
            parent_state_key = f"parent::{condition_id}::{source_force_id}::rep{replica_id:02d}"
            for branch in release["branches"]:
                run_key = f"release::{condition_id}::{branch['branch_id']}::rep{replica_id:02d}"
                jobs.append(
                    {
                        "job_kind": "matched_release",
                        "run_key": run_key,
                        "condition_id": condition_id,
                        "branch": deepcopy(branch),
                        "parent_factors": deepcopy(parent_factors),
                        "post_fork_factors": resolve_release_factors(parent_factors, branch),
                        "source_force_id": source_force_id,
                        "source_force_pn": source_force_pn,
                        "replica_id": replica_id,
                        "shared_invariants_sha256": shared_invariants_sha256,
                        "condition_sha256": content_sha256(conditions[condition_id]),
                        "parent_state_key": parent_state_key,
                        "matched_parent_contract": {
                            "status": "required_at_execution",
                            "required_fields": list(
                                release["matched_parent_contract"]["required_fields"]
                            ),
                            "values": {
                                field: None
                                for field in release["matched_parent_contract"]["required_fields"]
                            },
                        },
                        "seeds": _seed_map(master_seed, run_key, release_streams),
                        "topology_endpoint": deepcopy(topology_endpoint),
                        "execution_status": "blocked_parent_state_unresolved",
                    }
                )
    _assert_unique_run_seeds(jobs)

    plan = {
        "schema_version": 1,
        "kind": "topolock06_dry_run_plan",
        "experiment_id": base["experiment_id"],
        "run_mode": base["run_mode"],
        "matrix_order": list(CONDITION_ORDER),
        "replicas": base["replicas"],
        "shared_invariants": deepcopy(base["shared"]),
        "force_protocol_sha256": content_sha256(force),
        "release_protocol_sha256": content_sha256(release),
        "upstream_requirements_sha256": content_sha256(
            bundle["upstream_requirements"]
        ),
        "force_protocol_id": force["protocol_id"],
        "release_protocol_id": release["protocol_id"],
        "jobs": jobs,
    }
    plan["plan_sha256"] = content_sha256(plan)
    return plan


def endpoint_availability(gate_report: Mapping[str, Any]) -> dict[str, Any]:
    stage05 = next(
        (item for item in gate_report["contracts"] if item["key"] == "stage05"),
        {},
    )
    stage08 = next(
        (item for item in gate_report["contracts"] if item["key"] == "stage08"),
        {},
    )
    def block_availability(
        contract: Mapping[str, Any], *, unmet: str, ineligible: str
    ) -> dict[str, Any]:
        if contract.get("status") != "pass":
            return {"status": "unavailable", "reason_code": unmet}
        if contract.get("synthetic") is True:
            return {
                "status": "unavailable",
                "reason_code": "synthetic_upstream_contracts",
            }
        if gate_report.get("contract_path_mode") != "canonical_repository":
            return {
                "status": "unavailable",
                "reason_code": "contract_path_override_test_only",
            }
        if contract.get("production_eligible") is not True:
            return {"status": "unavailable", "reason_code": ineligible}
        return {"status": "available", "reason_code": None}

    geometry = block_availability(
        stage05,
        unmet="stage05_feature_contract_unmet",
        ineligible="stage05_feature_contract_not_production_eligible",
    )
    passage = block_availability(
        stage08,
        unmet="stage08_event_contract_unmet",
        ineligible="stage08_event_contract_not_production_eligible",
    )
    return {
        "geometry": geometry,
        "passage": passage,
        "topology": deepcopy(gate_report["topology_endpoint"]),
    }


def validate_endpoint_record(
    raw: Mapping[str, Any],
    *,
    dry_run_dir: str | Path | None = None,
) -> dict[str, Any]:
    record = _mapping(raw, "endpoint record")
    _exact_keys(
        record,
        "endpoint record",
        {
            "schema_version",
            "job_kind",
            "run_key",
            "condition_id",
            "replica_id",
            "force_id",
            "branch_id",
            "parent_state_key",
            "upstream_model_version",
            "geometry",
            "passage",
            "topology",
            "provenance",
        },
    )
    _exact_version(record["schema_version"], 1, "endpoint schema_version")
    if record["condition_id"] not in CONDITION_ORDER:
        raise ValidationError("invalid endpoint identity")
    if isinstance(record["replica_id"], bool) or not isinstance(record["replica_id"], int):
        raise ValidationError("endpoint replica_id must be an integer")
    if not 0 <= record["replica_id"] < 4:
        raise ValidationError("endpoint replica_id is outside the preregistered replica range")
    force_ids = {point["force_id"] for point in EXPECTED_FORCE_POINTS}
    if record["force_id"] not in force_ids:
        raise ValidationError("endpoint force_id is outside the preregistered force grid")
    if record["upstream_model_version"] != "integrated_symmetric_v1":
        raise ValidationError("endpoint upstream model version mismatch")
    if record["job_kind"] == "constant_force":
        if record["branch_id"] is not None or record["parent_state_key"] is not None:
            raise ValidationError("constant-force endpoint cannot carry release identity")
        expected_run_key = (
            f"force::{record['condition_id']}::{record['force_id']}::"
            f"rep{record['replica_id']:02d}"
        )
    elif record["job_kind"] == "matched_release":
        if record["branch_id"] not in EXPECTED_RELEASE_BRANCHES:
            raise ValidationError("matched-release endpoint requires a known branch_id")
        expected_parent = (
            f"parent::{record['condition_id']}::{record['force_id']}::"
            f"rep{record['replica_id']:02d}"
        )
        if record["parent_state_key"] != expected_parent:
            raise ValidationError("matched-release parent_state_key mismatch")
        expected_run_key = (
            f"release::{record['condition_id']}::{record['branch_id']}::"
            f"rep{record['replica_id']:02d}"
        )
    else:
        raise ValidationError("endpoint job_kind must be constant_force or matched_release")
    if record["run_key"] != expected_run_key:
        raise ValidationError("endpoint run_key does not match its identity")
    geometry = _mapping(record["geometry"], "endpoint geometry")
    _exact_keys(
        geometry,
        "endpoint geometry",
        {
            "status",
            "reason_code",
            "R_g",
            "extension",
            "loop_size",
            "N_c",
            "ctd_contacts",
            "relaxation_time",
        },
    )
    geometry_values = (
        geometry["R_g"],
        geometry["extension"],
        geometry["loop_size"],
        geometry["N_c"],
        geometry["ctd_contacts"],
        geometry["relaxation_time"],
    )
    if geometry["status"] == "unavailable":
        if not isinstance(geometry["reason_code"], str) or not geometry["reason_code"]:
            raise ValidationError("unavailable geometry requires a reason code")
        if any(value is not None for value in geometry_values):
            raise ValidationError("unavailable geometry values must all be null")
    elif geometry["status"] == "available":
        if geometry["reason_code"] is not None:
            raise ValidationError("available geometry cannot carry a reason code")
        for name, value in zip(
            ("R_g", "extension", "loop_size", "N_c", "ctd_contacts", "relaxation_time"),
            geometry_values,
        ):
            if _finite_number(value, f"geometry {name}") < 0:
                raise ValidationError(f"geometry {name} must be nonnegative")
    else:
        raise ValidationError("geometry status must be available or unavailable")

    passage = _mapping(record["passage"], "endpoint passage")
    _exact_keys(
        passage,
        "endpoint passage",
        {"status", "reason_code", "passage_count", "event_stream_ref"},
    )
    if passage["status"] == "unavailable":
        if not isinstance(passage["reason_code"], str) or not passage["reason_code"]:
            raise ValidationError("unavailable passage requires a reason code")
        if passage["passage_count"] is not None or passage["event_stream_ref"] is not None:
            raise ValidationError("unavailable passage values must all be null")
    elif passage["status"] == "available":
        if passage["reason_code"] is not None:
            raise ValidationError("available passage cannot carry a reason code")
        if (
            isinstance(passage["passage_count"], bool)
            or not isinstance(passage["passage_count"], int)
            or passage["passage_count"] < 0
        ):
            raise ValidationError("available passage_count must be nonnegative")
        if not isinstance(passage["event_stream_ref"], str) or not passage["event_stream_ref"]:
            raise ValidationError("available passage requires an event_stream_ref")
        event_ref = PurePosixPath(passage["event_stream_ref"])
        if event_ref.is_absolute() or ".." in event_ref.parts:
            raise ValidationError("passage event_stream_ref must be portable and relative")
    else:
        raise ValidationError("passage status must be available or unavailable")

    topology = _mapping(record["topology"], "endpoint topology")
    _exact_keys(
        topology,
        "endpoint topology",
        {
            "status",
            "reason_code",
            "global_topology_trajectory",
            "durable_endpoint",
            "persistence",
            "closure_audit",
        },
    )
    if topology["status"] == "unavailable":
        topology_values = (
            topology["global_topology_trajectory"],
            topology["durable_endpoint"],
            topology["persistence"],
            topology["closure_audit"],
        )
        if not isinstance(topology["reason_code"], str) or not topology["reason_code"]:
            raise ValidationError("unavailable topology requires a reason code")
        if any(value is not None for value in topology_values):
            raise ValidationError("unavailable topology values must all be null")
    elif topology["status"] != "available":
        raise ValidationError("topology status must be available or unavailable")
    else:
        if topology["reason_code"] is not None:
            raise ValidationError("available topology cannot carry a reason code")
        if (
            not isinstance(topology["global_topology_trajectory"], list)
            or not topology["global_topology_trajectory"]
        ):
            raise ValidationError("available global topology trajectory must be non-empty")
        if not isinstance(topology["durable_endpoint"], bool):
            raise ValidationError("available durable_endpoint must be boolean")
        if not isinstance(topology["persistence"], Mapping) or not topology["persistence"]:
            raise ValidationError("available topology persistence must be a non-empty mapping")
        closure = _mapping(topology["closure_audit"], "endpoint closure audit")
        _exact_keys(closure, "endpoint closure audit", {"methods", "disagreement"})
        if closure["methods"] != EXPECTED_TOPOLOGY_GATE["required_methods"]:
            raise ValidationError("available topology requires all three closure methods")
        if not isinstance(closure["disagreement"], bool):
            raise ValidationError("closure disagreement audit must be boolean")
        for index, state_raw in enumerate(topology["global_topology_trajectory"]):
            state = _mapping(state_raw, f"topology trajectory state {index}")
            _exact_keys(state, f"topology trajectory state {index}", {"frame", "state"})
            if (
                isinstance(state["frame"], bool)
                or not isinstance(state["frame"], int)
                or state["frame"] < 0
                or not isinstance(state["state"], str)
                or not state["state"]
            ):
                raise ValidationError("topology trajectory states require frame and state")
        persistence = _mapping(topology["persistence"], "endpoint topology persistence")
        _exact_keys(
            persistence,
            "endpoint topology persistence",
            {"definition", "observed_frames", "persists_through_window"},
        )
        if persistence["definition"] != "upstream_frozen":
            raise ValidationError("topology persistence definition moved")
        _positive_int(persistence["observed_frames"], "topology persistence observed_frames")
        if not isinstance(persistence["persists_through_window"], bool):
            raise ValidationError("topology persistence flag must be boolean")

    provenance = _mapping(record["provenance"], "endpoint provenance")
    _exact_keys(
        provenance,
        "endpoint provenance",
        {
            "config_sha256",
            "plan_sha256",
            "source_tree_sha256",
            "contract_sha256_by_stage",
            "seed_map",
            "matched_parent_contract",
            "git_commit",
            "dirty_state",
        },
    )
    for field in ("config_sha256", "plan_sha256", "source_tree_sha256"):
        if not _is_sha256(provenance[field]):
            raise ValidationError(f"endpoint {field} must be lowercase SHA-256")
    contract_hashes = _mapping(
        provenance["contract_sha256_by_stage"],
        "endpoint contract_sha256_by_stage",
    )
    _exact_keys(
        contract_hashes,
        "endpoint contract_sha256_by_stage",
        {"stage10", "stage05", "stage08"},
    )
    if any(value is not None and not _is_sha256(value) for value in contract_hashes.values()):
        raise ValidationError("endpoint stage contract hashes must be lowercase SHA-256 or null")
    if geometry["status"] == "available" and contract_hashes["stage05"] is None:
        raise ValidationError("available geometry requires a stage05 contract hash")
    if passage["status"] == "available" and contract_hashes["stage08"] is None:
        raise ValidationError("available passage requires a stage08 contract hash")
    if topology["status"] == "available" and any(
        contract_hashes[key] is None for key in ("stage10", "stage05", "stage08")
    ):
        raise ValidationError("available topology requires all upstream contract hashes")
    parent_contract_raw = provenance["matched_parent_contract"]
    if record["job_kind"] == "constant_force":
        if parent_contract_raw is not None:
            raise ValidationError("constant-force endpoint cannot carry a matched parent")
    else:
        parent_contract = _mapping(
            parent_contract_raw,
            "endpoint matched_parent_contract",
        )
        _exact_keys(
            parent_contract,
            "endpoint matched_parent_contract",
            {
                "pre_release_state_id",
                "checkpoint_sha256",
                "fork_time",
                "coordinate_sha256",
                "motor_state_sha256",
                "ctd_state_sha256",
                "passage_state_sha256",
                "topology_state_sha256",
                "rng_state_sha256",
                "topology_status",
            },
        )
        if parent_contract["pre_release_state_id"] != record["parent_state_key"]:
            raise ValidationError("matched parent state id disagrees with endpoint identity")
        for field in (
            "checkpoint_sha256",
            "coordinate_sha256",
            "motor_state_sha256",
            "ctd_state_sha256",
            "passage_state_sha256",
            "topology_state_sha256",
            "rng_state_sha256",
        ):
            if not _is_sha256(parent_contract[field]):
                raise ValidationError(f"matched parent {field} must be SHA-256")
        if _finite_number(parent_contract["fork_time"], "matched parent fork_time") < 0:
            raise ValidationError("matched parent fork_time must be nonnegative")
        if parent_contract["topology_status"] not in {"available", "unavailable"}:
            raise ValidationError("matched parent topology_status is invalid")
    seed_map = _mapping(provenance["seed_map"], "endpoint seed_map")
    seeds = list(seed_map.values())
    if any(
        isinstance(seed, bool) or not isinstance(seed, int) or seed < 1
        for seed in seeds
    ) or len(seeds) != len(set(seeds)):
        raise ValidationError("endpoint seeds must be unique positive integers")
    expected_streams = (
        [stream for stream in EXPECTED_SEED_STREAMS if stream != "release"]
        if record["job_kind"] == "constant_force"
        else ["motor", "passage", "ctd", "analysis", "release"]
    )
    expected_seeds = {
        stream: derive_seed(60260823, record["run_key"], stream)
        for stream in expected_streams
    }
    if seed_map != expected_seeds:
        raise ValidationError("endpoint seed_map does not match its canonical run_key")
    if not isinstance(provenance["git_commit"], str) or not provenance["git_commit"]:
        raise ValidationError("endpoint git_commit must be a non-empty string")
    if not isinstance(provenance["dirty_state"], bool):
        raise ValidationError("endpoint dirty_state must be boolean")

    if dry_run_dir is not None:
        context_root = Path(dry_run_dir)
        context_errors = verify_artifact_manifest(context_root)
        if context_errors:
            raise ValidationError(
                "endpoint dry-run context is invalid: " + "; ".join(context_errors)
            )
        plan = load_json(context_root / "plan.json")
        gate_report = load_json(context_root / "gate_report.json")
        summary = load_json(context_root / "dry_run_summary.json")
        source = load_json(context_root / "source_snapshot.json")
        matching_jobs = [
            job for job in plan["jobs"] if job.get("run_key") == record["run_key"]
        ]
        if len(matching_jobs) != 1:
            raise ValidationError("endpoint run_key is absent or duplicated in plan")
        job = matching_jobs[0]
        for field in ("job_kind", "condition_id", "replica_id"):
            if record[field] != job[field]:
                raise ValidationError(f"endpoint {field} disagrees with plan")
        planned_force_id = job.get("force_id", job.get("source_force_id"))
        if record["force_id"] != planned_force_id:
            raise ValidationError("endpoint force_id disagrees with plan")
        if record["job_kind"] == "matched_release":
            if (
                record["branch_id"] != job["branch"]["branch_id"]
                or record["parent_state_key"] != job["parent_state_key"]
            ):
                raise ValidationError("endpoint release identity disagrees with plan")
        expected_availability = summary["endpoint_availability"]
        for block_name in ("geometry", "passage", "topology"):
            expected_block = _mapping(
                expected_availability[block_name],
                f"context {block_name} availability",
            )
            actual_block = record[block_name]
            if (
                actual_block["status"] != expected_block["status"]
                or actual_block["reason_code"] != expected_block["reason_code"]
            ):
                raise ValidationError(
                    f"endpoint {block_name} availability disagrees with context"
                )
        if job["topology_endpoint"] != expected_availability["topology"]:
            raise ValidationError("plan and summary topology availability disagree")
        if provenance["seed_map"] != job["seeds"]:
            raise ValidationError("endpoint seeds disagree with plan")
        if provenance["plan_sha256"] != plan["plan_sha256"]:
            raise ValidationError("endpoint plan hash disagrees with context")
        if provenance["source_tree_sha256"] != source["tree_sha256"]:
            raise ValidationError("endpoint source hash disagrees with context")
        if provenance["config_sha256"] != sha256_file(
            context_root / "resolved_config.json"
        ):
            raise ValidationError("endpoint config hash disagrees with context")
        expected_contract_hashes = {
            item["key"]: (
                item["contract_sha256"] if item.get("status") == "pass" else None
            )
            for item in gate_report["contracts"]
        }
        if provenance["contract_sha256_by_stage"] != expected_contract_hashes:
            raise ValidationError("endpoint contract hashes disagree with gate context")
        if provenance["git_commit"] != summary["git"].get("commit"):
            raise ValidationError("endpoint git commit disagrees with context")
        if provenance["dirty_state"] is not summary["git"].get("dirty"):
            raise ValidationError("endpoint dirty state disagrees with context")
    return record


def validate_endpoint_collection(records: Iterable[Mapping[str, Any]]) -> None:
    """Reject duplicate runs and unmatched pre-release provenance across branches."""

    seen_runs: set[str] = set()
    parents: dict[str, dict[str, Any]] = {}
    for record_raw in records:
        record = _mapping(record_raw, "endpoint collection record")
        run_key = record.get("run_key")
        if not isinstance(run_key, str) or not run_key or run_key in seen_runs:
            raise ValidationError("endpoint collection run_key must be unique")
        seen_runs.add(run_key)
        if record.get("job_kind") != "matched_release":
            continue
        parent_state_key = record["parent_state_key"]
        parent_contract = _mapping(
            _mapping(record["provenance"], "endpoint collection provenance")[
                "matched_parent_contract"
            ],
            "endpoint collection matched parent",
        )
        previous = parents.setdefault(parent_state_key, parent_contract)
        if previous != parent_contract:
            raise ValidationError(
                f"matched release branches disagree for parent {parent_state_key}"
            )


def git_provenance(repository_root: str | Path = REPOSITORY_ROOT) -> dict[str, Any]:
    root = Path(repository_root)
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=root,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain=v1", "--untracked-files=all"],
            cwd=root,
            check=True,
            capture_output=True,
            text=True,
        ).stdout
    except (FileNotFoundError, subprocess.CalledProcessError):
        return {"available": False}
    return {
        "available": True,
        "commit": commit,
        "dirty": bool(status),
        "status_sha256": sha256_bytes(status.encode("utf-8")),
        "repository_basename": root.name,
    }


def stage_source_snapshot(stage_root: str | Path = STAGE_ROOT) -> dict[str, Any]:
    """Hash every reviewable stage source/config file, independent of git tracking."""

    root = Path(stage_root)
    included_suffixes = {".json", ".jsonl", ".md", ".py", ".yaml", ".yml"}
    files: dict[str, dict[str, Any]] = {}
    for path in sorted(item for item in root.rglob("*") if item.is_file()):
        relative = path.relative_to(root)
        if (
            relative.parts[0] == "outfile"
            or "__pycache__" in relative.parts
            or path.name == ".gitkeep"
            or path.suffix not in included_suffixes
        ):
            continue
        files[relative.as_posix()] = {
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
    return {
        "schema_version": 1,
        "kind": "topolock06_source_snapshot",
        "files": files,
        "tree_sha256": content_sha256(files),
    }


def atomic_write_text(path: str | Path, text: str) -> Path:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.tmp-{os.getpid()}")
    try:
        with temporary.open("x", encoding="utf-8") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, destination)
        descriptor = os.open(destination.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(descriptor)
        finally:
            os.close(descriptor)
    finally:
        if temporary.exists():
            temporary.unlink()
    return destination


def write_json(path: str | Path, value: Any) -> Path:
    return atomic_write_text(path, json.dumps(value, indent=2, sort_keys=True) + "\n")


def _create_empty_directory(path: str | Path) -> Path:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.mkdir(exist_ok=False)
    descriptor = os.open(destination.parent, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)
    return destination


def build_artifact_manifest(root: str | Path) -> dict[str, Any]:
    base = Path(root)
    files: dict[str, dict[str, Any]] = {}
    for path in sorted(item for item in base.rglob("*") if item.is_file()):
        if path.name == "manifest.json":
            continue
        relative = path.relative_to(base).as_posix()
        files[relative] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    return {"schema_version": 1, "kind": "topolock06_dry_run_manifest", "files": files}


def verify_artifact_manifest(root: str | Path) -> list[str]:
    base = Path(root)
    errors: list[str] = []
    try:
        manifest = load_json(base / "manifest.json")
        _exact_keys(
            manifest,
            "dry-run manifest",
            {
                "schema_version",
                "kind",
                "files",
                "created_at_utc",
                "plan_sha256",
                "synthetic_contracts_used",
                "git",
                "source_tree_sha256",
                "resolved_config_sha256",
            },
        )
        _exact_version(manifest["schema_version"], 1, "manifest schema_version")
        if manifest["kind"] != "topolock06_dry_run_manifest":
            raise ValidationError("manifest kind mismatch")
        expected = _mapping(manifest["files"], "manifest files")
        for relative, item_raw in expected.items():
            item = _mapping(item_raw, f"manifest file {relative}")
            _exact_keys(item, f"manifest file {relative}", {"bytes", "sha256"})
            if (
                isinstance(item["bytes"], bool)
                or not isinstance(item["bytes"], int)
                or item["bytes"] < 0
                or not _is_sha256(item["sha256"])
            ):
                raise ValidationError(f"manifest file metadata invalid for {relative}")
        actual = build_artifact_manifest(base)["files"]
        if expected != actual:
            errors.append("manifest file metadata differs from disk")

        plan = load_json(base / "plan.json")
        summary = load_json(base / "dry_run_summary.json")
        gate_report = load_json(base / "gate_report.json")
        resolved = load_json(base / "resolved_config.json")
        source = load_json(base / "source_snapshot.json")

        _exact_keys(
            plan,
            "dry-run plan",
            {
                "schema_version",
                "kind",
                "experiment_id",
                "run_mode",
                "matrix_order",
                "replicas",
                "shared_invariants",
                "force_protocol_sha256",
                "release_protocol_sha256",
                "upstream_requirements_sha256",
                "force_protocol_id",
                "release_protocol_id",
                "jobs",
                "plan_sha256",
            },
        )
        _exact_version(plan["schema_version"], 1, "plan schema_version")
        if plan["kind"] != "topolock06_dry_run_plan" or plan["run_mode"] != "dry_run_only":
            raise ValidationError("plan identity mismatch")
        if not isinstance(plan["jobs"], list) or not plan["jobs"]:
            raise ValidationError("plan jobs must be a non-empty list")
        recorded_plan_hash = plan.pop("plan_sha256")
        if content_sha256(plan) != recorded_plan_hash:
            errors.append("plan content hash is invalid")
        if manifest.get("plan_sha256") != recorded_plan_hash:
            errors.append("manifest and plan hashes disagree")
        if summary.get("plan_sha256") != recorded_plan_hash:
            errors.append("summary and plan hashes disagree")
        plan["plan_sha256"] = recorded_plan_hash

        _exact_keys(
            summary,
            "dry-run summary",
            {
                "schema_version",
                "kind",
                "created_at_utc",
                "run_mode",
                "runs_md",
                "imports_simulation_engine",
                "planned_jobs",
                "constant_force_jobs",
                "matched_release_jobs",
                "plan_sha256",
                "endpoint_availability",
                "production_authorized",
                "production_block_reasons",
                "git",
                "source_tree_sha256",
                "resolved_config_sha256",
            },
        )
        _exact_version(summary["schema_version"], 1, "summary schema_version")
        if (
            summary["kind"] != "topolock06_dry_run_summary"
            or summary["run_mode"] != "dry_run_only"
            or summary["runs_md"] is not False
            or summary["imports_simulation_engine"] is not False
            or summary["production_authorized"] is not False
        ):
            raise ValidationError("summary safety identity mismatch")
        force_count = sum(job.get("job_kind") == "constant_force" for job in plan["jobs"])
        release_count = sum(job.get("job_kind") == "matched_release" for job in plan["jobs"])
        if (
            summary["planned_jobs"] != len(plan["jobs"])
            or summary["constant_force_jobs"] != force_count
            or summary["matched_release_jobs"] != release_count
        ):
            errors.append("summary job counts disagree with plan")

        _exact_keys(
            gate_report,
            "gate report",
            {
                "schema_version",
                "contracts",
                "structural_contracts_ready",
                "contract_path_mode",
                "shared_invariants_sha256",
                "force_protocol_sha256",
                "topology_gate_structurally_ready",
                "topology_endpoint",
                "required_endpoints_ready",
                "synthetic_contracts_used",
                "production_contract_gate",
                "production_block_reasons",
            },
        )
        _exact_version(gate_report["schema_version"], 1, "gate report schema_version")
        if gate_report["production_contract_gate"] not in {"pass", "fail"}:
            raise ValidationError("gate report production status is invalid")
        if (
            gate_report["production_contract_gate"] == "pass"
            and gate_report["required_endpoints_ready"] is not True
        ):
            errors.append("production gate pass lacks required endpoints")
        if summary["endpoint_availability"] != endpoint_availability(gate_report):
            errors.append("summary endpoint availability disagrees with gate report")
        expected_blocks = list(
            dict.fromkeys(
                ["session_scope_dry_run_only", "pre_release_states_unresolved"]
                + gate_report["production_block_reasons"]
            )
        )
        if summary["production_block_reasons"] != expected_blocks:
            errors.append("summary production blockers disagree with gate report")

        _exact_keys(
            resolved,
            "resolved config",
            {
                "base",
                "conditions",
                "force_protocol",
                "release_protocol",
                "upstream_requirements",
            },
        )
        validated_bundle = {
            "base": validate_base(resolved["base"]),
            "conditions": [validate_condition(item) for item in resolved["conditions"]],
            "force_protocol": validate_force_protocol(resolved["force_protocol"]),
            "release_protocol": validate_release_protocol(resolved["release_protocol"]),
            "upstream_requirements": validate_requirements(resolved["upstream_requirements"]),
        }
        if [item["condition_id"] for item in validated_bundle["conditions"]] != list(
            CONDITION_ORDER
        ):
            raise ValidationError(
                "resolved conditions must use the preregistered matrix order"
            )
        recomputed_gate_report = _assemble_gate_report(
            validated_bundle["upstream_requirements"],
            gate_report["contracts"],
            override_used=gate_report["contract_path_mode"] == "override_test_only",
            shared_invariants_sha256=content_sha256(
                validated_bundle["base"]["shared"]
            ),
            force_protocol_sha256=content_sha256(
                validated_bundle["force_protocol"]
            ),
        )
        if gate_report != recomputed_gate_report:
            errors.append("gate report aggregates do not derive from contract results")
        recomputed_availability = endpoint_availability(recomputed_gate_report)
        if (
            recomputed_gate_report["contract_path_mode"] == "canonical_repository"
            and any(
                block["status"] == "available"
                for block in recomputed_availability.values()
            )
        ):
            live_canonical_report = evaluate_upstream_contracts(
                validated_bundle["upstream_requirements"],
                shared_invariants=validated_bundle["base"]["shared"],
                force_protocol=validated_bundle["force_protocol"],
            )
            if gate_report != live_canonical_report:
                errors.append("available endpoints disagree with live canonical contracts")
        expected_plan = expand_plan(validated_bundle, gate_report)
        if plan != expected_plan:
            errors.append("plan does not equal deterministic resolved-config expansion")
        matrix_text = (base / "matrix.jsonl").read_text(encoding="utf-8")
        expected_matrix = "\n".join(canonical_json(job) for job in plan["jobs"]) + "\n"
        if matrix_text != expected_matrix:
            errors.append("matrix JSONL does not exactly equal plan jobs")

        if manifest.get("git") != summary.get("git"):
            errors.append("manifest and summary git provenance disagree")
        _exact_keys(
            source,
            "source snapshot",
            {"schema_version", "kind", "files", "tree_sha256"},
        )
        _exact_version(source["schema_version"], 1, "source snapshot schema_version")
        if source["kind"] != "topolock06_source_snapshot":
            raise ValidationError("source snapshot kind mismatch")
        if content_sha256(source.get("files")) != source.get("tree_sha256"):
            errors.append("source snapshot tree hash is invalid")
        if manifest.get("source_tree_sha256") != source.get("tree_sha256"):
            errors.append("manifest and source snapshot hashes disagree")
        if summary.get("source_tree_sha256") != source.get("tree_sha256"):
            errors.append("summary and source snapshot hashes disagree")
        resolved_config_sha256 = sha256_file(base / "resolved_config.json")
        if (
            summary["resolved_config_sha256"] != resolved_config_sha256
            or manifest["resolved_config_sha256"] != resolved_config_sha256
        ):
            errors.append("resolved config hash cross-reference is invalid")
        if manifest["synthetic_contracts_used"] is not gate_report["synthetic_contracts_used"]:
            errors.append("manifest synthetic flag disagrees with gate report")
        if source != stage_source_snapshot():
            errors.append("recorded source snapshot differs from current stage source")
    except (KeyError, OSError, ValidationError) as exc:
        errors.append(f"cannot validate dry-run cross-references: {exc}")
    return errors


def write_dry_run(
    output_dir: str | Path,
    *,
    contracts_dir: str | Path | None = None,
    allow_synthetic: bool = False,
) -> dict[str, Any]:
    bundle = load_bundle(STAGE_ROOT)
    provenance = git_provenance()
    source_snapshot = stage_source_snapshot()
    gate_report = evaluate_upstream_contracts(
        bundle["upstream_requirements"],
        contracts_dir=contracts_dir,
        allow_synthetic=allow_synthetic,
        shared_invariants=bundle["base"]["shared"],
        force_protocol=bundle["force_protocol"],
    )
    plan = expand_plan(bundle, gate_report)
    destination = _create_empty_directory(output_dir)
    write_json(destination / "plan.json", plan)
    write_json(destination / "gate_report.json", gate_report)
    write_json(destination / "resolved_config.json", bundle)
    resolved_config_sha256 = sha256_file(destination / "resolved_config.json")
    write_json(destination / "source_snapshot.json", source_snapshot)
    lines = [canonical_json(job) for job in plan["jobs"]]
    atomic_write_text(destination / "matrix.jsonl", "\n".join(lines) + "\n")
    summary = {
        "schema_version": 1,
        "kind": "topolock06_dry_run_summary",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "run_mode": "dry_run_only",
        "runs_md": False,
        "imports_simulation_engine": False,
        "planned_jobs": len(plan["jobs"]),
        "constant_force_jobs": sum(job["job_kind"] == "constant_force" for job in plan["jobs"]),
        "matched_release_jobs": sum(job["job_kind"] == "matched_release" for job in plan["jobs"]),
        "plan_sha256": plan["plan_sha256"],
        "endpoint_availability": endpoint_availability(gate_report),
        "production_authorized": False,
        "production_block_reasons": list(
            dict.fromkeys(
                ["session_scope_dry_run_only", "pre_release_states_unresolved"]
                + gate_report["production_block_reasons"]
            )
        ),
        "git": provenance,
        "source_tree_sha256": source_snapshot["tree_sha256"],
        "resolved_config_sha256": resolved_config_sha256,
    }
    write_json(destination / "dry_run_summary.json", summary)
    manifest = build_artifact_manifest(destination)
    manifest.update(
        {
            "created_at_utc": datetime.now(timezone.utc).isoformat(),
            "plan_sha256": plan["plan_sha256"],
            "synthetic_contracts_used": gate_report["synthetic_contracts_used"],
            "git": provenance,
            "source_tree_sha256": source_snapshot["tree_sha256"],
            "resolved_config_sha256": resolved_config_sha256,
        }
    )
    write_json(destination / "manifest.json", manifest)
    return summary
