"""Versioned semantic validators for stage-08 interchange records."""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any, Mapping

from .errors import ContractError


FEATURE_SCHEMA = "urn:topolock:integration:feature:v1"
MODEL_SCHEMA = "urn:topolock:integration:hazard-model:v1"
PASSAGE_EVENT_SCHEMA = "urn:topolock:integration:passage-event:v1"
PROVENANCE_SCHEMA = "urn:topolock:integration:provenance:v1"
TOPOLOGY_SCHEMA = "urn:topolock:integration:topology-state:v1"
CLOSURE_GATE_SCHEMA = "urn:topolock:integration:closure-gate:v1"
CLOSURE_EVIDENCE_SCHEMA = "urn:topolock:integration:closure-evidence:v1"
ADMISSION_SCHEMA = "urn:topolock:integration:stage10-admission:v1"
EVENT_TIMING_SCHEMA = "urn:topolock:integration:event-timing:v1"
TIME_MAPPING_SCHEMA = "urn:topolock:integration:time-mapping:v1"

DATA_CLASSES = {"synthetic", "real", "reference"}
PARTITIONS = {"synthetic_fixture", "calibration", "held_out", "reference"}
MOTOR_STATES = {
    "active_one_sided", "active_two_sided", "active_mixed", "frozen",
    "bridge_only", "atp_off", "motor_off", "unbound",
}
CTD_MODES = {"off", "implicit_spring", "explicit_particles"}
FORCE_PROTOCOLS = {
    "none", "constant_force", "fixed_separation", "harmonic_endpoint_tethers",
    "curtain_field",
}
TIME_ENGINES = {"synthetic", "lammps", "openmm"}

STANDARD_ERROR_FIELDS = {
    "rho", "n_contacts", "alpha_rad", "theta_g_rad", "loop_length_beads",
    "left_intake", "right_intake", "ctd_bridge_count",
    "ctd_capture_fraction", "ctd_residence_blocks",
}


def _mapping(value: Any, name: str) -> Mapping[str, Any]:
    if not isinstance(value, Mapping):
        raise ContractError(f"{name} must be an object")
    return value


def _keys(value: Mapping[str, Any], required: set[str], optional: set[str], name: str) -> None:
    missing = required - set(value)
    extra = set(value) - required - optional
    if missing or extra:
        raise ContractError(f"{name} fields mismatch; missing={sorted(missing)}, extra={sorted(extra)}")


def _text(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ContractError(f"{name} must be non-empty text")
    return value


def _integer(value: Any, name: str, minimum: int = 0) -> int:
    if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
        raise ContractError(f"{name} must be an integer >= {minimum}")
    return value


def _number(value: Any, name: str, minimum: float | None = None) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
        raise ContractError(f"{name} must be finite")
    result = float(value)
    if minimum is not None and result < minimum:
        raise ContractError(f"{name} must be >= {minimum}")
    return result


def _enum(value: Any, allowed: set[str], name: str) -> str:
    if not isinstance(value, str) or value not in allowed:
        raise ContractError(f"{name} must be one of {', '.join(sorted(allowed))}")
    return value


def _digest(value: Any, name: str) -> str:
    if not isinstance(value, str) or len(value) != 64 or any(char not in "0123456789abcdef" for char in value):
        raise ContractError(f"{name} must be a lowercase SHA-256 digest")
    return value


def validate_time_basis(raw: Any) -> dict[str, Any]:
    value = dict(_mapping(raw, "time_basis"))
    _keys(
        value,
        {"basis_id", "engine", "coordinate", "block_definition", "physical_seconds_per_block", "mapping_provenance_ref"},
        set(),
        "time_basis",
    )
    _text(value["basis_id"], "time_basis.basis_id")
    _enum(value["engine"], TIME_ENGINES, "time_basis.engine")
    if value["coordinate"] != "simulation_block":
        raise ContractError("time_basis.coordinate must be simulation_block")
    _text(value["block_definition"], "time_basis.block_definition")
    physical = value["physical_seconds_per_block"]
    mapping_ref = value["mapping_provenance_ref"]
    if physical is None:
        if mapping_ref is not None:
            raise ContractError("dimensionless time basis cannot name a physical mapping")
    else:
        if _number(physical, "physical_seconds_per_block", 0.0) <= 0:
            raise ContractError("physical_seconds_per_block must be > 0")
        _text(mapping_ref, "mapping_provenance_ref")
    return value


def validate_force_protocol(raw: Any) -> dict[str, Any]:
    value = dict(_mapping(raw, "force_protocol"))
    _keys(
        value, {"kind"},
        {
            "endpoint_force_pn", "endpoint_separation_nm", "trap_separation_nm",
            "tether_stiffness_kj_per_mol_nm2", "body_force_pn",
        },
        "force_protocol",
    )
    kind = _enum(value["kind"], FORCE_PROTOCOLS, "force_protocol.kind")
    expected = {
        "none": set(), "constant_force": {"endpoint_force_pn"},
        "fixed_separation": {"endpoint_separation_nm"},
        "harmonic_endpoint_tethers": {
            "trap_separation_nm", "tether_stiffness_kj_per_mol_nm2",
        },
        "curtain_field": {"body_force_pn"},
    }[kind]
    if set(value) - {"kind"} != expected:
        raise ContractError(f"force_protocol {kind!r} requires exactly {sorted(expected)}")
    if kind == "constant_force":
        if _number(value["endpoint_force_pn"], "endpoint_force_pn", 0.0) <= 0:
            raise ContractError("constant_force requires endpoint_force_pn > 0")
    elif kind == "fixed_separation":
        if _number(value["endpoint_separation_nm"], "endpoint_separation_nm", 0.0) <= 0:
            raise ContractError("fixed_separation requires endpoint_separation_nm > 0")
    elif kind == "harmonic_endpoint_tethers":
        if _number(value["trap_separation_nm"], "trap_separation_nm", 0.0) <= 0:
            raise ContractError("harmonic endpoint tethers require trap_separation_nm > 0")
        if _number(
            value["tether_stiffness_kj_per_mol_nm2"],
            "tether_stiffness_kj_per_mol_nm2", 0.0,
        ) <= 0:
            raise ContractError("harmonic endpoint tethers require positive stiffness")
    elif kind == "curtain_field":
        vector = value["body_force_pn"]
        if not isinstance(vector, list) or len(vector) != 3:
            raise ContractError("body_force_pn must contain three components")
        numbers = [_number(item, f"body_force_pn[{index}]") for index, item in enumerate(vector)]
        if not any(numbers):
            raise ContractError("curtain_field requires a non-zero body force")
    return value


def _validate_observable_definition(raw: Any) -> dict[str, Any]:
    value = dict(_mapping(raw, "observable_definition"))
    _keys(
        value,
        {"extractor_id", "extractor_version", "window", "contact_cutoff_nm", "contact_definition", "density_definition", "alpha_definition", "theta_g_definition"},
        set(),
        "observable_definition",
    )
    _text(value["extractor_id"], "extractor_id")
    _integer(value["extractor_version"], "extractor_version", 1)
    window = dict(_mapping(value["window"], "observable_definition.window"))
    _keys(window, {"kind", "half_width_beads"}, set(), "observable_definition.window")
    if window["kind"] != "contour_centered":
        raise ContractError("only contour_centered feature windows are supported in v1")
    _integer(window["half_width_beads"], "window.half_width_beads", 1)
    if _number(value["contact_cutoff_nm"], "contact_cutoff_nm", 0.0) <= 0:
        raise ContractError("contact_cutoff_nm must be > 0")
    for field in ("contact_definition", "density_definition", "alpha_definition", "theta_g_definition"):
        _text(value[field], field)
    return value


def _validate_units(raw: Any) -> dict[str, Any]:
    value = dict(_mapping(raw, "units"))
    expected = {
        "time": "simulation_block", "rho": "dimensionless_local_volume_fraction",
        "n_contacts": "count", "angle": "radian", "contour": "zero_based_bead_index",
        "force": "piconewton", "length": "nanometer", "ctd_residence": "simulation_block",
    }
    if value != expected:
        raise ContractError("units must match the feature-v1 canonical unit map")
    return value


def validate_ctd_state(raw: Any) -> dict[str, Any]:
    value = dict(_mapping(raw, "ctd_state"))
    common = {"mode", "line_id", "bridge_count", "capture_fraction", "residence_blocks"}
    _keys(value, common, {"n_prot", "k_off_per_block"}, "ctd_state")
    mode = _enum(value["mode"], CTD_MODES, "ctd_state.mode")
    _text(value["line_id"], "ctd_state.line_id")
    bridge_count = _integer(value["bridge_count"], "ctd_state.bridge_count")
    capture = _number(value["capture_fraction"], "ctd_state.capture_fraction", 0.0)
    if capture > 1:
        raise ContractError("ctd_state.capture_fraction must lie in [0,1]")
    residence = _number(value["residence_blocks"], "ctd_state.residence_blocks", 0.0)
    if mode == "off":
        if set(value) != common or value["line_id"] != "off" or bridge_count or capture or residence:
            raise ContractError("CTD off requires zero exposure and line_id='off'")
    elif mode == "implicit_spring":
        if set(value) != common | {"k_off_per_block"} or value["line_id"] != "implicit-spring":
            raise ContractError("implicit CTD requires line_id and k_off_per_block")
        _number(value["k_off_per_block"], "ctd_state.k_off_per_block", 0.0)
    else:
        if set(value) != common | {"n_prot"} or value["line_id"] != "explicit-particles":
            raise ContractError("explicit CTD requires line_id and n_prot")
        _integer(value["n_prot"], "ctd_state.n_prot")
    return value


def validate_feature_record(raw: Any) -> dict[str, Any]:
    value = dict(_mapping(raw, "feature record"))
    required = {
        "$schema", "record_id", "run_id", "data_class", "partition_role", "chain_form", "segment_id",
        "frame_index", "md_block", "dt_blocks", "source_stage", "config_sha256",
        "provenance_ref", "time_basis", "observable_definition", "units", "local",
        "uncertainty", "loop_geometry", "motor_state", "ctd_state", "force_protocol",
    }
    _keys(value, required, set(), "feature record")
    if value["$schema"] != FEATURE_SCHEMA:
        raise ContractError(f"unsupported feature schema {value['$schema']!r}")
    for field in ("record_id", "run_id", "segment_id", "source_stage", "provenance_ref"):
        _text(value[field], field)
    data_class = _enum(value["data_class"], DATA_CLASSES, "data_class")
    _enum(value["chain_form"], {"ring", "open_chain"}, "chain_form")
    partition = _enum(value["partition_role"], PARTITIONS, "partition_role")
    allowed_partition = {
        "synthetic": {"synthetic_fixture"}, "reference": {"reference"},
        "real": {"calibration", "held_out"},
    }[data_class]
    if partition not in allowed_partition:
        raise ContractError("partition_role is incompatible with data_class")
    _integer(value["frame_index"], "frame_index")
    _integer(value["md_block"], "md_block")
    _integer(value["dt_blocks"], "dt_blocks", 1)
    _digest(value["config_sha256"], "config_sha256")
    validate_time_basis(value["time_basis"])
    _validate_observable_definition(value["observable_definition"])
    _validate_units(value["units"])

    local = dict(_mapping(value["local"], "local"))
    _keys(local, {"rho", "n_contacts", "alpha_rad", "theta_g_rad", "contour_indices"}, set(), "local")
    _number(local["rho"], "local.rho", 0.0)
    if float(local["rho"]) > 1:
        raise ContractError("local.rho must lie in [0,1]")
    _integer(local["n_contacts"], "local.n_contacts")
    for name in ("alpha_rad", "theta_g_rad"):
        if not 0 <= _number(local[name], f"local.{name}") <= math.pi:
            raise ContractError(f"local.{name} must lie in [0,pi]")
    indices = local["contour_indices"]
    if not isinstance(indices, list) or len(indices) != 2:
        raise ContractError("local.contour_indices must contain two indices")
    left_i, right_i = (_integer(item, "local contour index") for item in indices)
    if left_i >= right_i:
        raise ContractError("local.contour_indices must be strictly ordered")

    loop = dict(_mapping(value["loop_geometry"], "loop_geometry"))
    _keys(loop, {"chain_id", "left_anchor", "right_anchor", "loop_length_beads", "left_intake", "right_intake"}, set(), "loop_geometry")
    _text(loop["chain_id"], "loop_geometry.chain_id")
    left = _integer(loop["left_anchor"], "left_anchor")
    right = _integer(loop["right_anchor"], "right_anchor")
    if left >= right or _integer(loop["loop_length_beads"], "loop_length_beads", 1) != right - left:
        raise ContractError("loop anchors/length are inconsistent")
    _integer(loop["left_intake"], "left_intake")
    _integer(loop["right_intake"], "right_intake")

    motor = dict(_mapping(value["motor_state"], "motor_state"))
    _keys(motor, {"state", "bound", "update_id"}, set(), "motor_state")
    state = _enum(motor["state"], MOTOR_STATES, "motor_state.state")
    if not isinstance(motor["bound"], bool):
        raise ContractError("motor_state.bound must be boolean")
    _integer(motor["update_id"], "motor_state.update_id")
    expected_bound = state not in {"motor_off", "unbound"}
    if motor["bound"] != expected_bound:
        raise ContractError("motor_state.state/bound combination is invalid")

    validate_ctd_state(value["ctd_state"])
    validate_force_protocol(value["force_protocol"])
    uncertainty = dict(_mapping(value["uncertainty"], "uncertainty"))
    _keys(uncertainty, {"standard_error", "sampling_unit", "method", "independence_assumption"}, set(), "uncertainty")
    errors = dict(_mapping(uncertainty["standard_error"], "uncertainty.standard_error"))
    if set(errors) != STANDARD_ERROR_FIELDS:
        raise ContractError("uncertainty.standard_error fields do not match feature-v1")
    for name, error in errors.items():
        _number(error, f"standard_error.{name}", 0.0)
    _text(uncertainty["sampling_unit"], "uncertainty.sampling_unit")
    _text(uncertainty["method"], "uncertainty.method")
    if uncertainty["independence_assumption"] is not True:
        raise ContractError("feature-v1 delta propagation requires declared independent errors")
    return value


def validate_topology_state(raw: Any) -> dict[str, Any]:
    value = dict(_mapping(raw, "topology state"))
    _keys(value, {"$schema", "status", "chain_form", "gate"}, {"state_id", "global_invariant", "closure_audit"}, "topology state")
    if value["$schema"] != TOPOLOGY_SCHEMA:
        raise ContractError(f"unsupported topology schema {value['$schema']!r}")
    status = _enum(value["status"], {"available", "unavailable"}, "topology.status")
    chain_form = _enum(value["chain_form"], {"ring", "open_chain"}, "topology.chain_form")
    _text(value["gate"], "topology.gate")
    optional = set(value) - {"$schema", "status", "chain_form", "gate"}
    if status == "unavailable":
        if optional or value["gate"] == "passed":
            raise ContractError("unavailable topology cannot contain state fields or a passed gate")
    else:
        if optional != {"state_id", "global_invariant", "closure_audit"}:
            raise ContractError("available topology requires state_id, global_invariant, closure_audit")
        _text(value["state_id"], "topology.state_id")
        if value["gate"] != "passed":
            raise ContractError("available topology requires gate='passed'")
        _mapping(value["global_invariant"], "topology.global_invariant")
        audit = dict(_mapping(value["closure_audit"], "topology.closure_audit"))
        if chain_form == "open_chain":
            _keys(audit, {"methods", "results", "implementation", "gate_artifact_sha256", "gate_provenance_ref"}, set(), "topology.closure_audit")
            if value["gate"] != "passed" or set(audit["methods"]) != {
                "direct_bridging", "stochastic_infinity", "minimally_interfering"
            }:
                raise ContractError("available open-chain topology requires a passed three-closure audit")
            _digest(audit["gate_artifact_sha256"], "closure gate artifact digest")
            _text(audit["gate_provenance_ref"], "closure gate provenance_ref")
            _text(audit["implementation"], "closure implementation")
            results = dict(_mapping(audit["results"], "topology closure results"))
            if set(results) != set(audit["methods"]):
                raise ContractError("open-chain topology closure result set mismatch")
            canonical_invariants = set()
            for method, raw_result in results.items():
                result = dict(_mapping(raw_result, f"closure result {method}"))
                _keys(result, {"status", "invariant", "ambiguous", "implementation"}, set(), f"closure result {method}")
                if result["status"] != "available" or result["ambiguous"] is not False:
                    raise ContractError(f"closure result {method} is unavailable or ambiguous")
                invariant = _mapping(result["invariant"], f"closure invariant {method}")
                _text(result["implementation"], f"closure implementation {method}")
                canonical_invariants.add(json.dumps(invariant, sort_keys=True, separators=(",", ":")))
            if len(canonical_invariants) != 1:
                raise ContractError("open-chain closure results disagree")
            agreed = json.loads(next(iter(canonical_invariants)))
            if value["global_invariant"] != agreed:
                raise ContractError("open-chain global invariant is not the agreed closure invariant")
        else:
            _keys(audit, {"methods", "implementation"}, set(), "ring closure_audit")
            if audit["methods"] != ["closed_ring"]:
                raise ContractError("ring topology requires the closed_ring reference path")
            _text(audit["implementation"], "ring topology implementation")
    return value


def validate_passage_event(raw: Any) -> dict[str, Any]:
    value = dict(_mapping(raw, "passage event"))
    required = {
        "$schema", "event_id", "run_id", "config_sha256", "chain_id", "data_class", "segment_id",
        "frame_index", "md_block", "contour_indices", "hazard", "rng", "executed",
        "execution", "topology_before", "topology_after", "feature_record_id",
        "feature_snapshot", "feature_record_sha256", "feature_provenance_ref",
        "hazard_sha256", "model_id", "model_artifact_sha256", "model_provenance_ref",
        "calibration_provenance_ref", "stage10_trust_policy_sha256",
    }
    _keys(value, required, set(), "passage event")
    if value["$schema"] != PASSAGE_EVENT_SCHEMA:
        raise ContractError(f"unsupported passage-event schema {value['$schema']!r}")
    for field in ("event_id", "run_id", "chain_id", "segment_id", "feature_record_id", "feature_provenance_ref", "model_id", "model_provenance_ref", "calibration_provenance_ref"):
        _text(value[field], field)
    _digest(value["config_sha256"], "config_sha256")
    _digest(value["feature_record_sha256"], "feature_record_sha256")
    _digest(value["model_artifact_sha256"], "model_artifact_sha256")
    _enum(value["data_class"], {"synthetic", "real"}, "data_class")
    _integer(value["frame_index"], "frame_index")
    _integer(value["md_block"], "md_block")
    snapshot = validate_feature_record(value["feature_snapshot"])
    if snapshot["data_class"] == "real" and snapshot["chain_form"] == "open_chain":
        _digest(value["stage10_trust_policy_sha256"], "stage10_trust_policy_sha256")
    elif value["stage10_trust_policy_sha256"] is not None:
        raise ContractError("only real open-chain events may carry Stage-10 admission identity")
    snapshot_digest = hashlib.sha256(
        json.dumps(snapshot, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    ).hexdigest()
    if snapshot_digest != value["feature_record_sha256"]:
        raise ContractError("event feature snapshot digest mismatch")
    if snapshot["record_id"] != value["feature_record_id"] or snapshot["run_id"] != value["run_id"]:
        raise ContractError("event feature snapshot identity mismatch")
    if snapshot["config_sha256"] != value["config_sha256"] or snapshot["data_class"] != value["data_class"]:
        raise ContractError("event feature snapshot class/config mismatch")
    if snapshot["provenance_ref"] != value["feature_provenance_ref"] or snapshot["frame_index"] != value["frame_index"] or snapshot["md_block"] != value["md_block"]:
        raise ContractError("event feature snapshot provenance/time mismatch")
    if snapshot["loop_geometry"]["chain_id"] != value["chain_id"]:
        raise ContractError("event chain identity disagrees with feature snapshot")
    if value["contour_indices"] != snapshot["local"]["contour_indices"]:
        raise ContractError("event contour indices disagree with feature snapshot")

    hazard = dict(_mapping(value["hazard"], "hazard"))
    _keys(hazard, {"nu_pass_per_block", "ci95_per_block", "attempt_probability", "attempt_probability_ci95", "domain_status", "domain_mask", "domain_reasons", "uncertainty_method", "time_basis_id", "model_time_basis_id", "time_conversion_factor", "time_mapping_relative_variance", "time_mapping_uncertainty_refs"}, set(), "hazard")
    _number(hazard["nu_pass_per_block"], "nu_pass_per_block", 0.0)
    for name in ("ci95_per_block", "attempt_probability_ci95"):
        bounds = hazard[name]
        if not isinstance(bounds, list) or len(bounds) != 2:
            raise ContractError(f"hazard.{name} must contain two bounds")
        low, high = (_number(item, f"hazard.{name}", 0.0) for item in bounds)
        if low > high or ("probability" in name and high > 1):
            raise ContractError(f"hazard.{name} bounds are invalid")
    probability = _number(hazard["attempt_probability"], "attempt_probability", 0.0)
    if probability > 1 or hazard["domain_status"] != "in_domain":
        raise ContractError("runtime events require in-domain probability in [0,1]")
    if not isinstance(hazard["domain_mask"], Mapping) or not all(hazard["domain_mask"].values()):
        raise ContractError("runtime event domain mask must be entirely true")
    if hazard["domain_reasons"] != []:
        raise ContractError("in-domain runtime event cannot contain domain rejection reasons")
    _text(hazard["uncertainty_method"], "uncertainty_method")
    _text(hazard["model_time_basis_id"], "model_time_basis_id")
    if _number(hazard["time_conversion_factor"], "time_conversion_factor", 0.0) <= 0:
        raise ContractError("time_conversion_factor must be > 0")
    _number(hazard["time_mapping_relative_variance"], "time_mapping_relative_variance", 0.0)
    refs = hazard["time_mapping_uncertainty_refs"]
    if not isinstance(refs, list) or len(refs) != len(set(refs)) or not all(isinstance(item, str) and item for item in refs):
        raise ContractError("time_mapping_uncertainty_refs must contain unique provenance identities")
    if hazard["time_basis_id"] != snapshot["time_basis"]["basis_id"]:
        raise ContractError("event hazard time basis mismatch")
    rate = float(hazard["nu_pass_per_block"])
    expected_probability = -math.expm1(-rate * snapshot["dt_blocks"])
    if not math.isclose(probability, expected_probability, rel_tol=1e-12, abs_tol=1e-15):
        raise ContractError("event probability is inconsistent with rate and dt_blocks")
    rate_bounds = [float(item) for item in hazard["ci95_per_block"]]
    probability_bounds = [float(item) for item in hazard["attempt_probability_ci95"]]
    expected_bounds = [-math.expm1(-item * snapshot["dt_blocks"]) for item in rate_bounds]
    if any(not math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-15) for actual, expected in zip(probability_bounds, expected_bounds, strict=True)):
        raise ContractError("event probability interval is inconsistent with rate interval")
    if not rate_bounds[0] <= rate <= rate_bounds[1] or not probability_bounds[0] <= probability <= probability_bounds[1]:
        raise ContractError("event hazard point estimate is outside its interval")
    _digest(value["hazard_sha256"], "hazard_sha256")
    hazard_digest = hashlib.sha256(
        json.dumps(hazard, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    ).hexdigest()
    if hazard_digest != value["hazard_sha256"]:
        raise ContractError("event hazard digest mismatch")

    rng = dict(_mapping(value["rng"], "rng"))
    _keys(rng, {"algorithm", "seed", "counter_key", "draw"}, set(), "rng")
    if rng["algorithm"] != "sha256-counter-v1":
        raise ContractError("unsupported RNG algorithm")
    _integer(rng["seed"], "rng.seed")
    _text(rng["counter_key"], "rng.counter_key")
    draw = _number(rng["draw"], "rng.draw", 0.0)
    if draw >= 1:
        raise ContractError("rng.draw must lie in [0,1)")
    if not isinstance(value["executed"], bool):
        raise ContractError("executed must be boolean")
    execution = dict(_mapping(value["execution"], "execution"))
    _keys(
        execution,
        {
            "engine", "operation_id", "status", "executor_implementation_id",
            "executor_source_sha256", "executor_provenance_ref",
            "whole_chain_before_sha256", "whole_chain_after_sha256",
            "receipt", "receipt_sha256",
        },
        set(), "execution",
    )
    _text(execution["engine"], "execution.engine")
    _text(execution["operation_id"], "execution.operation_id")
    _text(execution["executor_implementation_id"], "execution.executor_implementation_id")
    _text(execution["executor_provenance_ref"], "execution.executor_provenance_ref")
    _digest(execution["executor_source_sha256"], "execution.executor_source_sha256")
    before_state_sha256 = _digest(execution["whole_chain_before_sha256"], "execution.whole_chain_before_sha256")
    after_state_sha256 = _digest(execution["whole_chain_after_sha256"], "execution.whole_chain_after_sha256")
    status_value = _enum(execution["status"], {"executed", "passage_off", "not_selected"}, "execution.status")
    if value["executed"] != (status_value == "executed"):
        raise ContractError("executed flag disagrees with execution.status")
    if status_value == "executed":
        if before_state_sha256 == after_state_sha256:
            raise ContractError("executed passage must change the canonical whole-chain state")
        receipt = dict(_mapping(execution["receipt"], "execution.receipt"))
        expected_receipt = {
            "$schema": "urn:topolock:integration:passage-execution-receipt:v1",
            "operation_id": execution["operation_id"],
            "operation_type": "explicit_strand_passage",
            "contour_indices": value["contour_indices"],
            "before_state_sha256": before_state_sha256,
            "after_state_sha256": after_state_sha256,
            "engine": execution["engine"],
            "executor_implementation_id": execution["executor_implementation_id"],
            "executor_source_sha256": execution["executor_source_sha256"],
            "executor_provenance_ref": execution["executor_provenance_ref"],
        }
        if receipt != expected_receipt:
            raise ContractError("execution receipt disagrees with whole-chain transition")
        receipt_sha256 = _digest(execution["receipt_sha256"], "execution.receipt_sha256")
        actual_receipt_sha256 = hashlib.sha256(
            json.dumps(receipt, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
        ).hexdigest()
        if receipt_sha256 != actual_receipt_sha256:
            raise ContractError("execution receipt digest mismatch")
    elif execution["receipt"] is not None or execution["receipt_sha256"] is not None:
        raise ContractError("unexecuted candidate cannot carry an execution receipt")
    elif before_state_sha256 != after_state_sha256:
        raise ContractError("unexecuted candidate cannot change whole-chain state")
    expected_counter_key = f"{value['config_sha256']}:{value['run_id']}:{value['feature_record_id']}"
    expected_rng_digest = hashlib.sha256(
        f"sha256-counter-v1:{rng['seed']}:{expected_counter_key}".encode("utf-8")
    ).digest()
    expected_draw = int.from_bytes(expected_rng_digest[:8], "big") / 2**64
    if rng["counter_key"] != expected_counter_key or draw != expected_draw:
        raise ContractError("event RNG counter key/draw cannot be reproduced")
    selected = draw < probability
    if (status_value == "not_selected") != (not selected):
        raise ContractError("event selection status disagrees with RNG draw")
    expected_operation_id = f"passage:{value['run_id']}:{value['feature_record_id']}"
    expected_event_id = f"event:{value['run_id']}:{value['feature_record_id']}"
    if execution["operation_id"] != expected_operation_id or value["event_id"] != expected_event_id:
        raise ContractError("event/operation identity is not deterministic")
    before = validate_topology_state(value["topology_before"])
    after = validate_topology_state(value["topology_after"])
    if not value["executed"] and before != after:
        raise ContractError("topology must be invariant without explicit passage execution")
    if before["chain_form"] != snapshot["chain_form"] or after["chain_form"] != snapshot["chain_form"]:
        raise ContractError("event topology chain_form disagrees with feature")
    return value


def validate_passage_event_stream(raw_events: Any) -> list[dict[str, Any]]:
    """Validate event identity, counter uniqueness, time order, and state chaining."""

    if not isinstance(raw_events, (list, tuple)) or not raw_events:
        raise ContractError("passage event stream must be non-empty")
    events = [validate_passage_event(item) for item in raw_events]
    identities = {
        (item["run_id"], item["config_sha256"], item["chain_id"], item["data_class"], item["model_id"],
         item["model_artifact_sha256"], item["model_provenance_ref"], item["calibration_provenance_ref"],
         item["stage10_trust_policy_sha256"],
         item["rng"]["algorithm"], item["rng"]["seed"], item["execution"]["engine"],
         item["execution"]["executor_implementation_id"], item["execution"]["executor_source_sha256"],
         item["execution"]["executor_provenance_ref"])
        for item in events
    }
    if len(identities) != 1:
        raise ContractError("passage event stream mixes run/config/class/model identity")
    if len({item["event_id"] for item in events}) != len(events):
        raise ContractError("passage event_id values must be unique")
    if len({item["rng"]["counter_key"] for item in events}) != len(events):
        raise ContractError("passage RNG counter keys must be unique")
    for previous, current in zip(events, events[1:]):
        if current["frame_index"] != previous["frame_index"] + 1:
            raise ContractError("passage event frame_index must be contiguous")
        if current["md_block"] != previous["md_block"] + previous["feature_snapshot"]["dt_blocks"]:
            raise ContractError("passage event stream contains a time overlap/gap")
        if current["topology_before"] != previous["topology_after"]:
            raise ContractError("passage event topology state chain is broken")
    return events
