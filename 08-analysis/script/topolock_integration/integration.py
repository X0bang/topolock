"""Deterministic, provenance-bound passage replay and event recording."""

from __future__ import annotations

import ast
import copy
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from typing import Any, Mapping, Protocol, Sequence

from .contracts import (
    PASSAGE_EVENT_SCHEMA, validate_feature_record, validate_passage_event,
    validate_passage_event_stream,
)
from .alignment import align_ctd_events_to_frames
from .hazard import LocalHazardModel, feature_vector
from .provenance import validate_provenance, verify_artifacts
from .time_mapping import load_role_bound_time_mapping
from .topology import (
    GlobalTopologyTracker, UnavailableOpenChainTracker, ValidatedOpenChainTracker,
)
from .openchain import Stage10AdmissionAttestation


class PassageExecutor(Protocol):
    engine_id: str
    implementation_id: str
    source_artifact_sha256: str
    provenance_ref: str

    def execute(self, global_state: Any, contour_indices: tuple[int, int], *, operation_id: str) -> "PassageExecutionResult":
        """Execute a structural passage on the whole-chain state."""


@dataclass(frozen=True)
class PassageExecutionResult:
    """Whole-chain state plus a receipt emitted by the bound executor."""

    whole_chain_state: Any
    receipt: Mapping[str, Any]


@dataclass(frozen=True)
class ReplayCursor:
    run_id: str
    config_sha256: str
    data_class: str
    last_segment_id: str
    last_md_block: int
    last_dt_blocks: int
    next_frame_index: int
    last_provenance_ref: str
    terminal_checkpoint_sha256: str | None
    terminal_rng_state_sha256: str | None
    terminal_global_state_sha256: str
    event_chain_sha256: str
    seen_record_ids: tuple[str, ...]
    rng_algorithm: str
    passage_seed: int
    purpose: str
    passage_enabled: bool
    model_artifact_sha256: str
    executor_engine_id: str
    executor_implementation_id: str
    executor_source_sha256: str
    executor_provenance_ref: str
    stage10_trust_policy_sha256: str | None


@dataclass(frozen=True)
class ReplayResult:
    final_global_state: Any
    events: tuple[dict[str, Any], ...]
    cursor: ReplayCursor


def _canonical_sha256(value: Mapping[str, Any]) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _state_sha256(value: Any) -> str:
    try:
        payload = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    except (TypeError, ValueError) as exc:
        raise ValueError("global replay state must be canonical-JSON serializable") from exc
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _executor_identity(
    executor: PassageExecutor, provenances: Mapping[str, Mapping[str, Any]],
    provenance_roots: Mapping[str, str | Path],
) -> tuple[str, str, str, str]:
    values = (
        getattr(executor, "engine_id", None), getattr(executor, "implementation_id", None),
        getattr(executor, "source_artifact_sha256", None), getattr(executor, "provenance_ref", None),
    )
    if not all(isinstance(item, str) and item.strip() for item in values):
        raise ValueError("passage executor identity/source/provenance fields must be non-empty")
    engine_id, implementation_id, source_digest, provenance_ref = values
    if len(source_digest) != 64 or any(char not in "0123456789abcdef" for char in source_digest):
        raise ValueError("passage executor source digest must be SHA-256")
    if provenance_ref not in provenances:
        raise ValueError("passage executor provenance is unresolved")
    provenance = provenances[provenance_ref]
    role = provenance["artifact_roles"].get("passage_executor_source")
    if role is None or provenance["artifacts"][role]["sha256"] != source_digest:
        raise ValueError("passage executor source is not provenance-role bound")
    _verify_executor_source_declaration(
        provenance, provenance_roots[provenance_ref],
        engine_id=engine_id, implementation_id=implementation_id,
        expected_source_sha256=source_digest,
    )
    return engine_id, implementation_id, source_digest, provenance_ref


def _verify_executor_source_declaration(
    provenance: Mapping[str, Any], root: str | Path, *, engine_id: str,
    implementation_id: str, expected_source_sha256: str,
) -> None:
    """Bind runtime/persisted executor names to literal declarations in covered source."""

    role = provenance["artifact_roles"].get("passage_executor_source")
    if role is None or provenance["artifacts"][role]["sha256"] != expected_source_sha256:
        raise ValueError("passage executor source is not provenance-role bound")
    path = Path(root) / role
    if not path.is_file() or path.is_symlink():
        raise ValueError("passage executor source must be a regular file")
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=role)
    except (OSError, UnicodeDecodeError, SyntaxError) as exc:
        raise ValueError(f"cannot parse passage executor source declaration: {exc}") from exc
    declarations: dict[str, str] = {}
    for statement in tree.body:
        if (
            isinstance(statement, (ast.Assign, ast.AnnAssign))
            and isinstance(statement.value, ast.Constant)
            and isinstance(statement.value.value, str)
        ):
            targets = statement.targets if isinstance(statement, ast.Assign) else [statement.target]
            for target in targets:
                if isinstance(target, ast.Name) and target.id in {"ENGINE_ID", "IMPLEMENTATION_ID"}:
                    if target.id in declarations:
                        raise ValueError("passage executor source declaration is duplicated")
                    declarations[target.id] = statement.value.value
    expected = {"ENGINE_ID": engine_id, "IMPLEMENTATION_ID": implementation_id}
    if declarations != expected:
        raise ValueError("passage executor runtime identity differs from provenance-covered source declarations")


def _execution_receipt(
    result: PassageExecutionResult, *, operation_id: str, contour_indices: tuple[int, int],
    before_sha256: str, executor_identity: tuple[str, str, str, str],
) -> tuple[Any, dict[str, Any], str, str]:
    if not isinstance(result, PassageExecutionResult):
        raise ValueError("passage executor must return PassageExecutionResult")
    after_sha256 = _state_sha256(result.whole_chain_state)
    if after_sha256 == before_sha256:
        raise ValueError("explicit passage executor produced no whole-chain state transition")
    receipt = copy.deepcopy(dict(result.receipt)) if isinstance(result.receipt, Mapping) else None
    engine_id, implementation_id, source_digest, provenance_ref = executor_identity
    expected = {
        "$schema", "operation_id", "operation_type", "contour_indices",
        "before_state_sha256", "after_state_sha256", "engine",
        "executor_implementation_id", "executor_source_sha256",
        "executor_provenance_ref",
    }
    if receipt is None or set(receipt) != expected:
        raise ValueError("passage execution receipt fields mismatch")
    if receipt != {
        "$schema": "urn:topolock:integration:passage-execution-receipt:v1",
        "operation_id": operation_id,
        "operation_type": "explicit_strand_passage",
        "contour_indices": list(contour_indices),
        "before_state_sha256": before_sha256,
        "after_state_sha256": after_sha256,
        "engine": engine_id,
        "executor_implementation_id": implementation_id,
        "executor_source_sha256": source_digest,
        "executor_provenance_ref": provenance_ref,
    }:
        raise ValueError("passage execution receipt disagrees with the executed transition")
    return result.whole_chain_state, receipt, _canonical_sha256(receipt), after_sha256


def _validate_stage10_attestation(
    records: list[Mapping[str, Any]], attestation: Stage10AdmissionAttestation | None,
    provenance_records: Mapping[str, Mapping[str, Any]],
    provenance_roots: Mapping[str, str | Path],
) -> str | None:
    first = records[0]
    if first["data_class"] != "real" or first["chain_form"] != "open_chain":
        if attestation is not None:
            raise ValueError("Stage-10 admission attestation is only valid for real open-chain replay")
        return None
    if not isinstance(attestation, Stage10AdmissionAttestation):
        raise ValueError("real open-chain replay requires a typed Stage-10 admission attestation")
    attestation.validate_issuance_and_current_bytes()
    provenance_refs = {record["provenance_ref"] for record in records}
    if len(provenance_refs) != 1:
        raise ValueError("one Stage-10 attestation cannot authorize mixed feature provenances")
    provenance_ref = next(iter(provenance_refs))
    provenance = provenance_records[provenance_ref]
    if provenance["source_stage"] != "10-open-chain-condensin-II":
        raise ValueError("real open-chain runtime features must descend from the admitted Stage-10 source")
    root = Path(provenance_roots[provenance_ref]).resolve()
    if root != Path(attestation.run_root).resolve():
        raise ValueError("Stage-10 attestation run root differs from feature provenance root")
    feature_role = provenance["artifact_roles"].get("feature_stream")
    polymer_role = provenance["artifact_roles"].get("polymer_contract")
    if feature_role is None or polymer_role is None:
        raise ValueError("Stage-10 feature provenance lacks feature/polymer roles")
    provenance_path = root / "provenance.json"
    if not provenance_path.is_file() or provenance_path.is_symlink():
        raise ValueError("Stage-10 provenance.json is unavailable or unsafe")
    try:
        disk_provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"cannot read admitted Stage-10 provenance.json: {exc}") from exc
    if disk_provenance != provenance:
        raise ValueError("in-memory Stage-10 provenance differs from the admitted disk bytes")
    feature_provenance_sha256 = hashlib.sha256(provenance_path.read_bytes()).hexdigest()
    attestation.validate_for_features(
        run_id=first["run_id"], config_sha256=first["config_sha256"],
        chain_id=first["loop_geometry"]["chain_id"],
        feature_stream_sha256=provenance["artifacts"][feature_role]["sha256"],
        feature_provenance_sha256=feature_provenance_sha256,
        polymer_contract_sha256=provenance["artifacts"][polymer_role]["sha256"],
        source_tree_sha256=attestation.source_tree_sha256,
        feature_source_tree_sha256=provenance["source_tree_sha256"],
        time_basis_id=first["time_basis"]["basis_id"],
    )
    if attestation.cross_engine_rate_allowed is not False:
        raise ValueError("Stage-10 nominal attestation must not authorize cross-engine rates")
    return attestation.trust_policy_sha256


def _counter_draw(seed: int, config_sha256: str, run_id: str, record_id: str) -> tuple[str, float]:
    key = f"{config_sha256}:{run_id}:{record_id}"
    digest = hashlib.sha256(f"sha256-counter-v1:{seed}:{key}".encode("utf-8")).digest()
    return key, int.from_bytes(digest[:8], "big") / 2**64


def _hazard_record(estimate: Any) -> dict[str, Any]:
    return {
        "nu_pass_per_block": estimate.nu_pass_per_block,
        "ci95_per_block": list(estimate.ci95_per_block or ()),
        "attempt_probability": estimate.attempt_probability,
        "attempt_probability_ci95": list(estimate.attempt_probability_ci95 or ()),
        "domain_status": estimate.domain.status,
        "domain_mask": dict(estimate.domain.mask),
        "domain_reasons": list(estimate.domain.reasons),
        "uncertainty_method": estimate.uncertainty_method,
        "time_basis_id": estimate.time_basis_id,
        "model_time_basis_id": estimate.model_time_basis_id,
        "time_conversion_factor": estimate.time_conversion_factor,
        "time_mapping_relative_variance": estimate.time_mapping_relative_variance,
        "time_mapping_uncertainty_refs": list(estimate.time_mapping_uncertainty_refs),
    }


def verify_passage_event_stream_against_model(
    raw_events: Sequence[Mapping[str, Any]], *, model: LocalHazardModel,
    provenance_records: Mapping[str, Mapping[str, Any]],
    provenance_roots: Mapping[str, str | Path], purpose: str,
    stage10_attestation: Stage10AdmissionAttestation | None = None,
) -> list[dict[str, Any]]:
    """Resolve persisted events back to their model/features and recompute every hazard."""

    events = validate_passage_event_stream(raw_events)
    features = [event["feature_snapshot"] for event in events]
    records, mapping_standard_errors, mapping_authorizations = _validated_feature_stream(
        features, model=model, provenance_records=provenance_records,
        provenance_roots=provenance_roots, purpose=purpose, cursor=None,
    )
    _validate_stage10_attestation(
        records, stage10_attestation, provenance_records, provenance_roots,
    )
    expected_trust_policy = None if stage10_attestation is None else stage10_attestation.trust_policy_sha256
    for event, feature in zip(events, records, strict=True):
        if event["stage10_trust_policy_sha256"] != expected_trust_policy:
            raise ValueError("persisted passage event Stage-10 admission identity mismatch")
        executor_ref = event["execution"]["executor_provenance_ref"]
        if executor_ref not in provenance_records:
            raise ValueError("persisted passage event executor provenance is unresolved")
        executor_provenance = validate_provenance(provenance_records[executor_ref])
        executor_role = executor_provenance["artifact_roles"].get("passage_executor_source")
        if (
            executor_role is None
            or executor_provenance["artifacts"][executor_role]["sha256"]
            != event["execution"]["executor_source_sha256"]
        ):
            raise ValueError("persisted passage event executor source is not provenance-role bound")
        _verify_executor_source_declaration(
            executor_provenance, provenance_roots[executor_ref],
            engine_id=event["execution"]["engine"],
            implementation_id=event["execution"]["executor_implementation_id"],
            expected_source_sha256=event["execution"]["executor_source_sha256"],
        )
        declared_seed = executor_provenance["seeds"].get("passage_seed")
        if declared_seed != event["rng"]["seed"]:
            raise ValueError("persisted passage event RNG seed disagrees with executor provenance")
        expected_identity = (
            model.model_id, model.artifact_sha256,
            model.model_provenance_ref, model.calibration_provenance_ref,
        )
        observed_identity = (
            event["model_id"], event["model_artifact_sha256"],
            event["model_provenance_ref"], event["calibration_provenance_ref"],
        )
        if observed_identity != expected_identity:
            raise ValueError("persisted passage event model/provenance identity mismatch")
        estimate = model.estimate(
            feature, strict_domain=True,
            time_mapping_standard_errors=mapping_standard_errors or None,
            time_mapping_authorizations=mapping_authorizations or None,
        )
        expected_hazard = _hazard_record(estimate)
        if _canonical_sha256(event["hazard"]) != _canonical_sha256(expected_hazard):
            raise ValueError("persisted passage event hazard does not reproduce from model/feature")
    return events


def _provenance_feature_records(
    provenance: Mapping[str, Any], root: str | Path,
) -> dict[str, dict[str, Any]]:
    role = provenance["artifact_roles"].get("feature_stream")
    if role is None:
        raise ValueError("feature provenance does not declare a feature_stream artifact role")
    path = Path(root) / role
    records: dict[str, dict[str, Any]] = {}
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise ValueError(f"cannot read provenance-covered feature stream: {exc}") from exc
    for line_number, line in enumerate(lines, 1):
        if not line.strip():
            continue
        try:
            record = validate_feature_record(json.loads(line))
        except (json.JSONDecodeError, ValueError) as exc:
            raise ValueError(f"invalid provenance feature stream line {line_number}: {exc}") from exc
        if record["record_id"] in records:
            raise ValueError("provenance feature stream contains duplicate record_id")
        records[record["record_id"]] = record
    if not records:
        raise ValueError("provenance feature stream is empty")
    return records


def _load_json_role(
    provenance: Mapping[str, Any], root: str | Path, role_name: str,
) -> tuple[dict[str, Any], str]:
    relative = provenance["artifact_roles"].get(role_name)
    if relative is None:
        raise ValueError(f"provenance lacks required {role_name} artifact role")
    try:
        value = json.loads((Path(root) / relative).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"cannot read {role_name} artifact: {exc}") from exc
    if not isinstance(value, dict):
        raise ValueError(f"{role_name} artifact must be an object")
    return value, provenance["artifacts"][relative]["sha256"]


def _validate_real_hazard_fit(
    model: LocalHazardModel, calibration_features: list[Mapping[str, Any]],
    provenance: Mapping[str, Any], root: str | Path,
) -> None:
    del model, calibration_features, provenance, root
    # A digest-covered target table and a self-reported fit report are not
    # independent evidence.  v1 therefore exposes the contract shape but does
    # not admit a real fitted model until deterministic fit reconstruction (or
    # an independently issued fit attestation) is implemented.
    raise ValueError(
        "real hazard fit admission is unavailable until targets, whole-chain "
        "passage receipts, and fitted parameters are independently reconstructed"
    )

def _validate_real_ctd_alignment(
    features: list[Mapping[str, Any]], provenance: Mapping[str, Any], root: str | Path,
) -> None:
    roles = provenance["artifact_roles"]
    has_initial = "ctd_initial_state" in roles
    has_events = "ctd_event_stream" in roles
    if not any(record["ctd_state"]["mode"] != "off" for record in features) and not has_initial and not has_events:
        return
    if has_initial != has_events:
        raise ValueError("CTD alignment requires both initial-state and event-stream roles")
    initial_wrapper, _ = _load_json_role(provenance, root, "ctd_initial_state")
    event_stream, _ = _load_json_role(provenance, root, "ctd_event_stream")
    if set(initial_wrapper) != {"$schema", "run_id", "config_sha256", "state"} or initial_wrapper["$schema"] != "urn:topolock:integration:ctd-initial-state:v1":
        raise ValueError("CTD initial-state artifact fields/schema mismatch")
    if set(event_stream) != {"$schema", "run_id", "config_sha256", "records"} or event_stream["$schema"] != "urn:topolock:integration:ctd-event-stream:v1":
        raise ValueError("CTD event-stream artifact fields/schema mismatch")
    identity = (features[0]["run_id"], features[0]["config_sha256"])
    if (initial_wrapper["run_id"], initial_wrapper["config_sha256"]) != identity or (event_stream["run_id"], event_stream["config_sha256"]) != identity:
        raise ValueError("CTD alignment artifacts disagree with feature run/config")
    records = event_stream["records"]
    align_ctd_events_to_frames(features, records, initial_ctd_state=initial_wrapper["state"])


def _validated_feature_stream(
    raw_features: Sequence[Mapping[str, Any]],
    *,
    model: LocalHazardModel,
    provenance_records: Mapping[str, Mapping[str, Any]],
    provenance_roots: Mapping[str, str | Path],
    purpose: str,
    cursor: ReplayCursor | None,
) -> tuple[list[dict[str, Any]], dict[str, float], dict[str, bool]]:
    if not raw_features:
        raise ValueError("feature stream is empty")
    if purpose not in {"synthetic_dry_run", "calibration_replay", "heldout_validation"}:
        raise ValueError("unsupported replay purpose")
    provenances = {name: validate_provenance(record) for name, record in provenance_records.items()}
    if any(name != record["provenance_id"] for name, record in provenances.items()):
        raise ValueError("provenance_records keys must equal provenance_id values")
    if set(provenances) != set(provenance_roots):
        raise ValueError("every provenance record requires exactly one verification root")
    for name, provenance in provenances.items():
        verify_artifacts(provenance_roots[name], provenance)
    covered_features = {
        name: _provenance_feature_records(provenance, provenance_roots[name])
        for name, provenance in provenances.items()
        if "feature_stream" in provenance["artifact_roles"]
    }
    for required_ref in (model.model_provenance_ref, model.calibration_provenance_ref):
        if required_ref not in provenances:
            raise ValueError(f"model provenance reference is unresolved: {required_ref}")
        if provenances[required_ref]["data_class"] != model.data_class:
            raise ValueError("model/provenance data_class mismatch")
    model_provenance = provenances[model.model_provenance_ref]
    model_role = model_provenance["artifact_roles"].get("hazard_model")
    if model_role is None:
        raise ValueError("model provenance does not declare a hazard_model artifact role")
    if model_provenance["artifacts"][model_role]["sha256"] != model.artifact_sha256:
        raise ValueError("hazard model artifact digest is not provenance-covered")
    calibration_provenance = provenances[model.calibration_provenance_ref]
    if "feature_stream" not in calibration_provenance["artifact_roles"]:
        raise ValueError("calibration provenance does not declare a feature_stream artifact role")
    calibration_features = list(covered_features[model.calibration_provenance_ref].values())
    if model.data_class == "real":
        if any(
            item["data_class"] != "real" or item["partition_role"] != "calibration"
            or item["provenance_ref"] != model.calibration_provenance_ref
            or item["source_stage"] != calibration_provenance["source_stage"]
            or item["time_basis"] != dict(model.time_basis)
            for item in calibration_features
        ):
            raise ValueError("model calibration feature stream has the wrong class/partition/provenance/time basis")
        model.validate_calibration_stream(calibration_features)
        _validate_real_hazard_fit(
            model, calibration_features, calibration_provenance,
            provenance_roots[model.calibration_provenance_ref],
        )
        _validate_real_ctd_alignment(
            calibration_features, calibration_provenance,
            provenance_roots[model.calibration_provenance_ref],
        )
    features = [validate_feature_record(record) for record in raw_features]
    first = features[0]
    if first["data_class"] == "reference":
        raise ValueError("reference records can never drive runtime passage replay")
    if first["data_class"] != model.data_class:
        raise ValueError("feature/model data_class mismatch")
    expected_partition = {
        "synthetic_dry_run": ("synthetic", "synthetic_fixture"),
        "calibration_replay": ("real", "calibration"),
        "heldout_validation": ("real", "held_out"),
    }[purpose]
    if (first["data_class"], first["partition_role"]) != expected_partition:
        raise ValueError("replay purpose is incompatible with feature class/partition")
    if first["data_class"] == "real" and first["time_basis"]["physical_seconds_per_block"] is None:
        raise ValueError("real rate replay requires a provenance-bound physical time mapping")
    mapping_standard_errors: dict[str, float] = {}
    mapping_authorizations: dict[str, bool] = {}
    if first["data_class"] == "real":
        mapping_pairs = (
            (first["time_basis"]["mapping_provenance_ref"], first["time_basis"]),
            (model.time_basis["mapping_provenance_ref"], model.time_basis),
        )
        mapping_refs = {pair[0] for pair in mapping_pairs}
        if None in mapping_refs or not mapping_refs <= set(provenances):
            raise ValueError("real cross-engine time mapping provenance is unresolved")
        if any(provenances[reference]["data_class"] != "real" for reference in mapping_refs):
            raise ValueError("real time mapping provenance has the wrong data_class")
        cross_engine = first["time_basis"] != dict(model.time_basis)
        for reference, time_basis in mapping_pairs:
            mapping = load_role_bound_time_mapping(
                provenances[reference], provenance_roots[reference], expected_time_basis=time_basis,
                require_cross_engine=cross_engine,
            )
            mapping_standard_errors[reference] = float(mapping["standard_error_seconds_per_block"])
            mapping_authorizations[reference] = bool(mapping["cross_engine_rate_allowed"])
    identities = {(
        item["run_id"], item["config_sha256"], item["data_class"],
        item["partition_role"], _canonical_sha256(item["time_basis"]),
        item["chain_form"], item["loop_geometry"]["chain_id"],
    ) for item in features}
    if len(identities) != 1:
        raise ValueError("feature stream mixes run/config/class/partition/time/chain identity")
    if len({item["record_id"] for item in features}) != len(features):
        raise ValueError("feature record_id values must be unique")
    if first["data_class"] == "real":
        for provenance_ref in {item["provenance_ref"] for item in features}:
            full_segment = sorted(
                covered_features[provenance_ref].values(), key=lambda item: item["frame_index"],
            )
            _validate_real_ctd_alignment(
                full_segment, provenances[provenance_ref], provenance_roots[provenance_ref],
            )
    if first["data_class"] == "real" and first["partition_role"] == "held_out":
        calibration_digest = calibration_provenance["artifacts"][calibration_provenance["artifact_roles"]["feature_stream"]]["sha256"]
        for provenance_ref in {item["provenance_ref"] for item in features}:
            if provenance_ref == model.calibration_provenance_ref:
                raise ValueError("held-out replay cannot reuse calibration provenance")
            role = provenances[provenance_ref]["artifact_roles"]["feature_stream"]
            if provenances[provenance_ref]["artifacts"][role]["sha256"] == calibration_digest:
                raise ValueError("held-out replay feature stream duplicates calibration data")

    previous_block = cursor.last_md_block if cursor else None
    previous_dt = cursor.last_dt_blocks if cursor else None
    previous_frame = cursor.next_frame_index - 1 if cursor else -1
    previous_segment = cursor.last_segment_id if cursor else None
    previous_provenance_ref = cursor.last_provenance_ref if cursor else None
    seen_record_ids = set(cursor.seen_record_ids) if cursor else set()
    segment_provenance: dict[str, str] = {}
    if cursor and (cursor.run_id, cursor.config_sha256, cursor.data_class) != (first["run_id"], first["config_sha256"], first["data_class"]):
        raise ValueError("replay cursor run/config/class mismatch")
    for feature in features:
        if feature["record_id"] in seen_record_ids:
            raise ValueError("feature record_id was already consumed by this replay cursor")
        if feature["frame_index"] != previous_frame + 1:
            raise ValueError("feature frame_index must be globally contiguous")
        if previous_block is not None and feature["md_block"] != previous_block + int(previous_dt):
            raise ValueError("feature stream contains a time overlap or gap")
        provenance_ref = feature["provenance_ref"]
        if provenance_ref not in provenances:
            raise ValueError(f"unresolved feature provenance_ref: {provenance_ref}")
        provenance = provenances[provenance_ref]
        existing_provenance_ref = segment_provenance.setdefault(feature["segment_id"], provenance_ref)
        if existing_provenance_ref != provenance_ref:
            raise ValueError("one segment cannot switch provenance_ref mid-stream")
        if cursor is not None and feature is features[0] and feature["segment_id"] == cursor.last_segment_id and provenance_ref != cursor.last_provenance_ref:
            raise ValueError("resumed slice cannot switch provenance within a segment")
        if (provenance["run_id"], provenance["config_sha256"], provenance["data_class"]) != (feature["run_id"], feature["config_sha256"], feature["data_class"]):
            raise ValueError("feature/provenance run/config/class mismatch")
        if provenance["source_stage"] != feature["source_stage"]:
            raise ValueError("feature/provenance source_stage mismatch")
        if "feature_stream" not in provenance["artifact_roles"]:
            raise ValueError("feature provenance does not declare a feature_stream artifact role")
        covered = covered_features[provenance_ref].get(feature["record_id"])
        if covered is None or _canonical_sha256(covered) != _canonical_sha256(feature):
            raise ValueError("supplied feature differs from its provenance-covered feature_stream record")
        lineage = provenance["lineage"]
        if lineage["segment_id"] != feature["segment_id"]:
            raise ValueError("feature/provenance segment mismatch")
        if feature["segment_id"] != previous_segment:
            if previous_segment is None:
                if lineage["parent_segment_id"] is not None:
                    raise ValueError("first replay segment cannot have an unresolved parent")
            elif lineage["parent_segment_id"] != previous_segment:
                raise ValueError("resume segment parent mismatch")
            if previous_segment is not None:
                if previous_provenance_ref is None or previous_provenance_ref not in provenances:
                    raise ValueError("resume parent provenance is unresolved")
                parent = provenances[previous_provenance_ref]
                parent_checkpoint_role = parent["artifact_roles"].get("checkpoint")
                parent_rng_role = parent["artifact_roles"].get("rng_state")
                if cursor is not None and feature is features[0]:
                    checkpoint_digest = cursor.terminal_checkpoint_sha256
                    rng_digest = cursor.terminal_rng_state_sha256
                else:
                    checkpoint_digest = None if parent_checkpoint_role is None else parent["artifacts"][parent_checkpoint_role]["sha256"]
                    rng_digest = None if parent_rng_role is None else parent["artifacts"][parent_rng_role]["sha256"]
                if checkpoint_digest is None or rng_digest is None:
                    raise ValueError("resume parent lacks terminal checkpoint/RNG artifact roles")
                if lineage["parent_checkpoint_sha256"] != checkpoint_digest or lineage["parent_rng_state_sha256"] != rng_digest:
                    raise ValueError("resume lineage does not match parent terminal checkpoint/RNG state")
            previous_segment = feature["segment_id"]
        previous_block = feature["md_block"]
        previous_dt = feature["dt_blocks"]
        previous_frame = feature["frame_index"]
        previous_provenance_ref = provenance_ref
        seen_record_ids.add(feature["record_id"])
    return features, mapping_standard_errors, mapping_authorizations


def replay_passage_candidates(
    features: Sequence[Mapping[str, Any]],
    *,
    model: LocalHazardModel,
    tracker: GlobalTopologyTracker,
    executor: PassageExecutor,
    initial_global_state: Any,
    seed: int,
    provenance_records: Mapping[str, Mapping[str, Any]],
    provenance_roots: Mapping[str, str | Path],
    purpose: str,
    passage_enabled: bool = True,
    cursor: ReplayCursor | None = None,
    stage10_attestation: Stage10AdmissionAttestation | None = None,
) -> ReplayResult:
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        raise ValueError("seed must be a non-negative integer")
    if cursor is not None and _state_sha256(initial_global_state) != cursor.terminal_global_state_sha256:
        raise ValueError("initial_global_state does not match replay cursor terminal state")
    records, mapping_standard_errors, mapping_authorizations = _validated_feature_stream(
        features, model=model, provenance_records=provenance_records,
        provenance_roots=provenance_roots, purpose=purpose, cursor=cursor,
    )
    executor_identity = _executor_identity(executor, provenance_records, provenance_roots)
    if provenance_records[executor_identity[3]]["data_class"] != records[0]["data_class"]:
        raise ValueError("passage executor provenance data_class disagrees with runtime features")
    stage10_trust_policy_sha256 = _validate_stage10_attestation(
        records, stage10_attestation, provenance_records, provenance_roots,
    )
    declared_seed = provenance_records[executor_identity[3]]["seeds"].get("passage_seed")
    if declared_seed != seed:
        raise ValueError("replay seed does not match executor provenance passage_seed")
    if cursor is not None:
        cursor_identity = (
            cursor.rng_algorithm, cursor.passage_seed, cursor.purpose,
            cursor.passage_enabled, cursor.model_artifact_sha256,
            cursor.executor_engine_id, cursor.executor_implementation_id,
            cursor.executor_source_sha256, cursor.executor_provenance_ref,
            cursor.stage10_trust_policy_sha256,
        )
        requested_identity = (
            "sha256-counter-v1", seed, purpose, passage_enabled,
            model.artifact_sha256, *executor_identity, stage10_trust_policy_sha256,
        )
        if cursor_identity != requested_identity:
            raise ValueError("replay cursor RNG/purpose/model/executor identity mismatch")
    tracker_chain_form = getattr(tracker, "chain_form", None)
    if tracker_chain_form not in {"ring", "open_chain"} or tracker_chain_form != records[0]["chain_form"]:
        raise ValueError("topology tracker chain_form does not match feature stream")
    open_chain_status: str | None = None
    tracker_polymer_digest: str | None = None
    if tracker_chain_form == "open_chain":
        if type(tracker) is UnavailableOpenChainTracker:
            UnavailableOpenChainTracker.validate_runtime_capability(tracker)
            open_chain_status = "unavailable"
        elif type(tracker) is ValidatedOpenChainTracker:
            ValidatedOpenChainTracker.validate_runtime_capability(tracker)
            open_chain_status = "available"
            if tracker.chain_id != records[0]["loop_geometry"]["chain_id"]:
                raise ValueError("topology tracker chain_id does not match feature stream")
            if tracker.identity != (
                records[0]["run_id"], records[0]["config_sha256"], records[0]["data_class"],
                records[0]["loop_geometry"]["chain_id"],
            ):
                raise ValueError("validated topology gate identity does not match feature stream")
            tracker_polymer_digest = tracker.polymer_contract_sha256
            gated_executor_identity = tracker.passage_executor_identity
            if tuple(gated_executor_identity) != executor_identity:
                raise ValueError("runtime passage executor differs from the closure-gated executor")
        else:
            raise ValueError("open-chain replay requires a framework-issued tracker capability")
    else:
        tracker_chain_id = getattr(tracker, "chain_id", None)
        if tracker_chain_id is not None and tracker_chain_id != records[0]["loop_geometry"]["chain_id"]:
            raise ValueError("topology tracker chain_id does not match feature stream")
        tracker_polymer_digest = getattr(tracker, "polymer_contract_sha256", None)
    if tracker_polymer_digest is not None:
        for provenance_ref in {record["provenance_ref"] for record in records}:
            provenance = provenance_records[provenance_ref]
            role = provenance["artifact_roles"].get("polymer_contract")
            if role is None or provenance["artifacts"][role]["sha256"] != tracker_polymer_digest:
                raise ValueError("validated closure gate polymer contract does not match feature provenance")

    def observe_topology(current_state: Any) -> dict[str, Any]:
        if type(tracker) is UnavailableOpenChainTracker:
            observation = UnavailableOpenChainTracker.observe(tracker, current_state)
        elif type(tracker) is ValidatedOpenChainTracker:
            observation = ValidatedOpenChainTracker.observe(tracker, current_state)
        else:
            observation = tracker.observe(current_state)
        if open_chain_status is not None and observation.get("status") != open_chain_status:
            raise ValueError("open-chain topology status disagrees with the issued tracker capability")
        return observation
    state = initial_global_state
    events: list[dict[str, Any]] = []
    for feature in records:
        # Runtime has no non-strict override: OOD raises before draw/execution.
        estimate = model.estimate(
            feature, strict_domain=True,
            time_mapping_standard_errors=mapping_standard_errors or None,
            time_mapping_authorizations=mapping_authorizations or None,
        )
        if estimate.nu_pass_per_block is None or estimate.attempt_probability is None:
            raise RuntimeError("runtime hazard unexpectedly returned a diagnostic-only estimate")
        before = copy.deepcopy(observe_topology(state))
        counter_key, draw = _counter_draw(seed, feature["config_sha256"], feature["run_id"], feature["record_id"])
        selected = draw < estimate.attempt_probability
        operation_id = f"passage:{feature['run_id']}:{feature['record_id']}"
        before_state_sha256 = _state_sha256(state)
        if selected and passage_enabled:
            result = executor.execute(
                copy.deepcopy(state), tuple(feature["local"]["contour_indices"]),
                operation_id=operation_id,
            )
            state, receipt, receipt_sha256, after_state_sha256 = _execution_receipt(
                result, operation_id=operation_id,
                contour_indices=tuple(feature["local"]["contour_indices"]),
                before_sha256=before_state_sha256, executor_identity=executor_identity,
            )
            executed, execution_status = True, "executed"
        elif selected:
            receipt, receipt_sha256, after_state_sha256 = None, None, before_state_sha256
            executed, execution_status = False, "passage_off"
        else:
            receipt, receipt_sha256, after_state_sha256 = None, None, before_state_sha256
            executed, execution_status = False, "not_selected"
        after = copy.deepcopy(observe_topology(state))
        feature_snapshot = copy.deepcopy(feature)
        hazard_record = _hazard_record(estimate)
        event = {
            "$schema": PASSAGE_EVENT_SCHEMA,
            "event_id": f"event:{feature['run_id']}:{feature['record_id']}",
            "run_id": feature["run_id"], "config_sha256": feature["config_sha256"],
            "chain_id": feature["loop_geometry"]["chain_id"],
            "data_class": feature["data_class"], "segment_id": feature["segment_id"],
            "frame_index": feature["frame_index"], "md_block": feature["md_block"],
            "contour_indices": list(feature["local"]["contour_indices"]),
            "hazard": hazard_record,
            "hazard_sha256": _canonical_sha256(hazard_record),
            "rng": {"algorithm": "sha256-counter-v1", "seed": seed, "counter_key": counter_key, "draw": draw},
            "executed": executed,
            "execution": {
                "engine": executor_identity[0], "operation_id": operation_id,
                "status": execution_status,
                "executor_implementation_id": executor_identity[1],
                "executor_source_sha256": executor_identity[2],
                "executor_provenance_ref": executor_identity[3],
                "whole_chain_before_sha256": before_state_sha256,
                "whole_chain_after_sha256": after_state_sha256,
                "receipt": receipt, "receipt_sha256": receipt_sha256,
            },
            "topology_before": before, "topology_after": after,
            "feature_record_id": feature["record_id"], "feature_snapshot": feature_snapshot,
            "feature_record_sha256": _canonical_sha256(feature_snapshot),
            "feature_provenance_ref": feature["provenance_ref"],
            "model_id": model.model_id, "model_artifact_sha256": model.artifact_sha256,
            "model_provenance_ref": model.model_provenance_ref,
            "calibration_provenance_ref": model.calibration_provenance_ref,
            "stage10_trust_policy_sha256": stage10_trust_policy_sha256,
        }
        if event["feature_record_sha256"] != _canonical_sha256(event["feature_snapshot"]):
            raise RuntimeError("feature snapshot hash changed while building event")
        events.append(validate_passage_event(event))
    validated_events = validate_passage_event_stream(events)
    last = records[-1]
    last_provenance = provenance_records[last["provenance_ref"]]
    checkpoint_role = last_provenance["artifact_roles"].get("checkpoint")
    rng_state_role = last_provenance["artifact_roles"].get("rng_state")
    terminal_checkpoint = last_provenance["lineage"]["terminal_checkpoint_sha256"]
    terminal_rng_state = last_provenance["lineage"]["terminal_rng_state_sha256"]
    if checkpoint_role is not None and last_provenance["artifacts"][checkpoint_role]["sha256"] != terminal_checkpoint:
        raise ValueError("terminal checkpoint role/lineage mismatch")
    if rng_state_role is not None and last_provenance["artifacts"][rng_state_role]["sha256"] != terminal_rng_state:
        raise ValueError("terminal RNG role/lineage mismatch")
    seen = set(cursor.seen_record_ids) if cursor else set()
    seen.update(record["record_id"] for record in records)
    event_chain_digest = cursor.event_chain_sha256 if cursor else "0" * 64
    for event in validated_events:
        event_chain_digest = hashlib.sha256(
            f"{event_chain_digest}:{_canonical_sha256(event)}".encode("utf-8")
        ).hexdigest()
    next_cursor = ReplayCursor(
        last["run_id"], last["config_sha256"], last["data_class"], last["segment_id"],
        last["md_block"], last["dt_blocks"], last["frame_index"] + 1,
        last["provenance_ref"],
        terminal_checkpoint,
        terminal_rng_state,
        _state_sha256(state), event_chain_digest,
        tuple(sorted(seen)),
        "sha256-counter-v1", seed, purpose, passage_enabled,
        model.artifact_sha256, *executor_identity, stage10_trust_policy_sha256,
    )
    return ReplayResult(state, tuple(validated_events), next_cursor)
