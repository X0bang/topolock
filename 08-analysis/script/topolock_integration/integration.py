"""Deterministic, provenance-bound passage replay and event recording."""

from __future__ import annotations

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
from .hazard import LocalHazardModel, feature_vector
from .provenance import validate_provenance, verify_artifacts
from .time_mapping import load_role_bound_time_mapping
from .topology import GlobalTopologyTracker


class PassageExecutor(Protocol):
    engine_id: str

    def execute(self, global_state: Any, contour_indices: tuple[int, int], *, operation_id: str) -> Any:
        """Execute a structural passage on the whole-chain state."""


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
) -> list[dict[str, Any]]:
    """Resolve persisted events back to their model/features and recompute every hazard."""

    events = validate_passage_event_stream(raw_events)
    features = [event["feature_snapshot"] for event in events]
    records, mapping_standard_errors = _validated_feature_stream(
        features, model=model, provenance_records=provenance_records,
        provenance_roots=provenance_roots, purpose=purpose, cursor=None,
    )
    for event, feature in zip(events, records, strict=True):
        declared_seed = provenance_records[event["feature_provenance_ref"]]["seeds"].get("passage_seed")
        if declared_seed != event["rng"]["seed"]:
            raise ValueError("persisted passage event RNG seed disagrees with feature provenance")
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


def _validated_feature_stream(
    raw_features: Sequence[Mapping[str, Any]],
    *,
    model: LocalHazardModel,
    provenance_records: Mapping[str, Mapping[str, Any]],
    provenance_roots: Mapping[str, str | Path],
    purpose: str,
    cursor: ReplayCursor | None,
) -> tuple[list[dict[str, Any]], dict[str, float]]:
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
            or item["time_basis"] != dict(model.time_basis)
            for item in calibration_features
        ):
            raise ValueError("model calibration feature stream has the wrong class/partition/provenance/time basis")
        model.validate_calibration_stream(calibration_features)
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
        for reference, time_basis in mapping_pairs:
            mapping = load_role_bound_time_mapping(
                provenances[reference], provenance_roots[reference], expected_time_basis=time_basis,
            )
            mapping_standard_errors[reference] = float(mapping["standard_error_seconds_per_block"])
    identities = {(
        item["run_id"], item["config_sha256"], item["data_class"],
        item["partition_role"], _canonical_sha256(item["time_basis"]),
        item["chain_form"], item["loop_geometry"]["chain_id"],
    ) for item in features}
    if len(identities) != 1:
        raise ValueError("feature stream mixes run/config/class/partition/time/chain identity")
    if len({item["record_id"] for item in features}) != len(features):
        raise ValueError("feature record_id values must be unique")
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
        if (provenance["run_id"], provenance["config_sha256"], provenance["data_class"]) != (feature["run_id"], feature["config_sha256"], feature["data_class"]):
            raise ValueError("feature/provenance run/config/class mismatch")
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
    return features, mapping_standard_errors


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
) -> ReplayResult:
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        raise ValueError("seed must be a non-negative integer")
    if not isinstance(getattr(executor, "engine_id", None), str) or not executor.engine_id.strip():
        raise ValueError("passage executor must declare a non-empty engine_id")
    if cursor is not None and _state_sha256(initial_global_state) != cursor.terminal_global_state_sha256:
        raise ValueError("initial_global_state does not match replay cursor terminal state")
    records, mapping_standard_errors = _validated_feature_stream(
        features, model=model, provenance_records=provenance_records,
        provenance_roots=provenance_roots, purpose=purpose, cursor=cursor,
    )
    for provenance_ref in {record["provenance_ref"] for record in records}:
        declared_seed = provenance_records[provenance_ref]["seeds"].get("passage_seed")
        if declared_seed != seed:
            raise ValueError("replay seed does not match feature provenance passage_seed")
    if cursor is not None:
        cursor_identity = (
            cursor.rng_algorithm, cursor.passage_seed, cursor.purpose,
            cursor.passage_enabled, cursor.model_artifact_sha256,
            cursor.executor_engine_id,
        )
        requested_identity = (
            "sha256-counter-v1", seed, purpose, passage_enabled,
            model.artifact_sha256, executor.engine_id,
        )
        if cursor_identity != requested_identity:
            raise ValueError("replay cursor RNG/purpose/model/executor identity mismatch")
    tracker_chain_form = getattr(tracker, "chain_form", None)
    if tracker_chain_form not in {"ring", "open_chain"} or tracker_chain_form != records[0]["chain_form"]:
        raise ValueError("topology tracker chain_form does not match feature stream")
    tracker_chain_id = getattr(tracker, "chain_id", None)
    if tracker_chain_id is not None and tracker_chain_id != records[0]["loop_geometry"]["chain_id"]:
        raise ValueError("topology tracker chain_id does not match feature stream")
    tracker_identity = getattr(tracker, "identity", None)
    if tracker_identity is not None and tracker_identity != (
        records[0]["run_id"], records[0]["config_sha256"], records[0]["data_class"],
        records[0]["loop_geometry"]["chain_id"],
    ):
        raise ValueError("validated topology gate identity does not match feature stream")
    tracker_polymer_digest = getattr(tracker, "polymer_contract_sha256", None)
    if tracker_polymer_digest is not None:
        for provenance_ref in {record["provenance_ref"] for record in records}:
            provenance = provenance_records[provenance_ref]
            role = provenance["artifact_roles"].get("polymer_contract")
            if role is None or provenance["artifacts"][role]["sha256"] != tracker_polymer_digest:
                raise ValueError("validated closure gate polymer contract does not match feature provenance")
    state = initial_global_state
    events: list[dict[str, Any]] = []
    for feature in records:
        # Runtime has no non-strict override: OOD raises before draw/execution.
        estimate = model.estimate(
            feature, strict_domain=True,
            time_mapping_standard_errors=mapping_standard_errors or None,
        )
        if estimate.nu_pass_per_block is None or estimate.attempt_probability is None:
            raise RuntimeError("runtime hazard unexpectedly returned a diagnostic-only estimate")
        before = copy.deepcopy(tracker.observe(state))
        counter_key, draw = _counter_draw(seed, feature["config_sha256"], feature["run_id"], feature["record_id"])
        selected = draw < estimate.attempt_probability
        operation_id = f"passage:{feature['run_id']}:{feature['record_id']}"
        if selected and passage_enabled:
            state = executor.execute(state, tuple(feature["local"]["contour_indices"]), operation_id=operation_id)
            executed, execution_status = True, "executed"
        elif selected:
            executed, execution_status = False, "passage_off"
        else:
            executed, execution_status = False, "not_selected"
        after = copy.deepcopy(tracker.observe(state))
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
            "execution": {"engine": executor.engine_id, "operation_id": operation_id, "status": execution_status},
            "topology_before": before, "topology_after": after,
            "feature_record_id": feature["record_id"], "feature_snapshot": feature_snapshot,
            "feature_record_sha256": _canonical_sha256(feature_snapshot),
            "feature_provenance_ref": feature["provenance_ref"],
            "model_id": model.model_id, "model_artifact_sha256": model.artifact_sha256,
            "model_provenance_ref": model.model_provenance_ref,
            "calibration_provenance_ref": model.calibration_provenance_ref,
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
        model.artifact_sha256, executor.engine_id,
    )
    return ReplayResult(state, tuple(validated_events), next_cursor)
