"""Strict provenance, safe artifact paths, and typed digest roles."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Mapping

from .contracts import DATA_CLASSES, PROVENANCE_SCHEMA
from .errors import ProvenanceError


HEX = frozenset("0123456789abcdef")


def canonical_json(value: Any) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _digest(value: Any, name: str) -> str:
    if not isinstance(value, str) or len(value) != 64 or any(char not in HEX for char in value):
        raise ProvenanceError(f"{name} must be a lowercase SHA-256 digest")
    return value


def _safe_relative(value: Any, name: str) -> str:
    if not isinstance(value, str) or not value:
        raise ProvenanceError(f"{name} must be a non-empty relative path")
    path = Path(value)
    if path.is_absolute() or path.as_posix() != value or any(part in {"", ".", ".."} for part in path.parts):
        raise ProvenanceError(f"{name} must be a safe relative path")
    return path.as_posix()


def validate_provenance(raw: Any) -> dict[str, Any]:
    if not isinstance(raw, Mapping):
        raise ProvenanceError("provenance must be an object")
    value = dict(raw)
    required = {
        "$schema", "provenance_id", "run_id", "data_class", "source_stage",
        "config_sha256", "source_tree_sha256", "schema_versions", "artifacts",
        "artifact_roles", "software", "seeds", "lineage",
    }
    if set(value) != required:
        raise ProvenanceError(f"provenance fields mismatch: {sorted(set(value) ^ required)}")
    if value["$schema"] != PROVENANCE_SCHEMA:
        raise ProvenanceError(f"unsupported provenance schema {value['$schema']!r}")
    for field in ("provenance_id", "run_id", "source_stage"):
        if not isinstance(value[field], str) or not value[field].strip():
            raise ProvenanceError(f"{field} must be non-empty text")
    if value["data_class"] not in DATA_CLASSES:
        raise ProvenanceError("invalid provenance data_class")
    _digest(value["config_sha256"], "config_sha256")
    _digest(value["source_tree_sha256"], "source_tree_sha256")
    versions = value["schema_versions"]
    required_namespaces = {
        "feature", "hazard_model", "passage_event", "provenance",
        "topology_state", "closure_gate", "stage10_admission", "event_timing",
        "closure_evidence", "time_mapping",
    }
    if not isinstance(versions, Mapping) or set(versions) != required_namespaces:
        raise ProvenanceError("schema_versions must name exactly the supported integration namespaces")
    if any(item != 1 or isinstance(item, bool) for item in versions.values()):
        raise ProvenanceError("unsupported integration schema version; v1 is required")
    artifacts = value["artifacts"]
    if not isinstance(artifacts, Mapping) or not artifacts:
        raise ProvenanceError("artifacts must be non-empty")
    for relative, record in artifacts.items():
        _safe_relative(relative, "artifact path")
        if not isinstance(record, Mapping) or set(record) != {"sha256", "bytes"}:
            raise ProvenanceError(f"artifact {relative!r} requires sha256 and bytes")
        _digest(record["sha256"], f"artifact {relative} sha256")
        if not isinstance(record["bytes"], int) or isinstance(record["bytes"], bool) or record["bytes"] < 0:
            raise ProvenanceError(f"artifact {relative} bytes must be non-negative")
    roles = value["artifact_roles"]
    if not isinstance(roles, Mapping) or not {"canonical_config", "source_manifest"} <= set(roles):
        raise ProvenanceError("artifact_roles requires canonical_config and source_manifest")
    for role, relative in roles.items():
        normalized = _safe_relative(relative, f"artifact role {role}")
        if normalized not in artifacts:
            raise ProvenanceError(f"artifact role {role} points outside artifacts")
    if artifacts[roles["canonical_config"]]["sha256"] != value["config_sha256"]:
        raise ProvenanceError("config_sha256 does not match canonical_config artifact")
    software = value["software"]
    if not isinstance(software, Mapping) or not software or not all(
        isinstance(name, str) and name and isinstance(version, str) and version for name, version in software.items()
    ):
        raise ProvenanceError("software names/versions must be non-empty")
    seeds = value["seeds"]
    if not isinstance(seeds, Mapping) or not seeds or not all(
        isinstance(seed, int) and not isinstance(seed, bool) and seed >= 0 for seed in seeds.values()
    ):
        raise ProvenanceError("seeds must contain non-negative integers")
    lineage = value["lineage"]
    fields = {
        "segment_id", "parent_segment_id", "resume_mode",
        "parent_checkpoint_sha256", "parent_rng_state_sha256",
        "terminal_checkpoint_sha256", "terminal_rng_state_sha256",
    }
    if not isinstance(lineage, Mapping) or set(lineage) != fields:
        raise ProvenanceError("lineage fields mismatch")
    if not isinstance(lineage["segment_id"], str) or not lineage["segment_id"]:
        raise ProvenanceError("lineage.segment_id must be non-empty")
    mode = lineage["resume_mode"]
    if mode not in {"fresh", "exact_resume", "portable_restart"}:
        raise ProvenanceError("unsupported lineage.resume_mode")
    if mode == "fresh":
        if any(lineage[name] is not None for name in ("parent_segment_id", "parent_checkpoint_sha256", "parent_rng_state_sha256")):
            raise ProvenanceError("fresh lineage cannot name parent/checkpoint/RNG state")
    else:
        if not isinstance(lineage["parent_segment_id"], str) or not lineage["parent_segment_id"]:
            raise ProvenanceError("resumed lineage requires parent_segment_id")
        _digest(lineage["parent_checkpoint_sha256"], "parent_checkpoint_sha256")
        _digest(lineage["parent_rng_state_sha256"], "parent_rng_state_sha256")
        if not {"parent_checkpoint", "parent_rng_state"} <= set(roles):
            raise ProvenanceError("resumed lineage requires parent_checkpoint and parent_rng_state artifact roles")
        if artifacts[roles["parent_checkpoint"]]["sha256"] != lineage["parent_checkpoint_sha256"]:
            raise ProvenanceError("parent checkpoint digest is not artifact-role covered")
        if artifacts[roles["parent_rng_state"]]["sha256"] != lineage["parent_rng_state_sha256"]:
            raise ProvenanceError("parent RNG state digest is not artifact-role covered")
    terminal_values = (
        lineage["terminal_checkpoint_sha256"], lineage["terminal_rng_state_sha256"],
    )
    if (terminal_values[0] is None) != (terminal_values[1] is None):
        raise ProvenanceError("terminal checkpoint and RNG state digests must be declared together")
    if terminal_values[0] is not None:
        _digest(terminal_values[0], "terminal_checkpoint_sha256")
        _digest(terminal_values[1], "terminal_rng_state_sha256")
        if not {"checkpoint", "rng_state"} <= set(roles):
            raise ProvenanceError("terminal checkpoint/RNG digests require checkpoint and rng_state roles")
        if artifacts[roles["checkpoint"]]["sha256"] != terminal_values[0]:
            raise ProvenanceError("terminal checkpoint digest is not artifact-role covered")
        if artifacts[roles["rng_state"]]["sha256"] != terminal_values[1]:
            raise ProvenanceError("terminal RNG state digest is not artifact-role covered")
    return value


def _contained_file(root: Path, relative: str) -> Path:
    candidate = root / relative
    if candidate.is_symlink() or any(parent.is_symlink() for parent in candidate.parents if parent != root.parent):
        raise ProvenanceError(f"artifact path contains a symlink: {relative}")
    try:
        resolved = candidate.resolve(strict=True)
    except FileNotFoundError as exc:
        raise ProvenanceError(f"artifact is missing: {relative}") from exc
    base = root.resolve(strict=True)
    if not resolved.is_relative_to(base) or not resolved.is_file():
        raise ProvenanceError(f"artifact escapes provenance root: {relative}")
    return resolved


def verify_artifacts(root: str | Path, provenance: Mapping[str, Any]) -> None:
    value = validate_provenance(provenance)
    base = Path(root)
    for relative, expected in value["artifacts"].items():
        path = _contained_file(base, relative)
        if path.stat().st_size != expected["bytes"] or sha256_file(path) != expected["sha256"]:
            raise ProvenanceError(f"artifact integrity mismatch: {relative}")
    manifest_path = _contained_file(base, value["artifact_roles"]["source_manifest"])
    try:
        source_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ProvenanceError(f"invalid source manifest: {exc}") from exc
    if not isinstance(source_manifest, Mapping) or set(source_manifest) != {"schema_version", "files", "tree_sha256"} or source_manifest["schema_version"] != 1:
        raise ProvenanceError("source manifest schema mismatch")
    files = source_manifest["files"]
    if not isinstance(files, Mapping) or not files:
        raise ProvenanceError("source manifest files must be non-empty")
    computed_tree = sha256_bytes(canonical_json(files).encode("utf-8"))
    if source_manifest["tree_sha256"] != computed_tree or value["source_tree_sha256"] != computed_tree:
        raise ProvenanceError("source_tree_sha256 does not match source manifest")
    for relative, expected in files.items():
        normalized = _safe_relative(relative, "source manifest path")
        if normalized not in value["artifacts"] or value["artifacts"][normalized] != expected:
            raise ProvenanceError("source manifest file is not covered by artifacts")


def load_provenance(path: str | Path) -> dict[str, Any]:
    try:
        raw = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ProvenanceError(f"cannot read provenance {path}: {exc}") from exc
    return validate_provenance(raw)


def artifact_records(root: str | Path, relative_paths: list[str]) -> dict[str, dict[str, Any]]:
    base = Path(root)
    records: dict[str, dict[str, Any]] = {}
    for relative in sorted(relative_paths):
        normalized = _safe_relative(relative, "artifact path")
        path = _contained_file(base, normalized)
        records[normalized] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    return records
