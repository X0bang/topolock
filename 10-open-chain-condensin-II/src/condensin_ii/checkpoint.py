"""Transactional motor and OpenMM checkpoint bundles.

The JSON manifest is the commit marker.  Artifacts use content-addressed,
generation-specific names, so an interrupted save cannot make the previous
manifest point at partially replaced files.  Each file is written through a
sibling temporary file, flushed with ``fsync()``, and installed with
``os.replace()``; the containing directory is then flushed as well.

OpenMM's binary Context checkpoint is the exact-resume artifact, but it is
restricted to a compatible OpenMM version and Platform.  The serialized State
XML is a portable restart artifact: it carries positions, velocities, box,
Context parameters, time, and available integrator parameters, but does not
promise restoration of a stochastic integrator's internal RNG stream.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import io
import json
import os
from pathlib import Path
import tempfile
from types import MappingProxyType
from typing import Any, Mapping

import numpy as np
import openmm

from .crossing import CrossingDiagnostics, CrossingEvent
from .motor import MotorConfig, MotorState


CHECKPOINT_SCHEMA_VERSION = 1
PHASE1_CHECKPOINT_SCHEMA_VERSION = 1
_UNSET = object()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _validate_sha256(value: str, field_name: str) -> str:
    if not isinstance(value, str) or len(value) != 64:
        raise ValueError(f"{field_name} must be a lowercase SHA256 hex digest")
    if any(character not in "0123456789abcdef" for character in value):
        raise ValueError(f"{field_name} must be a lowercase SHA256 hex digest")
    return value


def _fsync_directory(directory: Path) -> None:
    flags = os.O_RDONLY
    if hasattr(os, "O_DIRECTORY"):
        flags |= os.O_DIRECTORY
    descriptor = os.open(directory, flags)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def atomic_write_bytes(path: str | Path, data: bytes, *, mode: int = 0o644) -> None:
    """Atomically install ``data`` and make both contents and rename durable."""

    destination = Path(path)
    if not isinstance(data, bytes):
        raise TypeError("atomic_write_bytes data must be bytes")
    destination.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.tmp-",
        dir=destination.parent,
    )
    temporary = Path(temporary_name)
    try:
        os.fchmod(descriptor, mode)
        with os.fdopen(descriptor, "wb") as handle:
            descriptor = -1
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, destination)
        _fsync_directory(destination.parent)
    except Exception:
        if descriptor >= 0:
            os.close(descriptor)
        try:
            temporary.unlink()
        except FileNotFoundError:
            pass
        raise


def atomic_write_text(path: str | Path, text: str, *, mode: int = 0o644) -> None:
    if not isinstance(text, str):
        raise TypeError("atomic_write_text text must be str")
    atomic_write_bytes(path, text.encode("utf-8"), mode=mode)


@dataclass(frozen=True)
class ArtifactMetadata:
    filename: str
    sha256: str
    size_bytes: int
    resume_semantics: str
    exact: bool
    portable: bool
    includes_integrator_rng: bool
    limitation: str

    def validate(self) -> None:
        path = Path(self.filename)
        if path.name != self.filename or self.filename in {"", ".", ".."}:
            raise ValueError("artifact filename must be a plain basename")
        _validate_sha256(self.sha256, f"artifact {self.filename} sha256")
        if not isinstance(self.size_bytes, int) or isinstance(self.size_bytes, bool):
            raise ValueError("artifact size_bytes must be an integer")
        if self.size_bytes < 0:
            raise ValueError("artifact size_bytes must be non-negative")
        if self.resume_semantics not in {
            "exact_resume",
            "portable_restart",
            "motor_state",
            "phase1_progress",
        }:
            raise ValueError("unknown artifact resume_semantics")
        for field_name in ("exact", "portable", "includes_integrator_rng"):
            if not isinstance(getattr(self, field_name), bool):
                raise ValueError(f"artifact {field_name} must be boolean")

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "ArtifactMetadata":
        artifact = cls(**dict(data))
        artifact.validate()
        return artifact


@dataclass(frozen=True)
class CheckpointManifest:
    schema_version: int
    config_sha256: str
    trajectory_sha256: str
    motor_config_sha256: str
    next_update_id: int
    last_committed_event_id: int | None
    openmm_version: str
    platform_name: str
    platform_properties: Mapping[str, str]
    artifacts: Mapping[str, ArtifactMetadata]

    def validate(self) -> None:
        if self.schema_version != CHECKPOINT_SCHEMA_VERSION:
            raise ValueError(
                f"unsupported checkpoint schema_version={self.schema_version}"
            )
        _validate_sha256(self.config_sha256, "config_sha256")
        _validate_sha256(self.trajectory_sha256, "trajectory_sha256")
        _validate_sha256(self.motor_config_sha256, "motor_config_sha256")
        if (
            not isinstance(self.next_update_id, int)
            or isinstance(self.next_update_id, bool)
            or self.next_update_id < 0
        ):
            raise ValueError("next_update_id must be a non-negative integer")
        expected_last = None if self.next_update_id == 0 else self.next_update_id - 1
        if self.last_committed_event_id != expected_last:
            raise ValueError(
                "last_committed_event_id must be next_update_id-1, or None at update 0"
            )
        if not isinstance(self.openmm_version, str) or not self.openmm_version:
            raise ValueError("openmm_version must be a non-empty string")
        if not isinstance(self.platform_name, str) or not self.platform_name:
            raise ValueError("platform_name must be a non-empty string")
        if set(self.artifacts) != {"binary", "portable", "motor"}:
            raise ValueError(
                "checkpoint manifest must contain binary, portable, and motor artifacts"
            )
        semantics = {
            "binary": ("exact_resume", True, False, True),
            "portable": ("portable_restart", False, True, False),
            "motor": ("motor_state", True, True, False),
        }
        filenames: set[str] = set()
        for key, artifact in self.artifacts.items():
            artifact.validate()
            expected = semantics[key]
            observed = (
                artifact.resume_semantics,
                artifact.exact,
                artifact.portable,
                artifact.includes_integrator_rng,
            )
            if observed != expected:
                raise ValueError(f"artifact metadata semantics mismatch for {key}")
            if artifact.filename in filenames:
                raise ValueError("checkpoint artifacts must have distinct filenames")
            filenames.add(artifact.filename)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "config_sha256": self.config_sha256,
            "trajectory_sha256": self.trajectory_sha256,
            "motor_config_sha256": self.motor_config_sha256,
            "next_update_id": self.next_update_id,
            "last_committed_event_id": self.last_committed_event_id,
            "openmm_version": self.openmm_version,
            "platform_name": self.platform_name,
            "platform_properties": dict(sorted(self.platform_properties.items())),
            "artifacts": {
                key: asdict(self.artifacts[key]) for key in sorted(self.artifacts)
            },
        }

    def to_json(self) -> str:
        return json.dumps(
            self.to_dict(),
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=True,
        ) + "\n"

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "CheckpointManifest":
        values = dict(data)
        raw_artifacts = values.get("artifacts")
        if not isinstance(raw_artifacts, dict):
            raise ValueError("checkpoint artifacts must be a JSON object")
        values["artifacts"] = MappingProxyType(
            {
                key: ArtifactMetadata.from_dict(value)
                for key, value in raw_artifacts.items()
            }
        )
        raw_properties = values.get("platform_properties")
        if not isinstance(raw_properties, dict):
            raise ValueError("platform_properties must be a JSON object")
        if not all(
            isinstance(key, str) and isinstance(value, str)
            for key, value in raw_properties.items()
        ):
            raise ValueError("platform_properties keys and values must be strings")
        values["platform_properties"] = MappingProxyType(dict(raw_properties))
        manifest = cls(**values)
        manifest.validate()
        return manifest

    @classmethod
    def from_json(cls, text: str) -> "CheckpointManifest":
        data = json.loads(text)
        if not isinstance(data, dict):
            raise ValueError("checkpoint manifest JSON must contain an object")
        return cls.from_dict(data)


@dataclass(frozen=True)
class LoadedCheckpoint:
    directory: Path
    manifest: CheckpointManifest
    motor_state: MotorState
    binary_checkpoint: bytes
    portable_state_xml: str


@dataclass(frozen=True)
class Phase1Progress:
    """State outside OpenMM that is required for lossless Phase-1 continuation."""

    completed_block: int
    previous_positions_nm: np.ndarray
    saved_positions_nm: np.ndarray
    saved_md_blocks: np.ndarray
    crossing_events: tuple[CrossingEvent, ...]
    crossing_diagnostics: tuple[tuple[int, CrossingDiagnostics], ...]
    initialization_metadata: Mapping[str, Any]
    accumulated_wall_seconds: float
    part_index: int

    def validate(self) -> None:
        if (
            not isinstance(self.completed_block, int)
            or isinstance(self.completed_block, bool)
            or self.completed_block < 0
        ):
            raise ValueError("completed_block must be a non-negative integer")
        previous = np.asarray(self.previous_positions_nm)
        saved = np.asarray(self.saved_positions_nm)
        blocks = np.asarray(self.saved_md_blocks)
        if previous.ndim != 2 or previous.shape[1] != 3 or len(previous) < 2:
            raise ValueError("previous_positions_nm must have shape (n_beads, 3)")
        if saved.ndim != 3 or saved.shape[1:] != previous.shape:
            raise ValueError(
                "saved_positions_nm must have shape (n_frames, n_beads, 3)"
            )
        if not np.isfinite(previous).all() or not np.isfinite(saved).all():
            raise ValueError("Phase-1 checkpoint positions must be finite")
        if blocks.ndim != 1 or blocks.dtype.kind not in "iu" or len(blocks) != len(saved):
            raise ValueError("saved_md_blocks must be one integer per saved frame")
        if len(blocks) < 1 or int(blocks[0]) != 0:
            raise ValueError("saved_md_blocks must begin at block 0")
        if len(blocks) > 1 and np.any(np.diff(blocks) <= 0):
            raise ValueError("saved_md_blocks must be strictly increasing")
        if int(blocks[-1]) != self.completed_block:
            raise ValueError("last saved_md_block must equal completed_block")
        if len(self.crossing_diagnostics) != self.completed_block:
            raise ValueError(
                "crossing diagnostics must cover every completed block interval"
            )
        for expected, (interval, diagnostic) in enumerate(
            self.crossing_diagnostics
        ):
            if interval != expected:
                raise ValueError("crossing diagnostic intervals must be contiguous")
            if diagnostic.candidate_pairs < 0:
                raise ValueError("crossing candidate_pairs must be non-negative")
        for event in self.crossing_events:
            if not 0 <= event.interval_index < self.completed_block:
                raise ValueError("crossing event lies outside completed intervals")
        if not isinstance(self.initialization_metadata, Mapping):
            raise ValueError("initialization_metadata must be a mapping")
        if (
            not isinstance(self.accumulated_wall_seconds, (int, float))
            or isinstance(self.accumulated_wall_seconds, bool)
            or not np.isfinite(self.accumulated_wall_seconds)
            or self.accumulated_wall_seconds < 0
        ):
            raise ValueError("accumulated_wall_seconds must be finite and non-negative")
        if (
            not isinstance(self.part_index, int)
            or isinstance(self.part_index, bool)
            or self.part_index < 0
        ):
            raise ValueError("part_index must be a non-negative integer")


@dataclass(frozen=True)
class Phase1CheckpointManifest:
    """Commit marker for a Phase-1 Context plus project-owned progress state."""

    schema_version: int
    kind: str
    config_sha256: str
    completed_block: int
    saved_frame_count: int
    crossing_interval_count: int
    crossing_event_count: int
    part_index: int
    source_run_name: str
    openmm_version: str
    platform_name: str
    platform_properties: Mapping[str, str]
    artifacts: Mapping[str, ArtifactMetadata]

    def validate(self) -> None:
        if self.schema_version != PHASE1_CHECKPOINT_SCHEMA_VERSION:
            raise ValueError(
                f"unsupported Phase-1 checkpoint schema_version={self.schema_version}"
            )
        if self.kind != "phase1_calibration":
            raise ValueError("unsupported Phase-1 checkpoint kind")
        _validate_sha256(self.config_sha256, "config_sha256")
        integer_fields = (
            ("completed_block", self.completed_block, 0),
            ("saved_frame_count", self.saved_frame_count, 1),
            ("crossing_interval_count", self.crossing_interval_count, 0),
            ("crossing_event_count", self.crossing_event_count, 0),
            ("part_index", self.part_index, 0),
        )
        for name, value, minimum in integer_fields:
            if (
                not isinstance(value, int)
                or isinstance(value, bool)
                or value < minimum
            ):
                raise ValueError(f"{name} must be an integer >= {minimum}")
        if self.crossing_interval_count != self.completed_block:
            raise ValueError("crossing_interval_count must equal completed_block")
        if (
            not isinstance(self.source_run_name, str)
            or Path(self.source_run_name).name != self.source_run_name
            or not self.source_run_name
        ):
            raise ValueError("source_run_name must be a plain basename")
        if not isinstance(self.openmm_version, str) or not self.openmm_version:
            raise ValueError("openmm_version must be non-empty")
        if not isinstance(self.platform_name, str) or not self.platform_name:
            raise ValueError("platform_name must be non-empty")
        if set(self.artifacts) != {"binary", "portable", "progress"}:
            raise ValueError(
                "Phase-1 checkpoint must contain binary, portable, and progress artifacts"
            )
        semantics = {
            "binary": ("exact_resume", True, False, True),
            "portable": ("portable_restart", False, True, False),
            "progress": ("phase1_progress", True, True, False),
        }
        filenames: set[str] = set()
        for key, artifact in self.artifacts.items():
            artifact.validate()
            observed = (
                artifact.resume_semantics,
                artifact.exact,
                artifact.portable,
                artifact.includes_integrator_rng,
            )
            if observed != semantics[key]:
                raise ValueError(f"Phase-1 artifact semantics mismatch for {key}")
            if artifact.filename in filenames:
                raise ValueError("Phase-1 checkpoint artifacts must have distinct filenames")
            filenames.add(artifact.filename)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "kind": self.kind,
            "config_sha256": self.config_sha256,
            "completed_block": self.completed_block,
            "saved_frame_count": self.saved_frame_count,
            "crossing_interval_count": self.crossing_interval_count,
            "crossing_event_count": self.crossing_event_count,
            "part_index": self.part_index,
            "source_run_name": self.source_run_name,
            "openmm_version": self.openmm_version,
            "platform_name": self.platform_name,
            "platform_properties": dict(sorted(self.platform_properties.items())),
            "artifacts": {
                key: asdict(self.artifacts[key]) for key in sorted(self.artifacts)
            },
        }

    def to_json(self) -> str:
        return json.dumps(
            self.to_dict(), sort_keys=True, separators=(",", ":"), ensure_ascii=True
        ) + "\n"

    @classmethod
    def from_json(cls, text: str) -> "Phase1CheckpointManifest":
        data = json.loads(text)
        if not isinstance(data, dict):
            raise ValueError("Phase-1 checkpoint manifest must contain an object")
        values = dict(data)
        raw_artifacts = values.get("artifacts")
        raw_properties = values.get("platform_properties")
        if not isinstance(raw_artifacts, dict) or not isinstance(raw_properties, dict):
            raise ValueError("invalid Phase-1 checkpoint manifest mappings")
        values["artifacts"] = MappingProxyType(
            {key: ArtifactMetadata.from_dict(value) for key, value in raw_artifacts.items()}
        )
        if not all(
            isinstance(key, str) and isinstance(value, str)
            for key, value in raw_properties.items()
        ):
            raise ValueError("platform_properties keys and values must be strings")
        values["platform_properties"] = MappingProxyType(dict(raw_properties))
        manifest = cls(**values)
        manifest.validate()
        return manifest


@dataclass(frozen=True)
class LoadedPhase1Checkpoint:
    directory: Path
    manifest_path: Path
    manifest: Phase1CheckpointManifest
    progress: Phase1Progress
    binary_checkpoint: bytes
    portable_state_xml: str


def _artifact_metadata(
    filename: str,
    data: bytes,
    *,
    resume_semantics: str,
    exact: bool,
    portable: bool,
    includes_integrator_rng: bool,
    limitation: str,
) -> ArtifactMetadata:
    artifact = ArtifactMetadata(
        filename=filename,
        sha256=sha256_bytes(data),
        size_bytes=len(data),
        resume_semantics=resume_semantics,
        exact=exact,
        portable=portable,
        includes_integrator_rng=includes_integrator_rng,
        limitation=limitation,
    )
    artifact.validate()
    return artifact


def _platform_properties(context: openmm.Context) -> dict[str, str]:
    platform = context.getPlatform()
    properties: dict[str, str] = {}
    for name in platform.getPropertyNames():
        try:
            properties[name] = platform.getPropertyValue(context, name)
        except Exception:
            # Some plugins advertise properties that are not readable from a
            # live Context.  Exact restore still records the Platform name.
            continue
    return properties


def save_checkpoint(
    checkpoint_dir: str | Path,
    *,
    context: openmm.Context,
    motor_state: MotorState,
    config_sha256: str,
    trajectory_sha256: str,
    last_committed_event_id: int | None,
    motor_config: MotorConfig,
) -> CheckpointManifest:
    """Durably save an OpenMM+motor checkpoint and commit ``latest.json`` last."""

    directory = Path(checkpoint_dir)
    directory.mkdir(parents=True, exist_ok=True)
    _validate_sha256(config_sha256, "config_sha256")
    _validate_sha256(trajectory_sha256, "trajectory_sha256")
    motor_state.validate(motor_config)
    _validate_sha256(motor_state.config_sha256, "motor_state.config_sha256")
    expected_last = None if motor_state.update_id == 0 else motor_state.update_id - 1
    if last_committed_event_id != expected_last:
        raise ValueError(
            "last_committed_event_id does not match motor_state.update_id"
        )

    binary_data = context.createCheckpoint()
    portable_state = context.getState(
        positions=True,
        velocities=True,
        parameters=True,
        integratorParameters=True,
        enforcePeriodicBox=False,
    )
    portable_data = openmm.XmlSerializer.serialize(portable_state).encode("utf-8")
    motor_data = motor_state.to_json().encode("utf-8")
    generation = f"u{motor_state.update_id:012d}"
    binary_name = f"context.{generation}.{sha256_bytes(binary_data)[:12]}.chk"
    portable_name = f"state.{generation}.{sha256_bytes(portable_data)[:12]}.xml"
    motor_name = f"motor_state.{generation}.{sha256_bytes(motor_data)[:12]}.json"

    artifacts = {
        "binary": _artifact_metadata(
            binary_name,
            binary_data,
            resume_semantics="exact_resume",
            exact=True,
            portable=False,
            includes_integrator_rng=True,
            limitation="requires compatible OpenMM version, Platform, and hardware",
        ),
        "portable": _artifact_metadata(
            portable_name,
            portable_data,
            resume_semantics="portable_restart",
            exact=False,
            portable=True,
            includes_integrator_rng=False,
            limitation="does not preserve a stochastic integrator's internal RNG stream",
        ),
        "motor": _artifact_metadata(
            motor_name,
            motor_data,
            resume_semantics="motor_state",
            exact=True,
            portable=True,
            includes_integrator_rng=False,
            limitation="valid only with the recorded motor config and trajectory hashes",
        ),
    }
    platform = context.getPlatform()
    manifest = CheckpointManifest(
        schema_version=CHECKPOINT_SCHEMA_VERSION,
        config_sha256=config_sha256,
        trajectory_sha256=trajectory_sha256,
        motor_config_sha256=motor_state.config_sha256,
        next_update_id=motor_state.update_id,
        last_committed_event_id=last_committed_event_id,
        openmm_version=openmm.__version__,
        platform_name=platform.getName(),
        platform_properties=MappingProxyType(_platform_properties(context)),
        artifacts=MappingProxyType(artifacts),
    )
    manifest.validate()

    # Unique artifact names keep the old committed generation readable until
    # latest.json is atomically replaced.
    atomic_write_bytes(directory / binary_name, binary_data)
    atomic_write_bytes(directory / portable_name, portable_data)
    atomic_write_bytes(directory / motor_name, motor_data)
    atomic_write_text(directory / "latest.json", manifest.to_json())
    return manifest


def _read_verified_artifact(
    directory: Path,
    artifact: ArtifactMetadata,
) -> bytes:
    path = directory / artifact.filename
    try:
        data = path.read_bytes()
    except FileNotFoundError as exc:
        raise ValueError(f"checkpoint artifact is missing: {artifact.filename}") from exc
    if len(data) != artifact.size_bytes:
        raise ValueError(f"checkpoint artifact size mismatch: {artifact.filename}")
    if sha256_bytes(data) != artifact.sha256:
        raise ValueError(f"checkpoint artifact SHA256 mismatch: {artifact.filename}")
    return data


def load_checkpoint(
    checkpoint_dir: str | Path,
    *,
    expected_config_sha256: str,
    expected_trajectory_sha256: str,
    expected_next_update_id: int | None = None,
    expected_last_committed_event_id: int | None | object = _UNSET,
    motor_config: MotorConfig,
) -> LoadedCheckpoint:
    """Verify all hashes and lineage fields before returning checkpoint bytes."""

    directory = Path(checkpoint_dir)
    try:
        manifest_text = (directory / "latest.json").read_text(encoding="utf-8")
    except FileNotFoundError as exc:
        raise ValueError("checkpoint latest.json is missing") from exc
    manifest = CheckpointManifest.from_json(manifest_text)
    if manifest.config_sha256 != _validate_sha256(
        expected_config_sha256,
        "expected_config_sha256",
    ):
        raise ValueError("checkpoint config SHA256 mismatch")
    if manifest.trajectory_sha256 != _validate_sha256(
        expected_trajectory_sha256,
        "expected_trajectory_sha256",
    ):
        raise ValueError("checkpoint trajectory SHA256 mismatch")
    if (
        expected_next_update_id is not None
        and manifest.next_update_id != expected_next_update_id
    ):
        raise ValueError("checkpoint next_update_id mismatch")
    if (
        expected_last_committed_event_id is not _UNSET
        and manifest.last_committed_event_id
        != expected_last_committed_event_id
    ):
        raise ValueError("checkpoint last_committed_event_id mismatch")

    binary_data = _read_verified_artifact(directory, manifest.artifacts["binary"])
    portable_data = _read_verified_artifact(directory, manifest.artifacts["portable"])
    motor_data = _read_verified_artifact(directory, manifest.artifacts["motor"])
    try:
        motor_text = motor_data.decode("utf-8")
        portable_text = portable_data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("checkpoint text artifact is not valid UTF-8") from exc
    motor_state = MotorState.from_json(motor_text, config=motor_config)
    if motor_state.config_sha256 != manifest.motor_config_sha256:
        raise ValueError("checkpoint motor config SHA256 mismatch")
    if motor_state.update_id != manifest.next_update_id:
        raise ValueError("checkpoint motor state next update mismatch")

    return LoadedCheckpoint(
        directory=directory,
        manifest=manifest,
        motor_state=motor_state,
        binary_checkpoint=binary_data,
        portable_state_xml=portable_text,
    )


def restore_exact(context: openmm.Context, checkpoint: LoadedCheckpoint) -> None:
    """Restore the binary artifact after enforcing exact-resume compatibility."""

    manifest = checkpoint.manifest
    if openmm.__version__ != manifest.openmm_version:
        raise ValueError("exact checkpoint OpenMM version mismatch")
    platform = context.getPlatform()
    if platform.getName() != manifest.platform_name:
        raise ValueError("exact checkpoint Platform mismatch")
    current_properties = _platform_properties(context)
    for name, expected in manifest.platform_properties.items():
        if current_properties.get(name) != expected:
            raise ValueError(f"exact checkpoint Platform property mismatch: {name}")
    context.loadCheckpoint(checkpoint.binary_checkpoint)


def restore_portable(context: openmm.Context, checkpoint: LoadedCheckpoint) -> None:
    """Restore State XML without claiming stochastic-RNG continuation."""

    try:
        state = openmm.XmlSerializer.deserialize(checkpoint.portable_state_xml)
    except Exception as exc:
        raise ValueError("portable OpenMM State XML cannot be deserialized") from exc
    context.setState(state)


def _serialize_phase1_progress(progress: Phase1Progress) -> bytes:
    progress.validate()
    events = progress.crossing_events
    diagnostics = progress.crossing_diagnostics
    metadata = json.dumps(
        dict(progress.initialization_metadata),
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    ).encode("utf-8")
    buffer = io.BytesIO()
    np.savez_compressed(
        buffer,
        completed_block=np.asarray([progress.completed_block], dtype="<i8"),
        previous_positions_nm=np.asarray(progress.previous_positions_nm, dtype="<f8"),
        saved_positions_nm=np.asarray(progress.saved_positions_nm, dtype="<f8"),
        saved_md_blocks=np.asarray(progress.saved_md_blocks, dtype="<i8"),
        event_interval=np.asarray([event.interval_index for event in events], dtype="<i8"),
        event_segment_i=np.asarray([event.segment_i for event in events], dtype="<i8"),
        event_segment_j=np.asarray([event.segment_j for event in events], dtype="<i8"),
        event_fraction=np.asarray([event.fraction for event in events], dtype="<f8"),
        event_sign=np.asarray([event.sign for event in events], dtype="i1"),
        diagnostic_interval=np.asarray(
            [interval for interval, _ in diagnostics], dtype="<i8"
        ),
        diagnostic_candidate_pairs=np.asarray(
            [item.candidate_pairs for _, item in diagnostics], dtype="<i8"
        ),
        diagnostic_minimum_distance_nm=np.asarray(
            [item.minimum_distance_nm for _, item in diagnostics], dtype="<f8"
        ),
        diagnostic_max_bead_displacement_nm=np.asarray(
            [item.max_bead_displacement_nm for _, item in diagnostics], dtype="<f8"
        ),
        diagnostic_max_bond_length_nm=np.asarray(
            [item.max_bond_length_nm for _, item in diagnostics], dtype="<f8"
        ),
        initialization_metadata_utf8=np.frombuffer(metadata, dtype="u1"),
        accumulated_wall_seconds=np.asarray(
            [progress.accumulated_wall_seconds], dtype="<f8"
        ),
        part_index=np.asarray([progress.part_index], dtype="<i8"),
    )
    return buffer.getvalue()


def _one_scalar(array: np.ndarray, name: str) -> Any:
    if array.shape != (1,):
        raise ValueError(f"Phase-1 progress {name} must contain one scalar")
    return array[0].item()


def _deserialize_phase1_progress(data: bytes) -> Phase1Progress:
    expected = {
        "completed_block",
        "previous_positions_nm",
        "saved_positions_nm",
        "saved_md_blocks",
        "event_interval",
        "event_segment_i",
        "event_segment_j",
        "event_fraction",
        "event_sign",
        "diagnostic_interval",
        "diagnostic_candidate_pairs",
        "diagnostic_minimum_distance_nm",
        "diagnostic_max_bead_displacement_nm",
        "diagnostic_max_bond_length_nm",
        "initialization_metadata_utf8",
        "accumulated_wall_seconds",
        "part_index",
    }
    try:
        with np.load(io.BytesIO(data), allow_pickle=False) as archive:
            if set(archive.files) != expected:
                raise ValueError("Phase-1 progress artifact has unexpected arrays")
            arrays = {name: np.asarray(archive[name]) for name in archive.files}
    except (OSError, ValueError) as exc:
        raise ValueError("Phase-1 progress artifact is not a valid safe NPZ") from exc
    integer_names = {
        "completed_block",
        "saved_md_blocks",
        "event_interval",
        "event_segment_i",
        "event_segment_j",
        "event_sign",
        "diagnostic_interval",
        "diagnostic_candidate_pairs",
        "initialization_metadata_utf8",
        "part_index",
    }
    for name in integer_names:
        if arrays[name].dtype.kind not in "iu":
            raise ValueError(f"Phase-1 progress {name} must be integer")
    event_lengths = {
        len(arrays[name])
        for name in (
            "event_interval",
            "event_segment_i",
            "event_segment_j",
            "event_fraction",
            "event_sign",
        )
    }
    diagnostic_lengths = {
        len(arrays[name])
        for name in (
            "diagnostic_interval",
            "diagnostic_candidate_pairs",
            "diagnostic_minimum_distance_nm",
            "diagnostic_max_bead_displacement_nm",
            "diagnostic_max_bond_length_nm",
        )
    }
    if len(event_lengths) != 1 or len(diagnostic_lengths) != 1:
        raise ValueError("Phase-1 progress event/diagnostic arrays disagree in length")
    events = tuple(
        CrossingEvent(
            interval_index=int(interval),
            segment_i=int(segment_i),
            segment_j=int(segment_j),
            fraction=float(fraction),
            sign=int(sign),
        )
        for interval, segment_i, segment_j, fraction, sign in zip(
            arrays["event_interval"],
            arrays["event_segment_i"],
            arrays["event_segment_j"],
            arrays["event_fraction"],
            arrays["event_sign"],
            strict=True,
        )
    )
    diagnostics = tuple(
        (
            int(interval),
            CrossingDiagnostics(
                candidate_pairs=int(candidate_pairs),
                minimum_distance_nm=float(minimum_distance),
                max_bead_displacement_nm=float(max_displacement),
                max_bond_length_nm=float(max_bond_length),
            ),
        )
        for interval, candidate_pairs, minimum_distance, max_displacement, max_bond_length in zip(
            arrays["diagnostic_interval"],
            arrays["diagnostic_candidate_pairs"],
            arrays["diagnostic_minimum_distance_nm"],
            arrays["diagnostic_max_bead_displacement_nm"],
            arrays["diagnostic_max_bond_length_nm"],
            strict=True,
        )
    )
    try:
        metadata_text = arrays["initialization_metadata_utf8"].astype(
            "u1", copy=False
        ).tobytes().decode("utf-8")
        initialization_metadata = json.loads(metadata_text)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError("Phase-1 initialization metadata is invalid UTF-8 JSON") from exc
    progress = Phase1Progress(
        completed_block=int(_one_scalar(arrays["completed_block"], "completed_block")),
        previous_positions_nm=np.asarray(arrays["previous_positions_nm"], dtype=np.float64),
        saved_positions_nm=np.asarray(arrays["saved_positions_nm"], dtype=np.float64),
        saved_md_blocks=np.asarray(arrays["saved_md_blocks"], dtype=np.int64),
        crossing_events=events,
        crossing_diagnostics=diagnostics,
        initialization_metadata=MappingProxyType(dict(initialization_metadata)),
        accumulated_wall_seconds=float(
            _one_scalar(arrays["accumulated_wall_seconds"], "accumulated_wall_seconds")
        ),
        part_index=int(_one_scalar(arrays["part_index"], "part_index")),
    )
    progress.validate()
    return progress


def save_phase1_checkpoint(
    checkpoint_dir: str | Path,
    *,
    context: openmm.Context,
    progress: Phase1Progress,
    config_sha256: str,
    source_run_name: str,
) -> Phase1CheckpointManifest:
    """Commit a Phase-1 exact Context and all non-Context continuation state."""

    progress.validate()
    _validate_sha256(config_sha256, "config_sha256")
    if Path(source_run_name).name != source_run_name or not source_run_name:
        raise ValueError("source_run_name must be a plain basename")
    directory = Path(checkpoint_dir)
    directory.mkdir(parents=True, exist_ok=True)
    binary_data = context.createCheckpoint()
    portable_state = context.getState(
        positions=True,
        velocities=True,
        parameters=True,
        integratorParameters=True,
        enforcePeriodicBox=False,
    )
    portable_data = openmm.XmlSerializer.serialize(portable_state).encode("utf-8")
    progress_data = _serialize_phase1_progress(progress)
    generation = f"b{progress.completed_block:012d}"
    binary_name = f"context.{generation}.{sha256_bytes(binary_data)[:12]}.chk"
    portable_name = f"state.{generation}.{sha256_bytes(portable_data)[:12]}.xml"
    progress_name = f"progress.{generation}.{sha256_bytes(progress_data)[:12]}.npz"
    artifacts = MappingProxyType(
        {
            "binary": _artifact_metadata(
                binary_name,
                binary_data,
                resume_semantics="exact_resume",
                exact=True,
                portable=False,
                includes_integrator_rng=True,
                limitation="requires compatible OpenMM version, Platform, and hardware",
            ),
            "portable": _artifact_metadata(
                portable_name,
                portable_data,
                resume_semantics="portable_restart",
                exact=False,
                portable=True,
                includes_integrator_rng=False,
                limitation="does not preserve a stochastic integrator's internal RNG stream",
            ),
            "progress": _artifact_metadata(
                progress_name,
                progress_data,
                resume_semantics="phase1_progress",
                exact=True,
                portable=True,
                includes_integrator_rng=False,
                limitation="must be paired with the manifest's exact config hash",
            ),
        }
    )
    platform = context.getPlatform()
    manifest = Phase1CheckpointManifest(
        schema_version=PHASE1_CHECKPOINT_SCHEMA_VERSION,
        kind="phase1_calibration",
        config_sha256=config_sha256,
        completed_block=progress.completed_block,
        saved_frame_count=len(progress.saved_md_blocks),
        crossing_interval_count=len(progress.crossing_diagnostics),
        crossing_event_count=len(progress.crossing_events),
        part_index=progress.part_index,
        source_run_name=source_run_name,
        openmm_version=openmm.__version__,
        platform_name=platform.getName(),
        platform_properties=MappingProxyType(_platform_properties(context)),
        artifacts=artifacts,
    )
    manifest.validate()
    atomic_write_bytes(directory / binary_name, binary_data)
    atomic_write_bytes(directory / portable_name, portable_data)
    atomic_write_bytes(directory / progress_name, progress_data)
    generation_manifest = directory / f"manifest.{generation}.json"
    atomic_write_text(generation_manifest, manifest.to_json())
    atomic_write_text(directory / "latest.json", manifest.to_json())
    return manifest


def load_phase1_checkpoint(
    checkpoint_dir: str | Path,
    *,
    expected_config_sha256: str,
) -> LoadedPhase1Checkpoint:
    """Verify a committed Phase-1 checkpoint before returning any state."""

    requested = Path(checkpoint_dir)
    if requested.is_file():
        directory = requested.parent
        manifest_path = requested
    else:
        directory = requested
        if (directory / "checkpoint").is_dir() and not (directory / "latest.json").is_file():
            directory = directory / "checkpoint"
        manifest_path = directory / "latest.json"
    try:
        manifest_text = manifest_path.read_text(encoding="utf-8")
    except FileNotFoundError as exc:
        raise ValueError("Phase-1 checkpoint manifest is missing") from exc
    manifest = Phase1CheckpointManifest.from_json(manifest_text)
    if manifest.config_sha256 != _validate_sha256(
        expected_config_sha256, "expected_config_sha256"
    ):
        raise ValueError("Phase-1 checkpoint config SHA256 mismatch")
    binary_data = _read_verified_artifact(directory, manifest.artifacts["binary"])
    portable_data = _read_verified_artifact(directory, manifest.artifacts["portable"])
    progress_data = _read_verified_artifact(directory, manifest.artifacts["progress"])
    try:
        portable_text = portable_data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("Phase-1 portable State is not valid UTF-8") from exc
    progress = _deserialize_phase1_progress(progress_data)
    if progress.completed_block != manifest.completed_block:
        raise ValueError("Phase-1 checkpoint completed_block mismatch")
    if len(progress.saved_md_blocks) != manifest.saved_frame_count:
        raise ValueError("Phase-1 checkpoint saved_frame_count mismatch")
    if len(progress.crossing_events) != manifest.crossing_event_count:
        raise ValueError("Phase-1 checkpoint crossing_event_count mismatch")
    if progress.part_index != manifest.part_index:
        raise ValueError("Phase-1 checkpoint part_index mismatch")
    return LoadedPhase1Checkpoint(
        directory=directory,
        manifest_path=manifest_path,
        manifest=manifest,
        progress=progress,
        binary_checkpoint=binary_data,
        portable_state_xml=portable_text,
    )


def restore_phase1_exact(
    context: openmm.Context, checkpoint: LoadedPhase1Checkpoint
) -> None:
    """Restore a Phase-1 binary Context after strict compatibility checks."""

    manifest = checkpoint.manifest
    if openmm.__version__ != manifest.openmm_version:
        raise ValueError("exact Phase-1 checkpoint OpenMM version mismatch")
    platform = context.getPlatform()
    if platform.getName() != manifest.platform_name:
        raise ValueError("exact Phase-1 checkpoint Platform mismatch")
    current_properties = _platform_properties(context)
    for name, expected in manifest.platform_properties.items():
        if current_properties.get(name) != expected:
            raise ValueError(f"exact Phase-1 Platform property mismatch: {name}")
    context.loadCheckpoint(checkpoint.binary_checkpoint)
