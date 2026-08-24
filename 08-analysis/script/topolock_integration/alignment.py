"""Strict feature/event alignment and resume continuity."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Mapping, Sequence

from .contracts import MOTOR_STATES, validate_ctd_state, validate_feature_record
from .errors import AlignmentError


def _digest(value: str, name: str) -> None:
    if len(value) != 64 or any(char not in "0123456789abcdef" for char in value):
        raise AlignmentError(f"{name} must be a lowercase SHA-256 digest")


@dataclass(frozen=True)
class ResumeSegment:
    segment_id: str
    parent_segment_id: str | None
    config_sha256: str
    start_md_block: int
    end_md_block: int
    cadence_blocks: int
    first_frame_sha256: str
    last_frame_sha256: str
    terminal_checkpoint_sha256: str
    terminal_rng_state_sha256: str
    parent_checkpoint_sha256: str | None = None
    parent_rng_state_sha256: str | None = None

    def validate(self) -> None:
        if not self.segment_id:
            raise AlignmentError("segment_id must be non-empty")
        if self.start_md_block < 0 or self.end_md_block < self.start_md_block or self.cadence_blocks < 1:
            raise AlignmentError("segment block range/cadence is invalid")
        if (self.end_md_block - self.start_md_block) % self.cadence_blocks:
            raise AlignmentError("segment range is not aligned to cadence")
        for name in (
            "config_sha256", "first_frame_sha256", "last_frame_sha256",
            "terminal_checkpoint_sha256", "terminal_rng_state_sha256",
        ):
            _digest(getattr(self, name), name)
        if self.parent_segment_id is None:
            if self.parent_checkpoint_sha256 is not None or self.parent_rng_state_sha256 is not None:
                raise AlignmentError("fresh segment cannot carry parent checkpoint/RNG hashes")
        else:
            if self.parent_checkpoint_sha256 is None or self.parent_rng_state_sha256 is None:
                raise AlignmentError("resume segment requires checkpoint and RNG hashes")
            _digest(self.parent_checkpoint_sha256, "parent_checkpoint_sha256")
            _digest(self.parent_rng_state_sha256, "parent_rng_state_sha256")


def validate_resume_chain(segments: Sequence[ResumeSegment]) -> tuple[ResumeSegment, ...]:
    if not segments:
        raise AlignmentError("resume chain must contain at least one segment")
    seen: set[str] = set()
    previous: ResumeSegment | None = None
    for segment in segments:
        segment.validate()
        if segment.segment_id in seen:
            raise AlignmentError("duplicate segment_id")
        seen.add(segment.segment_id)
        if previous is None:
            if segment.parent_segment_id is not None:
                raise AlignmentError("first segment cannot name a parent")
        else:
            if segment.parent_segment_id != previous.segment_id:
                raise AlignmentError("resume parent mismatch")
            if segment.config_sha256 != previous.config_sha256 or segment.cadence_blocks != previous.cadence_blocks:
                raise AlignmentError("resume config/cadence mismatch")
            expected = previous.end_md_block + previous.cadence_blocks
            if segment.start_md_block < expected:
                raise AlignmentError("resume overlap is forbidden")
            if segment.start_md_block > expected:
                raise AlignmentError("resume gap is forbidden")
            if segment.parent_checkpoint_sha256 != previous.terminal_checkpoint_sha256:
                raise AlignmentError("resume parent checkpoint does not match previous terminal checkpoint")
            if segment.parent_rng_state_sha256 != previous.terminal_rng_state_sha256:
                raise AlignmentError("resume parent RNG state does not match previous terminal RNG state")
        previous = segment
    return tuple(segments)


def validate_motor_state(raw: Any) -> dict[str, Any]:
    if not isinstance(raw, Mapping) or set(raw) != {"state", "bound", "update_id"}:
        raise AlignmentError("motor state fields mismatch")
    value = dict(raw)
    if value["state"] not in MOTOR_STATES or not isinstance(value["bound"], bool):
        raise AlignmentError("motor state enum/bound is invalid")
    if not isinstance(value["update_id"], int) or isinstance(value["update_id"], bool) or value["update_id"] < 0:
        raise AlignmentError("motor update_id must be non-negative")
    if value["bound"] != (value["state"] not in {"motor_off", "unbound"}):
        raise AlignmentError("motor state/bound combination is invalid")
    return value


def _align_state_events(
    feature_records: Sequence[Mapping[str, Any]],
    events: Sequence[Mapping[str, Any]],
    *,
    initial_state: Mapping[str, Any],
    state_field: str,
    state_validator: Callable[[Any], dict[str, Any]],
    event_name: str,
) -> tuple[dict[str, Any], ...]:
    frames = [validate_feature_record(record) for record in feature_records]
    if not frames:
        raise AlignmentError("feature stream is empty")
    blocks = [item["md_block"] for item in frames]
    if any(right <= left for left, right in zip(blocks, blocks[1:])):
        raise AlignmentError("feature blocks must be strictly increasing")
    identities = {(item["run_id"], item["config_sha256"], item["data_class"], item["provenance_ref"]) for item in frames}
    if len(identities) != 1:
        raise AlignmentError("feature stream mixes run/config/class/provenance")
    run_id, config_sha256, _, _ = next(iter(identities))
    current = state_validator(initial_state)
    normalized: list[dict[str, Any]] = []
    previous_id, previous_block = -1, -1
    for raw in events:
        required = {"event_id", "event_effective_md_block", "config_sha256", "run_id", "state_after"}
        if not isinstance(raw, Mapping) or set(raw) != required:
            raise AlignmentError(f"{event_name} event fields mismatch")
        event = dict(raw)
        if event["event_id"] != previous_id + 1:
            raise AlignmentError(f"{event_name} event ids must be contiguous from zero")
        block = event["event_effective_md_block"]
        if not isinstance(block, int) or isinstance(block, bool) or block <= previous_block:
            raise AlignmentError(f"{event_name} effective blocks must be strictly increasing")
        if event["run_id"] != run_id or event["config_sha256"] != config_sha256:
            raise AlignmentError(f"{event_name} event run/config mismatch")
        event["state_after"] = state_validator(event["state_after"])
        normalized.append(event)
        previous_id, previous_block = event["event_id"], block
    if normalized and (normalized[0]["event_effective_md_block"] < blocks[0] or normalized[-1]["event_effective_md_block"] > blocks[-1]):
        raise AlignmentError(f"{event_name} event lies outside feature range")
    aligned, cursor = [], 0
    latest_id: int | None = None
    for frame in frames:
        while cursor < len(normalized) and normalized[cursor]["event_effective_md_block"] <= frame["md_block"]:
            current = normalized[cursor]["state_after"]
            latest_id = normalized[cursor]["event_id"]
            cursor += 1
        if frame[state_field] != current:
            raise AlignmentError(f"aligned {event_name} state disagrees with feature frame")
        aligned.append({"feature": frame, f"latest_{event_name}_event_id": latest_id, f"{event_name}_state_after": dict(current)})
    if cursor != len(normalized):
        raise AlignmentError(f"not all {event_name} events were consumed")
    return tuple(aligned)


def align_motor_events_to_frames(
    feature_records: Sequence[Mapping[str, Any]], motor_events: Sequence[Mapping[str, Any]],
    *, initial_motor_state: Mapping[str, Any],
) -> tuple[dict[str, Any], ...]:
    """Align explicit effective blocks; never infer offset from event_id."""

    return _align_state_events(
        feature_records, motor_events, initial_state=initial_motor_state,
        state_field="motor_state", state_validator=validate_motor_state, event_name="motor",
    )


def align_ctd_events_to_frames(
    feature_records: Sequence[Mapping[str, Any]], ctd_events: Sequence[Mapping[str, Any]],
    *, initial_ctd_state: Mapping[str, Any],
) -> tuple[dict[str, Any], ...]:
    return _align_state_events(
        feature_records, ctd_events, initial_state=initial_ctd_state,
        state_field="ctd_state", state_validator=validate_ctd_state, event_name="ctd",
    )
