"""Deterministic one-dimensional condensin-II motor state machine.

The module deliberately has no NumPy, OpenMM, or polychrom dependency.  A
``MotorConfig`` is immutable, ``MotorState`` is a complete checkpoint, and a
transition is committed as one ``MotorEvent``.  This makes a precomputed motor
trajectory independent of the later 3D polymer simulation.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from enum import Enum
import csv
import hashlib
import io
import json
from typing import Any, Iterable, Mapping, Sequence


SCHEMA_VERSION = 1
_UINT64_MASK = (1 << 64) - 1


class MotorMode(str, Enum):
    ONE_SIDED_LEFT = "one_sided_left"
    ONE_SIDED_RIGHT = "one_sided_right"
    TWO_SIDED = "two_sided"
    MIXED = "mixed"


class MotorStatus(str, Enum):
    ACTIVE = "active"
    ENDPOINT_STOPPED = "endpoint_stopped"
    UNBOUND = "unbound"


class EventType(str, Enum):
    STEP = "step"
    ENDPOINT_STOP = "endpoint_stop"
    UNBIND = "unbind"


class RemainderSide(str, Enum):
    LEFT = "left"
    RIGHT = "right"


def _canonical_json(data: Mapping[str, Any]) -> str:
    return json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def _coerce_enum(value: Any, enum_type: type[Enum], field_name: str) -> Enum:
    try:
        return enum_type(value)
    except (TypeError, ValueError) as exc:
        choices = ", ".join(repr(item.value) for item in enum_type)
        raise ValueError(f"{field_name} must be one of: {choices}") from exc


@dataclass(frozen=True)
class MotorConfig:
    """Immutable rules for one motor residence.

    ``total_step_beads`` is the total contour intake per update.  For odd
    two-sided steps, the extra bead alternates between the two arms.  A mixed
    motor selects its residence-long mode once at initialization.
    """

    n_beads: int
    initial_left: int
    initial_right: int
    mode: MotorMode | str
    total_step_beads: int = 1
    endpoint_guard_beads: int = 0
    unbind_after_updates: int | None = None
    two_sided_fraction: float = 0.5
    one_sided_left_fraction: float = 0.5
    seed: int = 0
    endpoint_policy: str = "stop_before_guard"
    schema_version: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        object.__setattr__(self, "mode", _coerce_enum(self.mode, MotorMode, "mode"))
        self.validate()

    @property
    def minimum_left(self) -> int:
        return self.endpoint_guard_beads

    @property
    def maximum_right(self) -> int:
        return self.n_beads - 1 - self.endpoint_guard_beads

    def validate(self) -> None:
        if self.schema_version != SCHEMA_VERSION:
            raise ValueError(f"unsupported MotorConfig schema_version={self.schema_version}")
        if not isinstance(self.n_beads, int) or isinstance(self.n_beads, bool) or self.n_beads < 2:
            raise ValueError("n_beads must be an integer >= 2")
        if (
            not isinstance(self.total_step_beads, int)
            or isinstance(self.total_step_beads, bool)
            or self.total_step_beads <= 0
        ):
            raise ValueError("total_step_beads must be a positive integer")
        if (
            not isinstance(self.endpoint_guard_beads, int)
            or isinstance(self.endpoint_guard_beads, bool)
            or self.endpoint_guard_beads < 0
        ):
            raise ValueError("endpoint_guard_beads must be a non-negative integer")
        if not isinstance(self.initial_left, int) or isinstance(self.initial_left, bool):
            raise ValueError("initial_left must be an integer")
        if not isinstance(self.initial_right, int) or isinstance(self.initial_right, bool):
            raise ValueError("initial_right must be an integer")
        if self.minimum_left >= self.maximum_right:
            raise ValueError("endpoint guards leave no room for a loop")
        if not (self.minimum_left <= self.initial_left < self.initial_right <= self.maximum_right):
            raise ValueError("initial anchors must satisfy guard <= left < right <= N-1-guard")
        if self.unbind_after_updates is not None:
            if (
                not isinstance(self.unbind_after_updates, int)
                or isinstance(self.unbind_after_updates, bool)
                or self.unbind_after_updates < 0
            ):
                raise ValueError("unbind_after_updates must be None or a non-negative integer")
        if not 0.0 <= self.two_sided_fraction <= 1.0:
            raise ValueError("two_sided_fraction must lie in [0, 1]")
        if not 0.0 <= self.one_sided_left_fraction <= 1.0:
            raise ValueError("one_sided_left_fraction must lie in [0, 1]")
        if isinstance(self.seed, bool) or not isinstance(self.seed, int) or self.seed < 0:
            raise ValueError("seed must be a non-negative integer")
        if self.endpoint_policy != "stop_before_guard":
            raise ValueError("v0 supports only endpoint_policy='stop_before_guard'")

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["mode"] = self.mode.value
        return data

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "MotorConfig":
        return cls(**dict(data))

    def to_json(self) -> str:
        return _canonical_json(self.to_dict()) + "\n"

    @classmethod
    def from_json(cls, text: str) -> "MotorConfig":
        data = json.loads(text)
        if not isinstance(data, dict):
            raise ValueError("MotorConfig JSON must contain an object")
        return cls.from_dict(data)

    @property
    def sha256(self) -> str:
        return hashlib.sha256(_canonical_json(self.to_dict()).encode("utf-8")).hexdigest()


@dataclass(frozen=True)
class MotorState:
    """Complete, JSON-safe motor checkpoint.

    ``update_id`` is the id of the next transition. ``age_updates`` counts
    committed extrusion steps and therefore excludes terminal stop/unbind
    events.
    """

    config_sha256: str
    n_beads: int
    left: int
    right: int
    selected_mode: MotorMode | str
    bound: bool
    status: MotorStatus | str
    age_updates: int
    update_id: int
    remainder_side: RemainderSide | str
    rng_algorithm: str
    rng_state: int
    stop_reason: str | None = None
    schema_version: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        object.__setattr__(
            self, "selected_mode", _coerce_enum(self.selected_mode, MotorMode, "selected_mode")
        )
        object.__setattr__(self, "status", _coerce_enum(self.status, MotorStatus, "status"))
        object.__setattr__(
            self,
            "remainder_side",
            _coerce_enum(self.remainder_side, RemainderSide, "remainder_side"),
        )

    @property
    def loop_length(self) -> int:
        return self.right - self.left

    @property
    def terminal(self) -> bool:
        return self.status is not MotorStatus.ACTIVE

    def validate(self, config: MotorConfig) -> None:
        if self.schema_version != SCHEMA_VERSION:
            raise ValueError(f"unsupported MotorState schema_version={self.schema_version}")
        if self.config_sha256 != config.sha256:
            raise ValueError("motor state does not belong to this MotorConfig")
        if self.n_beads != config.n_beads:
            raise ValueError("motor state n_beads does not match MotorConfig")
        if self.selected_mode is MotorMode.MIXED:
            raise ValueError("selected_mode must be a concrete residence-long mode")
        if config.mode is not MotorMode.MIXED and self.selected_mode is not config.mode:
            raise ValueError("selected_mode does not match the explicit MotorConfig mode")
        for field_name in ("n_beads", "left", "right", "age_updates", "update_id"):
            value = getattr(self, field_name)
            if not isinstance(value, int) or isinstance(value, bool):
                raise ValueError(f"{field_name} must be an integer")
        if not (config.minimum_left <= self.left < self.right <= config.maximum_right):
            raise ValueError("motor state anchors violate ordering or endpoint guards")
        if self.age_updates < 0:
            raise ValueError("age_updates must be a non-negative integer")
        if self.update_id < 0:
            raise ValueError("update_id must be a non-negative integer")
        if self.age_updates > self.update_id:
            raise ValueError("age_updates cannot exceed update_id")
        if self.rng_algorithm != "splitmix64-v1":
            raise ValueError(f"unsupported rng_algorithm={self.rng_algorithm!r}")
        if (
            not isinstance(self.rng_state, int)
            or isinstance(self.rng_state, bool)
            or not 0 <= self.rng_state <= _UINT64_MASK
        ):
            raise ValueError("rng_state must be an unsigned 64-bit integer")
        if not isinstance(self.bound, bool):
            raise ValueError("bound must be a boolean")
        if self.status is MotorStatus.UNBOUND and self.bound:
            raise ValueError("unbound motor state cannot have bound=True")
        if self.status is not MotorStatus.UNBOUND and not self.bound:
            raise ValueError("only an unbound motor may have bound=False")
        if self.status is MotorStatus.ACTIVE and self.stop_reason is not None:
            raise ValueError("active motor cannot have stop_reason")
        if self.status is not MotorStatus.ACTIVE and not self.stop_reason:
            raise ValueError("terminal motor state must record stop_reason")

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["selected_mode"] = self.selected_mode.value
        data["status"] = self.status.value
        data["remainder_side"] = self.remainder_side.value
        return data

    @classmethod
    def from_dict(
        cls, data: Mapping[str, Any], *, config: MotorConfig | None = None
    ) -> "MotorState":
        state = cls(**dict(data))
        if config is not None:
            state.validate(config)
        return state

    def to_json(self) -> str:
        return _canonical_json(self.to_dict()) + "\n"

    @classmethod
    def from_json(cls, text: str, *, config: MotorConfig | None = None) -> "MotorState":
        data = json.loads(text)
        if not isinstance(data, dict):
            raise ValueError("MotorState JSON must contain an object")
        return cls.from_dict(data, config=config)


@dataclass(frozen=True)
class MotorEvent:
    schema_version: int
    event_id: int
    event_type: EventType | str
    selected_mode: MotorMode | str
    old_left: int
    old_right: int
    new_left: int
    new_right: int
    left_intake: int
    right_intake: int
    total_intake: int
    loop_length: int
    bound: bool
    status: MotorStatus | str
    remainder_side: RemainderSide | str
    reason: str | None
    rng_state: int

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "event_type",
            _coerce_enum(self.event_type, EventType, "event_type"),
        )
        object.__setattr__(
            self, "selected_mode", _coerce_enum(self.selected_mode, MotorMode, "selected_mode")
        )
        object.__setattr__(self, "status", _coerce_enum(self.status, MotorStatus, "status"))
        object.__setattr__(
            self,
            "remainder_side",
            _coerce_enum(self.remainder_side, RemainderSide, "remainder_side"),
        )

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        for field in ("event_type", "selected_mode", "status", "remainder_side"):
            data[field] = getattr(self, field).value
        return data

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "MotorEvent":
        return cls(**dict(data))


@dataclass(frozen=True)
class Transition:
    state: MotorState
    event: MotorEvent | None


@dataclass(frozen=True)
class MotorTrajectory:
    initial_state: MotorState
    final_state: MotorState
    states: tuple[MotorState, ...]
    events: tuple[MotorEvent, ...]

    @property
    def anchor_pairs(self) -> tuple[tuple[int, int], ...]:
        return tuple((state.left, state.right) for state in self.states)

    @property
    def unique_anchor_pairs(self) -> tuple[tuple[int, int], ...]:
        return tuple(sorted(set(self.anchor_pairs)))


class _SplitMix64:
    """Tiny versioned RNG whose checkpoint is one unsigned integer."""

    def __init__(self, state: int):
        self.state = state & _UINT64_MASK

    def next_uint64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & _UINT64_MASK
        value = self.state
        value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & _UINT64_MASK
        value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & _UINT64_MASK
        return (value ^ (value >> 31)) & _UINT64_MASK

    def random(self) -> float:
        return self.next_uint64() / float(1 << 64)


def initial_state(config: MotorConfig) -> MotorState:
    """Create the load state and select a concrete mode for a mixed motor."""

    config.validate()
    rng = _SplitMix64(config.seed)
    selected_mode = config.mode
    if selected_mode is MotorMode.MIXED:
        if rng.random() < config.two_sided_fraction:
            selected_mode = MotorMode.TWO_SIDED
        elif rng.random() < config.one_sided_left_fraction:
            selected_mode = MotorMode.ONE_SIDED_LEFT
        else:
            selected_mode = MotorMode.ONE_SIDED_RIGHT
    state = MotorState(
        config_sha256=config.sha256,
        n_beads=config.n_beads,
        left=config.initial_left,
        right=config.initial_right,
        selected_mode=selected_mode,
        bound=True,
        status=MotorStatus.ACTIVE,
        age_updates=0,
        update_id=0,
        remainder_side=RemainderSide.LEFT,
        rng_algorithm="splitmix64-v1",
        rng_state=rng.state,
    )
    state.validate(config)
    return state


def _intake_for_step(state: MotorState, config: MotorConfig) -> tuple[int, int, RemainderSide]:
    step = config.total_step_beads
    if state.selected_mode is MotorMode.ONE_SIDED_LEFT:
        return step, 0, state.remainder_side
    if state.selected_mode is MotorMode.ONE_SIDED_RIGHT:
        return 0, step, state.remainder_side
    if state.selected_mode is not MotorMode.TWO_SIDED:
        raise AssertionError(f"unexpected selected mode: {state.selected_mode}")

    each, odd = divmod(step, 2)
    left_intake = each
    right_intake = each
    next_side = state.remainder_side
    if odd:
        if state.remainder_side is RemainderSide.LEFT:
            left_intake += 1
            next_side = RemainderSide.RIGHT
        else:
            right_intake += 1
            next_side = RemainderSide.LEFT
    return left_intake, right_intake, next_side


def advance(config: MotorConfig, state: MotorState) -> Transition:
    """Advance one motor update.

    Terminal states are idempotent: they return unchanged with ``event=None``.
    Endpoint steps are all-or-nothing, so a two-sided motor never silently
    degrades to one-sided motion at a boundary.
    """

    state.validate(config)
    if state.terminal:
        return Transition(state=state, event=None)

    if (
        config.unbind_after_updates is not None
        and state.age_updates >= config.unbind_after_updates
    ):
        new_state = replace(
            state,
            bound=False,
            status=MotorStatus.UNBOUND,
            update_id=state.update_id + 1,
            stop_reason="scheduled_unbind",
        )
        event = _make_event(
            old=state,
            new=new_state,
            event_type=EventType.UNBIND,
            left_intake=0,
            right_intake=0,
            reason="scheduled_unbind",
        )
        return Transition(state=new_state, event=event)

    left_intake, right_intake, next_remainder = _intake_for_step(state, config)
    new_left = state.left - left_intake
    new_right = state.right + right_intake
    if new_left < config.minimum_left or new_right > config.maximum_right:
        new_state = replace(
            state,
            status=MotorStatus.ENDPOINT_STOPPED,
            update_id=state.update_id + 1,
            stop_reason="endpoint_guard",
        )
        event = _make_event(
            old=state,
            new=new_state,
            event_type=EventType.ENDPOINT_STOP,
            left_intake=0,
            right_intake=0,
            reason="endpoint_guard",
        )
        return Transition(state=new_state, event=event)

    new_state = replace(
        state,
        left=new_left,
        right=new_right,
        age_updates=state.age_updates + 1,
        update_id=state.update_id + 1,
        remainder_side=next_remainder,
    )
    event = _make_event(
        old=state,
        new=new_state,
        event_type=EventType.STEP,
        left_intake=left_intake,
        right_intake=right_intake,
        reason=None,
    )
    return Transition(state=new_state, event=event)


def _make_event(
    *,
    old: MotorState,
    new: MotorState,
    event_type: EventType,
    left_intake: int,
    right_intake: int,
    reason: str | None,
) -> MotorEvent:
    return MotorEvent(
        schema_version=SCHEMA_VERSION,
        event_id=old.update_id,
        event_type=event_type,
        selected_mode=new.selected_mode,
        old_left=old.left,
        old_right=old.right,
        new_left=new.left,
        new_right=new.right,
        left_intake=left_intake,
        right_intake=right_intake,
        total_intake=left_intake + right_intake,
        loop_length=new.loop_length,
        bound=new.bound,
        status=new.status,
        remainder_side=new.remainder_side,
        reason=reason,
        rng_state=new.rng_state,
    )


def precompute(
    config: MotorConfig,
    *,
    state: MotorState | None = None,
    max_events: int | None = None,
) -> MotorTrajectory:
    """Generate transitions until terminal or until ``max_events`` commits.

    Passing a deserialized state resumes generation.  The default safety bound
    is deliberately finite even though every v0 mode moves monotonically toward
    an endpoint.
    """

    if max_events is not None:
        if isinstance(max_events, bool) or max_events < 0:
            raise ValueError("max_events must be None or a non-negative integer")
        event_limit = max_events
    else:
        event_limit = 2 * config.n_beads + 4

    current = initial_state(config) if state is None else state
    current.validate(config)
    start = current
    states = [current]
    events: list[MotorEvent] = []
    while not current.terminal and len(events) < event_limit:
        transition = advance(config, current)
        if transition.event is None:
            break
        current = transition.state
        states.append(current)
        events.append(transition.event)

    if max_events is None and not current.terminal:
        raise RuntimeError("motor did not terminate within the derived safety bound")
    return MotorTrajectory(
        initial_state=start,
        final_state=current,
        states=tuple(states),
        events=tuple(events),
    )


_EVENT_FIELDS = (
    "schema_version",
    "event_id",
    "event_type",
    "selected_mode",
    "old_left",
    "old_right",
    "new_left",
    "new_right",
    "left_intake",
    "right_intake",
    "total_intake",
    "loop_length",
    "bound",
    "status",
    "remainder_side",
    "reason",
    "rng_state",
)
_EVENT_INT_FIELDS = {
    "schema_version",
    "event_id",
    "old_left",
    "old_right",
    "new_left",
    "new_right",
    "left_intake",
    "right_intake",
    "total_intake",
    "loop_length",
    "rng_state",
}


def events_to_jsonl(events: Iterable[MotorEvent]) -> str:
    return "".join(_canonical_json(event.to_dict()) + "\n" for event in events)


def events_from_jsonl(text: str) -> tuple[MotorEvent, ...]:
    parsed: list[MotorEvent] = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        data = json.loads(line)
        if not isinstance(data, dict):
            raise ValueError(f"event JSONL line {line_number} must contain an object")
        parsed.append(MotorEvent.from_dict(data))
    return tuple(parsed)


def events_to_tsv(events: Iterable[MotorEvent]) -> str:
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=_EVENT_FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for event in events:
        row = event.to_dict()
        row["bound"] = "1" if event.bound else "0"
        row["reason"] = "" if event.reason is None else event.reason
        writer.writerow(row)
    return stream.getvalue()


def events_from_tsv(text: str) -> tuple[MotorEvent, ...]:
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    if tuple(reader.fieldnames or ()) != _EVENT_FIELDS:
        raise ValueError("motor event TSV header does not match schema v1")
    parsed: list[MotorEvent] = []
    for row in reader:
        data: dict[str, Any] = dict(row)
        for field in _EVENT_INT_FIELDS:
            data[field] = int(data[field])
        if data["bound"] not in {"0", "1"}:
            raise ValueError("bound must be encoded as 0 or 1")
        data["bound"] = data["bound"] == "1"
        data["reason"] = data["reason"] or None
        parsed.append(MotorEvent.from_dict(data))
    return tuple(parsed)


def verify_event_chain(
    config: MotorConfig,
    start_state: MotorState,
    events: Sequence[MotorEvent],
) -> MotorState:
    """Replay an event log and reject gaps, duplication, or altered events."""

    state = start_state
    state.validate(config)
    for event in events:
        transition = advance(config, state)
        if transition.event is None:
            raise ValueError("event log continues after a terminal motor state")
        if transition.event != event:
            raise ValueError(f"event log diverges at event_id={state.update_id}")
        state = transition.state
    return state
