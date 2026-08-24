"""Read-only Level-1 reference and recorded-ring replay hooks.

``P_create``, ``P_remove`` and ``B_topo`` are closed-ring regression
observables. Every object returned here is marked reference-only: none of
these values is a runtime transition probability or an input to ``nu_pass``.
"""

from __future__ import annotations

import csv
from collections import OrderedDict
import math
from pathlib import Path
from typing import Any, Iterable, Mapping

from .errors import ContractError


DENSITY_COLUMNS = {
    "phi",
    "n_pass",
    "n_create",
    "n_remove",
    "n_pass_from_unknot",
    "n_pass_from_knot",
    "P_create",
    "P_remove",
    "B_topo",
}
CTD_COLUMNS = {
    "line",
    "axis1_name",
    "axis1",
    "axis2_name",
    "axis2",
    "n",
    "n_endpoint",
    "p_endpoint",
}
PASSAGE_COLUMNS = {"step_prev", "step_curr", "i", "j", "s", "sign"}
TOPOLOGY_COLUMNS = {"step", "label"}

REFERENCE_ROLE = "level1_regression_reference_only"
_UNKNOT_LABELS = frozenset({"un", "unknot", "0_1", "0.1", "01", "u"})
_IDENTITY_TOLERANCE = 1.0e-12


def _reference_metadata(source: str) -> dict[str, Any]:
    return {
        "role": REFERENCE_ROLE,
        "source": source,
        "runtime_transition_allowed": False,
    }


def _read_tsv(path: str | Path, required: set[str]) -> list[dict[str, str]]:
    source = Path(path)
    try:
        handle = source.open(encoding="utf-8", newline="")
    except OSError as exc:
        raise ContractError(f"cannot read reference table {source}: {exc}") from exc
    with handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not required <= set(reader.fieldnames):
            raise ContractError(f"reference table {source} is missing required columns")
        rows = list(reader)
    if not rows:
        raise ContractError(f"reference table {source} is empty")
    for number, row in enumerate(rows, start=2):
        if None in row or any(row.get(name) is None for name in required):
            raise ContractError(f"reference table {source} has a malformed row at line {number}")
    return rows


def _read_recorded_tsv(path: str | Path, required: set[str]) -> list[dict[str, str]]:
    """Read driver tables whose real header is normally prefixed with ``#``."""

    source = Path(path)
    try:
        lines = source.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise ContractError(f"cannot read recorded ring table {source}: {exc}") from exc
    header: list[str] | None = None
    data: list[str] = []
    for raw in lines:
        stripped = raw.strip()
        if not stripped:
            continue
        candidate = stripped[1:].strip() if stripped.startswith("#") else stripped
        fields = candidate.split("\t")
        if header is None and required <= set(fields):
            header = fields
            continue
        if not stripped.startswith("#"):
            if header is None:
                raise ContractError(f"recorded ring table {source} has data before its header")
            data.append(raw)
    if header is None:
        raise ContractError(f"recorded ring table {source} is missing required columns")
    reader = csv.DictReader(["\t".join(header), *data], delimiter="\t")
    rows = list(reader)
    for number, row in enumerate(rows, start=1):
        if None in row or any(row.get(name) in {None, ""} for name in required):
            raise ContractError(f"recorded ring table {source} has malformed data row {number}")
    return rows


def _finite_float(text: str, name: str, *, minimum: float | None = None) -> float:
    try:
        value = float(text)
    except (TypeError, ValueError) as exc:
        raise ContractError(f"{name} must be numeric") from exc
    if not math.isfinite(value):
        raise ContractError(f"{name} must be finite")
    if minimum is not None and value < minimum:
        raise ContractError(f"{name} must be >= {minimum}")
    return value


def _count(text: str, name: str, *, minimum: int = 0) -> int:
    value = _finite_float(text, name)
    integer = int(value)
    if value != integer or integer < minimum:
        raise ContractError(f"{name} must be an integer >= {minimum}")
    return integer


def _probability_or_nan(text: str, name: str) -> float:
    try:
        value = float(text)
    except (TypeError, ValueError) as exc:
        raise ContractError(f"{name} must be a probability or nan") from exc
    if math.isnan(value):
        return value
    if not math.isfinite(value) or not 0.0 <= value <= 1.0:
        raise ContractError(f"{name} must lie in [0,1] or be nan")
    return value


def _require_close(observed: float, expected: float, name: str) -> None:
    if not math.isclose(observed, expected, rel_tol=_IDENTITY_TOLERANCE, abs_tol=_IDENTITY_TOLERANCE):
        raise ContractError(f"{name}={observed} violates the count identity; expected {expected}")


def _validate_density_metrics(record: Mapping[str, Any]) -> None:
    n_pass = record["n_pass"]
    n_create = record["n_create"]
    n_remove = record["n_remove"]
    from_unknot = record["n_pass_from_unknot"]
    from_knot = record["n_pass_from_knot"]
    if n_pass != from_unknot + from_knot:
        raise ContractError("n_pass must equal n_pass_from_unknot + n_pass_from_knot")
    if n_create > from_unknot:
        raise ContractError("n_create cannot exceed n_pass_from_unknot")
    if n_remove > from_knot:
        raise ContractError("n_remove cannot exceed n_pass_from_knot")

    expected_create = n_create / from_unknot if from_unknot else math.nan
    expected_remove = n_remove / from_knot if from_knot else math.nan
    for name, observed, expected in (
        ("P_create", record["P_create"], expected_create),
        ("P_remove", record["P_remove"], expected_remove),
    ):
        if math.isnan(expected):
            if not math.isnan(observed):
                raise ContractError(f"{name} must be nan when its state-conditioned denominator is zero")
        elif math.isnan(observed):
            raise ContractError(f"{name} cannot be nan when its denominator is non-zero")
        else:
            _require_close(observed, expected, name)

    expected_b = expected_create - expected_remove
    observed_b = record["B_topo"]
    if math.isnan(expected_b):
        if not math.isnan(observed_b):
            raise ContractError("B_topo must be nan when either conditional probability is unavailable")
    else:
        if not math.isfinite(observed_b) or not -1.0 <= observed_b <= 1.0:
            raise ContractError("B_topo must lie in [-1,1]")
        _require_close(observed_b, expected_b, "B_topo")


def load_density_reference(path: str | Path) -> tuple[dict[str, Any], ...]:
    """Load and validate a closed-ring H1 table for regression use only."""

    rows = _read_tsv(path, DENSITY_COLUMNS)
    result: list[dict[str, Any]] = []
    for index, row in enumerate(rows, start=1):
        converted: dict[str, Any] = _reference_metadata("03-H1-density")
        converted["phi"] = _finite_float(row["phi"], f"row {index} phi", minimum=0.0)
        for name in (
            "n_pass",
            "n_create",
            "n_remove",
            "n_pass_from_unknot",
            "n_pass_from_knot",
        ):
            converted[name] = _count(row[name], f"row {index} {name}")
        converted["P_create"] = _probability_or_nan(row["P_create"], f"row {index} P_create")
        converted["P_remove"] = _probability_or_nan(row["P_remove"], f"row {index} P_remove")
        try:
            converted["B_topo"] = float(row["B_topo"])
        except (TypeError, ValueError) as exc:
            raise ContractError(f"row {index} B_topo must be numeric or nan") from exc
        _validate_density_metrics(converted)
        result.append(converted)
    return tuple(result)


def load_ctd_endpoint_reference(path: str | Path) -> tuple[dict[str, Any], ...]:
    """Load CTD endpoint summaries without erasing their incompatible axes."""

    rows = _read_tsv(path, CTD_COLUMNS)
    result: list[dict[str, Any]] = []
    allowed_axes = {
        "explicit-particles": ("N_prot", "eps_P"),
        "implicit-spring": ("N_bridge", "k_off"),
    }
    for index, row in enumerate(rows, start=1):
        line = row["line"]
        if line not in allowed_axes or (row["axis1_name"], row["axis2_name"]) != allowed_axes[line]:
            raise ContractError("CTD line/axis semantics are incompatible or mixed")
        n = _count(row["n"], f"row {index} n", minimum=1)
        n_endpoint = _count(row["n_endpoint"], f"row {index} n_endpoint")
        if n_endpoint > n:
            raise ContractError("n_endpoint cannot exceed n")
        p_endpoint = _probability_or_nan(row["p_endpoint"], f"row {index} p_endpoint")
        if math.isnan(p_endpoint):
            raise ContractError("p_endpoint cannot be nan when n is positive")
        _require_close(p_endpoint, n_endpoint / n, "p_endpoint")
        converted = _reference_metadata("04-exp2-ctd")
        converted.update(
            {
                "line": line,
                "axis1_name": row["axis1_name"],
                "axis1": _finite_float(row["axis1"], f"row {index} axis1", minimum=0.0),
                "axis2_name": row["axis2_name"],
                "axis2": _finite_float(row["axis2"], f"row {index} axis2", minimum=0.0),
                "n": n,
                "n_endpoint": n_endpoint,
                "p_endpoint": p_endpoint,
            }
        )
        result.append(converted)
    return tuple(result)


def _is_unknot(label: Any) -> bool:
    if not isinstance(label, str) or not label.strip():
        raise ContractError("ring topology label must be non-empty text")
    return label.strip().lower() in _UNKNOT_LABELS


def aggregate_ring_replay(outcomes: Iterable[Mapping[str, Any]], *, passage_enabled: bool) -> dict[str, Any]:
    """Aggregate explicit ring outcomes as a regression reference.

    One record represents one observation interval and may carry
    ``event_count > 1``. Its state change contributes at most one create or
    remove to the numerator, while all detected events contribute to the
    appropriate state-conditioned denominator, matching the Level-1 legacy
    definition without pretending that an individual event caused the change.
    """

    records = list(outcomes)
    if not passage_enabled and records:
        raise ContractError("passage-off replay contains passage events")

    n_pass = 0
    creates = 0
    removes = 0
    from_unknot = 0
    for index, item in enumerate(records, start=1):
        if "before" not in item or "after" not in item:
            raise ContractError(f"ring replay outcome {index} lacks before/after topology")
        before_unknot = _is_unknot(item["before"])
        after_unknot = _is_unknot(item["after"])
        raw_count = item.get("event_count", 1)
        if isinstance(raw_count, bool) or not isinstance(raw_count, int) or raw_count < 1:
            raise ContractError(f"ring replay outcome {index} event_count must be a positive integer")
        n_pass += raw_count
        from_unknot += raw_count if before_unknot else 0
        creates += int(before_unknot and not after_unknot)
        removes += int(not before_unknot and after_unknot)

    from_knot = n_pass - from_unknot
    p_create = creates / from_unknot if from_unknot else math.nan
    p_remove = removes / from_knot if from_knot else math.nan
    b_topo = p_create - p_remove if math.isfinite(p_create) and math.isfinite(p_remove) else math.nan
    result = _reference_metadata("recorded-ring-replay")
    result.update(
        {
            "n_pass": n_pass,
            "n_create": creates,
            "n_remove": removes,
            "n_pass_from_unknot": from_unknot,
            "n_pass_from_knot": from_knot,
            "P_create": p_create,
            "P_remove": p_remove,
            "B_topo": b_topo,
        }
    )
    _validate_density_metrics(result)
    return result


def replay_recorded_ring_run(
    passage_log: str | Path,
    topology_labels: str | Path,
    *,
    passage_enabled: bool,
    multi_event_policy: str = "reject",
) -> dict[str, Any]:
    """Align a recorded ring passage stream with exact endpoint labels.

    ``multi_event_policy='reject'`` is the default fail-closed behavior.
    ``'unavailable'`` retains the interval-level net transition for aggregate
    regression, while explicitly withholding individual-event attribution.
    Missing endpoints, duplicate topology steps and malformed streams always
    raise :class:`ContractError`.
    """

    if multi_event_policy not in {"reject", "unavailable"}:
        raise ContractError("multi_event_policy must be 'reject' or 'unavailable'")
    passage_rows = _read_recorded_tsv(passage_log, PASSAGE_COLUMNS)
    topology_rows = _read_recorded_tsv(topology_labels, TOPOLOGY_COLUMNS)

    labels: dict[int, str] = {}
    previous_step = -1
    for number, row in enumerate(topology_rows, start=1):
        step = _count(row["step"], f"topology row {number} step")
        label = row["label"].strip()
        _is_unknot(label)
        if step <= previous_step or step in labels:
            raise ContractError("topology label steps must be unique and strictly increasing")
        labels[step] = label
        previous_step = step

    intervals: OrderedDict[tuple[int, int], list[dict[str, Any]]] = OrderedDict()
    previous_interval: tuple[int, int] | None = None
    for number, row in enumerate(passage_rows, start=1):
        step_prev = _count(row["step_prev"], f"passage row {number} step_prev")
        step_curr = _count(row["step_curr"], f"passage row {number} step_curr")
        if step_curr <= step_prev:
            raise ContractError("passage interval must have step_curr > step_prev")
        interval = (step_prev, step_curr)
        if previous_interval is not None and interval < previous_interval:
            raise ContractError("passage intervals must be ordered")
        previous_interval = interval
        segment_i = _count(row["i"], f"passage row {number} i")
        segment_j = _count(row["j"], f"passage row {number} j")
        if segment_i == segment_j:
            raise ContractError("passage event segments must be distinct")
        crossing_fraction = _finite_float(row["s"], f"passage row {number} s")
        if not 0.0 <= crossing_fraction <= 1.0:
            raise ContractError("passage crossing fraction s must lie in [0,1]")
        sign_value = _finite_float(row["sign"], f"passage row {number} sign")
        if sign_value not in {-1.0, 1.0}:
            raise ContractError("passage sign must be -1 or 1")
        intervals.setdefault(interval, []).append(
            {"i": segment_i, "j": segment_j, "s": crossing_fraction, "sign": int(sign_value)}
        )

    if not passage_enabled:
        if intervals:
            raise ContractError("passage-off recorded run contains passage events")
        state_keys = {
            "unknot" if _is_unknot(label) else label.strip().lower()
            for label in labels.values()
        }
        if len(state_keys) > 1:
            raise ContractError("passage-off recorded run changes global ring topology")

    replay_intervals: list[dict[str, Any]] = []
    unavailable_events = 0
    for (step_prev, step_curr), events in intervals.items():
        if step_prev not in labels or step_curr not in labels:
            raise ContractError(
                f"recorded passage interval {step_prev}:{step_curr} lacks exact endpoint topology labels"
            )
        if len(events) > 1 and multi_event_policy == "reject":
            raise ContractError(
                f"recorded passage interval {step_prev}:{step_curr} has {len(events)} events; "
                "individual topology attribution is unavailable"
            )
        attribution = "available" if len(events) == 1 else "unavailable_multi_event"
        unavailable_events += len(events) if len(events) > 1 else 0
        replay_intervals.append(
            {
                "step_prev": step_prev,
                "step_curr": step_curr,
                "event_count": len(events),
                "events": tuple(events),
                "before": labels[step_prev],
                "after": labels[step_curr],
                "individual_event_attribution": attribution,
            }
        )

    aggregate = aggregate_ring_replay(replay_intervals, passage_enabled=passage_enabled)
    result = _reference_metadata("recorded-ring-replay")
    result.update(
        {
            "passage_log": str(Path(passage_log)),
            "topology_labels": str(Path(topology_labels)),
            "n_intervals": len(replay_intervals),
            "n_unavailable_attribution_events": unavailable_events,
            "intervals": tuple(replay_intervals),
            "aggregate": aggregate,
        }
    )
    return result
