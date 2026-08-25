"""Detector sensitivity and cadence gates kept separate from equilibrium."""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

from .crossing import detect_crossings


@dataclass(frozen=True)
class SyntheticCrossingGate:
    transverse_detected: bool
    coplanar_detected: bool
    near_miss_rejected: bool
    time_reversal_consistent: bool
    cadence_halving_consistent: bool
    passed: bool


def _transverse_frames(x: float = 0.5) -> tuple[np.ndarray, np.ndarray]:
    previous = np.array(
        [[0, 0, 0], [1, 0, 0], [x, -1, 1], [x, 1, 1]], dtype=float
    )
    current = previous.copy()
    current[2:, 2] = -1
    return previous, current


def _coplanar_frames(x: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    previous = np.array(
        [[-1, 0, 0], [1, 0, 0], [x, 1, 0], [x, 2, 0]], dtype=float
    )
    current = previous.copy()
    current[2:, 1] -= 3
    return previous, current


def synthetic_crossing_gate() -> SyntheticCrossingGate:
    """Exercise known-positive, known-negative, reversal, and half-cadence paths."""

    previous, current = _transverse_frames()
    transverse, _ = detect_crossings(previous, current)
    coplanar_previous, coplanar_current = _coplanar_frames()
    coplanar, _ = detect_crossings(coplanar_previous, coplanar_current)
    near_previous, near_current = _transverse_frames(x=1.5)
    near, _ = detect_crossings(near_previous, near_current)
    reverse, _ = detect_crossings(current, previous)
    reversal = (
        len(transverse) == len(reverse) == 1
        and transverse[0].segment_i == reverse[0].segment_i
        and transverse[0].segment_j == reverse[0].segment_j
        and abs(transverse[0].fraction + reverse[0].fraction - 1.0) < 1e-10
        and transverse[0].sign == -reverse[0].sign
    )
    midpoint = 0.5 * (previous + current)
    first_half, _ = detect_crossings(previous, midpoint)
    second_half, _ = detect_crossings(midpoint, current)
    halved = (
        len(transverse) == 1
        and len(first_half) + len(second_half) == 1
        and first_half[0].segment_i == transverse[0].segment_i
        and first_half[0].segment_j == transverse[0].segment_j
    )
    values = {
        "transverse_detected": len(transverse) == 1,
        "coplanar_detected": len(coplanar) == 1,
        "near_miss_rejected": len(near) == 0,
        "time_reversal_consistent": reversal,
        "cadence_halving_consistent": halved,
    }
    return SyntheticCrossingGate(**values, passed=all(values.values()))


def synthetic_crossing_gate_dict() -> dict[str, bool]:
    return asdict(synthetic_crossing_gate())
