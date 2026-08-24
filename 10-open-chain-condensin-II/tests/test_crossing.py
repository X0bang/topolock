from __future__ import annotations

import numpy as np
import pytest

from condensin_ii import crossing
from condensin_ii.crossing import (
    candidate_pairs,
    detect_crossings,
    poisson_zero_event_upper95,
)


def crossing_frames(x: float = 0.5) -> tuple[np.ndarray, np.ndarray]:
    previous = np.array(
        [[0, 0, 0], [1, 0, 0], [x, -1, 1], [x, 1, 1]],
        dtype=float,
    )
    current = previous.copy()
    current[2:, 2] = -1
    return previous, current


def test_detects_mid_interval_crossing_with_safe_end_frames():
    previous, current = crossing_frames()
    events, diagnostics = detect_crossings(previous, current)

    assert len(events) == 1
    assert (events[0].segment_i, events[0].segment_j) == (0, 2)
    assert events[0].fraction == pytest.approx(0.5)
    assert events[0].sign in {-1, 1}
    assert diagnostics.candidate_pairs >= 1


def test_near_miss_is_not_a_crossing():
    previous, current = crossing_frames(x=1.5)
    events, diagnostics = detect_crossings(previous, current)
    assert events == ()
    assert diagnostics.minimum_distance_nm > 0


def test_time_reversal_preserves_pair_and_reverses_sign():
    previous, current = crossing_frames()
    forward, _ = detect_crossings(previous, current)
    reverse, _ = detect_crossings(current, previous)
    assert forward[0].fraction == pytest.approx(1 - reverse[0].fraction)
    assert forward[0].sign == -reverse[0].sign


def coplanar_crossing_frames(x: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """A vertical segment sweeps through a static horizontal segment in z=0."""

    previous = np.array(
        [[-1, 0, 0], [1, 0, 0], [x, 1, 0], [x, 2, 0]],
        dtype=float,
    )
    current = previous.copy()
    current[2:, 1] -= 3
    return previous, current


def test_all_time_coplanar_crossing_is_not_lost_to_zero_volume_polynomial():
    previous, current = coplanar_crossing_frames()
    events, _ = detect_crossings(previous, current)

    assert len(events) == 1
    assert (events[0].segment_i, events[0].segment_j) == (0, 2)
    assert events[0].fraction == pytest.approx(0.5)


def test_coplanar_contact_is_time_reversal_symmetric():
    previous, current = coplanar_crossing_frames()
    forward, _ = detect_crossings(previous, current)
    reverse, _ = detect_crossings(current, previous)

    assert len(forward) == len(reverse) == 1
    assert forward[0].fraction == pytest.approx(1 - reverse[0].fraction)
    assert forward[0].sign == -reverse[0].sign


def test_coplanar_near_miss_is_not_reported():
    previous, current = coplanar_crossing_frames(x=1.01)
    events, _ = detect_crossings(previous, current)
    assert events == ()


def test_persistent_contact_at_interval_start_is_not_counted_again():
    previous = np.array(
        [[-1, 0, 0], [1, 0, 0], [0, -0.5, 0], [0, 0.5, 0]],
        dtype=float,
    )
    current = previous.copy()
    current[2:, 0] = 0.2
    events, _ = detect_crossings(previous, current)
    assert events == ()


def test_collinear_overlap_is_conservatively_reported():
    previous = np.array(
        [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]],
        dtype=float,
    )
    current = previous.copy()
    current[2:, 0] -= 4
    events, _ = detect_crossings(previous, current)
    reverse, _ = detect_crossings(current, previous)

    assert len(events) == len(reverse) == 1
    assert events[0].fraction == pytest.approx(1 - reverse[0].fraction)
    assert events[0].sign == -reverse[0].sign


def test_hash_broadphase_matches_brute_force():
    previous, current = crossing_frames()
    assert candidate_pairs(previous, current, method="hash") == candidate_pairs(
        previous, current, method="brute"
    )
    hashed, hashed_diagnostics = detect_crossings(previous, current, broadphase="hash")
    brute, brute_diagnostics = detect_crossings(previous, current, broadphase="brute")
    assert hashed == brute
    assert hashed_diagnostics.minimum_distance_nm == pytest.approx(
        brute_diagnostics.minimum_distance_nm
    )


def test_tree_minimum_distance_matches_brute_force_for_random_chain():
    rng = np.random.default_rng(807)
    previous = np.cumsum(rng.normal(size=(30, 3)), axis=0)
    current = previous + rng.normal(scale=0.05, size=previous.shape)
    _, diagnostics = detect_crossings(previous, current)
    brute = min(
        crossing._segment_distance(
            current[i], current[i + 1], current[j], current[j + 1]
        )
        for i in range(len(current) - 1)
        for j in range(i + 2, len(current) - 1)
    )
    assert diagnostics.minimum_distance_nm == pytest.approx(brute)


def test_adjacent_segments_are_excluded():
    previous, current = crossing_frames()
    pairs = candidate_pairs(previous, current, min_separation=2)
    assert all(j - i >= 2 for i, j in pairs)


def test_nonfinite_or_folded_input_is_rejected_at_boundary():
    previous, current = crossing_frames()
    current[0, 0] = np.nan
    with pytest.raises(ValueError, match="finite unwrapped"):
        detect_crossings(previous, current)


def test_poisson_gate_matches_300_relaxation_time_requirement():
    assert poisson_zero_event_upper95(300) < 0.01
    assert poisson_zero_event_upper95(299) > 0.01
    with pytest.raises(ValueError):
        poisson_zero_event_upper95(0)
