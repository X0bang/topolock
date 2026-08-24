"""Continuous strand-crossing detection for an unwrapped open chain.

Each bead moves linearly between two saved frames.  For a segment pair, the
signed coplanarity volume is a cubic polynomial in the frame fraction.  Simple
roots in ``(0, 1]`` are tested for an actual segment intersection.  Swept AABB
spatial hashing is a conservative broad phase; it changes speed, not results.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math
from typing import Iterable, Literal

import numpy as np
from scipy.spatial import cKDTree


@dataclass(frozen=True, order=True)
class CrossingEvent:
    """One non-adjacent segment crossing within a frame interval."""

    interval_index: int
    segment_i: int
    segment_j: int
    fraction: float
    sign: int


@dataclass(frozen=True)
class CrossingDiagnostics:
    """Sampling diagnostics that accompany crossing events."""

    candidate_pairs: int
    minimum_distance_nm: float
    max_bead_displacement_nm: float
    max_bond_length_nm: float


def _frames(previous: np.ndarray, current: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    p = np.asarray(previous, dtype=np.float64)
    c = np.asarray(current, dtype=np.float64)
    if p.shape != c.shape or p.ndim != 2 or p.shape[1] != 3 or p.shape[0] < 4:
        raise ValueError("frames must share shape (n_beads, 3) with n_beads >= 4")
    if not np.isfinite(p).all() or not np.isfinite(c).all():
        raise ValueError("frames must contain only finite unwrapped coordinates")
    return p, c


def _swept_bounds(p: np.ndarray, c: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    low = np.minimum.reduce((p[:-1], p[1:], c[:-1], c[1:]))
    high = np.maximum.reduce((p[:-1], p[1:], c[:-1], c[1:]))
    return low, high


def _brute_pairs(n_segments: int, min_separation: int) -> list[tuple[int, int]]:
    return [
        (i, j)
        for i in range(n_segments)
        for j in range(i + min_separation, n_segments)
    ]


def _hashed_pairs(
    low: np.ndarray,
    high: np.ndarray,
    *,
    cell_size_nm: float,
    min_separation: int,
) -> list[tuple[int, int]]:
    if not math.isfinite(cell_size_nm) or cell_size_nm <= 0:
        raise ValueError("cell_size_nm must be finite and positive")
    cells: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    for segment, (lower, upper) in enumerate(zip(low, high, strict=True)):
        first = np.floor(lower / cell_size_nm).astype(np.int64)
        last = np.floor(upper / cell_size_nm).astype(np.int64)
        for x in range(int(first[0]), int(last[0]) + 1):
            for y in range(int(first[1]), int(last[1]) + 1):
                for z in range(int(first[2]), int(last[2]) + 1):
                    cells[(x, y, z)].append(segment)

    pairs: set[tuple[int, int]] = set()
    for members in cells.values():
        unique = sorted(set(members))
        for offset, i in enumerate(unique):
            for j in unique[offset + 1 :]:
                if j - i >= min_separation:
                    pairs.add((i, j))
    return sorted(pairs)


def candidate_pairs(
    previous: np.ndarray,
    current: np.ndarray,
    *,
    min_separation: int = 2,
    cell_size_nm: float = 4.0,
    method: Literal["hash", "brute"] = "hash",
) -> tuple[tuple[int, int], ...]:
    """Return conservative non-adjacent swept-AABB candidates."""

    p, c = _frames(previous, current)
    if not isinstance(min_separation, int) or isinstance(min_separation, bool):
        raise ValueError("min_separation must be an integer")
    if min_separation < 2:
        raise ValueError("min_separation must be >= 2; adjacent segments share a bead")
    low, high = _swept_bounds(p, c)
    if method == "hash":
        pairs = _hashed_pairs(
            low,
            high,
            cell_size_nm=cell_size_nm,
            min_separation=min_separation,
        )
    elif method == "brute":
        pairs = _brute_pairs(p.shape[0] - 1, min_separation)
    else:
        raise ValueError("method must be 'hash' or 'brute'")
    return tuple(
        (i, j)
        for i, j in pairs
        if np.all(low[i] <= high[j]) and np.all(low[j] <= high[i])
    )


def _volume(
    fraction: float,
    a0: np.ndarray,
    b0: np.ndarray,
    c0: np.ndarray,
    d0: np.ndarray,
    a1: np.ndarray,
    b1: np.ndarray,
    c1: np.ndarray,
    d1: np.ndarray,
) -> float:
    a = a0 + fraction * (a1 - a0)
    b = b0 + fraction * (b1 - b0)
    cc = c0 + fraction * (c1 - c0)
    d = d0 + fraction * (d1 - d0)
    return float(np.dot(np.cross(b - a, d - cc), cc - a))


def _cubic_coefficients(*points: np.ndarray) -> np.ndarray:
    values = np.array([_volume(s, *points) for s in (0.0, 1 / 3, 2 / 3, 1.0)])
    v0, v1, v2, v3 = values
    return np.array(
        (
            v0,
            (-11 * v0 + 18 * v1 - 9 * v2 + 2 * v3) / 2,
            (2 * v0 - 5 * v1 + 4 * v2 - v3) * 4.5,
            (-v0 + 3 * v1 - 3 * v2 + v3) * 4.5,
        ),
        dtype=np.float64,
    )


def _segments_meet(
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    d: np.ndarray,
    *,
    coordinate_tolerance: float,
) -> bool:
    r = b - a
    w = d - c
    offset = c - a
    cross = np.cross(r, w)
    denominator = float(np.dot(cross, cross))
    if denominator <= coordinate_tolerance**4:
        return False
    u = float(np.dot(np.cross(offset, w), cross) / denominator)
    v = float(np.dot(np.cross(offset, r), cross) / denominator)
    return (
        -coordinate_tolerance <= u <= 1 + coordinate_tolerance
        and -coordinate_tolerance <= v <= 1 + coordinate_tolerance
    )


def _quadratic_coefficients(values: np.ndarray) -> np.ndarray:
    """Return coefficients from values at ``t = 0, 1/2, 1``."""

    v0, vh, v1 = values
    return np.array(
        (v0, 4.0 * vh - 3.0 * v0 - v1, 2.0 * (v0 - 2.0 * vh + v1)),
        dtype=np.float64,
    )


def _orientation_coefficients(
    a0: np.ndarray,
    b0: np.ndarray,
    c0: np.ndarray,
    a1: np.ndarray,
    b1: np.ndarray,
    c1: np.ndarray,
) -> np.ndarray:
    values = []
    for fraction in (0.0, 0.5, 1.0):
        a = a0 + fraction * (a1 - a0)
        b = b0 + fraction * (b1 - b0)
        c = c0 + fraction * (c1 - c0)
        ab = b - a
        ac = c - a
        values.append(float(ab[0] * ac[1] - ab[1] * ac[0]))
    return _quadratic_coefficients(np.asarray(values))


def _real_unit_roots(coefficients: np.ndarray, root_tolerance: float) -> list[float]:
    scale = max(float(np.max(np.abs(coefficients))), 1.0)
    trimmed = coefficients.copy()
    while trimmed.size > 1 and abs(trimmed[-1]) <= root_tolerance * scale:
        trimmed = trimmed[:-1]
    if trimmed.size <= 1:
        return []
    roots = np.polynomial.polynomial.polyroots(trimmed)
    return [
        min(max(float(root.real), 0.0), 1.0)
        for root in roots
        if abs(float(root.imag)) <= root_tolerance
        and -root_tolerance <= float(root.real) <= 1.0 + root_tolerance
    ]


def _deduplicate_times(values: Iterable[float], tolerance: float) -> list[float]:
    result: list[float] = []
    for value in sorted(values):
        if not result or value - result[-1] > tolerance:
            result.append(value)
        else:
            result[-1] = 0.5 * (result[-1] + value)
    return result


def _coplanar_pair_crossings(
    points: tuple[np.ndarray, ...],
    *,
    root_tolerance: float,
    coordinate_tolerance: float,
) -> tuple[tuple[float, int], ...]:
    """Conservatively detect contact episodes for an all-time planar pair.

    The signed-volume polynomial is identically zero when the complete motion
    is coplanar, so its roots carry no information.  Across the three coordinate
    projections, segment-intersection status can change only when one of the
    endpoint/segment orientations is zero.  Those orientations are quadratic
    in time.  Collinear motion is covered by additionally considering equality
    times of cross-segment endpoint coordinates.

    One event is emitted at the centre of every new connected contact episode.
    A contact episode already present at ``t=0`` is deliberately omitted, which
    prevents a persistent contact from being counted again in every interval.
    """

    # Use all three coordinate-plane projections.  The instantaneous plane may
    # rotate even though the signed-volume polynomial is identically zero; at
    # least one coordinate projection is non-degenerate away from isolated
    # edge-on times.  Taking the union of all projected critical times avoids a
    # fixed-plane assumption.
    orientation_coefficients: list[np.ndarray] = []
    for first_axis, second_axis in ((0, 1), (0, 2), (1, 2)):
        projected = tuple(point[[first_axis, second_axis]] for point in points)
        a0, b0, c0, d0, a1, b1, c1, d1 = projected
        orientation_coefficients.extend(
            (
                _orientation_coefficients(a0, b0, c0, a1, b1, c1),
                _orientation_coefficients(a0, b0, d0, a1, b1, d1),
                _orientation_coefficients(c0, d0, a0, c1, d1, a1),
                _orientation_coefficients(c0, d0, b0, c1, d1, b1),
            )
        )
    critical: list[float] = [0.0, 1.0]
    for coefficients in orientation_coefficients:
        critical.extend(_real_unit_roots(coefficients, root_tolerance))

    # If both segments are collinear throughout, all orientations vanish.
    # Overlap can then start only when endpoints from opposite segments agree.
    a0, b0, c0, d0, a1, b1, c1, d1 = points
    for left0, left1 in ((a0, a1), (b0, b1)):
        for right0, right1 in ((c0, c1), (d0, d1)):
            for axis in range(3):
                difference = np.array(
                    (left0[axis] - right0[axis],
                     (left1[axis] - left0[axis]) - (right1[axis] - right0[axis])),
                    dtype=np.float64,
                )
                critical.extend(_real_unit_roots(difference, root_tolerance))
    critical = _deduplicate_times(critical, root_tolerance * 8.0)

    p3 = points[:4]
    c3 = points[4:]

    def contact(fraction: float) -> bool:
        a = p3[0] + fraction * (c3[0] - p3[0])
        b = p3[1] + fraction * (c3[1] - p3[1])
        cc = p3[2] + fraction * (c3[2] - p3[2])
        d = p3[3] + fraction * (c3[3] - p3[3])
        return _segment_distance(a, b, cc, d) <= coordinate_tolerance

    # Alternate critical points and open-cell midpoints.  Intersection status
    # is constant in every open cell because all its possible boundaries are
    # included above.  Contiguous true nodes are one contact episode.
    sample_times: list[float] = []
    for index, value in enumerate(critical):
        sample_times.append(value)
        if index + 1 < len(critical):
            sample_times.append(0.5 * (value + critical[index + 1]))
    states = [contact(value) for value in sample_times]

    hits: list[tuple[float, int]] = []
    index = 0
    while index < len(sample_times):
        if not states[index]:
            index += 1
            continue
        end = index
        while end + 1 < len(sample_times) and states[end + 1]:
            end += 1
        begins_at_zero = sample_times[index] <= root_tolerance
        if not begins_at_zero:
            fraction = 0.5 * (sample_times[index] + sample_times[end])
            derivatives = [
                coefficients[1] + 2.0 * fraction * coefficients[2]
                for coefficients in orientation_coefficients
            ]
            derivative = next(
                (value for value in derivatives if abs(value) > root_tolerance),
                0.0,
            )
            if derivative == 0.0:
                # Collinear boundary: a canonical endpoint-coordinate rate is
                # odd under time reversal and therefore supplies a stable sign.
                rates = [
                    (left1[axis] - left0[axis])
                    - (right1[axis] - right0[axis])
                    for left0, left1 in ((a0, a1), (b0, b1))
                    for right0, right1 in ((c0, c1), (d0, d1))
                    for axis in range(2)
                ]
                derivative = next(
                    (value for value in rates if abs(value) > root_tolerance),
                    1.0,
                )
            hits.append((fraction, 1 if derivative > 0 else -1))
        index = end + 1
    return tuple(hits)


def _pair_crossings(
    p: np.ndarray,
    c: np.ndarray,
    i: int,
    j: int,
    *,
    root_tolerance: float,
    coordinate_tolerance: float,
) -> Iterable[tuple[float, int]]:
    points = (p[i], p[i + 1], p[j], p[j + 1], c[i], c[i + 1], c[j], c[j + 1])
    coefficients = _cubic_coefficients(*points)
    scale = max(float(np.max(np.abs(coefficients))), 1.0)
    trimmed = coefficients.copy()
    while trimmed.size > 1 and abs(trimmed[-1]) <= root_tolerance * scale:
        trimmed = trimmed[:-1]
    if trimmed.size <= 1:
        return _coplanar_pair_crossings(
            points,
            root_tolerance=root_tolerance,
            coordinate_tolerance=coordinate_tolerance,
        )

    roots = np.polynomial.polynomial.polyroots(trimmed)
    hits: list[tuple[float, int]] = []
    for root in roots:
        if abs(float(root.imag)) > root_tolerance:
            continue
        fraction = float(root.real)
        # Count a root at the current endpoint, not at the previous endpoint;
        # adjacent intervals therefore cannot double count the same crossing.
        if fraction <= root_tolerance or fraction > 1 + root_tolerance:
            continue
        fraction = min(fraction, 1.0)
        derivative = coefficients[1] + fraction * (
            2 * coefficients[2] + 3 * fraction * coefficients[3]
        )
        if abs(float(derivative)) <= root_tolerance * scale:
            continue
        a = p[i] + fraction * (c[i] - p[i])
        b = p[i + 1] + fraction * (c[i + 1] - p[i + 1])
        cc = p[j] + fraction * (c[j] - p[j])
        d = p[j + 1] + fraction * (c[j + 1] - p[j + 1])
        if _segments_meet(a, b, cc, d, coordinate_tolerance=coordinate_tolerance):
            hits.append((fraction, 1 if derivative > 0 else -1))
    return tuple(hits)


def _segment_distance(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    """Shortest distance between two static finite 3D segments."""

    u, v, w = b - a, d - c, a - c
    aa, bb, cc = float(u @ u), float(u @ v), float(v @ v)
    dd, ee = float(u @ w), float(v @ w)
    denominator = aa * cc - bb * bb
    small = 1e-15
    s_num, s_den = denominator, denominator
    t_num, t_den = denominator, denominator
    if denominator < small:
        s_num, s_den, t_num, t_den = 0.0, 1.0, ee, cc
    else:
        s_num, t_num = bb * ee - cc * dd, aa * ee - bb * dd
        if s_num < 0:
            s_num, t_num, t_den = 0.0, ee, cc
        elif s_num > s_den:
            s_num, t_num, t_den = s_den, ee + bb, cc
    if t_num < 0:
        t_num = 0.0
        s_num = min(max(-dd, 0.0), aa)
        s_den = aa
    elif t_num > t_den:
        t_num = t_den
        s_num = min(max(bb - dd, 0.0), aa)
        s_den = aa
    s = 0.0 if abs(s_num) < small else s_num / s_den
    t = 0.0 if abs(t_num) < small else t_num / t_den
    return float(np.linalg.norm(w + s * u - t * v))


def _minimum_segment_distance(current: np.ndarray, min_separation: int) -> float:
    """Find the exact global segment distance with a midpoint-tree bound.

    An initial valid pair supplies an upper bound ``U``.  A pair that could
    improve it must have midpoint distance no larger than ``U + r_i + r_j``;
    querying within ``U + 2*r_max`` is therefore conservative and exact while
    avoiding the quadratic Python loop for long chains.
    """

    starts = current[:-1]
    ends = current[1:]
    midpoints = 0.5 * (starts + ends)
    half_lengths = 0.5 * np.linalg.norm(ends - starts, axis=1)
    n_segments = len(midpoints)
    tree = cKDTree(midpoints)
    neighbours = min(n_segments, max(4, 2 * min_separation + 2))
    _, indices = tree.query(midpoints, k=neighbours)
    if neighbours == 1:
        indices = indices[:, None]
    seed_pairs = {
        (min(i, int(j)), max(i, int(j)))
        for i, row in enumerate(indices)
        for j in np.atleast_1d(row)
        if i != int(j) and abs(i - int(j)) >= min_separation
    }
    if not seed_pairs:
        seed_pairs = set(_brute_pairs(n_segments, min_separation))
    upper = min(
        _segment_distance(starts[i], ends[i], starts[j], ends[j])
        for i, j in seed_pairs
    )
    search_radius = upper + 2 * float(half_lengths.max()) + 1e-12
    possible = (
        (i, j)
        for i, j in tree.query_pairs(search_radius)
        if j - i >= min_separation
    )
    return min(
        (
            _segment_distance(starts[i], ends[i], starts[j], ends[j])
            for i, j in possible
        ),
        default=upper,
    )


def detect_crossings(
    previous: np.ndarray,
    current: np.ndarray,
    *,
    interval_index: int = 0,
    min_separation: int = 2,
    cell_size_nm: float = 4.0,
    broadphase: Literal["hash", "brute"] = "hash",
    root_tolerance: float = 1e-9,
    coordinate_tolerance: float = 1e-8,
) -> tuple[tuple[CrossingEvent, ...], CrossingDiagnostics]:
    """Detect all continuous crossings between two unwrapped open-chain frames."""

    if not isinstance(interval_index, int) or interval_index < 0:
        raise ValueError("interval_index must be a non-negative integer")
    p, c = _frames(previous, current)
    pairs = candidate_pairs(
        p,
        c,
        min_separation=min_separation,
        cell_size_nm=cell_size_nm,
        method=broadphase,
    )
    events = [
        CrossingEvent(interval_index, i, j, fraction, sign)
        for i, j in pairs
        for fraction, sign in _pair_crossings(
            p,
            c,
            i,
            j,
            root_tolerance=root_tolerance,
            coordinate_tolerance=coordinate_tolerance,
        )
    ]
    events.sort()

    minimum = _minimum_segment_distance(c, min_separation)
    bond_lengths = np.linalg.norm(c[1:] - c[:-1], axis=1)
    diagnostics = CrossingDiagnostics(
        candidate_pairs=len(pairs),
        minimum_distance_nm=float(minimum),
        max_bead_displacement_nm=float(np.linalg.norm(c - p, axis=1).max()),
        max_bond_length_nm=float(bond_lengths.max()),
    )
    return tuple(events), diagnostics


def poisson_zero_event_upper95(exposure_in_relaxation_times: float) -> float:
    """One-sided 95% Poisson upper rate after observing zero events."""

    if not math.isfinite(exposure_in_relaxation_times) or exposure_in_relaxation_times <= 0:
        raise ValueError("exposure_in_relaxation_times must be finite and positive")
    return -math.log(0.05) / exposure_in_relaxation_times
