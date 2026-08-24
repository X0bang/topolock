"""Seeded, bounded initializers for open discrete worm-like chains.

The initializer samples the exact nearest-neighbour tangent law of the
discrete WLC, conditions the two endpoints with a fixed-bond-length FABRIK
projection, and rejects conformations that violate excluded volume.  It is an
equilibrium-like starting ensemble, not a replacement for MD equilibration.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

from .polymer import PolymerModel


@dataclass(frozen=True)
class WLCInitialization:
    """Accepted coordinates and auditable initializer diagnostics."""

    positions_nm: np.ndarray
    attempts: int
    endpoint_error_nm: float
    maximum_bond_error_nm: float
    minimum_nonadjacent_distance_nm: float
    mean_adjacent_tangent_dot: float
    theoretical_adjacent_tangent_dot: float


def discrete_wlc_tangent_correlation(
    persistence_length_nm: float,
    bond_length_nm: float,
) -> float:
    """Return ``E[t_i . t_(i+1)]`` for ``p(cos(theta)) ~ exp(k cos(theta))``.

    Here ``k = persistence_length / bond_length``.  The exact result is the
    Langevin function ``coth(k) - 1/k``; it approaches
    ``exp(-bond_length/persistence_length)`` in the continuum limit.
    """

    if not math.isfinite(persistence_length_nm) or persistence_length_nm <= 0:
        raise ValueError("persistence_length_nm must be finite and positive")
    if not math.isfinite(bond_length_nm) or bond_length_nm <= 0:
        raise ValueError("bond_length_nm must be finite and positive")
    concentration = persistence_length_nm / bond_length_nm
    # tanh is stable for both small and large positive concentration.
    return 1.0 / math.tanh(concentration) - 1.0 / concentration


def _orthonormal_frame(direction: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return two unit vectors perpendicular to a unit direction."""

    axis = np.array((1.0, 0.0, 0.0))
    if abs(float(direction[0])) > 0.8:
        axis = np.array((0.0, 1.0, 0.0))
    first = np.cross(direction, axis)
    first /= np.linalg.norm(first)
    second = np.cross(direction, first)
    return first, second


def _sample_self_avoiding_wlc_positions(
    n_bonds: int,
    *,
    bond_length_nm: float,
    excluded_diameter_nm: float,
    concentration: float,
    rng: np.random.Generator,
    max_direction_attempts: int = 128,
) -> np.ndarray | None:
    """Grow a Rosenbluth-like WLC while rejecting immediate self-overlaps."""

    positions = np.empty((n_bonds + 1, 3), dtype=np.float64)
    positions[0] = 0.0
    first = rng.normal(size=3)
    first /= np.linalg.norm(first)
    positions[1] = bond_length_nm * first
    previous = first
    exp_minus_two_k = math.exp(-2.0 * concentration)
    minimum_squared = excluded_diameter_nm * excluded_diameter_nm
    for index in range(2, n_bonds + 1):
        accepted = False
        for _ in range(max_direction_attempts):
            uniform = float(rng.random())
            cosine = 1.0 + math.log(
                exp_minus_two_k + uniform * (1.0 - exp_minus_two_k)
            ) / concentration
            cosine = min(1.0, max(-1.0, cosine))
            sine = math.sqrt(max(0.0, 1.0 - cosine * cosine))
            azimuth = 2.0 * math.pi * float(rng.random())
            first_perp, second_perp = _orthonormal_frame(previous)
            tangent = (
                cosine * previous
                + sine
                * (
                    math.cos(azimuth) * first_perp
                    + math.sin(azimuth) * second_perp
                )
            )
            candidate = positions[index - 1] + bond_length_nm * tangent
            # The immediately preceding bead is bonded and intentionally exempt.
            delta = positions[: index - 1] - candidate
            if np.all(np.einsum("ij,ij->i", delta, delta) >= minimum_squared):
                positions[index] = candidate
                previous = tangent
                accepted = True
                break
        if not accepted:
            return None
    return positions


def _rotation_to_positive_x(vector: np.ndarray) -> np.ndarray:
    """Return a proper rotation taking a nonzero vector to the positive x axis."""

    source = vector / np.linalg.norm(vector)
    target = np.array((1.0, 0.0, 0.0))
    cross = np.cross(source, target)
    sine = np.linalg.norm(cross)
    cosine = float(np.dot(source, target))
    if sine < 1e-14:
        if cosine > 0:
            return np.eye(3)
        # A pi rotation around y maps -x to +x.
        return np.diag((-1.0, 1.0, -1.0))
    skew = np.array(
        (
            (0.0, -cross[2], cross[1]),
            (cross[2], 0.0, -cross[0]),
            (-cross[1], cross[0], 0.0),
        )
    )
    return np.eye(3) + skew + skew @ skew * ((1.0 - cosine) / (sine * sine))


def _condition_endpoints_fabrik(
    positions: np.ndarray,
    *,
    bond_length_nm: float,
    endpoint_separation_nm: float,
    tolerance_nm: float,
    max_iterations: int,
) -> tuple[np.ndarray, float]:
    """Condition endpoint distance while retaining every fixed bond length."""

    conditioned = np.asarray(positions, dtype=np.float64).copy()
    conditioned -= conditioned[0]
    end_to_end = conditioned[-1]
    if np.linalg.norm(end_to_end) < 1e-14:
        return conditioned, math.inf
    conditioned = conditioned @ _rotation_to_positive_x(end_to_end).T
    origin = np.zeros(3)
    target = np.array((endpoint_separation_nm, 0.0, 0.0))

    for _ in range(max_iterations):
        conditioned[-1] = target
        for index in range(conditioned.shape[0] - 2, -1, -1):
            direction = conditioned[index] - conditioned[index + 1]
            norm = np.linalg.norm(direction)
            if norm < 1e-14:
                return conditioned, math.inf
            conditioned[index] = (
                conditioned[index + 1] + bond_length_nm * direction / norm
            )

        conditioned[0] = origin
        for index in range(1, conditioned.shape[0]):
            direction = conditioned[index] - conditioned[index - 1]
            norm = np.linalg.norm(direction)
            if norm < 1e-14:
                return conditioned, math.inf
            conditioned[index] = (
                conditioned[index - 1] + bond_length_nm * direction / norm
            )

        endpoint_error = float(np.linalg.norm(conditioned[-1] - target))
        if endpoint_error <= tolerance_nm:
            # Put the endpoints symmetrically about the origin.
            conditioned -= 0.5 * (conditioned[0] + conditioned[-1])
            return conditioned, endpoint_error

    return conditioned, float(np.linalg.norm(conditioned[-1] - target))


def minimum_nonadjacent_distance_nm(
    positions_nm: np.ndarray,
    *,
    chunk_size: int = 256,
) -> float:
    """Return the exact minimum distance for bead pairs separated by >=2 bonds.

    Chunking bounds temporary memory while retaining an exact all-pairs check.
    """

    positions = np.asarray(positions_nm, dtype=np.float64)
    if positions.ndim != 2 or positions.shape[1] != 3 or positions.shape[0] < 3:
        raise ValueError("positions_nm must have shape (N, 3) with N >= 3")
    if not np.isfinite(positions).all():
        raise ValueError("positions_nm must contain only finite values")
    if not isinstance(chunk_size, int) or isinstance(chunk_size, bool) or chunk_size < 1:
        raise ValueError("chunk_size must be a positive integer")

    minimum_squared = math.inf
    n_beads = positions.shape[0]
    indices = np.arange(n_beads)
    for start in range(0, n_beads, chunk_size):
        stop = min(start + chunk_size, n_beads)
        delta = positions[start:stop, None, :] - positions[None, :, :]
        squared = np.einsum("ijk,ijk->ij", delta, delta)
        valid = indices[None, :] >= (np.arange(start, stop)[:, None] + 2)
        if np.any(valid):
            minimum_squared = min(minimum_squared, float(np.min(squared[valid])))
    return math.sqrt(minimum_squared)


def initialize_self_avoiding_wlc(
    model: PolymerModel,
    *,
    endpoint_separation_nm: float,
    seed: int,
    max_attempts: int = 64,
    endpoint_tolerance_nm: float = 1e-6,
    fabrik_max_iterations: int = 2_000,
    excluded_volume_tolerance_nm: float = 1e-10,
) -> WLCInitialization:
    """Sample a fixed-end, self-avoiding, equilibrium-like discrete WLC.

    The two endpoints are returned on the x axis, centered at the origin.  All
    bonds equal ``model.bond_length_nm`` to numerical tolerance.  Nonadjacent
    pairs must be at least ``model.excluded_diameter_nm`` apart.  Conditioning
    perturbs the unconstrained WLC law, so callers must still equilibrate with
    the production Hamiltonian before collecting observables.

    ``RuntimeError`` is raised after exactly ``max_attempts`` rejected samples;
    no partially valid coordinates are returned.
    """

    model.validate()
    if (
        not math.isfinite(endpoint_separation_nm)
        or endpoint_separation_nm <= 0
        or endpoint_separation_nm >= (model.n_beads - 1) * model.bond_length_nm
    ):
        raise ValueError("endpoint separation must lie strictly within the contour length")
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        raise ValueError("seed must be a non-negative integer")
    integer_options = {
        "max_attempts": max_attempts,
        "fabrik_max_iterations": fabrik_max_iterations,
    }
    for name, value in integer_options.items():
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    for name, value in {
        "endpoint_tolerance_nm": endpoint_tolerance_nm,
        "excluded_volume_tolerance_nm": excluded_volume_tolerance_nm,
    }.items():
        if not math.isfinite(value) or value < 0:
            raise ValueError(f"{name} must be finite and non-negative")

    rng = np.random.default_rng(seed)
    concentration = model.persistence_length_nm / model.bond_length_nm
    theoretical = discrete_wlc_tangent_correlation(
        model.persistence_length_nm, model.bond_length_nm
    )
    last_reason = "no sample attempted"
    for attempt in range(1, max_attempts + 1):
        positions = _sample_self_avoiding_wlc_positions(
            model.n_beads - 1,
            bond_length_nm=model.bond_length_nm,
            excluded_diameter_nm=model.excluded_diameter_nm,
            concentration=concentration,
            rng=rng,
        )
        if positions is None:
            last_reason = "sequential self-avoiding WLC growth became trapped"
            continue
        positions, endpoint_error = _condition_endpoints_fabrik(
            positions,
            bond_length_nm=model.bond_length_nm,
            endpoint_separation_nm=endpoint_separation_nm,
            tolerance_nm=endpoint_tolerance_nm,
            max_iterations=fabrik_max_iterations,
        )
        if endpoint_error > endpoint_tolerance_nm:
            last_reason = f"FABRIK endpoint error {endpoint_error:.6g} nm"
            continue

        bonds = positions[1:] - positions[:-1]
        bond_lengths = np.linalg.norm(bonds, axis=1)
        maximum_bond_error = float(np.max(np.abs(bond_lengths - model.bond_length_nm)))
        if maximum_bond_error > min(model.maximum_bond_extension_nm, 1e-8):
            last_reason = f"maximum bond error {maximum_bond_error:.6g} nm"
            continue

        minimum_distance = minimum_nonadjacent_distance_nm(positions)
        if minimum_distance + excluded_volume_tolerance_nm < model.excluded_diameter_nm:
            last_reason = (
                f"nonadjacent distance {minimum_distance:.6g} nm below "
                f"excluded diameter {model.excluded_diameter_nm:.6g} nm"
            )
            continue

        unit_tangents = bonds / bond_lengths[:, None]
        tangent_dot = np.einsum(
            "ij,ij->i", unit_tangents[:-1], unit_tangents[1:]
        )
        return WLCInitialization(
            positions_nm=positions,
            attempts=attempt,
            endpoint_error_nm=endpoint_error,
            maximum_bond_error_nm=maximum_bond_error,
            minimum_nonadjacent_distance_nm=minimum_distance,
            mean_adjacent_tangent_dot=float(np.mean(tangent_dot)),
            theoretical_adjacent_tangent_dot=theoretical,
        )

    raise RuntimeError(
        f"failed to initialize a self-avoiding WLC after {max_attempts} attempts; "
        f"last rejection: {last_reason}"
    )
