"""Local geometric diagnostics for topology-preserving bead-spring dynamics."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import math

import numpy as np
from scipy.spatial import cKDTree

from .polymer import PolymerModel


@dataclass(frozen=True)
class LocalContactStatistics:
    """Finite-trajectory exposure to nonadjacent bead contacts."""

    frame_count: int
    bead_pair_frames: int
    wca_contact_pair_frames: int
    excluded_diameter_pair_frames: int
    critical_pair_frames: int
    minimum_nonadjacent_bead_distance_nm: float
    maximum_observed_bond_length_nm: float


@dataclass(frozen=True)
class GeometricUncrossabilityGate:
    """Nikunen-style geometric criterion with an explicit soft-core caveat."""

    maximum_allowed_bond_length_nm: float
    required_effective_minimum_separation_nm: float
    observed_minimum_nonadjacent_bead_distance_nm: float
    observed_maximum_bond_length_nm: float
    observed_geometric_criterion_passed: bool
    configured_length_criterion_passed: bool
    wca_energy_at_critical_separation_kj_per_mol: float
    wca_energy_at_critical_separation_kbt: float
    hard_core_proof: bool
    interpretation: str


def wca_energy_kj_per_mol(
    distance_nm: float,
    *,
    sigma_nm: float,
    epsilon_kj_per_mol: float,
) -> float:
    """Return the shifted WCA energy used by the project force field."""

    values = (distance_nm, sigma_nm, epsilon_kj_per_mol)
    if any(not math.isfinite(value) or value <= 0 for value in values):
        raise ValueError("WCA distance, sigma, and epsilon must be finite and positive")
    cutoff = (2.0 ** (1.0 / 6.0)) * sigma_nm
    if distance_nm >= cutoff:
        return 0.0
    ratio6 = (sigma_nm / distance_nm) ** 6
    return 4.0 * epsilon_kj_per_mol * (ratio6 * ratio6 - ratio6) + epsilon_kj_per_mol


def local_contact_statistics(
    positions_nm: np.ndarray,
    model: PolymerModel,
) -> LocalContactStatistics:
    """Count exact nonadjacent bead contacts over one or more frames.

    A four-nearest-neighbour query is sufficient for the exact minimum: for
    any bead, at most self plus its two contour neighbours are excluded.
    Radius queries independently count every unordered contact pair.
    """

    model.validate()
    positions = np.asarray(positions_nm, dtype=np.float64)
    if positions.ndim == 2:
        positions = positions[None, ...]
    if (
        positions.ndim != 3
        or positions.shape[1:] != (model.n_beads, 3)
        or not np.isfinite(positions).all()
    ):
        raise ValueError(
            f"positions_nm must be finite with shape ({model.n_beads}, 3) "
            f"or (frames, {model.n_beads}, 3)"
        )

    cutoff = (2.0 ** (1.0 / 6.0)) * model.excluded_diameter_nm
    critical = model.maximum_bond_length_nm / math.sqrt(2.0)
    minimum = math.inf
    maximum_bond = 0.0
    contact_count = 0
    diameter_count = 0
    critical_count = 0
    neighbour_count = min(4, model.n_beads)

    for frame in positions:
        bonds = np.linalg.norm(frame[1:] - frame[:-1], axis=1)
        maximum_bond = max(maximum_bond, float(np.max(bonds)))
        tree = cKDTree(frame)
        distances, neighbours = tree.query(frame, k=neighbour_count)
        for bead, (row_distances, row_neighbours) in enumerate(
            zip(np.atleast_2d(distances), np.atleast_2d(neighbours), strict=True)
        ):
            valid = np.abs(row_neighbours - bead) >= 2
            if np.any(valid):
                minimum = min(minimum, float(np.min(row_distances[valid])))

        pairs = tree.query_pairs(cutoff, output_type="ndarray")
        if pairs.size == 0:
            continue
        pairs = np.asarray(pairs, dtype=np.int64).reshape(-1, 2)
        pairs = pairs[np.abs(pairs[:, 1] - pairs[:, 0]) >= 2]
        if len(pairs) == 0:
            continue
        pair_distances = np.linalg.norm(frame[pairs[:, 1]] - frame[pairs[:, 0]], axis=1)
        contact_count += len(pair_distances)
        diameter_count += int(np.count_nonzero(pair_distances <= model.excluded_diameter_nm))
        critical_count += int(np.count_nonzero(pair_distances <= critical))

    if not math.isfinite(minimum):
        raise ValueError("could not identify a nonadjacent bead pair")
    pairs_per_frame = (model.n_beads - 1) * (model.n_beads - 2) // 2
    return LocalContactStatistics(
        frame_count=len(positions),
        bead_pair_frames=len(positions) * pairs_per_frame,
        wca_contact_pair_frames=contact_count,
        excluded_diameter_pair_frames=diameter_count,
        critical_pair_frames=critical_count,
        minimum_nonadjacent_bead_distance_nm=minimum,
        maximum_observed_bond_length_nm=maximum_bond,
    )


def geometric_uncrossability_gate(
    statistics: LocalContactStatistics,
    model: PolymerModel,
) -> GeometricUncrossabilityGate:
    """Evaluate the geometric length criterion without claiming a hard core."""

    model.validate()
    critical = model.maximum_bond_length_nm / math.sqrt(2.0)
    thermal_energy = 0.00831446261815324 * model.temperature_kelvin
    barrier = wca_energy_kj_per_mol(
        critical,
        sigma_nm=model.excluded_diameter_nm,
        epsilon_kj_per_mol=model.excluded_epsilon_kj_per_mol,
    )
    observed = (
        statistics.critical_pair_frames == 0
        and statistics.minimum_nonadjacent_bead_distance_nm > critical
        and statistics.maximum_observed_bond_length_nm <= model.maximum_bond_length_nm
    )
    configured = model.excluded_diameter_nm > critical
    return GeometricUncrossabilityGate(
        maximum_allowed_bond_length_nm=model.maximum_bond_length_nm,
        required_effective_minimum_separation_nm=critical,
        observed_minimum_nonadjacent_bead_distance_nm=(
            statistics.minimum_nonadjacent_bead_distance_nm
        ),
        observed_maximum_bond_length_nm=statistics.maximum_observed_bond_length_nm,
        observed_geometric_criterion_passed=observed,
        configured_length_criterion_passed=configured,
        wca_energy_at_critical_separation_kj_per_mol=barrier,
        wca_energy_at_critical_separation_kbt=barrier / thermal_energy,
        hard_core_proof=False,
        interpretation=(
            "The finite WCA potential makes this an empirical trajectory gate, "
            "not a mathematical hard-core proof."
        ),
    )


def geometric_uncrossability_gate_dict(
    statistics: LocalContactStatistics,
    model: PolymerModel,
) -> dict[str, object]:
    """JSON-ready form of :func:`geometric_uncrossability_gate`."""

    return asdict(geometric_uncrossability_gate(statistics, model))
