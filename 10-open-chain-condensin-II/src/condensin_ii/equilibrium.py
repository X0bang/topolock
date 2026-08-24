"""Canonical fixed-end shape sampling for the Phase-1 discrete WLC.

Crankshaft moves rotate a contiguous internal arc around the chord joining its
two boundary beads.  They preserve both tether positions and every backbone
bond exactly.  With a symmetric angle proposal and the Metropolis criterion,
the moves sample the fixed-bond bending+WCA Hamiltonian.  The production model
uses FENE bonds, so a subsequent Langevin burn-in remains mandatory to restore
radial bond fluctuations before observables are collected.
"""

from __future__ import annotations

from dataclasses import dataclass
import copy
import math
from typing import Any, Mapping

import numpy as np
from openmm import unit
from scipy.spatial import cKDTree

from .polymer import PolymerModel


class EquilibriumSamplerError(ValueError):
    """Raised when a sampler input or state violates its exact invariants."""


@dataclass(frozen=True)
class CrankshaftState:
    """Complete replay state for an exact split/resume of the sampler."""

    positions_nm: np.ndarray
    rng_state: Mapping[str, Any]
    attempted_moves: int
    accepted_moves: int
    bending_energy_kj_per_mol: float
    wca_energy_kj_per_mol: float

    @property
    def acceptance_fraction(self) -> float:
        if self.attempted_moves == 0:
            return 0.0
        return self.accepted_moves / self.attempted_moves


@dataclass(frozen=True)
class CrankshaftResult:
    """Final replay state plus regularly sampled fixed-bond conformations."""

    state: CrankshaftState
    samples_nm: np.ndarray
    sample_move: np.ndarray
    sample_bending_energy_kj_per_mol: np.ndarray
    sample_wca_energy_kj_per_mol: np.ndarray


def _thermal_energy_kj_per_mol(model: PolymerModel) -> float:
    return float(
        unit.MOLAR_GAS_CONSTANT_R.value_in_unit(
            unit.kilojoule_per_mole / unit.kelvin
        )
        * model.temperature_kelvin
    )


def bending_energy_kj_per_mol(
    positions_nm: np.ndarray,
    model: PolymerModel,
    *,
    centers: np.ndarray | None = None,
) -> float:
    """Evaluate the OpenMM ``kappa*(1+cos(theta))`` bending energy."""

    positions = _validated_positions(positions_nm, model)
    if centers is None:
        selected = np.arange(1, model.n_beads - 1, dtype=np.int64)
    else:
        selected = np.asarray(centers, dtype=np.int64)
        if selected.ndim != 1 or np.any(selected < 1) or np.any(
            selected >= model.n_beads - 1
        ):
            raise EquilibriumSamplerError("bending centers must lie in [1, N-2]")
    if selected.size == 0:
        return 0.0
    left = positions[selected] - positions[selected - 1]
    right = positions[selected + 1] - positions[selected]
    left /= np.linalg.norm(left, axis=1)[:, None]
    right /= np.linalg.norm(right, axis=1)[:, None]
    tangent_dot = np.einsum("ij,ij->i", left, right)
    return float(model.bending_kj_per_mol * np.sum(1.0 - tangent_dot))


def _wca_pair_energy(distance_nm: np.ndarray, model: PolymerModel) -> np.ndarray:
    cutoff = (2.0 ** (1.0 / 6.0)) * model.excluded_diameter_nm
    result = np.zeros_like(distance_nm, dtype=np.float64)
    active = distance_nm < cutoff
    if np.any(distance_nm[active] <= 0.0):
        result[active] = math.inf
        return result
    ratio6 = (model.excluded_diameter_nm / distance_nm[active]) ** 6
    result[active] = model.excluded_epsilon_kj_per_mol * (
        4.0 * (ratio6 * ratio6 - ratio6) + 1.0
    )
    return result


def wca_energy_kj_per_mol(
    positions_nm: np.ndarray,
    model: PolymerModel,
    *,
    chunk_size: int = 128,
) -> float:
    """Evaluate the nonperiodic WCA energy, excluding bonded neighbours."""

    positions = _validated_positions(positions_nm, model)
    if not isinstance(chunk_size, int) or isinstance(chunk_size, bool) or chunk_size < 1:
        raise EquilibriumSamplerError("chunk_size must be a positive integer")
    total = 0.0
    indices = np.arange(model.n_beads)
    for start in range(0, model.n_beads, chunk_size):
        stop = min(start + chunk_size, model.n_beads)
        local = np.arange(start, stop)[:, None]
        valid = indices[None, :] >= local + 2
        delta = positions[start:stop, None, :] - positions[None, :, :]
        distance = np.linalg.norm(delta, axis=2)
        total += float(np.sum(_wca_pair_energy(distance[valid], model)))
    return total


def _validated_positions(positions_nm: np.ndarray, model: PolymerModel) -> np.ndarray:
    model.validate()
    positions = np.asarray(positions_nm, dtype=np.float64)
    if positions.shape != (model.n_beads, 3) or not np.isfinite(positions).all():
        raise EquilibriumSamplerError(
            f"positions_nm must be finite with shape ({model.n_beads}, 3)"
        )
    bonds = np.linalg.norm(np.diff(positions, axis=0), axis=1)
    tolerance = max(1e-9, 1e-10 * model.bond_length_nm)
    if np.max(np.abs(bonds - model.bond_length_nm)) > tolerance:
        raise EquilibriumSamplerError(
            "fixed-bond sampler requires every bond to equal bond_length_nm"
        )
    return positions


def crankshaft_rotate(
    positions_nm: np.ndarray,
    left_boundary: int,
    right_boundary: int,
    angle_radians: float,
) -> np.ndarray:
    """Return one exact rigid crankshaft proposal without mutating the input."""

    positions = np.asarray(positions_nm, dtype=np.float64)
    if positions.ndim != 2 or positions.shape[1] != 3 or not np.isfinite(positions).all():
        raise EquilibriumSamplerError("positions_nm must be a finite (N, 3) array")
    n_beads = positions.shape[0]
    if (
        not isinstance(left_boundary, int)
        or isinstance(left_boundary, bool)
        or not isinstance(right_boundary, int)
        or isinstance(right_boundary, bool)
        or left_boundary < 0
        or right_boundary >= n_beads
        or right_boundary - left_boundary < 2
    ):
        raise EquilibriumSamplerError("crankshaft boundaries must satisfy 0 <= i < i+2 <= j < N")
    if not isinstance(angle_radians, (int, float)) or not math.isfinite(angle_radians):
        raise EquilibriumSamplerError("angle_radians must be finite")
    origin = positions[left_boundary]
    chord = positions[right_boundary] - origin
    norm = float(np.linalg.norm(chord))
    if norm <= 1e-12:
        raise EquilibriumSamplerError("crankshaft boundary chord is degenerate")
    axis = chord / norm
    selected = positions[left_boundary + 1 : right_boundary] - origin
    cosine = math.cos(float(angle_radians))
    sine = math.sin(float(angle_radians))
    rotated = (
        selected * cosine
        + np.cross(axis, selected) * sine
        + np.outer(selected @ axis, axis) * (1.0 - cosine)
    )
    proposal = positions.copy()
    proposal[left_boundary + 1 : right_boundary] = origin + rotated
    return proposal


def _cross_wca_energy(
    positions_nm: np.ndarray,
    model: PolymerModel,
    moved: np.ndarray,
    fixed: np.ndarray,
    *,
    chunk_size: int,
) -> float:
    # WCA is compactly supported.  A sparse neighbour query avoids the O(N*m)
    # distance matrix that made global moves prohibitively expensive at N=2425.
    # ``chunk_size`` remains in the public contract for validation/backward
    # compatibility; cKDTree owns its internal memory blocking.
    del chunk_size
    cutoff = (2.0 ** (1.0 / 6.0)) * model.excluded_diameter_nm
    pairs = cKDTree(positions_nm[moved]).sparse_distance_matrix(
        cKDTree(positions_nm[fixed]),
        cutoff,
        output_type="coo_matrix",
    )
    if pairs.nnz == 0:
        return 0.0
    separated = np.abs(moved[pairs.row] - fixed[pairs.col]) >= 2
    return float(np.sum(_wca_pair_energy(pairs.data[separated], model)))


def run_fixed_end_crankshaft(
    positions_nm: np.ndarray,
    model: PolymerModel,
    *,
    n_moves: int,
    seed: int | None = None,
    state: CrankshaftState | None = None,
    maximum_angle_radians: float = math.pi,
    minimum_span_beads: int = 2,
    maximum_span_beads: int | None = None,
    sample_every_moves: int = 100,
    pair_chunk_size: int = 128,
) -> CrankshaftResult:
    """Run replayable Metropolis crankshaft moves at the model temperature.

    Exactly one of ``seed`` and ``state`` must be supplied.  Sample cadence is
    global, so a split run produces the same samples and final state as an
    uninterrupted run when the two sample streams are concatenated.
    """

    if not isinstance(n_moves, int) or isinstance(n_moves, bool) or n_moves < 0:
        raise EquilibriumSamplerError("n_moves must be a non-negative integer")
    if (seed is None) == (state is None):
        raise EquilibriumSamplerError("supply exactly one of seed or state")
    if seed is not None and (
        not isinstance(seed, int) or isinstance(seed, bool) or seed < 0
    ):
        raise EquilibriumSamplerError("seed must be a non-negative integer")
    for name, value in (
        ("minimum_span_beads", minimum_span_beads),
        ("sample_every_moves", sample_every_moves),
        ("pair_chunk_size", pair_chunk_size),
    ):
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            raise EquilibriumSamplerError(f"{name} must be a positive integer")
    max_span = maximum_span_beads or model.n_beads - 1
    if (
        not isinstance(max_span, int)
        or isinstance(max_span, bool)
        or minimum_span_beads < 2
        or max_span < minimum_span_beads
        or max_span >= model.n_beads
    ):
        raise EquilibriumSamplerError("span bounds must satisfy 2 <= min <= max < N")
    if (
        not isinstance(maximum_angle_radians, (int, float))
        or not math.isfinite(maximum_angle_radians)
        or maximum_angle_radians <= 0.0
        or maximum_angle_radians > math.pi
    ):
        raise EquilibriumSamplerError("maximum_angle_radians must lie in (0, pi]")

    if state is None:
        positions = _validated_positions(positions_nm, model).copy()
        rng = np.random.default_rng(seed)
        attempted = 0
        accepted = 0
        bending = bending_energy_kj_per_mol(positions, model)
        wca = wca_energy_kj_per_mol(positions, model, chunk_size=pair_chunk_size)
    else:
        positions = _validated_positions(state.positions_nm, model).copy()
        supplied = _validated_positions(positions_nm, model)
        if not np.array_equal(supplied, positions):
            raise EquilibriumSamplerError("positions_nm must equal state.positions_nm on resume")
        rng = np.random.default_rng()
        rng.bit_generator.state = copy.deepcopy(dict(state.rng_state))
        attempted = state.attempted_moves
        accepted = state.accepted_moves
        bending = float(state.bending_energy_kj_per_mol)
        wca = float(state.wca_energy_kj_per_mol)

    beta = 1.0 / _thermal_energy_kj_per_mol(model)
    sample_positions: list[np.ndarray] = []
    sample_move: list[int] = []
    sample_bending: list[float] = []
    sample_wca: list[float] = []
    all_indices = np.arange(model.n_beads, dtype=np.int64)

    for _ in range(n_moves):
        span = int(rng.integers(minimum_span_beads, max_span + 1))
        left = int(rng.integers(0, model.n_beads - span))
        right = left + span
        angle = float(rng.uniform(-maximum_angle_radians, maximum_angle_radians))
        proposal = crankshaft_rotate(positions, left, right, angle)
        moved = np.arange(left + 1, right, dtype=np.int64)
        fixed = np.concatenate((all_indices[: left + 1], all_indices[right:]))
        old_cross = _cross_wca_energy(
            positions, model, moved, fixed, chunk_size=pair_chunk_size
        )
        new_cross = _cross_wca_energy(
            proposal, model, moved, fixed, chunk_size=pair_chunk_size
        )
        centers = np.asarray(
            [value for value in (left, right) if 0 < value < model.n_beads - 1],
            dtype=np.int64,
        )
        old_boundary = bending_energy_kj_per_mol(positions, model, centers=centers)
        new_boundary = bending_energy_kj_per_mol(proposal, model, centers=centers)
        delta_bending = new_boundary - old_boundary
        delta_wca = new_cross - old_cross
        delta = delta_bending + delta_wca
        accept = delta <= 0.0 or float(rng.random()) < math.exp(-beta * delta)
        attempted += 1
        if accept:
            positions = proposal
            bending += delta_bending
            wca += delta_wca
            accepted += 1
        if attempted % sample_every_moves == 0:
            sample_positions.append(positions.copy())
            sample_move.append(attempted)
            sample_bending.append(bending)
            sample_wca.append(wca)

    final = CrankshaftState(
        positions_nm=positions.copy(),
        rng_state=copy.deepcopy(rng.bit_generator.state),
        attempted_moves=attempted,
        accepted_moves=accepted,
        bending_energy_kj_per_mol=bending,
        wca_energy_kj_per_mol=wca,
    )
    return CrankshaftResult(
        state=final,
        samples_nm=np.asarray(sample_positions, dtype=np.float64).reshape(
            (-1, model.n_beads, 3)
        ),
        sample_move=np.asarray(sample_move, dtype=np.int64),
        sample_bending_energy_kj_per_mol=np.asarray(sample_bending, dtype=np.float64),
        sample_wca_energy_kj_per_mol=np.asarray(sample_wca, dtype=np.float64),
    )
