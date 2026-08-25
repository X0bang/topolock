"""Robust multi-chain convergence diagnostics for polymer observables.

The implementation follows the rank-normalized split-Rhat and bulk/tail ESS
workflow of Vehtari et al. and uses an initial-positive/monotone sequence for
autocorrelation sums.  These diagnostics complement, rather than reinterpret,
the older single-exponential relaxation fits.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Mapping

import numpy as np
from scipy.special import ndtri
from scipy.stats import rankdata


class ConvergenceError(ValueError):
    """Raised when chains are too short, nonfinite, or otherwise incompatible."""


@dataclass(frozen=True)
class EquilibrationSelection:
    start_index: int
    statistical_inefficiency: float
    effective_samples: float
    retained_samples: int
    candidate_count: int


@dataclass(frozen=True)
class ChainDiagnostics:
    n_chains: int
    draws_per_chain: int
    split_chain_count: int
    split_draws_per_chain: int
    rank_normalized_rhat: float
    folded_rank_normalized_rhat: float
    rhat: float
    bulk_ess: float
    tail_ess: float
    mcse_mean: float
    rhat_limit: float
    minimum_bulk_ess: float
    minimum_tail_ess: float
    passed: bool


def _one_dimensional(values: np.ndarray) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    if array.ndim != 1 or len(array) < 4 or not np.isfinite(array).all():
        raise ConvergenceError("series must be a finite one-dimensional array of length >= 4")
    if float(np.var(array)) <= np.finfo(float).tiny:
        raise ConvergenceError("series variance is zero")
    return array


def _autocovariance(values: np.ndarray) -> np.ndarray:
    centered = values - np.mean(values)
    n = len(centered)
    transform = np.fft.rfft(centered, n=2 * n)
    covariance = np.fft.irfft(transform * np.conjugate(transform), n=2 * n)[:n]
    return covariance / np.arange(n, 0, -1, dtype=np.float64)


def integrated_autocorrelation_time(values: np.ndarray) -> float:
    """Return a Geyer initial-positive, initial-monotone IACT estimate."""

    series = _one_dimensional(values)
    autocovariance = _autocovariance(series)
    rho = autocovariance / autocovariance[0]
    pair_sums: list[float] = []
    for lag in range(0, len(rho) - 1, 2):
        pair = float(rho[lag] + rho[lag + 1])
        if pair <= 0.0:
            break
        if pair_sums:
            pair = min(pair, pair_sums[-1])
        pair_sums.append(pair)
    tau = -1.0 + 2.0 * sum(pair_sums)
    return max(1.0, float(tau))


def detect_equilibration(
    values: np.ndarray,
    *,
    minimum_retained: int = 50,
    maximum_candidates: int = 200,
) -> EquilibrationSelection:
    """Choose burn-in by maximizing retained effective samples.

    This is the objective proposed by Chodera.  Candidate thinning bounds the
    cost without changing the selected objective or silently discarding data.
    """

    series = _one_dimensional(values)
    if (
        not isinstance(minimum_retained, int)
        or isinstance(minimum_retained, bool)
        or minimum_retained < 4
        or minimum_retained > len(series)
    ):
        raise ConvergenceError("minimum_retained must lie in [4, len(series)]")
    if (
        not isinstance(maximum_candidates, int)
        or isinstance(maximum_candidates, bool)
        or maximum_candidates < 2
    ):
        raise ConvergenceError("maximum_candidates must be an integer >= 2")
    stop = len(series) - minimum_retained
    candidates = np.unique(
        np.linspace(0, stop, min(maximum_candidates, stop + 1), dtype=np.int64)
    )
    best: tuple[float, int, float] | None = None
    for start in candidates:
        retained = series[int(start) :]
        if float(np.var(retained)) <= np.finfo(float).tiny:
            continue
        inefficiency = integrated_autocorrelation_time(retained)
        effective = len(retained) / inefficiency
        candidate = (effective, -int(start), inefficiency)
        if best is None or candidate[:2] > best[:2]:
            best = candidate
    if best is None:
        raise ConvergenceError("no nondegenerate equilibration window is available")
    effective, negative_start, inefficiency = best
    start = -negative_start
    return EquilibrationSelection(
        start_index=start,
        statistical_inefficiency=float(inefficiency),
        effective_samples=float(effective),
        retained_samples=len(series) - start,
        candidate_count=len(candidates),
    )


def _chains(values: np.ndarray) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    if array.ndim != 2 or array.shape[0] < 2 or array.shape[1] < 8:
        raise ConvergenceError("chains must have shape (M, N) with M >= 2 and N >= 8")
    if not np.isfinite(array).all():
        raise ConvergenceError("chains must contain only finite values")
    if np.any(np.var(array, axis=1) <= np.finfo(float).tiny):
        raise ConvergenceError("every chain must have nonzero variance")
    return array


def _split(values: np.ndarray) -> np.ndarray:
    chains = _chains(values)
    half = chains.shape[1] // 2
    return np.concatenate((chains[:, :half], chains[:, -half:]), axis=0)


def _rank_normalize(values: np.ndarray) -> np.ndarray:
    flat = values.reshape(-1)
    ranks = rankdata(flat, method="average")
    probability = (ranks - 3.0 / 8.0) / (len(flat) + 1.0 / 4.0)
    return ndtri(probability).reshape(values.shape)


def _basic_rhat(values: np.ndarray) -> float:
    m, n = values.shape
    chain_means = np.mean(values, axis=1)
    between = n * float(np.var(chain_means, ddof=1))
    within = float(np.mean(np.var(values, axis=1, ddof=1)))
    if within <= np.finfo(float).tiny:
        raise ConvergenceError("within-chain variance is zero")
    variance = (n - 1.0) / n * within + between / n
    return float(math.sqrt(variance / within))


def _multi_chain_ess(values: np.ndarray) -> float:
    m, n = values.shape
    autocovariances = np.asarray([_autocovariance(chain) for chain in values])
    within = float(np.mean(autocovariances[:, 0]))
    between = n * float(np.var(np.mean(values, axis=1), ddof=1))
    variance_plus = (n - 1.0) / n * within + between / n
    if variance_plus <= np.finfo(float).tiny:
        raise ConvergenceError("pooled chain variance is zero")
    rho = np.ones(n, dtype=np.float64)
    rho[1:] = 1.0 - (within - np.mean(autocovariances[:, 1:], axis=0)) / variance_plus
    pair_sums: list[float] = []
    for lag in range(0, n - 1, 2):
        pair = float(rho[lag] + rho[lag + 1])
        if pair <= 0.0:
            break
        if pair_sums:
            pair = min(pair, pair_sums[-1])
        pair_sums.append(pair)
    tau = max(1.0, -1.0 + 2.0 * sum(pair_sums))
    return float(np.clip(m * n / tau, 1.0, m * n))


def diagnose_chains(
    values: np.ndarray,
    *,
    rhat_limit: float = 1.01,
    minimum_bulk_ess: float = 400.0,
    minimum_tail_ess: float = 400.0,
) -> ChainDiagnostics:
    """Compute rank/folded split-Rhat, bulk/tail ESS, and an MCSE."""

    chains = _chains(values)
    for name, value in (
        ("rhat_limit", rhat_limit),
        ("minimum_bulk_ess", minimum_bulk_ess),
        ("minimum_tail_ess", minimum_tail_ess),
    ):
        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not math.isfinite(value)
        ):
            raise ConvergenceError(f"{name} must be finite")
    if rhat_limit <= 1.0 or minimum_bulk_ess <= 0.0 or minimum_tail_ess <= 0.0:
        raise ConvergenceError("diagnostic thresholds must be positive and rhat_limit > 1")

    split = _split(chains)
    ranked = _rank_normalize(split)
    rank_rhat = _basic_rhat(ranked)
    folded = np.abs(split - np.median(split))
    folded_rhat = _basic_rhat(_rank_normalize(folded))
    rhat = max(rank_rhat, folded_rhat)
    bulk_ess = _multi_chain_ess(ranked)
    lower, upper = np.quantile(split, (0.05, 0.95))
    lower_indicator = (split <= lower).astype(np.float64)
    upper_indicator = (split >= upper).astype(np.float64)
    tail_ess = min(
        _multi_chain_ess(lower_indicator),
        _multi_chain_ess(upper_indicator),
    )
    variance_plus = (
        (split.shape[1] - 1.0) / split.shape[1]
        * float(np.mean(np.var(split, axis=1, ddof=1)))
        + float(np.var(np.mean(split, axis=1), ddof=1))
    )
    mcse = math.sqrt(max(0.0, variance_plus) / bulk_ess)
    return ChainDiagnostics(
        n_chains=chains.shape[0],
        draws_per_chain=chains.shape[1],
        split_chain_count=split.shape[0],
        split_draws_per_chain=split.shape[1],
        rank_normalized_rhat=rank_rhat,
        folded_rank_normalized_rhat=folded_rhat,
        rhat=rhat,
        bulk_ess=bulk_ess,
        tail_ess=tail_ess,
        mcse_mean=mcse,
        rhat_limit=float(rhat_limit),
        minimum_bulk_ess=float(minimum_bulk_ess),
        minimum_tail_ess=float(minimum_tail_ess),
        passed=(
            rhat <= rhat_limit
            and bulk_ess >= minimum_bulk_ess
            and tail_ess >= minimum_tail_ess
        ),
    )


def polymer_observable_series(
    positions_nm: np.ndarray,
    *,
    frame_chunk_size: int = 32,
) -> Mapping[str, np.ndarray]:
    """Return invariant global observables without copying a whole trajectory.

    Long shape-sampler trajectories can contain tens of millions of bead
    coordinates.  Processing bounded frame chunks keeps peak memory
    independent of trajectory length while preserving the same per-frame
    definitions.
    """

    positions = np.asarray(positions_nm)
    if positions.ndim != 3 or positions.shape[1] < 4 or positions.shape[2] != 3:
        raise ConvergenceError("positions_nm must have shape (frames, beads, 3)")
    if len(positions) < 1 or not np.isfinite(positions).all():
        raise ConvergenceError("positions_nm must contain finite frames")
    if (
        not isinstance(frame_chunk_size, int)
        or isinstance(frame_chunk_size, bool)
        or frame_chunk_size < 1
    ):
        raise ConvergenceError("frame_chunk_size must be a positive integer")

    n_frames, n_beads, _ = positions.shape
    bead_fraction = np.linspace(0.0, 1.0, positions.shape[1])
    weights = np.asarray(
        [np.sin(math.pi * mode * bead_fraction) for mode in (1, 2, 3)]
    )
    result = {
        "radius_of_gyration_nm": np.empty(n_frames, dtype=np.float64),
        "Q1_norm_nm": np.empty(n_frames, dtype=np.float64),
        "Q2_norm_nm": np.empty(n_frames, dtype=np.float64),
        "Q3_norm_nm": np.empty(n_frames, dtype=np.float64),
        "mean_adjacent_tangent_dot": np.empty(n_frames, dtype=np.float64),
    }
    for start in range(0, n_frames, frame_chunk_size):
        stop = min(start + frame_chunk_size, n_frames)
        chunk = np.asarray(positions[start:stop], dtype=np.float64)
        centered = chunk - np.mean(chunk, axis=1, keepdims=True)
        result["radius_of_gyration_nm"][start:stop] = np.sqrt(
            np.mean(np.sum(centered * centered, axis=2), axis=1)
        )
        chord = (
            chunk[:, :1, :] * (1.0 - bead_fraction[None, :, None])
            + chunk[:, -1:, :] * bead_fraction[None, :, None]
        )
        relative = chunk - chord
        for index, mode in enumerate((1, 2, 3)):
            vector = np.einsum("fbc,b->fc", relative, weights[index]) / n_beads
            result[f"Q{mode}_norm_nm"][start:stop] = np.linalg.norm(vector, axis=1)
        tangents = np.diff(chunk, axis=1)
        tangents /= np.linalg.norm(tangents, axis=2)[:, :, None]
        result["mean_adjacent_tangent_dot"][start:stop] = np.mean(
            np.sum(tangents[:, :-1] * tangents[:, 1:], axis=2), axis=1
        )
    return result
