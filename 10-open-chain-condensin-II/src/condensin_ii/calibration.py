"""Numerical calibration observables for the open-chain polymer baseline.

All routines are pure NumPy/SciPy and consume plain arrays with units encoded
in argument names.  Confidence intervals state their sampling unit explicitly:
frames for bond/tangent statistics, time origins for autocorrelation, and
replicas for force-extension curves.  They do not silently treat every bond or
every coordinate as an independent simulation replicate.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Final

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.stats import chi2, linregress, sem, t


DEFAULT_CONFIDENCE: Final = 0.95


class CalibrationError(ValueError):
    """Raised when a calibration observable is undefined for the input."""


@dataclass(frozen=True)
class BondLengthStats:
    n_frames: int
    n_bonds: int
    n_samples: int
    mean_nm: float
    standard_deviation_nm: float
    median_nm: float
    minimum_nm: float
    maximum_nm: float
    mean_ci_nm: tuple[float, float]
    confidence: float


@dataclass(frozen=True)
class TangentCorrelation:
    separation_beads: NDArray[np.int64]
    mean_correlation: NDArray[np.float64]
    correlation_ci: NDArray[np.float64]
    n_frames: int
    confidence: float


@dataclass(frozen=True)
class ExponentialFit:
    """A decay time/length and CI obtained from a log-linear slope fit."""

    value: float
    value_ci: tuple[float, float]
    slope: float
    intercept: float
    r_squared: float
    n_points: int
    confidence: float


@dataclass(frozen=True)
class InternalModeAutocorrelation:
    """Normalized ACF of a chord-subtracted internal sine mode ``Q_p``."""

    lag_blocks: NDArray[np.int64]
    mean_correlation: NDArray[np.float64]
    correlation_ci: NDArray[np.float64]
    n_time_origins: NDArray[np.int64]
    confidence: float
    mode_number: int = 1


@dataclass(frozen=True)
class EndToEndAutocorrelation:
    """Legacy end-to-end-vector ACF for untethered diagnostics only."""

    lag_blocks: NDArray[np.int64]
    mean_correlation: NDArray[np.float64]
    correlation_ci: NDArray[np.float64]
    n_time_origins: NDArray[np.int64]
    confidence: float


@dataclass(frozen=True)
class RadiusOfGyrationAutocorrelation:
    """Normalized ACF of scalar radius-of-gyration fluctuations."""

    lag_blocks: NDArray[np.int64]
    mean_correlation: NDArray[np.float64]
    correlation_ci: NDArray[np.float64]
    n_time_origins: NDArray[np.int64]
    confidence: float
    mean_radius_of_gyration_nm: float


@dataclass(frozen=True)
class ForceExtensionSummary:
    force_pn: NDArray[np.float64]
    n_replicas: NDArray[np.int64]
    mean_extension_nm: NDArray[np.float64]
    standard_deviation_nm: NDArray[np.float64]
    extension_ci_nm: NDArray[np.float64]
    mean_extension_fraction: NDArray[np.float64]
    confidence: float


@dataclass(frozen=True)
class CrossingGateSummary:
    crossing_count: int
    observed_chain_time_blocks: float
    tau_r_blocks: float
    exposure_chain_tau_r: float
    observed_rate_per_chain_tau_r: float
    upper_rate_per_chain_tau_r: float
    target_rate_per_chain_tau_r: float
    confidence: float
    passed: bool


def _validate_confidence(confidence: float) -> None:
    if (
        isinstance(confidence, bool)
        or not isinstance(confidence, (int, float))
        or not math.isfinite(confidence)
        or not 0.0 < confidence < 1.0
    ):
        raise CalibrationError("confidence must be a finite number strictly between 0 and 1")


def _positions(value: ArrayLike, *, min_frames: int = 2) -> NDArray[np.float64]:
    positions = np.asarray(value)
    if positions.dtype.kind not in "iuf":
        raise CalibrationError("positions_nm must be numeric")
    if positions.ndim != 3 or positions.shape[2] != 3:
        raise CalibrationError("positions_nm must have shape (n_frames, n_beads, 3)")
    if positions.shape[0] < min_frames or positions.shape[1] < 2:
        raise CalibrationError(
            f"positions_nm requires at least {min_frames} frames and two beads"
        )
    positions = np.asarray(positions, dtype=np.float64)
    if not np.all(np.isfinite(positions)):
        raise CalibrationError("positions_nm must contain only finite values")
    return positions


def _mean_t_ci(samples: NDArray[np.float64], confidence: float) -> tuple[float, float]:
    samples = np.asarray(samples, dtype=np.float64)
    if samples.ndim != 1 or len(samples) < 2:
        raise CalibrationError("a t confidence interval requires at least two samples")
    center = float(np.mean(samples))
    standard_error = float(sem(samples))
    half_width = float(t.ppf((1.0 + confidence) / 2.0, len(samples) - 1)) * standard_error
    return center - half_width, center + half_width


def bond_length_statistics(
    positions_nm: ArrayLike,
    *,
    confidence: float = DEFAULT_CONFIDENCE,
) -> BondLengthStats:
    """Summarize adjacent-bond lengths; the mean CI samples whole frames."""

    _validate_confidence(confidence)
    positions = _positions(positions_nm)
    lengths = np.linalg.norm(np.diff(positions, axis=1), axis=2)
    if np.any(lengths <= 0.0):
        raise CalibrationError("bond lengths must be strictly positive")
    frame_means = np.mean(lengths, axis=1)
    return BondLengthStats(
        n_frames=positions.shape[0],
        n_bonds=positions.shape[1] - 1,
        n_samples=lengths.size,
        mean_nm=float(np.mean(lengths)),
        standard_deviation_nm=float(np.std(lengths, ddof=1)),
        median_nm=float(np.median(lengths)),
        minimum_nm=float(np.min(lengths)),
        maximum_nm=float(np.max(lengths)),
        mean_ci_nm=_mean_t_ci(frame_means, confidence),
        confidence=confidence,
    )


def tangent_correlation(
    positions_nm: ArrayLike,
    *,
    max_separation_beads: int | None = None,
    confidence: float = DEFAULT_CONFIDENCE,
) -> TangentCorrelation:
    """Compute ``<t_i dot t_(i+s)>`` and frame-level confidence intervals."""

    _validate_confidence(confidence)
    positions = _positions(positions_nm)
    bonds = np.diff(positions, axis=1)
    lengths = np.linalg.norm(bonds, axis=2)
    if np.any(lengths <= 0.0):
        raise CalibrationError("tangent correlation is undefined for zero-length bonds")
    tangents = bonds / lengths[..., None]
    n_frames, n_bonds, _ = tangents.shape

    if max_separation_beads is None:
        max_separation_beads = n_bonds - 1
    if (
        not isinstance(max_separation_beads, int)
        or isinstance(max_separation_beads, bool)
        or not 0 <= max_separation_beads < n_bonds
    ):
        raise CalibrationError("max_separation_beads must be an integer in [0, n_bonds)")

    separations = np.arange(max_separation_beads + 1, dtype=np.int64)
    means = np.empty(len(separations), dtype=np.float64)
    intervals = np.empty((len(separations), 2), dtype=np.float64)
    for index, separation in enumerate(separations):
        if separation == 0:
            products = np.sum(tangents * tangents, axis=2)
        else:
            products = np.sum(
                tangents[:, :-separation] * tangents[:, separation:], axis=2
            )
        frame_means = np.mean(products, axis=1)
        means[index] = float(np.mean(frame_means))
        intervals[index] = _mean_t_ci(frame_means, confidence)

    return TangentCorrelation(
        separation_beads=separations,
        mean_correlation=means,
        correlation_ci=intervals,
        n_frames=n_frames,
        confidence=confidence,
    )


def _initial_decay_points(
    x: NDArray[np.float64],
    correlation: NDArray[np.float64],
    minimum_correlation: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    if x.ndim != 1 or correlation.ndim != 1 or x.shape != correlation.shape:
        raise CalibrationError("decay coordinates and correlation must be matching 1D arrays")
    if len(x) < 4 or not np.all(np.isfinite(x)) or not np.all(np.isfinite(correlation)):
        raise CalibrationError("exponential fit requires at least four finite correlation points")
    if np.any(np.diff(x) <= 0):
        raise CalibrationError("decay coordinates must be strictly increasing")
    if not np.isclose(x[0], 0.0) or not np.isclose(correlation[0], 1.0, atol=1e-6):
        raise CalibrationError(
            "normalized decay input must start at coordinate 0 with correlation 1"
        )

    selected_x: list[float] = []
    selected_y: list[float] = []
    for coordinate, value in zip(x[1:], correlation[1:], strict=True):
        if value <= minimum_correlation:
            break
        selected_x.append(float(coordinate))
        selected_y.append(float(value))
    if len(selected_x) < 3:
        raise CalibrationError(
            "exponential fit needs at least three contiguous positive-lag points "
            "above minimum_correlation"
        )
    return np.asarray(selected_x), np.asarray(selected_y)


def _fit_exponential_decay(
    x: NDArray[np.float64],
    correlation: NDArray[np.float64],
    *,
    minimum_correlation: float,
    confidence: float,
) -> ExponentialFit:
    _validate_confidence(confidence)
    if not 0.0 < minimum_correlation < 1.0:
        raise CalibrationError("minimum_correlation must lie strictly between 0 and 1")
    fit_x, fit_y = _initial_decay_points(x, correlation, minimum_correlation)
    result = linregress(fit_x, np.log(fit_y))
    if not math.isfinite(result.slope) or result.slope >= 0.0:
        raise CalibrationError("correlation does not have a finite negative decay slope")

    dof = len(fit_x) - 2
    critical = float(t.ppf((1.0 + confidence) / 2.0, dof))
    slope_low = result.slope - critical * result.stderr
    slope_high = result.slope + critical * result.stderr
    value = -1.0 / result.slope
    value_low = -1.0 / slope_low
    value_high = math.inf if slope_high >= 0.0 else -1.0 / slope_high
    return ExponentialFit(
        value=float(value),
        value_ci=(float(value_low), float(value_high)),
        slope=float(result.slope),
        intercept=float(result.intercept),
        r_squared=float(result.rvalue**2),
        n_points=len(fit_x),
        confidence=confidence,
    )


def fit_persistence_length(
    correlation: TangentCorrelation,
    *,
    mean_bond_length_nm: float,
    minimum_correlation: float = 0.05,
    confidence: float = DEFAULT_CONFIDENCE,
) -> ExponentialFit:
    """Fit ``C(s)=A exp(-s/l_p)``; returned value and CI are in nanometers."""

    if (
        isinstance(mean_bond_length_nm, bool)
        or not isinstance(mean_bond_length_nm, (int, float))
        or not math.isfinite(mean_bond_length_nm)
        or mean_bond_length_nm <= 0.0
    ):
        raise CalibrationError("mean_bond_length_nm must be finite and positive")
    distance_nm = np.asarray(correlation.separation_beads, dtype=np.float64) * float(
        mean_bond_length_nm
    )
    return _fit_exponential_decay(
        distance_nm,
        np.asarray(correlation.mean_correlation, dtype=np.float64),
        minimum_correlation=minimum_correlation,
        confidence=confidence,
    )


def _internal_sine_mode(
    positions_nm: NDArray[np.float64],
    mode_number: int,
) -> NDArray[np.float64]:
    """Project chord-subtracted coordinates onto open-chain mode ``Q_p``.

    Subtracting each frame's endpoint-to-endpoint chord makes the observable
    invariant to rigid translation and to changes of the tether separation.
    The sine weights vanish at both endpoints, so fixed endpoint fluctuations
    cannot masquerade as internal polymer relaxation.
    """

    n_beads = positions_nm.shape[1]
    if n_beads < 3:
        raise CalibrationError(
            "internal-mode autocorrelation requires at least three beads"
        )
    if (
        not isinstance(mode_number, int)
        or isinstance(mode_number, bool)
        or not 1 <= mode_number <= n_beads - 2
    ):
        raise CalibrationError(
            f"mode_number must be an integer in [1, {n_beads - 2}]"
        )
    contour_fraction = np.linspace(0.0, 1.0, n_beads, dtype=np.float64)
    chord = (
        positions_nm[:, :1, :] * (1.0 - contour_fraction)[None, :, None]
        + positions_nm[:, -1:, :] * contour_fraction[None, :, None]
    )
    residual = positions_nm - chord
    weights = np.sin(np.pi * mode_number * contour_fraction)
    weights[[0, -1]] = 0.0
    # Dividing by sum(w**2) makes the mode amplitude interpretable in nm; the
    # normalization cancels from the normalized ACF but avoids an N-dependent
    # numerical scale.
    return np.einsum("fni,n->fi", residual, weights) / float(weights @ weights)


def internal_mode_autocorrelation(
    positions_nm: ArrayLike,
    md_block: ArrayLike,
    *,
    mode_number: int = 1,
    max_lag_frames: int | None = None,
    confidence: float = DEFAULT_CONFIDENCE,
) -> InternalModeAutocorrelation:
    """Autocorrelate internal sine mode ``Q_p`` at uniform MD-block cadence.

    For a doubly tethered chain the end-to-end vector is constrained and is
    therefore not a relaxation observable.  This routine first subtracts the
    instantaneous linear endpoint chord, then projects all bead residuals onto
    ``sin(p*pi*i/(N-1))``.  ``mode_number=p`` may independently select any
    discrete internal mode from 1 through ``N-2``; recording it in the result
    prevents a fitted timescale from losing its observable identity.  The
    resulting three-dimensional mode vector is mean-centered over frames
    before its normalized dot-product ACF and time-origin t confidence
    intervals are calculated.
    """

    _validate_confidence(confidence)
    positions = _positions(positions_nm, min_frames=4)
    blocks = np.asarray(md_block)
    if blocks.dtype.kind not in "iu" or blocks.ndim != 1 or len(blocks) != len(positions):
        raise CalibrationError("md_block must be an integer array with one value per frame")
    blocks = np.asarray(blocks, dtype=np.int64)
    if np.any(blocks < 0) or np.any(np.diff(blocks) <= 0):
        raise CalibrationError("md_block must be non-negative and strictly increasing")
    strides = np.diff(blocks)
    if np.any(strides != strides[0]):
        raise CalibrationError("internal-mode autocorrelation requires uniformly spaced md_block")

    if max_lag_frames is None:
        max_lag_frames = len(positions) // 2
    if (
        not isinstance(max_lag_frames, int)
        or isinstance(max_lag_frames, bool)
        or not 1 <= max_lag_frames <= len(positions) - 2
    ):
        raise CalibrationError("max_lag_frames must leave at least two time origins")

    mode = _internal_sine_mode(positions, mode_number)
    fluctuations = mode - np.mean(mode, axis=0)
    denominator = float(np.mean(np.sum(fluctuations * fluctuations, axis=1)))
    if denominator <= 0.0 or not math.isfinite(denominator):
        raise CalibrationError(
            f"internal sine mode Q{mode_number} has zero or invalid fluctuation variance"
        )

    lags = np.arange(max_lag_frames + 1, dtype=np.int64)
    means = np.empty(len(lags), dtype=np.float64)
    intervals = np.empty((len(lags), 2), dtype=np.float64)
    origins = np.empty(len(lags), dtype=np.int64)
    for index, lag in enumerate(lags):
        if lag == 0:
            products = np.sum(fluctuations * fluctuations, axis=1) / denominator
        else:
            products = (
                np.sum(fluctuations[:-lag] * fluctuations[lag:], axis=1) / denominator
            )
        means[index] = float(np.mean(products))
        intervals[index] = _mean_t_ci(products, confidence)
        origins[index] = len(products)

    return InternalModeAutocorrelation(
        lag_blocks=lags * int(strides[0]),
        mean_correlation=means,
        correlation_ci=intervals,
        n_time_origins=origins,
        confidence=confidence,
        mode_number=mode_number,
    )


def radius_of_gyration_autocorrelation(
    positions_nm: ArrayLike,
    md_block: ArrayLike,
    *,
    max_lag_frames: int | None = None,
    confidence: float = DEFAULT_CONFIDENCE,
) -> RadiusOfGyrationAutocorrelation:
    """Autocorrelate scalar ``R_g`` fluctuations at uniform block cadence.

    ``R_g`` is invariant to rigid translation and supplies a global size-mode
    diagnostic whose slow tail can be compared with low-order ``Q_p`` modes.
    It is intentionally kept separate rather than pooling unlike observables
    into one fitted timescale.
    """

    _validate_confidence(confidence)
    positions = _positions(positions_nm, min_frames=4)
    blocks = np.asarray(md_block)
    if blocks.dtype.kind not in "iu" or blocks.ndim != 1 or len(blocks) != len(positions):
        raise CalibrationError("md_block must be an integer array with one value per frame")
    blocks = np.asarray(blocks, dtype=np.int64)
    if np.any(blocks < 0) or np.any(np.diff(blocks) <= 0):
        raise CalibrationError("md_block must be non-negative and strictly increasing")
    strides = np.diff(blocks)
    if np.any(strides != strides[0]):
        raise CalibrationError(
            "radius-of-gyration autocorrelation requires uniformly spaced md_block"
        )
    if max_lag_frames is None:
        max_lag_frames = len(positions) // 2
    if (
        not isinstance(max_lag_frames, int)
        or isinstance(max_lag_frames, bool)
        or not 1 <= max_lag_frames <= len(positions) - 2
    ):
        raise CalibrationError("max_lag_frames must leave at least two time origins")

    centered = positions - np.mean(positions, axis=1, keepdims=True)
    radius_nm = np.sqrt(np.mean(np.sum(centered * centered, axis=2), axis=1))
    fluctuations = radius_nm - np.mean(radius_nm)
    denominator = float(np.mean(fluctuations * fluctuations))
    if denominator <= 0.0 or not math.isfinite(denominator):
        raise CalibrationError(
            "radius of gyration has zero or invalid fluctuation variance"
        )

    lags = np.arange(max_lag_frames + 1, dtype=np.int64)
    means = np.empty(len(lags), dtype=np.float64)
    intervals = np.empty((len(lags), 2), dtype=np.float64)
    origins = np.empty(len(lags), dtype=np.int64)
    for index, lag in enumerate(lags):
        if lag == 0:
            products = fluctuations * fluctuations / denominator
        else:
            products = fluctuations[:-lag] * fluctuations[lag:] / denominator
        means[index] = float(np.mean(products))
        intervals[index] = _mean_t_ci(products, confidence)
        origins[index] = len(products)

    return RadiusOfGyrationAutocorrelation(
        lag_blocks=lags * int(strides[0]),
        mean_correlation=means,
        correlation_ci=intervals,
        n_time_origins=origins,
        confidence=confidence,
        mean_radius_of_gyration_nm=float(np.mean(radius_nm)),
    )


def end_to_end_autocorrelation(
    positions_nm: ArrayLike,
    md_block: ArrayLike,
    *,
    max_lag_frames: int | None = None,
    confidence: float = DEFAULT_CONFIDENCE,
) -> EndToEndAutocorrelation:
    """Autocorrelate the end-to-end vector for untethered compatibility.

    This observable is not a valid global relaxation coordinate when both
    endpoints are tethered.  New tethered workflows must use
    :func:`internal_mode_autocorrelation`; this historical API retains its
    original numerical meaning for archived callers.
    """

    _validate_confidence(confidence)
    positions = _positions(positions_nm, min_frames=4)
    blocks = np.asarray(md_block)
    if blocks.dtype.kind not in "iu" or blocks.ndim != 1 or len(blocks) != len(positions):
        raise CalibrationError("md_block must be an integer array with one value per frame")
    blocks = np.asarray(blocks, dtype=np.int64)
    if np.any(blocks < 0) or np.any(np.diff(blocks) <= 0):
        raise CalibrationError("md_block must be non-negative and strictly increasing")
    strides = np.diff(blocks)
    if np.any(strides != strides[0]):
        raise CalibrationError("end-to-end autocorrelation requires uniformly spaced md_block")
    if max_lag_frames is None:
        max_lag_frames = len(positions) // 2
    if (
        not isinstance(max_lag_frames, int)
        or isinstance(max_lag_frames, bool)
        or not 1 <= max_lag_frames <= len(positions) - 2
    ):
        raise CalibrationError("max_lag_frames must leave at least two time origins")

    vectors = positions[:, -1] - positions[:, 0]
    fluctuations = vectors - np.mean(vectors, axis=0)
    denominator = float(np.mean(np.sum(fluctuations * fluctuations, axis=1)))
    if denominator <= 0.0 or not math.isfinite(denominator):
        raise CalibrationError("end-to-end vector has zero or invalid fluctuation variance")
    lags = np.arange(max_lag_frames + 1, dtype=np.int64)
    means = np.empty(len(lags), dtype=np.float64)
    intervals = np.empty((len(lags), 2), dtype=np.float64)
    origins = np.empty(len(lags), dtype=np.int64)
    for index, lag in enumerate(lags):
        if lag == 0:
            products = np.sum(fluctuations * fluctuations, axis=1) / denominator
        else:
            products = (
                np.sum(fluctuations[:-lag] * fluctuations[lag:], axis=1)
                / denominator
            )
        means[index] = float(np.mean(products))
        intervals[index] = _mean_t_ci(products, confidence)
        origins[index] = len(products)
    return EndToEndAutocorrelation(
        lag_blocks=lags * int(strides[0]),
        mean_correlation=means,
        correlation_ci=intervals,
        n_time_origins=origins,
        confidence=confidence,
    )


def estimate_tau_r(
    autocorrelation: (
        InternalModeAutocorrelation
        | RadiusOfGyrationAutocorrelation
        | EndToEndAutocorrelation
    ),
    *,
    minimum_correlation: float = 0.05,
    confidence: float = DEFAULT_CONFIDENCE,
) -> ExponentialFit:
    """Estimate ``tau_R`` in MD blocks from the initial positive ACF decay."""

    return _fit_exponential_decay(
        np.asarray(autocorrelation.lag_blocks, dtype=np.float64),
        np.asarray(autocorrelation.mean_correlation, dtype=np.float64),
        minimum_correlation=minimum_correlation,
        confidence=confidence,
    )


def force_extension_summary(
    force_pn: ArrayLike,
    extension_nm: ArrayLike,
    *,
    contour_length_nm: float,
    confidence: float = DEFAULT_CONFIDENCE,
) -> ForceExtensionSummary:
    """Aggregate replicate extensions at each exact force value."""

    _validate_confidence(confidence)
    forces = np.asarray(force_pn)
    extensions = np.asarray(extension_nm)
    if forces.dtype.kind not in "iuf" or extensions.dtype.kind not in "iuf":
        raise CalibrationError("force_pn and extension_nm must be numeric")
    if forces.ndim != 1 or extensions.ndim != 1 or forces.shape != extensions.shape:
        raise CalibrationError("force_pn and extension_nm must be matching 1D arrays")
    if len(forces) < 2:
        raise CalibrationError("force-extension summary requires replicate observations")
    forces = np.asarray(forces, dtype=np.float64)
    extensions = np.asarray(extensions, dtype=np.float64)
    if not np.all(np.isfinite(forces)) or not np.all(np.isfinite(extensions)):
        raise CalibrationError("force_pn and extension_nm must be finite")
    if np.any(forces < 0.0):
        raise CalibrationError("force_pn must be non-negative")
    if (
        isinstance(contour_length_nm, bool)
        or not isinstance(contour_length_nm, (int, float))
        or not math.isfinite(contour_length_nm)
        or contour_length_nm <= 0.0
    ):
        raise CalibrationError("contour_length_nm must be finite and positive")
    if np.any(extensions < 0.0) or np.any(extensions > contour_length_nm):
        raise CalibrationError("extension_nm must lie between zero and contour_length_nm")

    unique_forces = np.unique(forces)
    counts = np.empty(len(unique_forces), dtype=np.int64)
    means = np.empty(len(unique_forces), dtype=np.float64)
    deviations = np.empty(len(unique_forces), dtype=np.float64)
    intervals = np.empty((len(unique_forces), 2), dtype=np.float64)
    for index, force in enumerate(unique_forces):
        group = extensions[forces == force]
        if len(group) < 2:
            raise CalibrationError(
                f"force {force:g} pN has fewer than two replicas; CI is undefined"
            )
        counts[index] = len(group)
        means[index] = float(np.mean(group))
        deviations[index] = float(np.std(group, ddof=1))
        intervals[index] = _mean_t_ci(group, confidence)

    return ForceExtensionSummary(
        force_pn=unique_forces,
        n_replicas=counts,
        mean_extension_nm=means,
        standard_deviation_nm=deviations,
        extension_ci_nm=intervals,
        mean_extension_fraction=means / float(contour_length_nm),
        confidence=confidence,
    )


def crossing_poisson_gate(
    crossing_count: int,
    *,
    observed_chain_time_blocks: float,
    tau_r_blocks: float,
    target_rate_per_chain_tau_r: float = 0.01,
    confidence: float = DEFAULT_CONFIDENCE,
) -> CrossingGateSummary:
    """Apply the zero-crossing gate using an exact one-sided Poisson bound.

    Exposure is aggregate chain time divided by ``tau_R``.  Passing requires
    both zero detected events and an upper confidence bound strictly below the
    target rate, matching the baseline acceptance criterion in ``plan.md``.
    """

    _validate_confidence(confidence)
    if (
        not isinstance(crossing_count, int)
        or isinstance(crossing_count, bool)
        or crossing_count < 0
    ):
        raise CalibrationError("crossing_count must be a non-negative integer")
    for name, value in (
        ("observed_chain_time_blocks", observed_chain_time_blocks),
        ("tau_r_blocks", tau_r_blocks),
        ("target_rate_per_chain_tau_r", target_rate_per_chain_tau_r),
    ):
        if (
            isinstance(value, bool)
            or not isinstance(value, (int, float))
            or not math.isfinite(value)
            or value <= 0.0
        ):
            raise CalibrationError(f"{name} must be finite and positive")

    exposure = float(observed_chain_time_blocks) / float(tau_r_blocks)
    observed_rate = crossing_count / exposure
    upper_count = 0.5 * float(chi2.ppf(confidence, 2 * (crossing_count + 1)))
    upper_rate = upper_count / exposure
    target = float(target_rate_per_chain_tau_r)
    return CrossingGateSummary(
        crossing_count=crossing_count,
        observed_chain_time_blocks=float(observed_chain_time_blocks),
        tau_r_blocks=float(tau_r_blocks),
        exposure_chain_tau_r=exposure,
        observed_rate_per_chain_tau_r=observed_rate,
        upper_rate_per_chain_tau_r=upper_rate,
        target_rate_per_chain_tau_r=target,
        confidence=confidence,
        passed=crossing_count == 0 and upper_rate < target,
    )
