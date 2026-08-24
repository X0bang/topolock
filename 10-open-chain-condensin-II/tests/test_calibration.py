from __future__ import annotations

import math

import numpy as np
import pytest

from condensin_ii.calibration import (
    CalibrationError,
    EndToEndAutocorrelation,
    RadiusOfGyrationAutocorrelation,
    TangentCorrelation,
    bond_length_statistics,
    crossing_poisson_gate,
    end_to_end_autocorrelation,
    estimate_tau_r,
    fit_persistence_length,
    force_extension_summary,
    internal_mode_autocorrelation,
    radius_of_gyration_autocorrelation,
    tangent_correlation,
)


def test_bond_length_statistics_and_frame_level_ci():
    positions = np.array(
        [
            [[0, 0, 0], [1, 0, 0], [3, 0, 0]],
            [[0, 0, 0], [2, 0, 0], [4, 0, 0]],
        ],
        dtype=float,
    )

    stats = bond_length_statistics(positions)

    assert (stats.n_frames, stats.n_bonds, stats.n_samples) == (2, 2, 4)
    assert stats.mean_nm == pytest.approx(1.75)
    assert stats.standard_deviation_nm == pytest.approx(np.std([1, 2, 2, 2], ddof=1))
    assert stats.median_nm == 2.0
    assert stats.minimum_nm == 1.0
    assert stats.maximum_nm == 2.0
    assert stats.mean_ci_nm[0] < stats.mean_nm < stats.mean_ci_nm[1]


def test_bond_statistics_reject_zero_length_and_too_few_frames():
    one_frame = np.array([[[0, 0, 0], [1, 0, 0]]], dtype=float)
    with pytest.raises(CalibrationError, match="at least 2 frames"):
        bond_length_statistics(one_frame)

    repeated = np.array(
        [[[0, 0, 0], [0, 0, 0]], [[0, 0, 0], [0, 0, 0]]], dtype=float
    )
    with pytest.raises(CalibrationError, match="strictly positive"):
        bond_length_statistics(repeated)


def test_tangent_correlation_uses_unit_tangents_and_frame_ci():
    positions = np.array(
        [
            [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]],
            [[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 2, 0]],
        ],
        dtype=float,
    )

    result = tangent_correlation(positions, max_separation_beads=2)

    np.testing.assert_array_equal(result.separation_beads, [0, 1, 2])
    np.testing.assert_allclose(result.mean_correlation, [1.0, 0.75, 0.5])
    assert result.correlation_ci.shape == (3, 2)
    assert result.n_frames == 2


def test_tangent_correlation_rejects_invalid_lag_and_degenerate_bond():
    positions = np.repeat(np.arange(4, dtype=float)[None, :, None], 3, axis=0)
    positions = np.pad(positions, ((0, 0), (0, 0), (0, 2)))
    with pytest.raises(CalibrationError, match="max_separation_beads"):
        tangent_correlation(positions, max_separation_beads=3)

    positions[:, 2] = positions[:, 1]
    with pytest.raises(CalibrationError, match="zero-length"):
        tangent_correlation(positions)


def synthetic_decay(length: float, spacing: float = 2.0) -> TangentCorrelation:
    separation = np.arange(8, dtype=np.int64)
    mean = np.exp(-(separation * spacing) / length)
    return TangentCorrelation(
        separation_beads=separation,
        mean_correlation=mean,
        correlation_ci=np.column_stack([mean, mean]),
        n_frames=20,
        confidence=0.95,
    )


def test_persistence_fit_recovers_known_length_and_ci():
    fit = fit_persistence_length(
        synthetic_decay(50.0, spacing=2.0), mean_bond_length_nm=2.0
    )

    assert fit.value == pytest.approx(50.0)
    assert fit.value_ci == pytest.approx((50.0, 50.0))
    assert fit.r_squared == pytest.approx(1.0)
    assert fit.n_points == 7


def test_persistence_fit_rejects_nondecaying_or_short_signal():
    flat = synthetic_decay(50.0)
    flat = TangentCorrelation(
        flat.separation_beads,
        np.ones_like(flat.mean_correlation),
        flat.correlation_ci,
        flat.n_frames,
        flat.confidence,
    )
    with pytest.raises(CalibrationError, match="negative decay slope"):
        fit_persistence_length(flat, mean_bond_length_nm=2.0)

    short = synthetic_decay(1.0)
    with pytest.raises(CalibrationError, match="three contiguous"):
        fit_persistence_length(short, mean_bond_length_nm=2.0)


def test_persistence_fit_rejects_unnormalized_correlation():
    decay = synthetic_decay(50.0)
    unnormalized = TangentCorrelation(
        decay.separation_beads,
        decay.mean_correlation * 0.9,
        decay.correlation_ci,
        decay.n_frames,
        decay.confidence,
    )
    with pytest.raises(CalibrationError, match="must start"):
        fit_persistence_length(unnormalized, mean_bond_length_nm=2.0)


def tethered_internal_mode_positions(values: list[float], n_beads: int = 5) -> np.ndarray:
    """Embed a scalar mode amplitude in a chain with fixed endpoints."""

    positions = np.zeros((len(values), n_beads, 3), dtype=float)
    positions[:, :, 0] = np.arange(n_beads, dtype=float)
    weights = np.sin(np.pi * np.arange(n_beads) / (n_beads - 1))
    weights[[0, -1]] = 0.0
    positions[:, :, 1] = np.asarray(values)[:, None] * weights[None, :]
    return positions


def test_internal_mode_autocorrelation_matches_manual_values_with_fixed_tethers():
    positions = tethered_internal_mode_positions([-2, -1, 0, 1, 2])
    result = internal_mode_autocorrelation(
        positions, [0, 5, 10, 15, 20], max_lag_frames=2
    )

    np.testing.assert_array_equal(result.lag_blocks, [0, 5, 10])
    np.testing.assert_allclose(result.mean_correlation, [1.0, 0.5, -1 / 6])
    np.testing.assert_array_equal(result.n_time_origins, [5, 4, 3])
    assert result.correlation_ci.shape == (3, 2)
    assert result.mode_number == 1


def test_internal_modes_are_independently_selectable_and_auditable():
    n_beads = 7
    q1 = np.asarray([-2, -1, 0, 1, 2], dtype=float)
    q2 = np.asarray([-2, 2, 0, -2, 2], dtype=float)
    bead = np.arange(n_beads, dtype=float)
    w1 = np.sin(np.pi * bead / (n_beads - 1))
    w2 = np.sin(2 * np.pi * bead / (n_beads - 1))
    positions = np.zeros((len(q1), n_beads, 3), dtype=float)
    positions[:, :, 0] = bead
    positions[:, :, 1] = q1[:, None] * w1 + q2[:, None] * w2

    mode1 = internal_mode_autocorrelation(
        positions, np.arange(5), mode_number=1, max_lag_frames=2
    )
    mode2 = internal_mode_autocorrelation(
        positions, np.arange(5), mode_number=2, max_lag_frames=2
    )

    assert mode1.mode_number == 1
    assert mode2.mode_number == 2
    np.testing.assert_allclose(mode1.mean_correlation, [1.0, 0.5, -1 / 6])
    np.testing.assert_allclose(mode2.mean_correlation, [1.0, -0.625, -5 / 12])


@pytest.mark.parametrize("mode_number", [0, 6, -1, 1.5, True])
def test_internal_mode_rejects_invalid_mode_number(mode_number):
    positions = tethered_internal_mode_positions([-2, -1, 0, 1, 2], n_beads=7)
    with pytest.raises(CalibrationError, match="mode_number"):
        internal_mode_autocorrelation(
            positions,
            np.arange(5),
            mode_number=mode_number,
            max_lag_frames=2,
        )


def test_internal_mode_autocorrelation_rejects_bad_sampling_and_zero_variance():
    positions = tethered_internal_mode_positions([1, 2, 3, 4, 5])
    with pytest.raises(CalibrationError, match="uniformly spaced"):
        internal_mode_autocorrelation(positions, [0, 1, 2, 4, 5])

    # A changing end-to-end vector remains a straight chord and must not be
    # mistaken for internal relaxation.
    static = np.zeros((5, 5, 3), dtype=float)
    for frame, endpoint in enumerate([1, 2, 3, 4, 5]):
        static[frame, :, 0] = np.linspace(0.0, endpoint, 5)
    with pytest.raises(CalibrationError, match="zero or invalid"):
        internal_mode_autocorrelation(static, [0, 1, 2, 3, 4])


def test_historical_end_to_end_entry_point_retains_original_semantics():
    positions = tethered_internal_mode_positions([-2, -1, 0, 1, 2])
    with pytest.raises(CalibrationError, match="end-to-end vector has zero"):
        end_to_end_autocorrelation(
            positions, [0, 5, 10, 15, 20], max_lag_frames=2
        )


def test_internal_mode_acf_and_tau_recover_stationary_exponential_process():
    rng = np.random.default_rng(20260823)
    tau_blocks = 20.0
    rho = math.exp(-1.0 / tau_blocks)
    amplitudes = np.empty(12_000, dtype=float)
    amplitudes[0] = rng.normal()
    noise_scale = math.sqrt(1.0 - rho * rho)
    for frame in range(1, len(amplitudes)):
        amplitudes[frame] = rho * amplitudes[frame - 1] + noise_scale * rng.normal()

    positions = tethered_internal_mode_positions(amplitudes.tolist(), n_beads=9)
    autocorrelation = internal_mode_autocorrelation(
        positions, np.arange(len(positions)), max_lag_frames=100
    )
    fit = estimate_tau_r(autocorrelation, minimum_correlation=0.1)

    np.testing.assert_allclose(
        autocorrelation.mean_correlation[:6],
        np.exp(-np.arange(6) / tau_blocks),
        atol=0.025,
    )
    assert autocorrelation.correlation_ci.shape == (101, 2)
    assert fit.value == pytest.approx(tau_blocks, rel=0.2)
    assert fit.r_squared > 0.98


def test_radius_of_gyration_autocorrelation_matches_scaled_chain_signal():
    scales = np.asarray([8, 9, 10, 11, 12], dtype=float)
    base = np.arange(5, dtype=float) - 2.0
    positions = np.zeros((len(scales), len(base), 3), dtype=float)
    positions[:, :, 0] = scales[:, None] * base[None, :]

    result = radius_of_gyration_autocorrelation(
        positions, [0, 5, 10, 15, 20], max_lag_frames=2
    )

    assert isinstance(result, RadiusOfGyrationAutocorrelation)
    np.testing.assert_array_equal(result.lag_blocks, [0, 5, 10])
    np.testing.assert_allclose(result.mean_correlation, [1.0, 0.5, -1 / 6])
    assert result.mean_radius_of_gyration_nm == pytest.approx(
        10 * math.sqrt(2)
    )
    assert result.correlation_ci.shape == (3, 2)


def test_radius_of_gyration_autocorrelation_rejects_static_size():
    positions = np.repeat(
        tethered_internal_mode_positions([1.0], n_beads=5), 5, axis=0
    )
    with pytest.raises(CalibrationError, match="radius of gyration has zero"):
        radius_of_gyration_autocorrelation(
            positions, np.arange(5), max_lag_frames=2
        )


def test_tau_r_fit_recovers_known_block_time():
    lags = np.arange(0, 80, 10, dtype=np.int64)
    mean = np.exp(-lags / 20.0)
    autocorrelation = EndToEndAutocorrelation(
        lag_blocks=lags,
        mean_correlation=mean,
        correlation_ci=np.column_stack([mean, mean]),
        n_time_origins=np.arange(100, 92, -1),
        confidence=0.95,
    )

    fit = estimate_tau_r(autocorrelation)

    assert fit.value == pytest.approx(20.0)
    assert fit.value_ci == pytest.approx((20.0, 20.0))
    assert fit.r_squared == pytest.approx(1.0)


def test_force_extension_groups_replicates_and_reports_ci():
    result = force_extension_summary(
        force_pn=[0.1, 0.1, 0.2, 0.2, 0.2],
        extension_nm=[10, 12, 18, 20, 22],
        contour_length_nm=100,
    )

    np.testing.assert_allclose(result.force_pn, [0.1, 0.2])
    np.testing.assert_array_equal(result.n_replicas, [2, 3])
    np.testing.assert_allclose(result.mean_extension_nm, [11, 20])
    np.testing.assert_allclose(result.mean_extension_fraction, [0.11, 0.20])
    assert np.all(result.extension_ci_nm[:, 0] < result.mean_extension_nm)
    assert np.all(result.extension_ci_nm[:, 1] > result.mean_extension_nm)


def test_force_extension_rejects_singleton_group_and_unphysical_extension():
    with pytest.raises(CalibrationError, match="fewer than two replicas"):
        force_extension_summary([0.1, 0.1, 0.2], [10, 11, 20], contour_length_nm=100)
    with pytest.raises(CalibrationError, match="between zero"):
        force_extension_summary([0.1, 0.1], [10, 101], contour_length_nm=100)


def test_zero_crossing_gate_passes_at_300_tau_r_exposure():
    result = crossing_poisson_gate(
        0,
        observed_chain_time_blocks=3_000,
        tau_r_blocks=10,
    )

    assert result.exposure_chain_tau_r == 300
    assert result.observed_rate_per_chain_tau_r == 0
    assert result.upper_rate_per_chain_tau_r == pytest.approx(-math.log(0.05) / 300)
    assert result.upper_rate_per_chain_tau_r < 0.01
    assert result.passed


def test_crossing_gate_fails_for_insufficient_exposure_or_any_event():
    too_short = crossing_poisson_gate(
        0, observed_chain_time_blocks=2_990, tau_r_blocks=10
    )
    assert not too_short.passed

    event = crossing_poisson_gate(
        1, observed_chain_time_blocks=1_000_000, tau_r_blocks=10
    )
    assert event.upper_rate_per_chain_tau_r < 0.01
    assert not event.passed


@pytest.mark.parametrize(
    "kwargs",
    [
        {"crossing_count": -1, "observed_chain_time_blocks": 10, "tau_r_blocks": 1},
        {"crossing_count": 0, "observed_chain_time_blocks": 0, "tau_r_blocks": 1},
        {"crossing_count": 0, "observed_chain_time_blocks": 10, "tau_r_blocks": 0},
        {
            "crossing_count": 0,
            "observed_chain_time_blocks": 10,
            "tau_r_blocks": 1,
            "confidence": 1.0,
        },
    ],
)
def test_crossing_gate_rejects_invalid_inputs(kwargs):
    with pytest.raises(CalibrationError):
        crossing_poisson_gate(**kwargs)
