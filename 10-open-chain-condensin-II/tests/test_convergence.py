from __future__ import annotations

import math

import numpy as np
import pytest

from condensin_ii.convergence import (
    ConvergenceError,
    detect_equilibration,
    diagnose_chains,
    integrated_autocorrelation_time,
    polymer_observable_series,
)


def ar1_chains(seed: int, *, chains: int, draws: int, rho: float) -> np.ndarray:
    rng = np.random.default_rng(seed)
    values = np.empty((chains, draws), dtype=float)
    values[:, 0] = rng.normal(size=chains)
    scale = math.sqrt(1.0 - rho * rho)
    for index in range(1, draws):
        values[:, index] = rho * values[:, index - 1] + scale * rng.normal(size=chains)
    return values


def test_iid_chains_pass_rank_rhat_and_ess_thresholds():
    chains = np.random.default_rng(20260824).normal(size=(4, 2_000))
    result = diagnose_chains(chains)

    assert result.rhat < 1.01
    assert result.bulk_ess > 4_000
    assert result.tail_ess > 4_000
    assert result.passed is True


def test_ar1_iact_and_multichain_ess_have_the_expected_scale():
    rho = 0.9
    chains = ar1_chains(314159, chains=4, draws=8_000, rho=rho)
    expected_tau = (1.0 + rho) / (1.0 - rho)
    tau = integrated_autocorrelation_time(chains[0])
    result = diagnose_chains(chains)

    assert tau == pytest.approx(expected_tau, rel=0.3)
    assert result.bulk_ess == pytest.approx(chains.size / expected_tau, rel=0.35)
    assert result.rhat < 1.02


def test_shifted_replica_fails_split_rhat_even_with_many_draws():
    chains = np.random.default_rng(7).normal(size=(4, 2_000))
    chains[-1] += 2.0
    result = diagnose_chains(chains)

    assert result.rhat > 1.1
    assert result.passed is False


def test_chodera_selection_discards_a_strong_initial_transient():
    stationary = ar1_chains(99, chains=1, draws=3_000, rho=0.8)[0]
    signal = stationary.copy()
    signal[:400] += np.linspace(12.0, 0.0, 400)
    result = detect_equilibration(signal, minimum_retained=200)

    assert result.start_index > 200
    assert result.retained_samples > 2_000
    assert result.effective_samples > 200


def test_polymer_observables_are_rigid_motion_invariant():
    rng = np.random.default_rng(11)
    positions = np.cumsum(rng.normal(size=(12, 16, 3)), axis=1)
    angle = 0.73
    rotation = np.array(
        [
            [math.cos(angle), -math.sin(angle), 0.0],
            [math.sin(angle), math.cos(angle), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    transformed = positions @ rotation.T + np.array((100.0, -20.0, 3.0))
    original = polymer_observable_series(positions)
    moved = polymer_observable_series(transformed)

    assert original.keys() == moved.keys()
    for name in original:
        np.testing.assert_allclose(original[name], moved[name], atol=2e-13)


def test_polymer_observables_do_not_depend_on_frame_chunking():
    rng = np.random.default_rng(8675309)
    positions = np.cumsum(rng.normal(size=(17, 21, 3)), axis=1).astype(np.float32)
    single = polymer_observable_series(positions, frame_chunk_size=1)
    uneven = polymer_observable_series(positions, frame_chunk_size=6)
    whole = polymer_observable_series(positions, frame_chunk_size=len(positions))

    assert single.keys() == uneven.keys() == whole.keys()
    for name in single:
        np.testing.assert_array_equal(single[name], uneven[name])
        np.testing.assert_array_equal(single[name], whole[name])


def test_polymer_observables_reject_invalid_frame_chunk_size():
    positions = np.zeros((2, 4, 3))
    with pytest.raises(ConvergenceError, match="frame_chunk_size"):
        polymer_observable_series(positions, frame_chunk_size=0)


def test_convergence_rejects_degenerate_or_short_chains():
    with pytest.raises(ConvergenceError, match="M >= 2"):
        diagnose_chains(np.ones((1, 20)))
    with pytest.raises(ConvergenceError, match="nonzero variance"):
        diagnose_chains(np.ones((2, 20)))
