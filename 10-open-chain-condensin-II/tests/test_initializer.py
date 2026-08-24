from __future__ import annotations

import numpy as np
import pytest

from condensin_ii.initializer import (
    discrete_wlc_tangent_correlation,
    initialize_self_avoiding_wlc,
    minimum_nonadjacent_distance_nm,
)
from condensin_ii.polymer import PolymerModel


@pytest.fixture
def wlc_model() -> PolymerModel:
    return PolymerModel(
        n_beads=96,
        bond_length_nm=6.8,
        maximum_bond_extension_nm=0.3,
        bond_stiffness_kj_per_mol_nm2=2000.0,
        excluded_diameter_nm=7.3,
        excluded_epsilon_kj_per_mol=4.0,
        persistence_length_nm=50.0,
    )


def test_initializer_is_seeded_and_satisfies_all_hard_geometry_gates(wlc_model):
    kwargs = dict(
        endpoint_separation_nm=180.0,
        seed=112358,
        max_attempts=64,
    )
    first = initialize_self_avoiding_wlc(wlc_model, **kwargs)
    second = initialize_self_avoiding_wlc(wlc_model, **kwargs)

    assert np.array_equal(first.positions_nm, second.positions_nm)
    assert first.attempts == second.attempts
    assert np.linalg.norm(first.positions_nm[-1] - first.positions_nm[0]) == pytest.approx(
        180.0, abs=1e-6
    )
    assert first.positions_nm[0] == pytest.approx((-90.0, 0.0, 0.0), abs=1e-6)
    assert first.positions_nm[-1] == pytest.approx((90.0, 0.0, 0.0), abs=1e-6)
    bond_lengths = np.linalg.norm(np.diff(first.positions_nm, axis=0), axis=1)
    assert np.max(np.abs(bond_lengths - wlc_model.bond_length_nm)) < 1e-8
    assert np.all(
        np.abs(bond_lengths - wlc_model.bond_length_nm)
        <= wlc_model.maximum_bond_extension_nm
    )
    assert first.minimum_nonadjacent_distance_nm >= wlc_model.excluded_diameter_nm
    assert minimum_nonadjacent_distance_nm(first.positions_nm) == pytest.approx(
        first.minimum_nonadjacent_distance_nm
    )


def test_discrete_wlc_local_correlation_matches_theory_as_an_ensemble(wlc_model):
    measured = []
    for seed in range(20):
        result = initialize_self_avoiding_wlc(
            wlc_model,
            endpoint_separation_nm=180.0,
            seed=seed,
            max_attempts=64,
        )
        measured.append(result.mean_adjacent_tangent_dot)

    exact = discrete_wlc_tangent_correlation(50.0, 6.8)
    continuum = np.exp(-6.8 / 50.0)
    assert exact == pytest.approx(0.8640008, abs=1e-5)
    assert exact == pytest.approx(continuum, abs=0.012)
    assert np.mean(measured) == pytest.approx(exact, abs=0.035)


def test_initializer_fails_after_a_bounded_number_of_attempts(wlc_model):
    impossible_self_avoidance = PolymerModel(
        **{
            **wlc_model.__dict__,
            "n_beads": 24,
            "excluded_diameter_nm": 13.5,
        }
    )
    with pytest.raises(RuntimeError, match="after 3 attempts"):
        initialize_self_avoiding_wlc(
            impossible_self_avoidance,
            endpoint_separation_nm=6.8,
            seed=7,
            max_attempts=3,
        )


@pytest.mark.parametrize(
    "separation",
    [0.0, -1.0, 95 * 6.8, np.inf],
)
def test_initializer_rejects_invalid_endpoint_targets(wlc_model, separation):
    with pytest.raises(ValueError, match="strictly within"):
        initialize_self_avoiding_wlc(
            wlc_model,
            endpoint_separation_nm=separation,
            seed=1,
        )
