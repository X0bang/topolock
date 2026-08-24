from __future__ import annotations

import math

import numpy as np
import pytest
from openmm import unit

from condensin_ii.equilibrium import (
    EquilibriumSamplerError,
    bending_energy_kj_per_mol,
    crankshaft_rotate,
    run_fixed_end_crankshaft,
    wca_energy_kj_per_mol,
)
from condensin_ii.initializer import initialize_self_avoiding_wlc
from condensin_ii.polymer import PolymerModel, build_open_chain_system


@pytest.fixture
def sampler_model() -> PolymerModel:
    return PolymerModel(
        n_beads=32,
        bond_length_nm=2.0,
        maximum_bond_extension_nm=0.2,
        bond_stiffness_kj_per_mol_nm2=2000.0,
        excluded_diameter_nm=2.3,
        excluded_epsilon_kj_per_mol=4.0,
        persistence_length_nm=8.0,
    )


@pytest.fixture
def initial_positions(sampler_model: PolymerModel) -> np.ndarray:
    return initialize_self_avoiding_wlc(
        sampler_model,
        endpoint_separation_nm=20.0,
        seed=1729,
        max_attempts=64,
    ).positions_nm


def test_crankshaft_is_exactly_reversible_and_preserves_fixed_geometry(initial_positions):
    moved = crankshaft_rotate(initial_positions, 3, 24, 0.731)
    restored = crankshaft_rotate(moved, 3, 24, -0.731)

    np.testing.assert_allclose(restored, initial_positions, atol=2e-14)
    np.testing.assert_array_equal(moved[[0, -1, 3, 24]], initial_positions[[0, -1, 3, 24]])
    np.testing.assert_allclose(
        np.linalg.norm(np.diff(moved, axis=0), axis=1),
        np.linalg.norm(np.diff(initial_positions, axis=0), axis=1),
        atol=2e-14,
    )


@pytest.mark.integration
def test_numpy_shape_energy_matches_openmm_reference(sampler_model, initial_positions):
    import openmm

    system = build_open_chain_system(sampler_model, initial_positions)
    integrator = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(initial_positions * unit.nanometer)
    openmm_energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole
    )
    numpy_energy = bending_energy_kj_per_mol(
        initial_positions, sampler_model
    ) + wca_energy_kj_per_mol(initial_positions, sampler_model)
    assert numpy_energy == pytest.approx(openmm_energy, rel=2e-10, abs=2e-10)
    del context, integrator


def test_seeded_sampler_preserves_invariants_and_tracks_exact_energy(
    sampler_model, initial_positions
):
    first = run_fixed_end_crankshaft(
        initial_positions,
        sampler_model,
        n_moves=120,
        seed=20260824,
        maximum_angle_radians=0.8,
        sample_every_moves=20,
    )
    second = run_fixed_end_crankshaft(
        initial_positions,
        sampler_model,
        n_moves=120,
        seed=20260824,
        maximum_angle_radians=0.8,
        sample_every_moves=20,
    )

    np.testing.assert_array_equal(first.state.positions_nm, second.state.positions_nm)
    np.testing.assert_array_equal(first.samples_nm, second.samples_nm)
    np.testing.assert_array_equal(first.state.positions_nm[[0, -1]], initial_positions[[0, -1]])
    np.testing.assert_allclose(
        np.linalg.norm(np.diff(first.state.positions_nm, axis=0), axis=1),
        sampler_model.bond_length_nm,
        atol=2e-12,
    )
    assert 0 < first.state.accepted_moves < first.state.attempted_moves
    assert first.state.bending_energy_kj_per_mol == pytest.approx(
        bending_energy_kj_per_mol(first.state.positions_nm, sampler_model), abs=1e-9
    )
    assert first.state.wca_energy_kj_per_mol == pytest.approx(
        wca_energy_kj_per_mol(first.state.positions_nm, sampler_model), abs=1e-9
    )


def test_split_resume_is_bitwise_identical_to_uninterrupted_run(
    sampler_model, initial_positions
):
    full = run_fixed_end_crankshaft(
        initial_positions,
        sampler_model,
        n_moves=100,
        seed=271828,
        maximum_angle_radians=0.5,
        sample_every_moves=10,
    )
    prefix = run_fixed_end_crankshaft(
        initial_positions,
        sampler_model,
        n_moves=37,
        seed=271828,
        maximum_angle_radians=0.5,
        sample_every_moves=10,
    )
    suffix = run_fixed_end_crankshaft(
        prefix.state.positions_nm,
        sampler_model,
        n_moves=63,
        state=prefix.state,
        maximum_angle_radians=0.5,
        sample_every_moves=10,
    )

    np.testing.assert_array_equal(suffix.state.positions_nm, full.state.positions_nm)
    assert suffix.state.rng_state == full.state.rng_state
    np.testing.assert_array_equal(
        np.concatenate((prefix.sample_move, suffix.sample_move)), full.sample_move
    )
    np.testing.assert_array_equal(
        np.concatenate((prefix.samples_nm, suffix.samples_nm)), full.samples_nm
    )


def test_sampler_rejects_non_fixed_bond_input(sampler_model, initial_positions):
    invalid = initial_positions.copy()
    invalid[10, 0] += 0.01
    with pytest.raises(EquilibriumSamplerError, match="every bond"):
        run_fixed_end_crankshaft(invalid, sampler_model, n_moves=1, seed=1)
