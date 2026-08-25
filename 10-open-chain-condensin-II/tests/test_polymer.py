from __future__ import annotations

import gc
import numpy as np
import openmm
from openmm import unit
import pytest

from condensin_ii.polymer import (
    GeometryForces,
    PolymerModel,
    build_open_chain_system,
    create_polychrom_simulation,
    derived_velocity_seed,
    create_context,
    make_integrator,
    positions_from_context,
    straight_chain,
    u_shaped_chain,
)


@pytest.fixture
def model() -> PolymerModel:
    return PolymerModel(
        n_beads=12,
        bond_length_nm=0.5,
        maximum_bond_extension_nm=0.2,
        bond_stiffness_kj_per_mol_nm2=2000.0,
        excluded_diameter_nm=0.8,
        excluded_epsilon_kj_per_mol=2.5,
        persistence_length_nm=2.0,
    )


def test_topology_gate_rejects_bonds_that_can_span_excluded_diameter(model):
    unsafe = PolymerModel(
        **{
            **model.__dict__,
            "maximum_bond_extension_nm": 0.3,
        }
    )
    with pytest.raises(ValueError, match="maximum bond length"):
        unsafe.validate()


def test_straight_chain_has_exact_spacing_and_center(model):
    positions = straight_chain(model)
    assert positions.shape == (model.n_beads, 3)
    assert np.linalg.norm(positions[1:] - positions[:-1], axis=1) == pytest.approx(
        model.bond_length_nm
    )
    assert positions.mean(axis=0) == pytest.approx(0.0)


def test_u_shape_preserves_contour_spacing_and_endpoint_separation(model):
    positions = u_shaped_chain(model, endpoint_separation_nm=1.0)
    distances = np.linalg.norm(positions[1:] - positions[:-1], axis=1)
    assert distances.max() <= model.bond_length_nm * 1.001
    assert np.linalg.norm(positions[-1] - positions[0]) == pytest.approx(1.0)
    assert positions[0, 2] == pytest.approx(0.0)
    assert positions[-1, 2] == pytest.approx(0.0)
    assert positions[:, 2].min() >= -1e-12
    assert positions[len(positions) // 2, 2] > 0


def test_system_force_counts_and_no_backbone_closure(model):
    positions = straight_chain(model)
    system = build_open_chain_system(model, positions)
    assert system.getNumParticles() == model.n_beads
    assert system.getNumForces() == 3
    backbone = system.getForce(0)
    bending = system.getForce(1)
    excluded = system.getForce(2)
    assert backbone.getNumBonds() == model.n_beads - 1
    assert bending.getNumAngles() == model.n_beads - 2
    assert excluded.getNumExclusions() == model.n_beads - 1
    endpoints = {
        tuple(backbone.getBondParameters(index)[:2])
        for index in range(backbone.getNumBonds())
    }
    assert (0, model.n_beads - 1) not in endpoints


@pytest.mark.integration
def test_reference_tiny_dynamics_remains_finite(model):
    positions = straight_chain(model)
    geometry = GeometryForces(endpoint_tether_k_kj_per_mol_nm2=10.0)
    system = build_open_chain_system(model, positions, geometry=geometry)
    integrator = make_integrator(
        temperature_kelvin=model.temperature_kelvin,
        collision_rate_per_picosecond=1.0,
        timestep_femtoseconds=1.0,
        seed=123,
    )
    context = create_context(system, integrator, platform_name="Reference")
    try:
        context.setPositions(positions * unit.nanometer)
        context.setVelocitiesToTemperature(model.temperature_kelvin * unit.kelvin, 123)
        initial = context.getState(getEnergy=True).getPotentialEnergy()
        integrator.step(10)
        final = context.getState(getEnergy=True).getPotentialEnergy()
        result = positions_from_context(context)
        assert np.isfinite(initial.value_in_unit(unit.kilojoule_per_mole))
        assert np.isfinite(final.value_in_unit(unit.kilojoule_per_mole))
        assert np.isfinite(result).all()
    finally:
        del context
        del integrator


def test_internal_body_force_and_endpoint_constant_force_are_distinct(model):
    positions = straight_chain(model)
    with pytest.raises(ValueError, match="positive plane stiffness"):
        build_open_chain_system(
            model,
            positions,
            geometry=GeometryForces(plane_z_nm=0.0),
        )
    with pytest.raises(ValueError, match="located at z=0"):
        build_open_chain_system(
            model,
            positions,
            geometry=GeometryForces(
                plane_z_nm=1.0,
                plane_k_kj_per_mol_nm2=10.0,
            ),
        )
    system = build_open_chain_system(
        model,
        positions,
        geometry=GeometryForces(
            body_force_pn=(0.07, 0.0, 0.0),
            endpoint_constant_force_pn=0.07,
        ),
    )
    body = system.getForce(system.getNumForces() - 2)
    endpoint = system.getForce(system.getNumForces() - 1)
    assert body.getName() == "internal_curtain_body_force"
    assert body.getNumParticles() == model.n_beads - 2
    assert endpoint.getName() == "endpoint_constant_force"
    assert endpoint.getNumParticles() == 2
    assert endpoint.getParticleParameters(0)[0] == 0
    assert endpoint.getParticleParameters(1)[0] == model.n_beads - 1


def test_platform_selection_is_explicit(model):
    positions = straight_chain(model)
    system = build_open_chain_system(model, positions)
    integrator = openmm.VerletIntegrator(0.001)
    context = create_context(system, integrator, platform_name="CPU")
    try:
        assert context.getPlatform().getName() == "CPU"
    finally:
        del context
        del integrator


@pytest.mark.integration
def test_polychrom_lifecycle_runs_project_forces(model):
    positions = straight_chain(model)
    simulation = create_polychrom_simulation(
        model,
        positions,
        platform_name="Reference",
        integrator_seed=321,
    )
    result = simulation.do_block(5, save=False)
    assert result["block"] == 0
    assert np.isfinite(result["pos"]).all()
    assert simulation.context.getPlatform().getName() == "Reference"


@pytest.mark.integration
def test_seeded_velocity_initialization_and_block_partition_are_exact(model):
    positions = straight_chain(model)
    one_block = create_polychrom_simulation(
        model,
        positions,
        platform_name="Reference",
        integrator_seed=654,
    )
    # OpenMM does not promise identical stochastic streams for two independently
    # active Contexts with the same seed.  Save an instantiated stream, finish
    # the direct branch, destroy its Context, then restore the paired branch.
    one_block.do_block(5, save=False)
    checkpoint = one_block.context.createCheckpoint()
    direct = one_block.do_block(10, save=False)
    del one_block
    gc.collect()
    two_blocks = create_polychrom_simulation(
        model,
        positions,
        platform_name="Reference",
        integrator_seed=654,
    )
    two_blocks.context.loadCheckpoint(checkpoint)
    two_blocks.do_block(5, save=False)
    partitioned = two_blocks.do_block(5, save=False)

    np.testing.assert_array_equal(direct["pos"], partitioned["pos"])
    assert derived_velocity_seed(654) == derived_velocity_seed(654)
    assert derived_velocity_seed(654) != derived_velocity_seed(655)
