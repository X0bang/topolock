from dataclasses import replace

import pytest

from condensin_ii.collision_challenge import (
    CollisionChallengeResult,
    CollisionChallengeSpec,
    collision_matrix_gate,
    initial_collision_positions,
    production_collision_model,
    run_collision_challenge,
    zero_failure_upper_probability,
)


def _result(*, timestep=10.0, passed=True, crossings=0):
    return CollisionChallengeResult(
        spec={
            "angle_degrees": 90.0,
            "impact_speed_nm_per_ps": 1.0,
            "timestep_femtoseconds": timestep,
            "seed": 1,
            "initial_center_height_nm": 12.0,
            "collision_rate_per_picosecond": 0.01,
            "temperature_kelvin": 300.0,
        },
        requested_platform="Reference",
        actual_platform="Reference",
        integrated_steps=10,
        simulated_picoseconds=0.1,
        elapsed_seconds=0.01,
        contact_engaged=True,
        rebounded=True,
        crossing_count=crossings,
        finite=True,
        maximum_bond_length_nm=6.9,
        minimum_intersegment_bead_distance_nm=6.0,
        minimum_segment_distance_nm=3.0,
        maximum_potential_energy_kj_per_mol=100.0,
        passed=passed,
        error=None,
    )


def test_collision_geometry_contains_two_separate_centered_segments():
    model = production_collision_model()
    spec = CollisionChallengeSpec(90.0, 1.0, 10.0, 101)
    positions = initial_collision_positions(model, spec)
    assert positions.shape == (4, 3)
    assert positions[:2, 2].tolist() == [0.0, 0.0]
    assert positions[2:, 2].tolist() == [12.0, 12.0]
    assert positions[0, 0] == pytest.approx(-model.bond_length_nm / 2)
    assert positions[2, 1] == pytest.approx(-model.bond_length_nm / 2)


@pytest.mark.parametrize(
    "field,value",
    (
        ("angle_degrees", 0.0),
        ("angle_degrees", 91.0),
        ("impact_speed_nm_per_ps", 0.0),
        ("timestep_femtoseconds", -1.0),
        ("seed", 0),
    ),
)
def test_collision_spec_rejects_invalid_values(field, value):
    spec = replace(CollisionChallengeSpec(90.0, 1.0, 10.0, 101), **{field: value})
    with pytest.raises(ValueError):
        spec.validate()


def test_exact_zero_failure_bound_reaches_one_percent_at_299_trials():
    assert zero_failure_upper_probability(298) > 0.01
    assert zero_failure_upper_probability(299) < 0.01


def test_matrix_gate_requires_each_timestep_to_pass_independently():
    complete = [_result(timestep=10.0) for _ in range(299)] + [
        _result(timestep=5.0) for _ in range(299)
    ]
    assert collision_matrix_gate(complete).passed

    insufficient_half = collision_matrix_gate(complete[:-1])
    assert not insufficient_half.passed
    assert not insufficient_half.timestep_groups["5"]["passed"]

    failed = complete.copy()
    failed[10] = _result(timestep=10.0, passed=False, crossings=1)
    gate = collision_matrix_gate(failed)
    assert not gate.passed
    assert gate.crossing_count == 1


@pytest.mark.integration
def test_reference_challenge_engages_and_rebounds_without_crossing():
    result = run_collision_challenge(
        CollisionChallengeSpec(90.0, 3.0, 10.0, 107),
        platform_name="Reference",
        precision="double",
    )
    assert result.actual_platform == "Reference"
    assert result.contact_engaged
    assert result.rebounded
    assert result.crossing_count == 0
    assert result.maximum_bond_length_nm < 7.1
    assert result.passed
