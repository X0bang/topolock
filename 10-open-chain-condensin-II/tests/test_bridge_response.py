from dataclasses import replace

import pytest

from condensin_ii.bridge_response import BridgeCandidate, bridge_energy_kbt


def test_bridge_energy_uses_explicit_thermal_units():
    energy = bridge_energy_kbt(
        14.0,
        equilibrium_length_nm=10.0,
        stiffness_kj_per_mol_nm2=2.0,
        temperature_kelvin=300.0,
    )
    assert energy == pytest.approx(16.0 / (0.00831446261815324 * 300.0))


def test_bridge_candidate_validates_ramp_and_work_budget():
    candidate = BridgeCandidate("probe", 14.0, 1.0)
    candidate.validate()
    with pytest.raises(ValueError):
        replace(candidate, hold_blocks=0).validate()
    with pytest.raises(ValueError):
        replace(candidate, work_budget_kbt=0.0).validate()
