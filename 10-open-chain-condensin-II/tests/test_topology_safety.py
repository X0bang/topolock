import importlib.util
import math
from pathlib import Path
import sys

import numpy as np
import pytest

from condensin_ii.polymer import PolymerModel
from condensin_ii.topology_safety import (
    geometric_uncrossability_gate,
    local_contact_statistics,
    wca_energy_kj_per_mol,
)


SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "02-open-chain-polymer-calibration"
    / "analysis"
    / "local_topology_audit.py"
)
SPEC = importlib.util.spec_from_file_location("local_topology_audit", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
AUDIT = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = AUDIT
SPEC.loader.exec_module(AUDIT)


@pytest.fixture
def model():
    return PolymerModel(
        n_beads=4,
        bond_length_nm=1.0,
        maximum_bond_extension_nm=0.2,
        bond_stiffness_kj_per_mol_nm2=100.0,
        excluded_diameter_nm=1.5,
        excluded_epsilon_kj_per_mol=4.0,
        persistence_length_nm=2.0,
    )


def test_contact_statistics_find_exact_nonadjacent_minimum(model):
    positions = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.9, 0.0]]
    )
    result = local_contact_statistics(positions, model)
    assert result.frame_count == 1
    assert result.bead_pair_frames == 3
    assert result.minimum_nonadjacent_bead_distance_nm == pytest.approx(0.9)
    assert result.critical_pair_frames == 0
    assert result.excluded_diameter_pair_frames == 2


def test_geometric_gate_distinguishes_observation_from_hard_core(model):
    safe = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]]
    )
    statistics = local_contact_statistics(np.stack([safe, safe]), model)
    gate = geometric_uncrossability_gate(statistics, model)
    assert gate.required_effective_minimum_separation_nm == pytest.approx(
        1.2 / math.sqrt(2.0)
    )
    assert gate.observed_geometric_criterion_passed
    assert gate.configured_length_criterion_passed
    assert gate.wca_energy_at_critical_separation_kbt > 1.0
    assert gate.hard_core_proof is False


def test_geometric_gate_rejects_critical_penetration(model):
    unsafe = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.5, 0.0]]
    )
    statistics = local_contact_statistics(unsafe, model)
    gate = geometric_uncrossability_gate(statistics, model)
    assert statistics.critical_pair_frames == 1
    assert not gate.observed_geometric_criterion_passed


def test_wca_energy_is_shifted_to_zero_at_cutoff():
    cutoff = 2 ** (1 / 6) * 1.5
    assert wca_energy_kj_per_mol(cutoff, sigma_nm=1.5, epsilon_kj_per_mol=4.0) == 0.0
    assert wca_energy_kj_per_mol(1.0, sigma_nm=1.5, epsilon_kj_per_mol=4.0) > 0.0


def _audit_record(name, model, *, crossing_count=0):
    return (
        {
            "run_name": name,
            "manifest_sha256": "a" * 64,
            "completed_md_steps": 1_000,
            "crossing_count": crossing_count,
            "bond_limit_violation_intervals": 0,
            "segment_ccd_intervals": 10,
            "swept_aabb_candidate_pair_intervals": 2,
            "minimum_segment_distance_nm": 0.9,
            "local_contact_statistics": {
                "wca_contact_pair_frames": 20,
                "critical_pair_frames": 0,
                "minimum_nonadjacent_bead_distance_nm": 0.9,
            },
            "geometric_gate": {"observed_geometric_criterion_passed": True},
        },
        object(),
        model,
    )


def test_local_audit_aggregates_exposure_without_claiming_hard_core(monkeypatch, model):
    monkeypatch.setattr(
        AUDIT,
        "_one_run",
        lambda path: _audit_record(path.name, model),
    )
    report = AUDIT.audit_local_topology([Path("first"), Path("second")])
    assert report["status"] == "pass_empirical"
    assert report["aggregate"]["wca_contact_pair_frames"] == 40
    assert report["aggregate"]["segment_ccd_intervals"] == 20
    assert report["hard_core_proof"] is False
    assert report["replacement_300_tau_gate_evaluated"] is False
    assert report["coupled_readiness"] is False


def test_local_audit_rejects_any_crossing(monkeypatch, model):
    monkeypatch.setattr(
        AUDIT,
        "_one_run",
        lambda path: _audit_record(path.name, model, crossing_count=1),
    )
    report = AUDIT.audit_local_topology([Path("failed")])
    assert report["status"] == "fail"
    assert any("detected crossing" in reason for reason in report["reasons"])
