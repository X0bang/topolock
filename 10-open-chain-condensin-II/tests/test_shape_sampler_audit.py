from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import sys

import pytest

from condensin_ii.config import dump_config
from condensin_ii.equilibrium_runner import ShapeSamplerProtocol, run_shape_sampler
from test_equilibrium_runner import tiny_sampler_config


SCRIPT = Path(__file__).resolve().parents[1] / "02-open-chain-polymer-calibration" / "analysis" / "shape_sampler_audit.py"
SPEC = importlib.util.spec_from_file_location("shape_sampler_audit", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
AUDIT = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = AUDIT
SPEC.loader.exec_module(AUDIT)

STAGED_SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "02-open-chain-polymer-calibration"
    / "analysis"
    / "staged_equilibration_audit.py"
)
STAGED_SPEC = importlib.util.spec_from_file_location(
    "staged_equilibration_audit", STAGED_SCRIPT
)
assert STAGED_SPEC is not None and STAGED_SPEC.loader is not None
STAGED = importlib.util.module_from_spec(STAGED_SPEC)
sys.modules[STAGED_SPEC.name] = STAGED
STAGED_SPEC.loader.exec_module(STAGED)


def test_shape_audit_is_read_only_and_requires_four_replicas(tmp_path):
    config = dump_config(tiny_sampler_config(), tmp_path / "config.yaml")
    run = tmp_path / "rep00"
    run_shape_sampler(
        config,
        run,
        target_moves=100,
        checkpoint_every_moves=50,
        protocol=ShapeSamplerProtocol(seed=501, sample_every_moves=10),
    )
    report = AUDIT.audit_shape_sampler_runs([run])

    assert report["read_only"] is True
    assert report["status"] == "insufficient"
    assert report["full_fene_equilibrium_claim"] is False
    assert any("four independent" in reason for reason in report["reasons"])
    assert str(tmp_path) not in json.dumps(report)


def test_shape_audit_rejects_manifest_mutation(tmp_path):
    config = dump_config(tiny_sampler_config(), tmp_path / "config.yaml")
    run = tmp_path / "rep00"
    run_shape_sampler(
        config,
        run,
        target_moves=80,
        checkpoint_every_moves=40,
        protocol=ShapeSamplerProtocol(seed=502, sample_every_moves=10),
    )
    (run / "summary.json").write_text("changed")
    with pytest.raises(AUDIT.ShapeAuditError, match="differs from final manifest"):
        AUDIT.audit_shape_sampler_runs([run])


def _synthetic_burnin(index: int) -> dict:
    observables = {
        "radius_of_gyration_nm": 100.0,
        "Q1_norm_nm": 40.0,
        "Q2_norm_nm": 20.0,
        "Q3_norm_nm": 10.0,
        "mean_adjacent_tangent_dot": 0.86,
    }
    return {
        "replica_id": f"replica_{index:03d}",
        "run_name": f"burnin-{index}",
        "frames": 101,
        "completed_blocks": 200,
        "timestep_femtoseconds": 10.0,
        "collision_rate_per_picosecond": 0.01,
        "target_bond_length_nm": 6.8,
        "target_persistence_length_nm": 50.0,
        "maximum_allowed_bond_length_nm": 7.1,
        "bond_length": {"mean_nm": 6.8},
        "late_persistence_length": {"value": 50.0},
        "initial_observables": observables,
        "late_observables": observables.copy(),
        "crossing_count": 0,
        "bond_limit_violation_intervals": 0,
        "maximum_observed_bond_length_nm": 7.0,
        "shape_sampler": {"source_run_name": f"shape-{index}"},
    }


def test_staged_audit_passes_four_distinct_stable_replicas(tmp_path, monkeypatch):
    shape_audit = tmp_path / "shape-audit.json"
    shape_audit.write_text(
        json.dumps(
            {
                "kind": "fixed_bond_shape_sampler_multichain_audit",
                "status": "pass",
            }
        )
    )
    monkeypatch.setattr(
        STAGED,
        "_one_burnin",
        lambda _path, index: _synthetic_burnin(index),
    )

    report = STAGED.audit_staged_equilibration(
        shape_audit, [tmp_path / f"run-{index}" for index in range(4)]
    )

    assert report["status"] == "pass"
    assert report["reasons"] == []
    assert report["relaxation_time_selected"] is False
    assert report["coupled_readiness"] is False


def test_staged_audit_rejects_crossing_duplicate_source_and_drift(
    tmp_path, monkeypatch
):
    shape_audit = tmp_path / "shape-audit.json"
    shape_audit.write_text(
        json.dumps(
            {
                "kind": "fixed_bond_shape_sampler_multichain_audit",
                "status": "pass",
            }
        )
    )

    def failed_replica(_path, index):
        result = _synthetic_burnin(index)
        result["shape_sampler"]["source_run_name"] = "same-shape"
        result["late_observables"]["radius_of_gyration_nm"] = 130.0
        if index == 3:
            result["crossing_count"] = 1
        return result

    monkeypatch.setattr(STAGED, "_one_burnin", failed_replica)
    report = STAGED.audit_staged_equilibration(
        shape_audit, [tmp_path / f"run-{index}" for index in range(4)]
    )

    assert report["status"] == "insufficient"
    assert any("distinct shape-sampler" in reason for reason in report["reasons"])
    assert any("detected crossing" in reason for reason in report["reasons"])
    assert any("radius_of_gyration_nm" in reason for reason in report["reasons"])
