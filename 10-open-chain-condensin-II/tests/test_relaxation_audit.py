from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pytest

from condensin_ii.hdf5io import PolymerTrajectory, write_polymer_trajectory


SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "02-open-chain-polymer-calibration"
    / "analysis"
    / "relaxation_audit.py"
)
SPEC = importlib.util.spec_from_file_location("phase1_relaxation_audit", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
AUDIT = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = AUDIT
SPEC.loader.exec_module(AUDIT)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _completed_run(path: Path, *, n_frames: int = 32) -> Path:
    path.mkdir()
    n_beads = 12
    bead = np.arange(n_beads, dtype=float)
    positions = np.zeros((n_frames, n_beads, 3), dtype=float)
    positions[:, :, 0] = bead
    # Nonstationary deterministic signals intentionally make convergence
    # insufficient; the audit must report that fact instead of selecting tau.
    for frame in range(n_frames):
        positions[frame, :, 1] = (
            0.2 * np.sin(frame / 4.0) * np.sin(np.pi * bead / (n_beads - 1))
            + 0.1 * np.cos(frame / 3.0) * np.sin(2 * np.pi * bead / (n_beads - 1))
            + 0.05 * np.sin(frame / 2.0) * np.sin(3 * np.pi * bead / (n_beads - 1))
        )
    write_polymer_trajectory(
        path / "polymer_trajectory.h5",
        PolymerTrajectory(
            positions,
            np.arange(n_frames, dtype=np.int64),
            "a" * 64,
        ),
    )
    (path / "crossing_diagnostics.tsv").write_text(
        "interval_index\tcrossing_count\tcandidate_pairs\tminimum_distance_nm\t"
        "max_bead_displacement_nm\tmax_bond_length_nm\n"
        + "".join(
            f"{index}\t0\t0\t1.5\t0.1\t1.1\n" for index in range(n_frames - 1)
        )
    )
    (path / "crossing_events.tsv").write_text(
        "interval_index\tsegment_i\tsegment_j\tfraction\tsign\n"
    )
    (path / "analysis_summary.json").write_text(
        json.dumps(
            {
                "crossing_count": 0,
                "configured_maximum_bond_length_nm": 1.2,
                "bond_limit_violation_intervals": 0,
            }
        )
    )
    (path / "metadata.json").write_text(
        json.dumps({"actual_platform": "CPU", "condition": {"condition_id": "C0"}})
    )
    (path / "summary.json").write_text(json.dumps({"status": "pilot_complete"}))
    files = {}
    for child in path.iterdir():
        if child.is_file():
            files[child.name] = {"bytes": child.stat().st_size, "sha256": _sha256(child)}
    (path / "manifest.json").write_text(json.dumps({"schema_version": 1, "files": files}))
    return path


def test_single_replica_audit_is_descriptive_and_never_claims_gate(tmp_path):
    run = _completed_run(tmp_path / "rep00")
    report = AUDIT.audit_runs([run])

    assert report["read_only"] is True
    assert report["replica_count"] == 1
    assert report["aggregate"]["crossing_count"] == 0
    assert report["aggregate"]["crossing_candidate_pairs"] == 0
    assert report["aggregate"]["bond_limit_violation_intervals"] == 0
    assert report["aggregate"]["maximum_observed_bond_length_nm"] == 1.1
    assert report["aggregate"]["sample_weighted_mean_bond_length_nm"] > 1.0
    assert report["relaxation_exposure_selection"]["status"] == "insufficient"
    assert report["relaxation_exposure_selection"]["selected_tau_blocks"] is None
    assert report["aggregate"]["selected_exposure_chain_tau"] is None
    assert report["production_gate_evaluated"] is False
    assert report["production_gate_passed"] is None
    replica = report["replicas"][0]
    assert set(replica["relaxation_fits"]) == {
        "Q1",
        "Q2",
        "Q3",
        "radius_of_gyration",
    }
    assert set(replica["relaxation_fits"]["Q1"]) == {
        "full",
        "first_half",
        "second_half",
    }
    assert replica["crossing_and_bond_diagnostics"]["events"] == 0


def test_multiple_replicas_are_aggregated_without_absolute_paths(tmp_path):
    first = _completed_run(tmp_path / "rep00")
    second = _completed_run(tmp_path / "rep01")
    report = AUDIT.audit_runs([first, second])

    assert report["replica_count"] == 2
    assert report["aggregate"]["observed_chain_time_blocks"] == 62
    encoded = json.dumps(report)
    assert str(tmp_path) not in encoded
    assert [item["replica_id"] for item in report["replicas"]] == [
        "replica_000",
        "replica_001",
    ]


def test_missing_or_changed_final_manifest_is_rejected(tmp_path):
    active = tmp_path / "active"
    active.mkdir()
    with pytest.raises(AUDIT.AuditError, match="no final manifest"):
        AUDIT.audit_runs([active])

    complete = _completed_run(tmp_path / "complete")
    (complete / "summary.json").write_text("changed")
    with pytest.raises(AUDIT.AuditError, match="differs from final manifest"):
        AUDIT.audit_runs([complete])


def test_cli_writes_stdout_and_refuses_output_overwrite(tmp_path, capsys):
    run = _completed_run(tmp_path / "rep00")
    output = tmp_path / "audit.json"
    assert AUDIT.main([str(run), "--out", str(output)]) == 0
    stdout = capsys.readouterr().out
    assert json.loads(stdout)["kind"] == "phase1_relaxation_convergence_audit"
    assert json.loads(output.read_text()) == json.loads(stdout)

    with pytest.raises(SystemExit) as exc:
        AUDIT.main([str(run), "--out", str(output)])
    assert exc.value.code == 2
