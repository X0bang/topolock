from __future__ import annotations

import json

import pytest

from condensin_ii.phase0 import (
    _capture,
    inactive_candidate_nonbonded_null_smoke,
    run_phase0_smoke,
)


@pytest.mark.integration
def test_phase0_reference_cpu_and_hdf5_smokes(tmp_path):
    output = tmp_path / "phase0"
    summary = run_phase0_smoke(output, platforms=("Reference", "CPU"))
    assert summary["software_gate"]["status"] == "pass"
    assert summary["required_status"] == "incomplete"
    assert summary["phase0_gate"] == {"status": "incomplete", "complete": False}
    assert summary["cuda_status"] == "not_requested"
    assert summary["cuda_phase3_device_gate"]["status"] == "not_evaluated"
    assert summary["fixed_bond"]["upload_count"] == 1
    assert summary["fixed_bond"]["active_pair_count"] == 1
    assert summary["fixed_bond"]["context_rebuilt"] is False
    assert summary["inactive_candidate_nonbonded_null"]["status"] == "pass"
    assert (output / "project_roundtrip.h5").is_file()
    assert (output / "polychrom_roundtrip" / "blocks_0-1.h5").is_file()
    manifest = json.loads((output / "manifest.json").read_text())
    assert "summary.json" in manifest["files"]


def test_phase0_refuses_to_overwrite(tmp_path):
    output = tmp_path / "phase0"
    output.mkdir()
    (output / "keep.txt").write_text("do not replace")
    with pytest.raises(FileExistsError):
        run_phase0_smoke(output, platforms=("Reference",))


def test_cuda_no_device_has_distinct_classification():
    def no_device():
        raise RuntimeError("Error loading CUDA module: CUDA_ERROR_NO_DEVICE (100)")

    report = _capture("CUDA", no_device)
    assert report["status"] == "fail"
    assert report["classification"] == "no_visible_cuda_device"


@pytest.mark.integration
def test_inactive_candidate_nonbonded_null_is_in_machine_report():
    report = inactive_candidate_nonbonded_null_smoke()
    assert report["status"] == "pass"
    assert report["baseline_nonbonded_energy_kj_per_mol"] > 0
    assert report["max_abs_energy_delta_kj_per_mol"] == 0
    assert report["max_abs_force_delta_kj_per_mol_nm"] == 0
    assert report["baseline_exclusion_count"] == report["candidate_exclusion_count"]


@pytest.mark.integration
def test_requested_cuda_failure_fails_full_phase0_gate(tmp_path, monkeypatch):
    from condensin_ii import phase0

    original = phase0.openmm_platform_smoke

    def smoke(name):
        if name == "CUDA":
            raise RuntimeError("Error loading CUDA module: CUDA_ERROR_NO_DEVICE (100)")
        return original(name)

    monkeypatch.setattr(phase0, "openmm_platform_smoke", smoke)
    summary = run_phase0_smoke(
        tmp_path / "phase0-cuda-fail",
        platforms=("Reference", "CPU", "CUDA"),
    )
    assert summary["software_gate"]["status"] == "pass"
    assert summary["cuda_phase3_device_gate"]["status"] == "fail"
    assert summary["cuda_phase3_device_gate"]["phase3_cuda_authorized"] is False
    assert summary["phase0_gate"] == {"status": "fail", "complete": False}
    assert summary["required_status"] == "fail"
