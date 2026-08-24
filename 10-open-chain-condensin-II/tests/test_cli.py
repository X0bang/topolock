from __future__ import annotations

import json
from pathlib import Path

import pytest

from condensin_ii.cli import main


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_calibration_dry_run_cli(capsys):
    result = main(
        [
            "calibrate-polymer",
            "--config",
            str(
                PROJECT_ROOT
                / "02-open-chain-polymer-calibration/infile/calibration.yaml"
            ),
            "--dry-run",
        ]
    )
    assert result == 0
    report = json.loads(capsys.readouterr().out)
    assert report["n_beads"] == 2_425
    assert report["production_gate_evaluated"] is False


def test_coupled_dry_run_cli(capsys):
    result = main(
        [
            "coupled-dry-run",
            "--config",
            str(PROJECT_ROOT / "04-coupled-pilot/infile/coupled_pilot.yaml"),
        ]
    )
    assert result == 0
    report = json.loads(capsys.readouterr().out)
    assert report["creates_openmm_context"] is False
    assert report["runs_md"] is False
    # The bridge protocol consumes 20 blocks before extrusion may begin, so
    # only the post-ramp motor slots contribute candidate bonds.
    assert report["unique_candidate_bonds"] == 11


def test_motor_generate_metadata_preserves_condition_and_mixture(tmp_path):
    output = tmp_path / "motor"
    result = main(
        [
            "motor-generate",
            "--config",
            str(PROJECT_ROOT / "03-motor-unit-tests/infile/motor.yaml"),
            "--out",
            str(output),
        ]
    )
    assert result == 0
    metadata = json.loads((output / "metadata.json").read_text())
    assert metadata["config_schema_version"] == 2
    assert metadata["condition"]["condition_id"] == "E3"
    assert metadata["configured_motor_mode"] == "mixed"
    assert metadata["two_sided_fraction"] == 0.5


def test_calibration_resume_cli_requires_explicit_new_output():
    with pytest.raises(ValueError, match="requires an explicit new --out"):
        main(
            [
                "calibrate-polymer",
                "--config",
                str(
                    PROJECT_ROOT
                    / "02-open-chain-polymer-calibration/infile/calibration.yaml"
                ),
                "--resume-from",
                "prior-run/checkpoint",
            ]
        )
