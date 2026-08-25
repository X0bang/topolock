from __future__ import annotations

import json
import hashlib
from dataclasses import replace

import numpy as np
import pytest

from condensin_ii.config import config_from_dict, dump_config
from condensin_ii.crossing import CrossingEvent
from condensin_ii.hdf5io import read_polymer_trajectory
import condensin_ii.runner as runner_module
from condensin_ii.runner import calibration_dry_run, run_calibration_pilot


def _tiny_config():
    return config_from_dict(
        {
            "schema_version": 2,
            "condition": {
                "condition_id": "C0",
                "motor_activity": "none",
                "bridge_present": False,
            },
            "polymer": {
                "dna_length_bp": 200,
                "bp_per_bead": 10,
                "bond_length_nm": 0.5,
                "persistence_length_nm": 2.0,
                "excluded_diameter_nm": 0.8,
                "maximum_bond_extension_nm": 0.2,
                "bond_stiffness_kj_per_mol_nm2": 2000.0,
                "excluded_epsilon_kj_per_mol": 2.5,
                "particle_mass_dalton": 100.0,
                "endpoint_guard_beads": 1,
            },
            "dynamics": {
                "temperature_kelvin": 300.0,
                "timestep_femtoseconds": 1.0,
                "collision_rate_per_picosecond": 1.0,
                "md_steps_per_block": 5,
                "blocks_per_motor_update": 2,
                "total_blocks": 4,
                "save_every_blocks": 1,
                "crossing_check_every_blocks": 1,
            },
            "motor": {
                "enabled": False,
                "mode": "two_sided",
                "initial_left_bead": 8,
                "initial_right_bead": 11,
                "step_size_bp": 10,
                "max_updates": 2,
            },
            "slip_link": {
                "enabled": False,
                "equilibrium_length_nm": 0.5,
                "stiffness_kj_per_mol_nm2": 20.0,
                "pre_equilibration_blocks": 0,
                "capture_radius_nm": 0.5,
                "activation_ramp_blocks": 0,
            },
            "geometry": {
                "geometry_id": "G00",
                "endpoint_separation_nm": 3.0,
                "endpoint_tether_k_kj_per_mol_nm2": 10.0,
                "plane_enabled": False,
                "plane_z_nm": None,
                "plane_k_kj_per_mol_nm2": 0.0,
                "body_force_pn": [0.0, 0.0, 0.0],
                "endpoint_constant_force_pn": 0.0,
            },
            "platform": {
                "name": "reference",
                "precision": "double",
            },
            "seeds": {
                "initialization_seed": 101,
                "integrator_seed": 102,
                "motor_seed": 103,
            },
            "output": {
                "run_name": "tiny",
                "directory": "02-open-chain-polymer-calibration/outfile",
                "checkpoint_every_blocks": 2,
            },
        }
    )


def test_calibration_dry_run_is_side_effect_free_and_explicit_about_gate():
    summary = calibration_dry_run(_tiny_config())
    assert summary["n_beads"] == 20
    assert summary["total_md_steps"] == 20
    assert summary["saved_frames_including_initial"] == 5
    assert summary["production_gate_evaluated"] is False


@pytest.mark.integration
def test_tiny_reference_calibration_writes_strict_artifacts(tmp_path):
    config_path = dump_config(_tiny_config(), tmp_path / "tiny.yaml")
    output = tmp_path / "run"
    summary = run_calibration_pilot(config_path, output)
    assert summary["status"] == "pilot_complete"
    assert summary["saved_frames_including_initial"] == 5
    assert summary["production_gate_evaluated"] is False
    trajectory = read_polymer_trajectory(output / "polymer_trajectory.h5")
    assert trajectory.positions_nm.shape == (5, 20, 3)
    assert trajectory.md_block.tolist() == [0, 1, 2, 3, 4]
    assert (output / "polychrom_blocks" / "blocks_0-3.h5").is_file()
    analysis = json.loads((output / "analysis_summary.json").read_text())
    assert analysis["production_gate_passed"] is None
    assert analysis["bond_limit_violation_intervals"] == 0
    assert (output / "environment.txt").is_file()
    assert (output / "crossing_events.tsv").read_text().startswith("interval_index")
    checkpoint = json.loads((output / "checkpoint/latest.json").read_text())
    assert checkpoint["completed_block"] == 4
    assert checkpoint["crossing_interval_count"] == 4
    assert checkpoint["artifacts"]["binary"]["includes_integrator_rng"] is True
    assert checkpoint["artifacts"]["portable"]["exact"] is False
    assert checkpoint["artifacts"]["progress"]["resume_semantics"] == "phase1_progress"
    manifest = json.loads((output / "manifest.json").read_text())
    assert "polymer_trajectory.h5" in manifest["files"]
    metadata = json.loads((output / "metadata.json").read_text())
    assert metadata["config_schema_version"] == 2
    assert metadata["condition"]["condition_id"] == "C0"
    assert metadata["initialization"]["initialization_seed_consumed"] is False
    assert metadata["time_mapping"]["status"] == "dimensionless_only"
    assert metadata["throughput_md_steps_per_second"] > 0


def test_calibration_refuses_to_overwrite(tmp_path):
    config_path = dump_config(_tiny_config(), tmp_path / "tiny.yaml")
    output = tmp_path / "run"
    output.mkdir()
    (output / "keep.txt").write_text("keep")
    with pytest.raises(FileExistsError):
        run_calibration_pilot(config_path, output, max_blocks=1)


@pytest.mark.integration
def test_crossing_is_checkpointed_and_stops_replica_fail_closed(tmp_path, monkeypatch):
    config_path = dump_config(_tiny_config(), tmp_path / "tiny.yaml")
    output = tmp_path / "failed"
    original = runner_module.detect_crossings

    def injected(previous, current, **kwargs):
        _, diagnostics = original(previous, current, **kwargs)
        event = CrossingEvent(kwargs["interval_index"], 0, 2, 0.5, 1)
        return (event,), diagnostics

    monkeypatch.setattr(runner_module, "detect_crossings", injected)
    summary = run_calibration_pilot(config_path, output)
    assert summary["status"] == "failed_crossing"
    assert summary["blocks"] == 1
    assert summary["requested_blocks"] == 4
    assert summary["crossing_count"] == 1
    assert json.loads((output / "termination.json").read_text())["resume_allowed"] is False
    checkpoint = json.loads((output / "checkpoint/latest.json").read_text())
    assert checkpoint["completed_block"] == 1
    assert checkpoint["crossing_event_count"] == 1
    metadata = json.loads((output / "metadata.json").read_text())
    assert metadata["completed_md_steps"] == 5
    assert metadata["fail_closed"]["terminated_on_crossing"] is True
    assert (output / "manifest.json").is_file()

    child = tmp_path / "forbidden-resume"
    with pytest.raises(ValueError, match="fail-closed checkpoint"):
        run_calibration_pilot(config_path, child, resume_from=output)
    assert not child.exists()


@pytest.mark.integration
def test_reference_checkpoint_resume_matches_uninterrupted_and_keeps_parent_immutable(
    tmp_path,
):
    config_path = dump_config(_tiny_config(), tmp_path / "tiny.yaml")
    full = tmp_path / "full"
    resumed = tmp_path / "resumed"
    run_calibration_pilot(config_path, full)
    parent_hashes_before = {
        path.relative_to(full).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in full.rglob("*")
        if path.is_file()
    }

    summary = run_calibration_pilot(
        config_path,
        resumed,
        resume_from=full / "checkpoint/manifest.b000000000002.json",
    )
    assert summary["status"] == "resumed_pilot_complete"
    uninterrupted = read_polymer_trajectory(full / "polymer_trajectory.h5")
    continued = read_polymer_trajectory(resumed / "polymer_trajectory.h5")
    assert np.array_equal(continued.md_block, uninterrupted.md_block)
    assert np.array_equal(continued.positions_nm, uninterrupted.positions_nm)
    assert (resumed / "crossing_diagnostics.tsv").read_bytes() == (
        full / "crossing_diagnostics.tsv"
    ).read_bytes()
    assert (resumed / "crossing_events.tsv").read_bytes() == (
        full / "crossing_events.tsv"
    ).read_bytes()
    part = read_polymer_trajectory(resumed / "polymer_trajectory.part001.h5")
    assert part.md_block.tolist() == [2, 3, 4]
    lineage = json.loads((resumed / "metadata.json").read_text())["restart_lineage"]
    assert lineage["resumed"] is True
    assert lineage["resume_semantics"] == "exact_binary_context"
    assert lineage["integrator_rng_continuity"] is True
    assert lineage["parent_completed_block"] == 2
    parent_hashes_after = {
        path.relative_to(full).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in full.rglob("*")
        if path.is_file()
    }
    assert parent_hashes_after == parent_hashes_before

    nested = full / "resumed-child"
    with pytest.raises(ValueError, match="outside the immutable parent run"):
        run_calibration_pilot(config_path, nested, resume_from=full)
    assert not nested.exists()

    # A process may die after committing its final checkpoint but before
    # materializing reports.  Equal-target resume must therefore be a valid
    # zero-integration finalization into another immutable directory.
    finalized = tmp_path / "finalized"
    final_summary = run_calibration_pilot(
        config_path,
        finalized,
        resume_from=full,
    )
    assert final_summary["completed_from_block"] == 4
    final_trajectory = read_polymer_trajectory(finalized / "polymer_trajectory.h5")
    assert np.array_equal(final_trajectory.positions_nm, uninterrupted.positions_nm)
    assert (finalized / "checkpoint/latest.json").is_file()

    refinalized = tmp_path / "refinalized"
    refinal_summary = run_calibration_pilot(
        config_path,
        refinalized,
        resume_from=finalized,
    )
    assert refinal_summary["completed_from_block"] == 4
    assert (refinalized / "checkpoint/latest.json").is_file()


@pytest.mark.integration
def test_resume_rejects_corrupt_or_mismatched_checkpoint_before_child_creation(tmp_path):
    config = _tiny_config()
    config_path = dump_config(config, tmp_path / "tiny.yaml")
    parent = tmp_path / "parent"
    run_calibration_pilot(config_path, parent, max_blocks=2)

    latest = json.loads((parent / "checkpoint/latest.json").read_text())
    progress = parent / "checkpoint" / latest["artifacts"]["progress"]["filename"]
    progress.write_bytes(progress.read_bytes() + b"corrupt")
    corrupt_child = tmp_path / "corrupt-child"
    with pytest.raises(ValueError, match="size mismatch"):
        run_calibration_pilot(config_path, corrupt_child, resume_from=parent)
    assert not corrupt_child.exists()

    other_parent = tmp_path / "other-parent"
    run_calibration_pilot(config_path, other_parent, max_blocks=2)
    mismatched = replace(
        config,
        seeds=replace(config.seeds, integrator_seed=config.seeds.integrator_seed + 100),
    )
    mismatch_path = dump_config(mismatched, tmp_path / "mismatch.yaml")
    mismatch_child = tmp_path / "mismatch-child"
    with pytest.raises(ValueError, match="config SHA256 mismatch"):
        run_calibration_pilot(mismatch_path, mismatch_child, resume_from=other_parent)
    assert not mismatch_child.exists()
