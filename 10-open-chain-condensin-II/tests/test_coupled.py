from __future__ import annotations

from pathlib import Path

import yaml

from condensin_ii.config import config_from_dict, load_config
from condensin_ii.coupled import (
    coupled_dry_run,
    coupled_dry_run_from_path,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
PILOT_CONFIG = PROJECT_ROOT / "04-coupled-pilot/infile/coupled_pilot.yaml"
CONTROL_DIR = PROJECT_ROOT / "04-coupled-pilot/infile"


def test_checked_in_pilot_is_deterministic_and_read_only():
    report = coupled_dry_run_from_path(PILOT_CONFIG)

    assert report["n_beads"] == 2_425
    assert report["total_md_steps"] == 4_000
    assert report["scheduled_motor_update_slots"] == 20
    assert report["activation_protocol_blocks"] == 20
    assert report["post_protocol_motor_update_slots"] == 10
    assert report["motor_updates"] == 10
    assert report["motor_update_budget"] == 10
    assert report["precomputed_motor_events"] == 10
    assert report["precomputed_step_events"] == 10
    assert report["unique_candidate_bonds"] == 11
    assert report["terminal_motor_status"] == "active"
    assert report["condition"] == {
        "condition_id": "E2",
        "scientific_role": "active_two_sided_extrusion",
        "motor_activity": "two_sided",
        "bridge_present": True,
        "active_extrusion": True,
    }
    assert report["requested_platform"] == {
        "name": "cuda",
        "precision": "mixed",
        "device_index": 0,
    }
    assert report["benchmark_required"] is True
    assert report["creates_openmm_context"] is False
    assert report["runs_md"] is False
    activation = report["slip_link_activation"]
    assert activation["initialization_geometry"] == (
        "u_shape_endpoints_z0_midpoint_positive_z"
    )
    assert activation["initial_anchor_distance_nm"] > activation["capture_radius_nm"]
    assert activation["initial_harmonic_energy_kbt"] > activation[
        "high_strain_threshold_kbt"
    ]
    assert activation["high_initial_strain"] is True
    assert activation["safe_to_activate_immediately"] is False
    assert activation["pre_equilibration_blocks"] == 10
    assert activation["activation_ramp_blocks"] == 10
    assert activation["capture_must_be_rechecked_after_pre_equilibration"] is True
    assert report["pilot_ready_for_activation"] is False
    assert report["geometry_forces"] == {
        "internal_curtain_body_force_pn": [0.0, 0.0, 0.0],
        "endpoint_constant_force_pn": 0.0,
        "endpoint_force_application": "equal_and_opposite_along_x",
    }


def test_trajectory_estimate_is_explicit_float32_coordinate_lower_bound():
    config = load_config(PILOT_CONFIG)
    report = coupled_dry_run(config)
    expected_frames = 1 + config.dynamics.total_blocks // config.dynamics.save_every_blocks

    assert report["saved_frames"] == expected_frames
    assert report["trajectory_bytes_lower_bound"] == (
        expected_frames * config.polymer.n_beads * 3 * 4
    )
    assert "float32 xyz only" in report["trajectory_lower_bound_assumption"]


def test_controls_preserve_semantics_and_candidate_bond_counts():
    expected = {
        "C0-baseline.yaml": ("C0", "none", False, 0, "not_loaded"),
        "C1-bridge-only.yaml": ("C1", "frozen", True, 1, "frozen"),
        "C2-atp-off.yaml": ("C2", "atp_off", True, 1, "atp_off"),
    }
    for filename, values in expected.items():
        condition_id, activity, bridge, bond_count, status = values
        report = coupled_dry_run_from_path(CONTROL_DIR / filename)

        assert report["condition"]["condition_id"] == condition_id
        assert report["condition"]["motor_activity"] == activity
        assert report["condition"]["bridge_present"] is bridge
        assert report["condition"]["active_extrusion"] is False
        assert report["scheduled_motor_update_slots"] == 20
        expected_protocol_blocks = 0 if condition_id == "C0" else 20
        assert report["activation_protocol_blocks"] == expected_protocol_blocks
        assert report["motor_updates"] == 0
        assert report["motor_update_budget"] == 0
        assert report["precomputed_motor_events"] == 0
        assert report["precomputed_step_events"] == 0
        assert report["unique_candidate_bonds"] == bond_count
        assert report["terminal_motor_status"] == status
        if bridge:
            assert report["slip_link_activation"]["safe_to_activate_immediately"] is False
        else:
            assert report["slip_link_activation"]["safe_to_activate_immediately"] is None


def test_motor_update_budget_respects_runtime_cap():
    raw = yaml.safe_load(PILOT_CONFIG.read_text(encoding="utf-8"))
    raw["motor"]["max_updates"] = 5
    raw["motor"]["unbind_after_updates"] = None
    report = coupled_dry_run(config_from_dict(raw))

    assert report["motor_updates"] == 10
    assert report["motor_update_budget"] == 5
    assert report["precomputed_motor_events"] == 5
    assert report["terminal_motor_status"] == "active"
