from __future__ import annotations

import json

import h5py
import pytest

from condensin_ii.config import config_from_dict, dump_config
from condensin_ii.equilibrium_runner import (
    SAMPLER_IMPLEMENTATION_ID,
    ShapeSamplerProtocol,
    load_shape_sampler_final,
    run_shape_sampler,
)
from condensin_ii.runner import run_calibration_pilot


def tiny_sampler_config():
    return config_from_dict(
        {
            "schema_version": 2,
            "condition": {"condition_id": "C0", "motor_activity": "none", "bridge_present": False},
            "polymer": {
                "dna_length_bp": 320,
                "bp_per_bead": 10,
                "bond_length_nm": 2.0,
                "persistence_length_nm": 8.0,
                "excluded_diameter_nm": 2.3,
                "maximum_bond_extension_nm": 0.2,
                "bond_stiffness_kj_per_mol_nm2": 2000.0,
                "excluded_epsilon_kj_per_mol": 4.0,
                "particle_mass_dalton": 100.0,
                "endpoint_guard_beads": 1,
                "initialization_method": "self_avoiding_wlc",
                "initialization_max_attempts": 64,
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
            "motor": {"enabled": False, "mode": "two_sided", "initial_left_bead": 14, "initial_right_bead": 17, "step_size_bp": 10, "max_updates": 2},
            "slip_link": {"enabled": False, "equilibrium_length_nm": 2.0, "stiffness_kj_per_mol_nm2": 20.0, "pre_equilibration_blocks": 0, "capture_radius_nm": 2.0, "activation_ramp_blocks": 0},
            "geometry": {"geometry_id": "G00", "endpoint_separation_nm": 20.0, "endpoint_tether_k_kj_per_mol_nm2": 10.0, "plane_enabled": False, "plane_z_nm": None, "plane_k_kj_per_mol_nm2": 0.0, "body_force_pn": [0.0, 0.0, 0.0], "endpoint_constant_force_pn": 0.0},
            "platform": {"name": "reference", "precision": "double"},
            "seeds": {"initialization_seed": 101, "integrator_seed": 102, "motor_seed": 103},
            "output": {"run_name": "tiny", "directory": "02-open-chain-polymer-calibration/outfile", "checkpoint_every_blocks": 2},
        }
    )


def test_immutable_sampler_output_and_exact_extension_resume(tmp_path):
    config = dump_config(tiny_sampler_config(), tmp_path / "config.yaml")
    protocol = ShapeSamplerProtocol(seed=919, sample_every_moves=10, maximum_angle_radians=0.5)
    parent = tmp_path / "parent"
    child = tmp_path / "child"
    direct = tmp_path / "direct"

    first = run_shape_sampler(config, parent, target_moves=40, checkpoint_every_moves=20, protocol=protocol)
    resumed = run_shape_sampler(config, child, target_moves=70, checkpoint_every_moves=20, protocol=protocol, resume_from=parent)
    run_shape_sampler(config, direct, target_moves=70, checkpoint_every_moves=35, protocol=protocol)

    assert first["completed_moves"] == 40
    assert resumed["resumed"] is True
    assert (parent / "manifest.json").is_file()
    with h5py.File(child / "shape_samples.h5") as child_h5, h5py.File(direct / "shape_samples.h5") as direct_h5:
        assert child_h5["move"][:].tolist() == list(range(10, 71, 10))
        assert child_h5["move"][:].tolist() == direct_h5["move"][:].tolist()
        assert (child_h5["positions_nm"][:] == direct_h5["positions_nm"][:]).all()
    child_latest = json.loads((child / "checkpoint/latest.json").read_text())
    direct_latest = json.loads((direct / "checkpoint/latest.json").read_text())
    assert child_latest["completed_moves"] == direct_latest["completed_moves"] == 70
    assert child_latest["sampler_implementation_id"] == SAMPLER_IMPLEMENTATION_ID
    assert direct_latest["sampler_implementation_id"] == SAMPLER_IMPLEMENTATION_ID
    assert json.loads((parent / "summary.json").read_text())["completed_moves"] == 40

    positions, provenance = load_shape_sampler_final(parent, expected_config=tiny_sampler_config())
    assert positions.shape == (32, 3)
    assert provenance["completed_moves"] == 40
    assert provenance["exact_float64_state"] is True
    assert provenance["sampler_implementation_id"] == SAMPLER_IMPLEMENTATION_ID
    assert provenance["legacy_implicit_implementation_id"] is False
    assert provenance["bending_energy_tracking_error_kj_per_mol"] < 1e-10
    assert provenance["wca_energy_tracking_error_kj_per_mol"] < 1e-10


def test_langevin_runner_consumes_only_manifest_complete_compatible_shape(tmp_path):
    config = dump_config(tiny_sampler_config(), tmp_path / "config.yaml")
    shape = tmp_path / "shape"
    run_shape_sampler(
        config,
        shape,
        target_moves=40,
        checkpoint_every_moves=20,
        protocol=ShapeSamplerProtocol(seed=920, sample_every_moves=10),
    )
    output = tmp_path / "langevin"
    summary = run_calibration_pilot(config, output, max_blocks=2, initial_shape_run=shape)

    assert summary["status"] == "pilot_complete"
    metadata = json.loads((output / "metadata.json").read_text())
    assert metadata["initialization"]["method"] == "fixed_bond_canonical_shape_checkpoint"
    assert metadata["initialization"]["shape_sampler"]["source_run_name"] == "shape"

    (shape / "manifest.json").unlink()
    with pytest.raises(ValueError, match="no final manifest"):
        run_calibration_pilot(
            config,
            tmp_path / "rejected",
            max_blocks=1,
            initial_shape_run=shape,
        )
