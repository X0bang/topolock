from __future__ import annotations

import copy
import json
from dataclasses import FrozenInstanceError
from pathlib import Path
import tempfile
import unittest

try:
    import h5py
    import numpy as np
    import yaml
except ImportError:
    h5py = np = yaml = None

from helpers import PROJECT_ROOT, cloned_feature
from topolock_integration.contracts import ADMISSION_SCHEMA, PROVENANCE_SCHEMA, TIME_MAPPING_SCHEMA
from topolock_integration.errors import GateError, ProvenanceError
from topolock_integration.integration import _validate_stage10_attestation
from topolock_integration.openchain import (
    PHASE0_SCHEMA, PHASE1_SCHEMA, PHASE3_SCHEMA, POLYMER_SCHEMA, REQUIRED_ROLES,
    Stage10AdmissionAttestation,
    _load_config, _polymer_physics_sha, audit_stage10_run, require_admissible_stage10_run,
    verify_stage10_manifest,
)
from topolock_integration.provenance import canonical_json, sha256_bytes, sha256_file


PRODUCER_ID = "synthetic-contract-producer/v1"


def _json(path: Path, value: dict) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _manifest(root: Path) -> None:
    files = {
        path.relative_to(root).as_posix(): {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
        for path in sorted(root.rglob("*")) if path.is_file() and path.name != "manifest.json"
    }
    _json(root / "manifest.json", {"schema_version": 1, "files": files})


def _artifact(root: Path, name: str) -> dict:
    path = root / name
    return {"bytes": path.stat().st_size, "sha256": sha256_file(path)}


def _rebind(root: Path, *names: str) -> None:
    provenance = json.loads((root / "provenance.json").read_text())
    for name in names:
        provenance["artifacts"][name] = _artifact(root, name)
    _json(root / "provenance.json", provenance)
    _manifest(root)


def _trusted_audit(root: Path) -> dict:
    """Exercise trust-policy mechanics; synthetic bytes remain non-scientific."""
    metadata = json.loads((root / "metadata.json").read_text())
    return audit_stage10_run(
        root, trusted_output_root=root.parent,
        expected_source_tree_sha256=metadata["source_tree"]["tree_sha256"],
        expected_producer_identity=PRODUCER_ID,
    )


def _config(run_id: str, condition_id: str = "E2") -> dict:
    activity, bridge, motor_enabled = {
        "C0": ("none", False, False), "C1": ("frozen", True, False),
        "C2": ("atp_off", True, False), "E1": ("one_sided", True, True),
        "E2": ("two_sided", True, True), "E3": ("mixed", True, True),
    }[condition_id]
    return {
        "schema_version": 2,
        "condition": {"condition_id": condition_id, "motor_activity": activity, "bridge_present": bridge},
        "polymer": {
            "dna_length_bp": 1000, "bp_per_bead": 10, "bond_length_nm": 6.8,
            "persistence_length_nm": 50.0, "excluded_diameter_nm": 7.2,
            "maximum_bond_extension_nm": 0.2, "bond_stiffness_kj_per_mol_nm2": 100.0,
            "excluded_epsilon_kj_per_mol": 2.0, "particle_mass_dalton": 100.0,
            "endpoint_guard_beads": 1, "initialization_method": "u_shape",
            "initialization_max_attempts": 64,
        },
        "dynamics": {
            "temperature_kelvin": 300.0, "timestep_femtoseconds": 10.0,
            "collision_rate_per_picosecond": 1.0, "md_steps_per_block": 10,
            "blocks_per_motor_update": 2, "total_blocks": 8, "save_every_blocks": 2,
            "crossing_check_every_blocks": 1,
        },
        "motor": {
            "enabled": motor_enabled,
            "mode": {"E1": "one_sided_left", "E3": "mixed"}.get(condition_id, "two_sided"),
            "initial_left_bead": 20,
            "initial_right_bead": 80, "step_size_bp": 20, "max_updates": 4,
            "two_sided_fraction": 1.0 if condition_id == "E3" else None,
            "unbind_after_updates": None,
        },
        "slip_link": {
            "enabled": bridge, "equilibrium_length_nm": 10.0,
            "stiffness_kj_per_mol_nm2": 5.0, "pre_equilibration_blocks": 1 if bridge else 0,
            "capture_radius_nm": 20.0, "activation_ramp_blocks": 1 if bridge else 0,
        },
        "geometry": {
            "geometry_id": "G00", "endpoint_separation_nm": 1000.0,
            "endpoint_tether_k_kj_per_mol_nm2": 5.0, "plane_enabled": False,
            "plane_z_nm": None, "plane_k_kj_per_mol_nm2": 0.0,
            "body_force_pn": [0.0, 0.0, 0.0], "endpoint_constant_force_pn": 0.0,
        },
        "platform": {"name": "cpu", "precision": "mixed", "device_index": None},
        "seeds": {"initialization_seed": 11, "integrator_seed": 12, "motor_seed": 13},
        "output": {"run_name": run_id, "directory": "outfile", "checkpoint_every_blocks": 2},
    }


def _dataset(handle, name: str, data, unit: str) -> None:
    dataset = handle.create_dataset(name, data=data)
    dataset.attrs["unit"] = unit


def build_bundle(
    root: Path, *, geometry_id: str = "G00",
    endpoint_constant_force_pn: float = 0.0, condition_id: str = "E2",
    endpoint_tether_k_kj_per_mol_nm2: float | None = None,
    forge_active_control: bool = False, unbind_after_updates: int | None = None,
) -> Path:
    """Create synthetic bytes for contract mechanics, never scientific evidence."""
    root.mkdir()
    run_id, provenance_id = "synthetic-contract-only", "stage10-contract-prov"
    config = _config(run_id, condition_id)
    config["motor"]["unbind_after_updates"] = unbind_after_updates
    if endpoint_tether_k_kj_per_mol_nm2 is None:
        endpoint_tether_k_kj_per_mol_nm2 = 0.0 if endpoint_constant_force_pn > 0 else 5.0
    has_plane = geometry_id in {"G10", "G11"}
    has_body = geometry_id in {"G01", "G11"}
    config["geometry"].update({
        "geometry_id": geometry_id,
        "plane_enabled": has_plane,
        "plane_z_nm": 0.0 if has_plane else None,
        "plane_k_kj_per_mol_nm2": 5.0 if has_plane else 0.0,
        "body_force_pn": [0.01, 0.0, 0.0] if has_body else [0.0, 0.0, 0.0],
        "endpoint_constant_force_pn": endpoint_constant_force_pn,
        "endpoint_tether_k_kj_per_mol_nm2": endpoint_tether_k_kj_per_mol_nm2,
    })
    (root / "config.resolved.yaml").write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    semantic = canonical_json(config).encode("utf-8")
    (root / "config.semantic.json").write_bytes(semantic)
    config_sha = sha256_bytes(semantic)
    phase1_config = _config(run_id + "-phase1", "C0")
    phase1_config["dynamics"]["total_blocks"] = 300
    phase1_config["geometry"] = json.loads(json.dumps(config["geometry"]))
    phase1_semantic = canonical_json(phase1_config).encode("utf-8")
    (root / "phase1-config.semantic.json").write_bytes(phase1_semantic)
    phase1_config_sha = sha256_bytes(phase1_semantic)
    polymer_physics_sha = _polymer_physics_sha(config)

    source = root / "source_snapshot" / "source.py"
    source.parent.mkdir()
    source.write_text("# synthetic contract-only source\n", encoding="utf-8")
    source_files = {"source.py": {"bytes": source.stat().st_size, "sha256": sha256_file(source)}}
    tree_sha = sha256_bytes(canonical_json(source_files).encode("utf-8"))
    _json(root / "source-manifest.json", {"schema_version": 1, "file_count": 1, "files": source_files, "tree_sha256": tree_sha})
    provenance_source_files = {"source_snapshot/source.py": source_files["source.py"]}
    provenance_tree_sha = sha256_bytes(canonical_json(provenance_source_files).encode("utf-8"))
    _json(root / "provenance-source-manifest.json", {"schema_version": 1, "files": provenance_source_files, "tree_sha256": provenance_tree_sha})

    contract = {
        "$schema": POLYMER_SCHEMA, "schema_version": 1, "config_sha256": config_sha,
        "polymer_physics_sha256": polymer_physics_sha,
        "chain_form": "open_chain", "chain_id": "stage10-contract-chain", "n_beads": 100, "dna_length_bp": 1000,
        "bp_per_bead": 10, "bond_length_nm": 6.8, "persistence_length_nm": 50.0,
        "excluded_diameter_nm": 7.2, "maximum_bond_extension_nm": 0.2,
        "endpoint_guard_beads": 1,
        "crossing_policy": {"execution": "disabled", "ccd_check_every_blocks": 1, "bond_limit_checked": True},
    }
    (root / "polymer-contract.json").write_bytes(canonical_json(contract).encode("utf-8"))
    contract_sha = sha256_file(root / "polymer-contract.json")

    blocks = np.asarray([0, 2, 4, 6, 8], dtype="<i8")
    active_stream = condition_id.startswith("E") or forge_active_control
    stream_condition = condition_id if condition_id.startswith("E") else "E2"
    active_anchors = {
        "E1": [[20, 80], [20, 80], [18, 80], [16, 80], [14, 80]],
        "E2": [[20, 80], [20, 80], [19, 81], [18, 82], [17, 83]],
        "E3": [[20, 80], [20, 80], [19, 81], [18, 82], [17, 83]],
    }[stream_condition]
    if unbind_after_updates == 2:
        active_anchors[-1] = list(active_anchors[-2])
    anchors = np.asarray(
        active_anchors if active_stream else [[20, 80]] * 5,
        dtype="<i4",
    )
    positions = np.zeros((5, 100, 3), dtype="<f4")
    positions[:, :, 0] = np.arange(100, dtype="<f4")
    with h5py.File(root / "polymer_trajectory.h5", "w") as handle:
        handle.attrs["format"] = "condensin_ii.polymer_trajectory"
        handle.attrs["schema_version"] = np.uint16(1)
        handle.attrs["config_sha256"] = config_sha
        _dataset(handle, "positions_nm", positions, "nanometer")
        _dataset(handle, "md_block", blocks, "simulation_block")
    with h5py.File(root / "lef_trajectory.h5", "w") as handle:
        handle.attrs["format"] = "condensin_ii.lef_trajectory"
        handle.attrs["schema_version"] = np.uint16(1)
        handle.attrs["config_sha256"] = config_sha
        _dataset(handle, "anchors_bead", anchors, "zero_based_bead_index")
        bound_values = np.full(5, config["condition"]["bridge_present"], dtype=np.bool_)
        if unbind_after_updates == 2 and active_stream:
            bound_values[-1] = False
        _dataset(handle, "bound", bound_values, "boolean")
        _dataset(handle, "update_id", np.asarray([0, 0, 1, 2, 3], dtype="<i8") if active_stream else np.zeros(5, dtype="<i8"), "motor_update")
        _dataset(handle, "md_block", blocks, "simulation_block")

    time_basis = {
        "basis_id": "openmm-nominal-integrator-v1", "engine": "openmm",
        "coordinate": "simulation_block", "block_definition": "10 OpenMM integration steps",
        "physical_seconds_per_block": 1e-13, "mapping_provenance_ref": provenance_id,
    }
    features = []
    for index, block in enumerate(blocks[:-1].tolist()):
        feature = cloned_feature(index)
        feature.update({"record_id": f"real-frame-{index:03d}", "run_id": run_id, "data_class": "real", "partition_role": "held_out", "source_stage": "10-open-chain-condensin-II", "config_sha256": config_sha, "provenance_ref": provenance_id, "segment_id": "segment-000", "frame_index": index, "md_block": block})
        feature["time_basis"] = time_basis
        feature["loop_geometry"]["chain_id"] = "stage10-contract-chain"
        feature["ctd_state"] = {"mode": "off", "line_id": "off", "bridge_count": 0, "capture_fraction": 0.0, "residence_blocks": 0.0}
        if active_stream:
            left_anchor, right_anchor = active_anchors[index]
            feature["loop_geometry"].update({
                "left_anchor": left_anchor, "right_anchor": right_anchor,
                "loop_length_beads": right_anchor - left_anchor,
                "left_intake": 0 if index < 2 else (2 if stream_condition == "E1" else 1),
                "right_intake": 0 if index < 2 or stream_condition == "E1" else 1,
            })
            feature["motor_state"] = {
                "state": "frozen" if index < 2 else {
                    "E1": "active_one_sided", "E2": "active_two_sided", "E3": "active_mixed",
                }[stream_condition],
                "bound": True, "update_id": max(0, index - 1),
            }
        if not active_stream:
            control_state = {"C0": "motor_off", "C1": "frozen", "C2": "atp_off"}[condition_id]
            feature["motor_state"] = {"state": control_state, "bound": config["condition"]["bridge_present"], "update_id": 0}
            feature["loop_geometry"].update({"left_anchor": 20, "right_anchor": 80, "loop_length_beads": 60, "left_intake": 0, "right_intake": 0})
        if endpoint_constant_force_pn > 0:
            feature["force_protocol"] = {
                "kind": "constant_force", "endpoint_force_pn": endpoint_constant_force_pn,
            }
        elif has_body:
            feature["force_protocol"] = {
                "kind": "curtain_field", "body_force_pn": [0.01, 0.0, 0.0],
            }
        elif endpoint_tether_k_kj_per_mol_nm2 > 0:
            feature["force_protocol"] = {
                "kind": "harmonic_endpoint_tethers", "trap_separation_nm": 1000.0,
                "tether_stiffness_kj_per_mol_nm2": endpoint_tether_k_kj_per_mol_nm2,
            }
        else:
            feature["force_protocol"] = {
                "kind": "fixed_separation", "endpoint_separation_nm": 1000.0,
            }
        features.append(feature)
    (root / "local_features.jsonl").write_text("".join(canonical_json(item) + "\n" for item in features), encoding="utf-8")

    timing = ([{"event_id": index, "event_effective_md_block": int(blocks[index + 2])} for index in range(3)] if active_stream else [])
    _json(root / "event_timing.json", {"$schema": "urn:topolock:integration:event-timing:v1", "run_id": run_id, "config_sha256": config_sha, "semantics": "event_effective_before_frame_at_same_md_block", "records": timing})
    header_fields = (
        "schema_version", "event_id", "event_type", "selected_mode", "old_left",
        "old_right", "new_left", "new_right", "left_intake", "right_intake",
        "total_intake", "loop_length", "bound", "status", "remainder_side",
        "reason", "rng_state",
    )
    motor_rows = []
    if active_stream:
        selected_mode = {"E1": "one_sided_left", "E2": "two_sided", "E3": "two_sided"}[stream_condition]
        rng_state = config["seeds"]["motor_seed"]
        if config["motor"]["mode"] == "mixed":
            rng_state = (rng_state + 0x9E3779B97F4A7C15) & ((1 << 64) - 1)
        for index, (old, new) in enumerate(zip(active_anchors[1:], active_anchors[2:])):
            left_intake, right_intake = old[0] - new[0], new[1] - old[1]
            is_unbind = unbind_after_updates == 2 and index == 2
            motor_rows.append({
                "schema_version": 1, "event_id": index, "event_type": "unbind" if is_unbind else "step",
                "selected_mode": selected_mode, "old_left": old[0], "old_right": old[1],
                "new_left": new[0], "new_right": new[1], "left_intake": left_intake,
                "right_intake": right_intake, "total_intake": left_intake + right_intake,
                "loop_length": new[1] - new[0], "bound": 0 if is_unbind else 1,
                "status": "unbound" if is_unbind else "active",
                "remainder_side": "left", "reason": "scheduled_unbind" if is_unbind else "", "rng_state": rng_state,
            })
    motor_text = "\t".join(header_fields) + "\n" + "".join(
        "\t".join(str(row[name]) for name in header_fields) + "\n" for row in motor_rows
    )
    (root / "motor_events.tsv").write_text(motor_text, encoding="utf-8")

    phase1_source = root / "phase1_source_snapshot" / "runner.py"
    phase1_source.parent.mkdir()
    phase1_source.write_text("# synthetic Phase-1 producer source\n", encoding="utf-8")
    phase1_source_files = {"runner.py": {"bytes": phase1_source.stat().st_size, "sha256": sha256_file(phase1_source)}}
    phase1_source_tree = sha256_bytes(canonical_json(phase1_source_files).encode("utf-8"))
    _json(root / "phase1-source-manifest.json", {"schema_version": 1, "file_count": 1, "files": phase1_source_files, "tree_sha256": phase1_source_tree})
    raw_records = []
    convergence_records = []
    for index in range(3):
        replica_id = f"replica-{index}"
        replica_run_id = f"{run_id}-phase1-{index}"
        replica_config = json.loads(json.dumps(phase1_config))
        replica_config["output"]["run_name"] = replica_run_id
        replica_config["seeds"] = {
            "initialization_seed": 101 + index * 10,
            "integrator_seed": 102 + index * 10,
            "motor_seed": 103 + index * 10,
        }
        config_name = f"phase1/{replica_id}/config.semantic.json"
        config_path = root / config_name
        config_path.parent.mkdir(parents=True)
        config_path.write_bytes(canonical_json(replica_config).encode("utf-8"))
        replica_config_sha = sha256_file(config_path)
        trajectory_name = f"phase1/{replica_id}/observable-trajectory.json"
        trajectory_path = root / trajectory_name
        observations = [
            {"md_block": block, "q1": 1.0, "q2": 2.0, "q3": 3.0, "rg": 4.0}
            for block in range(0, 301, 2)
        ]
        _json(trajectory_path, {
            "$schema": "urn:topolock:stage10:phase1-observable-trajectory:v1",
            "replica_id": replica_id, "run_id": replica_run_id,
            "config_sha256": replica_config_sha,
            "initialization_seed": replica_config["seeds"]["initialization_seed"],
            "integrator_seed": replica_config["seeds"]["integrator_seed"],
            "records": observations,
        })
        ccd_name = f"phase1/{replica_id}/ccd-receipts.json"
        ccd_path = root / ccd_name
        _json(ccd_path, {
            "$schema": "urn:topolock:stage10:phase1-ccd-receipts:v1",
            "replica_id": replica_id, "run_id": replica_run_id,
            "config_sha256": replica_config_sha,
            "records": [
                {"md_block": block, "ccd_checked": True, "crossing_detected": False, "bond_limit_violation": False}
                for block in range(1, 301)
            ],
        })
        convergence_name = f"phase1/{replica_id}/convergence.json"
        convergence_path = root / convergence_name
        windows = [
            {"start_index": start, "end_index": end, "means": {"q1": 1.0, "q2": 2.0, "q3": 3.0, "rg": 4.0}}
            for start, end in ((0, 51), (51, 101), (101, 151))
        ]
        _json(convergence_path, {
            "$schema": "urn:topolock:stage10:phase1-convergence-replica:v1",
            "replica_id": replica_id, "trajectory_sha256": sha256_file(trajectory_path),
            "relative_mean_tolerance": 0.05, "windows": windows,
        })
        raw_records.append({
            "replica_id": replica_id, "run_id": replica_run_id,
            "config_artifact": config_name, "config_sha256": replica_config_sha,
            "initialization_seed": replica_config["seeds"]["initialization_seed"],
            "integrator_seed": replica_config["seeds"]["integrator_seed"],
            "trajectory_artifact": trajectory_name, "trajectory_sha256": sha256_file(trajectory_path),
            "ccd_artifact": ccd_name, "ccd_sha256": sha256_file(ccd_path),
            "convergence_artifact": convergence_name, "convergence_sha256": sha256_file(convergence_path),
        })
        convergence_records.append({
            "replica_id": replica_id, "trajectory_sha256": sha256_file(trajectory_path),
            "convergence_sha256": sha256_file(convergence_path),
        })
    _json(root / "phase1-raw-diagnostics.json", {"$schema": "urn:topolock:stage10:phase1-raw-diagnostics:v1", "config_sha256": phase1_config_sha, "records": raw_records})
    _json(root / "phase1-convergence-windows.json", {"$schema": "urn:topolock:stage10:phase1-convergence-windows:v1", "config_sha256": phase1_config_sha, "window_definition": "trajectory_derived_autocorrelation_and_window_means_v1", "records": convergence_records})
    (root / "phase0-device-smoke.log").write_text("synthetic contract-mechanics CUDA smoke receipt\n", encoding="utf-8")
    _json(root / "phase0-device-report.json", {
        "$schema": "urn:topolock:stage10:phase0-device-report:v1",
        "producer_identity": PRODUCER_ID, "source_tree_sha256": tree_sha,
        "platform": "CUDA", "device_uuid": "synthetic-device-not-scientific",
        "device_name": "synthetic-contract-device", "driver_version": "synthetic",
        "openmm_version": "8.5.2", "visible_device_count": 1,
        "smoke_test_passed": True, "smoke_log_sha256": sha256_file(root / "phase0-device-smoke.log"),
    })
    _json(root / "phase0-evidence.json", {"$schema": PHASE0_SCHEMA, "schema_version": 1, "phase0_gate": {"status": "pass", "complete": True}, "software_gate": {"status": "pass"}, "cuda_phase3_device_gate": {"status": "pass", "phase3_cuda_authorized": True}, "required_status": "pass", "device_report_sha256": sha256_file(root / "phase0-device-report.json")})
    _json(root / "phase1-evidence.json", {"$schema": PHASE1_SCHEMA, "schema_version": 1, "kind": "phase1_polymer_production_gate", "config_sha256": phase1_config_sha, "polymer_physics_sha256": polymer_physics_sha, "phase1_source_tree_sha256": phase1_source_tree, "raw_diagnostics_sha256": sha256_file(root / "phase1-raw-diagnostics.json"), "convergence_windows_sha256": sha256_file(root / "phase1-convergence-windows.json"), "production_gate_evaluated": True, "production_gate_passed": True, "convergence_passed": True, "relaxation_exposure_selection": {"status": "sufficient", "selected_tau_blocks": 1.0}, "aggregate": {"observed_chain_time_blocks": 900, "selected_exposure_chain_tau": 900.0, "crossing_count": 0, "bond_limit_violation_intervals": 0}, "ccd_validation": {"evaluated": True, "passed": True, "check_every_blocks": 1, "sensitivity_passed": True}})
    phase3_receipts = []
    for block in range(1, 9):
        if config["slip_link"]["enabled"]:
            if block == 1:
                phase, fraction, capture = "pre_equilibration", 0.0, True
            elif block == 2:
                phase, fraction, capture = "ramp", 1.0, False
            else:
                phase, fraction, capture = "active", 1.0, False
        else:
            phase, fraction, capture = "inactive", 0.0, False
        phase3_receipts.append({"md_block": block, "ccd_checked": True, "crossing_detected": False, "bond_limit_violation": False, "activation_phase": phase, "capture_recheck_passed": capture, "stiffness_fraction": fraction})
    _json(root / "phase3-block-receipts.json", {"$schema": "urn:topolock:stage10:phase3-block-receipts:v1", "run_id": run_id, "config_sha256": config_sha, "producer_identity": PRODUCER_ID, "source_tree_sha256": tree_sha, "records": phase3_receipts})
    _json(root / "phase3-evidence.json", {"$schema": PHASE3_SCHEMA, "schema_version": 1, "kind": "phase3_coupled_runtime_gate", "run_id": run_id, "config_sha256": config_sha, "coupled_runtime_executed": True, "activation_safety": {"evaluated": True, "passed": True, "pre_equilibration_completed": True, "capture_recheck_passed": True, "stiffness_ramp_completed": True}, "aggregate": {"trajectory_frame_count": 5, "crossing_count": 0, "bond_limit_violation_intervals": 0, "maximum_adjacent_bond_nm": 1.0}, "ccd_validation": {"evaluated": True, "passed": True, "check_every_blocks": 1, "checked_intervals": 8}, "completed_md_block": 8, "block_receipts_sha256": sha256_file(root / "phase3-block-receipts.json")})
    _json(root / "time-mapping-evidence.json", {"$schema": TIME_MAPPING_SCHEMA, "provenance_ref": provenance_id, "status": "nominal_integrator_time", "evaluated": True, "passed": True, "time_basis": time_basis, "calibration_method": "integrator_timestep_times_md_steps_per_block", "derivation": {"kind": "integrator_product", "timestep_seconds": 1e-14, "steps_per_block": 10}, "standard_error_seconds_per_block": 0.0, "cross_engine_rate_allowed": False})

    metadata = {"schema_version": 1, "config_schema_version": 2, "kind": "phase3_coupled", "data_class": "real", "run_id": run_id, "provenance_id": provenance_id, "producer_identity": PRODUCER_ID, "config_sha256": config_sha, "canonical_config_sha256": sha256_file(root / "config.resolved.yaml"), "polymer_contract_sha256": contract_sha, "chain_id": "stage10-contract-chain", "source_tree": {"tree_sha256": tree_sha, "manifest_artifact": "source-manifest.json"}, "n_beads": 100, "completed_md_block": 8}
    _json(root / "metadata.json", metadata)
    gate = {"$schema": ADMISSION_SCHEMA, "run_id": run_id, "config_sha256": config_sha, "source_tree_sha256": tree_sha, "producer_identity": PRODUCER_ID, "polymer_contract_sha256": contract_sha, "phase0": {"evaluated": True, "passed": True, "evidence_artifact": "phase0-evidence.json"}, "phase1": {"evaluated": True, "passed": True, "evidence_artifact": "phase1-evidence.json", "phase1_config_sha256": phase1_config_sha, "polymer_physics_sha256": polymer_physics_sha, "convergence_passed": True, "no_crossing_exposure_tau_r": 900.0}, "phase3": {"evaluated": True, "passed": True, "evidence_artifact": "phase3-evidence.json", "activation_safety_passed": True, "crossing_gate_passed": True, "bond_limit_gate_passed": True}, "time_mapping": {"status": "nominal_integrator_time", "nominal_integrator_seconds_per_block": 1e-13, "cross_engine_rate_allowed": False, "evidence_artifact": "time-mapping-evidence.json"}}
    _json(root / "admission-gates.json", gate)

    artifact_names = [path.relative_to(root).as_posix() for path in root.rglob("*") if path.is_file()]
    artifacts = {name: _artifact(root, name) for name in artifact_names}
    provenance = {"$schema": PROVENANCE_SCHEMA, "provenance_id": provenance_id, "run_id": run_id, "data_class": "real", "source_stage": "10-open-chain-condensin-II", "config_sha256": config_sha, "source_tree_sha256": provenance_tree_sha, "schema_versions": {"feature": 1, "hazard_model": 1, "passage_event": 1, "provenance": 1, "topology_state": 1, "closure_gate": 1, "stage10_admission": 1, "event_timing": 1, "closure_evidence": 1, "time_mapping": 1}, "artifacts": artifacts, "artifact_roles": REQUIRED_ROLES, "software": {"openmm": "8.5.2", "polychrom": "1e9ac0f"}, "seeds": {"initialization_seed": 11, "integrator_seed": 12, "motor_seed": 13}, "lineage": {"segment_id": "segment-000", "parent_segment_id": None, "resume_mode": "fresh", "parent_checkpoint_sha256": None, "parent_rng_state_sha256": None, "terminal_checkpoint_sha256": None, "terminal_rng_state_sha256": None}}
    _json(root / "provenance.json", provenance)
    _manifest(root)
    return root


@unittest.skipIf(h5py is None or np is None or yaml is None, "analysis environment dependencies required")
class OpenChainAdmissionTests(unittest.TestCase):
    def test_runtime_feature_lineage_requires_typed_admission_attestation(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            attestation = _trusted_audit(root)["attestation"]
            features = [json.loads(line) for line in (root / "local_features.jsonl").read_text(encoding="utf-8").splitlines()]
            provenance = json.loads((root / "provenance.json").read_text(encoding="utf-8"))
            records = {provenance["provenance_id"]: provenance}
            roots = {provenance["provenance_id"]: root}
            self.assertEqual(
                _validate_stage10_attestation(features, attestation, records, roots),
                attestation.trust_policy_sha256,
            )
            with self.assertRaisesRegex(ValueError, "typed Stage-10"):
                _validate_stage10_attestation(features, None, records, roots)
            forged = copy.deepcopy(provenance)
            forged["seeds"]["passage_seed"] = 999
            with self.assertRaisesRegex(ValueError, "differs from the admitted disk bytes"):
                _validate_stage10_attestation(
                    features, attestation, {forged["provenance_id"]: forged}, roots,
                )
            (root / "phase0-device-smoke.log").write_text("changed after audit\n", encoding="utf-8")
            with self.assertRaisesRegex(ProvenanceError, "integrity mismatch"):
                _validate_stage10_attestation(features, attestation, records, roots)

    def test_contract_valid_is_distinct_from_external_admission(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            audit = audit_stage10_run(root)
            self.assertTrue(audit["contract_valid"], audit)
            self.assertFalse(audit["admissible"], audit)
            self.assertIsNone(audit["attestation"])
            audit = _trusted_audit(root)
            self.assertTrue(audit["admissible"], audit)
            attestation = audit["attestation"]
            self.assertFalse(attestation.cross_engine_rate_allowed)
            self.assertEqual(attestation.chain_id, "stage10-contract-chain")
            with self.assertRaises(TypeError):
                Stage10AdmissionAttestation(run_id="forged")
            fabricated = object.__new__(Stage10AdmissionAttestation)
            with self.assertRaisesRegex(GateError, "not issued"):
                fabricated.validate_issuance_and_current_bytes()
            with self.assertRaises(FrozenInstanceError):
                attestation.run_id = "forged"
            with self.assertRaises(TypeError):
                attestation.evidence_sha256["phase0-evidence.json"] = "0" * 64
            with self.assertRaisesRegex(GateError, "lineage mismatch"):
                attestation.validate_for_features(
                    run_id=attestation.run_id, config_sha256=attestation.config_sha256,
                    chain_id="forged-chain",
                    feature_stream_sha256=attestation.feature_stream_sha256,
                    feature_provenance_sha256=attestation.feature_provenance_sha256,
                    polymer_contract_sha256=attestation.polymer_contract_sha256,
                    source_tree_sha256=attestation.source_tree_sha256,
                    feature_source_tree_sha256=attestation.feature_source_tree_sha256,
                    time_basis_id=attestation.time_basis_id,
                )
            self.assertEqual(audit["feature_count"], 4)
            self.assertNotEqual(audit["config_sha256"], audit["canonical_config_sha256"])

    def test_attestation_live_check_rehashes_every_manifest_artifact(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            attestation = _trusted_audit(root)["attestation"]
            with (root / "polymer_trajectory.h5").open("ab") as handle:
                handle.write(b"post-audit mutation")
            with self.assertRaisesRegex(ProvenanceError, "integrity mismatch"):
                attestation.validate_issuance_and_current_bytes()

    def test_external_trust_policy_identity_cannot_be_self_substituted(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            audit = audit_stage10_run(
                root, trusted_output_root=root.parent,
                expected_source_tree_sha256="0" * 64,
                expected_producer_identity=PRODUCER_ID,
            )
            self.assertTrue(audit["contract_valid"], audit)
            self.assertFalse(audit["admissible"], audit)
            self.assertIn("external trust policy", audit["reasons"][0])

    def test_inactive_condition_streams_are_motionless_and_admissible(self):
        for condition_id in ("C0", "C1", "C2"):
            with self.subTest(condition_id=condition_id), tempfile.TemporaryDirectory() as directory:
                root = build_bundle(Path(directory) / "run", condition_id=condition_id)
                audit = _trusted_audit(root)
                self.assertTrue(audit["admissible"], audit)
                self.assertEqual(audit["motor_event_count"], 0)

    def test_all_active_condition_modes_have_matching_motion(self):
        for condition_id in ("E1", "E2", "E3"):
            with self.subTest(condition_id=condition_id), tempfile.TemporaryDirectory() as directory:
                root = build_bundle(Path(directory) / "run", condition_id=condition_id)
                audit = _trusted_audit(root)
                self.assertTrue(audit["admissible"], audit)

    def test_scheduled_unbind_is_replayed_by_exact_motor_state_machine(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run", unbind_after_updates=2)
            audit = _trusted_audit(root)
            self.assertTrue(audit["admissible"], audit)
            self.assertEqual((root / "motor_events.tsv").read_text().splitlines()[-1].split("\t")[2], "unbind")

    def test_e2_one_sided_displacement_forgery_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            records = [json.loads(line) for line in (root / "local_features.jsonl").read_text().splitlines()]
            for index, record in enumerate(records):
                left = 20 - 2 * index
                record["loop_geometry"].update({"left_anchor": left, "right_anchor": 80, "loop_length_beads": 80 - left, "right_intake": 0})
            (root / "local_features.jsonl").write_text("".join(canonical_json(record) + "\n" for record in records), encoding="utf-8")
            with h5py.File(root / "lef_trajectory.h5", "r+") as handle:
                handle["anchors_bead"][:] = np.asarray([[20, 80], [20, 80], [18, 80], [16, 80], [14, 80]], dtype="<i4")
            _rebind(root, "local_features.jsonl", "lef_trajectory.h5")
            audit = _trusted_audit(root)
            self.assertFalse(audit["admissible"])
            self.assertTrue(any("motor" in reason.lower() for reason in audit["reasons"]), audit)

    def test_e2_all_frozen_zero_event_forgery_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            records = [json.loads(line) for line in (root / "local_features.jsonl").read_text().splitlines()]
            for record in records:
                record["motor_state"] = {"state": "frozen", "bound": True, "update_id": 0}
                record["loop_geometry"].update({"left_anchor": 20, "right_anchor": 80, "loop_length_beads": 60, "left_intake": 0, "right_intake": 0})
            (root / "local_features.jsonl").write_text("".join(canonical_json(record) + "\n" for record in records), encoding="utf-8")
            _json(root / "event_timing.json", {"$schema": "urn:topolock:integration:event-timing:v1", "run_id": records[0]["run_id"], "config_sha256": records[0]["config_sha256"], "semantics": "event_effective_before_frame_at_same_md_block", "records": []})
            header = (root / "motor_events.tsv").read_text().splitlines()[0]
            (root / "motor_events.tsv").write_text(header + "\n", encoding="utf-8")
            with h5py.File(root / "lef_trajectory.h5", "r+") as handle:
                handle["anchors_bead"][:] = np.asarray([[20, 80]] * 5, dtype="<i4")
                handle["update_id"][:] = 0
            _rebind(root, "local_features.jsonl", "event_timing.json", "motor_events.tsv", "lef_trajectory.h5")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertTrue(any("motor event stream" in reason or "active condition E2" in reason for reason in audit["reasons"]), audit)

    def test_inactive_c1_forged_active_movement_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run", condition_id="C1", forge_active_control=True)
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertTrue(any("inactive condition" in reason or "motor event stream" in reason for reason in audit["reasons"]), audit)

    def test_curtain_field_is_bound_to_config(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run", geometry_id="G01")
            audit = _trusted_audit(root)
            self.assertTrue(audit["admissible"], audit)
            first = json.loads((root / "local_features.jsonl").read_text().splitlines()[0])
            self.assertEqual(first["force_protocol"]["kind"], "curtain_field")

    def test_endpoint_force_protocols_are_mutually_exclusive_and_reachable(self):
        cases = (
            ({}, "harmonic_endpoint_tethers"),
            ({"endpoint_constant_force_pn": 0.07}, "constant_force"),
            ({"endpoint_tether_k_kj_per_mol_nm2": 0.0}, "fixed_separation"),
        )
        for kwargs, expected in cases:
            with self.subTest(expected=expected), tempfile.TemporaryDirectory() as directory:
                root = build_bundle(Path(directory) / "run", **kwargs)
                audit = _trusted_audit(root)
                self.assertTrue(audit["admissible"], audit)
                self.assertEqual(audit["force_protocol"], expected)

    def test_stage10_tether_plus_force_is_not_pure_constant_force(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(
                Path(directory) / "run", endpoint_constant_force_pn=0.07,
                endpoint_tether_k_kj_per_mol_nm2=5.0,
            )
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("pure constant-force protocol unavailable", audit["reasons"][0])

    def test_simultaneous_endpoint_and_body_forces_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(
                Path(directory) / "run", geometry_id="G01",
                endpoint_constant_force_pn=0.07,
            )
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("endpoint constant force", audit["reasons"][0])

    def test_time_mapping_uncertainty_must_be_sub_block(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            evidence = json.loads((root / "time-mapping-evidence.json").read_text())
            evidence["standard_error_seconds_per_block"] = 1e-6
            _json(root / "time-mapping-evidence.json", evidence)
            _rebind(root, "time-mapping-evidence.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertTrue(any(term in audit["reasons"][0] for term in ("uncertainty", "physical block duration")))

    def test_provenance_is_mandatory(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            manifest = json.loads((root / "manifest.json").read_text())
            del manifest["files"]["provenance.json"]
            _json(root / "manifest.json", manifest)
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("provenance.json", audit["missing_artifacts"])

    def test_evidence_content_not_gate_boolean_is_authoritative(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            evidence = json.loads((root / "phase1-evidence.json").read_text())
            evidence["production_gate_evaluated"] = False
            evidence["production_gate_passed"] = None
            _json(root / "phase1-evidence.json", evidence)
            _rebind(root, "phase1-evidence.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("Phase-1 production", audit["reasons"][0])

    def test_current_phase0_cuda_failure_shape_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            evidence = json.loads((root / "phase0-evidence.json").read_text())
            evidence["phase0_gate"] = {"status": "fail", "complete": False}
            evidence["cuda_phase3_device_gate"] = {"status": "fail", "phase3_cuda_authorized": False}
            evidence["required_status"] = "fail"
            _json(root / "phase0-evidence.json", evidence)
            _rebind(root, "phase0-evidence.json")
            self.assertFalse(audit_stage10_run(root)["admissible"])

    def test_phase0_summary_cannot_hide_failed_raw_device_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            device_path = root / "phase0-device-report.json"
            device = json.loads(device_path.read_text())
            device["smoke_test_passed"] = False
            _json(device_path, device)
            evidence_path = root / "phase0-evidence.json"
            evidence = json.loads(evidence_path.read_text())
            evidence["device_report_sha256"] = sha256_file(device_path)
            _json(evidence_path, evidence)
            _rebind(root, "phase0-device-report.json", "phase0-evidence.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["contract_valid"], audit)
            self.assertIn("raw real-device report", audit["reasons"][0])

    def test_fake_two_line_config_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            (root / "config.resolved.yaml").write_text("schema_version: 2\noutput: {}\n", encoding="utf-8")
            _rebind(root, "config.resolved.yaml")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("config", audit["reasons"][0].lower())

    def test_hdf5_dtype_and_units_are_exact(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            with h5py.File(root / "polymer_trajectory.h5", "r+") as handle:
                positions = handle["positions_nm"][:].astype(np.float64)
                del handle["positions_nm"]
                _dataset(handle, "positions_nm", positions, "nanometer")
            _rebind(root, "polymer_trajectory.h5")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("dtype/unit", audit["reasons"][0])

    def test_n_beads_and_anchor_bounds_are_enforced(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            with h5py.File(root / "lef_trajectory.h5", "r+") as handle:
                handle["anchors_bead"][2, 1] = 100
            _rebind(root, "lef_trajectory.h5")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("anchor", audit["reasons"][0])

    def test_initial_anchors_must_match_motor_config(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            records = [json.loads(line) for line in (root / "local_features.jsonl").read_text().splitlines()]
            offsets = [[-10, 10], [-10, 10], [-10, 10], [-10, 10]]
            for record, offset in zip(records, offsets, strict=True):
                record["loop_geometry"]["left_anchor"] += offset[0]
                record["loop_geometry"]["right_anchor"] += offset[1]
                record["loop_geometry"]["loop_length_beads"] += offset[1] - offset[0]
            (root / "local_features.jsonl").write_text("".join(canonical_json(item) + "\n" for item in records), encoding="utf-8")
            with h5py.File(root / "lef_trajectory.h5", "r+") as handle:
                handle["anchors_bead"][:] += np.asarray([-10, 10], dtype="<i4")
            _rebind(root, "local_features.jsonl", "lef_trajectory.h5")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertTrue(any("initial" in reason.lower() or "motor event" in reason.lower() for reason in audit["reasons"]), audit)

    def test_phase1_uses_independent_config_with_shared_physics(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            gate = json.loads((root / "admission-gates.json").read_text())
            metadata = json.loads((root / "metadata.json").read_text())
            self.assertNotEqual(gate["phase1"]["phase1_config_sha256"], metadata["config_sha256"])
            self.assertTrue(_trusted_audit(root)["admissible"])
            phase1 = json.loads((root / "phase1-config.semantic.json").read_text())
            phase1["polymer"]["persistence_length_nm"] = 51.0
            (root / "phase1-config.semantic.json").write_bytes(canonical_json(phase1).encode("utf-8"))
            _rebind(root, "phase1-config.semantic.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])

    def test_phase1_summary_must_recompute_from_raw_diagnostics(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            raw_path = root / "phase1-raw-diagnostics.json"
            raw = json.loads(raw_path.read_text())
            ccd_name = raw["records"][0]["ccd_artifact"]
            ccd_path = root / ccd_name
            ccd = json.loads(ccd_path.read_text())
            ccd["records"][0]["crossing_detected"] = True
            _json(ccd_path, ccd)
            raw["records"][0]["ccd_sha256"] = sha256_file(ccd_path)
            _json(raw_path, raw)
            evidence_path = root / "phase1-evidence.json"
            evidence = json.loads(evidence_path.read_text())
            evidence["raw_diagnostics_sha256"] = sha256_file(raw_path)
            _json(evidence_path, evidence)
            _rebind(root, ccd_name, "phase1-raw-diagnostics.json", "phase1-evidence.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("raw crossing/bond/CCD", audit["reasons"][0])

    def test_phase1_duplicate_replica_identity_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            raw_path = root / "phase1-raw-diagnostics.json"
            raw = json.loads(raw_path.read_text())
            raw["records"][1] = json.loads(json.dumps(raw["records"][0]))
            _json(raw_path, raw)
            evidence_path = root / "phase1-evidence.json"
            evidence = json.loads(evidence_path.read_text())
            evidence["raw_diagnostics_sha256"] = sha256_file(raw_path)
            _json(evidence_path, evidence)
            _rebind(root, "phase1-raw-diagnostics.json", "phase1-evidence.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["contract_valid"], audit)
            self.assertIn("replica identity", audit["reasons"][0])

    def test_phase1_cross_replica_mean_disagreement_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            raw_path = root / "phase1-raw-diagnostics.json"
            index_path = root / "phase1-convergence-windows.json"
            evidence_path = root / "phase1-evidence.json"
            raw = json.loads(raw_path.read_text())
            convergence_index = json.loads(index_path.read_text())
            changed_artifacts = []
            for record, q1_mean in zip(raw["records"], (1.0, 1000.0, -1000.0), strict=True):
                trajectory_name = record["trajectory_artifact"]
                trajectory_path = root / trajectory_name
                trajectory = json.loads(trajectory_path.read_text())
                for observation in trajectory["records"]:
                    observation["q1"] = q1_mean
                _json(trajectory_path, trajectory)
                record["trajectory_sha256"] = sha256_file(trajectory_path)

                convergence_name = record["convergence_artifact"]
                convergence_path = root / convergence_name
                convergence = json.loads(convergence_path.read_text())
                convergence["trajectory_sha256"] = record["trajectory_sha256"]
                for window in convergence["windows"]:
                    window["means"]["q1"] = q1_mean
                _json(convergence_path, convergence)
                record["convergence_sha256"] = sha256_file(convergence_path)

                indexed = next(
                    item for item in convergence_index["records"]
                    if item["replica_id"] == record["replica_id"]
                )
                indexed["trajectory_sha256"] = record["trajectory_sha256"]
                indexed["convergence_sha256"] = record["convergence_sha256"]
                changed_artifacts.extend((trajectory_name, convergence_name))

            _json(raw_path, raw)
            _json(index_path, convergence_index)
            evidence = json.loads(evidence_path.read_text())
            evidence["raw_diagnostics_sha256"] = sha256_file(raw_path)
            evidence["convergence_windows_sha256"] = sha256_file(index_path)
            _json(evidence_path, evidence)
            _rebind(
                root, *changed_artifacts, "phase1-raw-diagnostics.json",
                "phase1-convergence-windows.json", "phase1-evidence.json",
            )

            audit = _trusted_audit(root)
            self.assertFalse(audit["contract_valid"], audit)
            self.assertIn("cross-replica mean convergence", audit["reasons"][0])

    def test_lef_anchors_must_equal_feature_loop_anchors(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            records = [json.loads(line) for line in (root / "local_features.jsonl").read_text().splitlines()]
            records[2]["loop_geometry"]["left_anchor"] = 15
            records[2]["loop_geometry"]["right_anchor"] = 83
            (root / "local_features.jsonl").write_text("".join(canonical_json(item) + "\n" for item in records), encoding="utf-8")
            _rebind(root, "local_features.jsonl")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertTrue(
                any("LEF" in reason or "loop anchors/length" in reason for reason in audit["reasons"]),
                audit,
            )

    def test_last_feature_dt_cannot_exceed_trajectory_evidence(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            records = [json.loads(line) for line in (root / "local_features.jsonl").read_text().splitlines()]
            records[-1]["dt_blocks"] = 4
            (root / "local_features.jsonl").write_text("".join(canonical_json(item) + "\n" for item in records), encoding="utf-8")
            _rebind(root, "local_features.jsonl")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertTrue(any(term in audit["reasons"][0] for term in ("last feature interval", "feature intervals")))

    def test_polymer_contract_semantics_are_bound(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            contract = json.loads((root / "polymer-contract.json").read_text())
            contract["n_beads"] = 99
            (root / "polymer-contract.json").write_bytes(canonical_json(contract).encode("utf-8"))
            _rebind(root, "polymer-contract.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("polymer contract", audit["reasons"][0])

    def test_feature_stage_chain_partition_and_segment_are_exact(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            records = [json.loads(line) for line in (root / "local_features.jsonl").read_text().splitlines()]
            for record in records:
                record.update({"source_stage": "forged-stage", "chain_form": "ring", "partition_role": "calibration", "segment_id": "forged-segment"})
            (root / "local_features.jsonl").write_text("".join(canonical_json(item) + "\n" for item in records), encoding="utf-8")
            _rebind(root, "local_features.jsonl")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("identity", audit["reasons"][0])

    def test_provenance_seeds_must_equal_resolved_config(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            provenance = json.loads((root / "provenance.json").read_text())
            provenance["seeds"]["integrator_seed"] = 999
            _json(root / "provenance.json", provenance)
            _manifest(root)
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("seeds", audit["reasons"][0])

    def test_feature_intake_must_match_effective_motor_event(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            records = [json.loads(line) for line in (root / "local_features.jsonl").read_text().splitlines()]
            records[2]["loop_geometry"]["left_intake"] = 99
            (root / "local_features.jsonl").write_text("".join(canonical_json(item) + "\n" for item in records), encoding="utf-8")
            _rebind(root, "local_features.jsonl")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("motor event", audit["reasons"][0])

    def test_truncated_motor_event_stream_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            timing = json.loads((root / "event_timing.json").read_text())
            timing["records"].pop()
            _json(root / "event_timing.json", timing)
            lines = (root / "motor_events.tsv").read_text().splitlines()
            (root / "motor_events.tsv").write_text("\n".join(lines[:-1]) + "\n", encoding="utf-8")
            _rebind(root, "event_timing.json", "motor_events.tsv")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("scheduled update slot", audit["reasons"][0])

    def test_phase3_crossing_claim_and_hdf5_bond_diagnostic_are_recomputed(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            evidence = json.loads((root / "phase3-evidence.json").read_text())
            evidence["aggregate"]["crossing_count"] = 1
            _json(root / "phase3-evidence.json", evidence)
            _rebind(root, "phase3-evidence.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("crossing/bond", audit["reasons"][0])

    def test_phase3_self_reported_zero_cannot_hide_raw_crossing(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            receipts_path = root / "phase3-block-receipts.json"
            receipts = json.loads(receipts_path.read_text())
            receipts["records"][4]["crossing_detected"] = True
            _json(receipts_path, receipts)
            evidence_path = root / "phase3-evidence.json"
            evidence = json.loads(evidence_path.read_text())
            evidence["block_receipts_sha256"] = sha256_file(receipts_path)
            _json(evidence_path, evidence)
            _rebind(root, "phase3-block-receipts.json", "phase3-evidence.json")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["contract_valid"], audit)
            self.assertIn("not raw-receipt-derived", audit["reasons"][0])

    def test_terminal_hdf5_boundary_is_mandatory(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            with h5py.File(root / "polymer_trajectory.h5", "r+") as handle:
                handle["md_block"][-1] = 7
            _rebind(root, "polymer_trajectory.h5")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertIn("HDF5 frame", audit["reasons"][0])

    def test_source_snapshot_bytes_are_verified_not_self_asserted(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            source = root / "source_snapshot" / "source.py"
            source.write_text("# forged source\n", encoding="utf-8")
            _rebind(root, "source_snapshot/source.py")
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])
            self.assertTrue(any("source manifest" in reason or "source snapshot" in reason for reason in audit["reasons"]), audit)

    def test_motor_cadence_cannot_be_denser_than_feature_frames(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "config.yaml"
            config = _config("cadence-test")
            config["dynamics"].update({"save_every_blocks": 4, "total_blocks": 8})
            path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
            with self.assertRaisesRegex(GateError, "saved feature boundaries"):
                _load_config(path)

    def test_provenance_role_cannot_be_redirected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            provenance = json.loads((root / "provenance.json").read_text())
            provenance["artifact_roles"]["feature_stream"] = "source.py"
            _json(root / "provenance.json", provenance)
            _manifest(root)
            audit = audit_stage10_run(root)
            self.assertFalse(audit["admissible"])

    def test_unsafe_manifest_path_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            manifest = json.loads((root / "manifest.json").read_text())
            manifest["files"]["../escape"] = {"bytes": 1, "sha256": "0" * 64}
            _json(root / "manifest.json", manifest)
            with self.assertRaisesRegex(ProvenanceError, "unsafe"):
                verify_stage10_manifest(root)

    def test_symlink_artifact_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = build_bundle(Path(directory) / "run")
            metadata, original = root / "metadata.json", root / "metadata.real.json"
            metadata.rename(original)
            metadata.symlink_to(original.name)
            manifest = json.loads((root / "manifest.json").read_text())
            manifest["files"]["metadata.json"] = _artifact(root, "metadata.real.json")
            manifest["files"]["metadata.real.json"] = _artifact(root, "metadata.real.json")
            _json(root / "manifest.json", manifest)
            with self.assertRaisesRegex(ProvenanceError, "symlink"):
                verify_stage10_manifest(root)

    def test_current_stage10_archives_remain_fail_closed(self):
        archive = PROJECT_ROOT / "10-open-chain-condensin-II" / "03-motor-unit-tests" / "outfile" / "mixed_rep00-schema2-r1"
        if not archive.exists():
            self.skipTest("optional Stage-10 archive absent")
        audit = audit_stage10_run(archive)
        self.assertFalse(audit["admissible"])
        self.assertIn("provenance.json", audit["missing_artifacts"])
        with self.assertRaises(GateError):
            require_admissible_stage10_run(archive)


if __name__ == "__main__":
    unittest.main()
