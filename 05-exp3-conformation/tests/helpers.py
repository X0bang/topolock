from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import yaml


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_coupled_run(run_dir: Path, *, config_hash: str | None = None) -> Path:
    run_dir.mkdir(parents=True)
    n = 100
    blocks = np.arange(5, dtype=np.int64)
    base = np.stack(
        [np.arange(n) * 3.4, 2.0 * np.sin(np.arange(n) / 7), np.cos(np.arange(n) / 9)],
        axis=1,
    )
    positions = np.stack([base + [0.0, 0.05 * block, 0.0] for block in blocks]).astype("<f4")
    lef_blocks = np.array([0, 2, 4], dtype="<i8")
    anchors = np.array([[30, 40], [29, 40], [28, 41]], dtype="<i4")

    fields = (
        "schema_version",
        "event_id",
        "event_type",
        "selected_mode",
        "old_left",
        "old_right",
        "new_left",
        "new_right",
        "left_intake",
        "right_intake",
        "total_intake",
        "loop_length",
        "bound",
        "status",
        "remainder_side",
        "reason",
        "rng_state",
    )
    events = [
        [1, 0, "step", "one_sided_left", 30, 40, 29, 40, 1, 0, 1, 11, 1, "active", "left", "", 11],
        [1, 1, "step", "two_sided", 29, 40, 28, 41, 1, 1, 2, 13, 1, "active", "none", "", 12],
    ]
    with (run_dir / "motor_events.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(events)

    config = {
        "schema_version": 2,
        "condition": {"condition_id": "SYN", "motor_activity": "mixed", "bridge_present": True},
        "polymer": {"bp_per_bead": 10, "bond_length_nm": 3.4},
        "dynamics": {"temperature_kelvin": 300.0},
        "motor": {"mode": "mixed"},
        "slip_link": {"enabled": False},
        "geometry": {
            "geometry_id": "G-synthetic",
            "endpoint_constant_force_pn": 0.0,
            "endpoint_tether_k_kj_per_mol_nm2": 0.0,
            "endpoint_separation_nm": 100.0,
            "plane_enabled": False,
            "body_force_pn": [0.0, 0.0, 0.0],
        },
        "seeds": {"initialization_seed": 1, "integrator_seed": 2, "motor_seed": 3},
    }
    canonical = json.dumps(
        config, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    )
    actual_config_hash = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    if config_hash is not None and config_hash != actual_config_hash:
        raise ValueError("fixture config_hash override does not match canonical config")
    config_hash = actual_config_hash

    with h5py.File(run_dir / "polymer_trajectory.h5", "w") as handle:
        handle.attrs["format"] = "condensin_ii.polymer_trajectory"
        handle.attrs["schema_version"] = np.uint16(1)
        handle.attrs["config_sha256"] = config_hash
        dataset = handle.create_dataset("positions_nm", data=positions)
        dataset.attrs["unit"] = "nanometer"
        dataset = handle.create_dataset("md_block", data=blocks)
        dataset.attrs["unit"] = "simulation_block"

    with h5py.File(run_dir / "lef_trajectory.h5", "w") as handle:
        handle.attrs["format"] = "condensin_ii.lef_trajectory"
        handle.attrs["schema_version"] = np.uint16(1)
        handle.attrs["config_sha256"] = config_hash
        for name, data, unit in (
            ("anchors_bead", anchors, "zero_based_bead_index"),
            ("bound", np.ones(3, dtype=bool), "boolean"),
            ("update_id", np.arange(3, dtype="<i8"), "motor_update"),
            ("md_block", lef_blocks, "simulation_block"),
        ):
            dataset = handle.create_dataset(name, data=data)
            dataset.attrs["unit"] = unit
    (run_dir / "config.resolved.yaml").write_text(
        yaml.safe_dump(config, sort_keys=False), encoding="utf-8"
    )
    metadata = {
        "kind": "phase3_coupled_pilot",
        "config_sha256": config_hash,
        "production_gate_evaluated": True,
        "production_gate_passed": True,
        "selected_mode": "one_sided_left",
        "seeds": config["seeds"],
        "restart_lineage": {"resumed": False, "parent_checkpoint": None},
    }
    (run_dir / "metadata.json").write_text(json.dumps(metadata), encoding="utf-8")
    (run_dir / "analysis_summary.json").write_text(
        json.dumps(
            {
                "synthetic": True,
                "runs_md": True,
                "production_gate_evaluated": True,
                "production_gate_passed": True,
                "topology_claim": False,
            }
        ),
        encoding="utf-8",
    )
    files = {}
    for path in run_dir.iterdir():
        if path.name == "manifest.json":
            continue
        files[path.name] = {"bytes": path.stat().st_size, "sha256": sha(path)}
    (run_dir / "manifest.json").write_text(
        json.dumps({"schema_version": 1, "files": files}), encoding="utf-8"
    )
    return run_dir


def refresh_manifest(run_dir: Path, name: str) -> None:
    manifest_path = run_dir / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    path = run_dir / name
    manifest["files"][name] = {"bytes": path.stat().st_size, "sha256": sha(path)}
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
