from __future__ import annotations

import sys
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path

import h5py
import numpy as np


STAGE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STAGE_DIR / "analysis"))
sys.path.insert(0, str(STAGE_DIR / "script"))
sys.path.insert(0, str(STAGE_DIR))

import config
from phase10_reader import (
    CoupledGateError,
    _force_protocol,
    adapt_features,
    adapt_motor_events,
    read_coupled_run,
    scan_coupled_gate,
)
from tests.helpers import make_coupled_run, refresh_manifest


class Phase10AdapterTests(unittest.TestCase):
    def setUp(self) -> None:
        self.cfg = config.load_config(STAGE_DIR / "infile" / "05a_smoke.yaml")

    def test_valid_synthetic_alignment_preserves_realized_mode(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_coupled_run(Path(tmp) / "run")
            run = read_coupled_run(run_dir)
            rows = adapt_features(run, self.cfg)
            self.assertEqual(len(rows), 5)
            self.assertEqual(rows[2]["motor_mode_realized"], "one_sided_left")
            self.assertEqual(rows[4]["motor_mode_realized"], "two_sided")
            self.assertEqual(rows[2]["left_intake"], 1)
            self.assertEqual(rows[2]["right_intake"], 0)
            self.assertEqual(rows[4]["right_intake"], 1)
            self.assertEqual(rows[4]["time_unit"], "simulation_block")
            self.assertEqual(rows[0]["condition_id"], "SYN")
            self.assertEqual(rows[0]["out_of_domain"], "not_evaluated")
            self.assertEqual(len(adapt_motor_events(run)), 2)

    def test_config_hash_mismatch_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_coupled_run(Path(tmp) / "run")
            with h5py.File(run_dir / "lef_trajectory.h5", "r+") as handle:
                handle.attrs["config_sha256"] = "b" * 64
            refresh_manifest(run_dir, "lef_trajectory.h5")
            with self.assertRaisesRegex(CoupledGateError, "config SHA256"):
                read_coupled_run(run_dir)

    def test_resolved_config_hash_mismatch_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_coupled_run(Path(tmp) / "run")
            config_path = run_dir / "config.resolved.yaml"
            config_path.write_text(
                config_path.read_text(encoding="utf-8") + "tampered: true\n",
                encoding="utf-8",
            )
            refresh_manifest(run_dir, "config.resolved.yaml")
            with self.assertRaisesRegex(CoupledGateError, "canonical SHA256"):
                read_coupled_run(run_dir)

    def test_non_boolean_bound_dtype_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_coupled_run(Path(tmp) / "run")
            with h5py.File(run_dir / "lef_trajectory.h5", "r+") as handle:
                del handle["bound"]
                dataset = handle.create_dataset("bound", data=np.array([2, 2, 2], dtype="i1"))
                dataset.attrs["unit"] = "boolean"
            refresh_manifest(run_dir, "lef_trajectory.h5")
            with self.assertRaisesRegex(CoupledGateError, "dtype"):
                read_coupled_run(run_dir)

    def test_multi_event_between_polymer_frames_is_lossless(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_coupled_run(Path(tmp) / "run")
            path = run_dir / "polymer_trajectory.h5"
            with h5py.File(path, "r") as handle:
                positions = np.asarray(handle["positions_nm"])[[0, 4]]
                config_hash = str(handle.attrs["config_sha256"])
            with h5py.File(path, "w") as handle:
                handle.attrs["format"] = "condensin_ii.polymer_trajectory"
                handle.attrs["schema_version"] = np.uint16(1)
                handle.attrs["config_sha256"] = config_hash
                dataset = handle.create_dataset("positions_nm", data=positions.astype("<f4"))
                dataset.attrs["unit"] = "nanometer"
                dataset = handle.create_dataset("md_block", data=np.array([0, 4], dtype="<i8"))
                dataset.attrs["unit"] = "simulation_block"
            refresh_manifest(run_dir, "polymer_trajectory.h5")
            run = read_coupled_run(run_dir)
            features = adapt_features(run, self.cfg)
            events = adapt_motor_events(run)
            self.assertEqual([row["event_id"] for row in events], [0, 1])
            self.assertEqual(len(features), 2)
            self.assertEqual(features[0]["event_id"], "")
            self.assertEqual(features[1]["event_id"], 1)

    def test_resume_lineage_is_manifested_and_strict(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = make_coupled_run(Path(tmp) / "run")
            metadata_path = run_dir / "metadata.json"
            metadata = json.loads(metadata_path.read_text())
            metadata["restart_lineage"]["resumed"] = True
            metadata["resume_segments"] = [
                {"start_md_block": 0},
                {"start_md_block": 2},
            ]
            metadata_path.write_text(json.dumps(metadata), encoding="utf-8")
            checkpoint = run_dir / "checkpoint" / "latest.json"
            checkpoint.parent.mkdir()
            artifacts = {}
            for key, name in (
                ("binary", "context.chk"),
                ("portable", "state.xml"),
                ("motor", "motor_state.json"),
            ):
                path = checkpoint.parent / name
                path.write_bytes(f"synthetic-{key}".encode())
                import hashlib

                artifacts[key] = {
                    "filename": name,
                    "size_bytes": path.stat().st_size,
                    "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                }
            checkpoint.write_text(
                json.dumps(
                    {
                        "config_sha256": metadata["config_sha256"],
                        "next_update_id": 1,
                        "artifacts": artifacts,
                    }
                ),
                encoding="utf-8",
            )
            refresh_manifest(run_dir, "metadata.json")
            refresh_manifest(run_dir, "checkpoint/latest.json")
            for artifact in artifacts.values():
                refresh_manifest(run_dir, f"checkpoint/{artifact['filename']}")
            read_coupled_run(run_dir)
            metadata["resume_segments"][1]["start_md_block"] = 0
            metadata_path.write_text(json.dumps(metadata), encoding="utf-8")
            refresh_manifest(run_dir, "metadata.json")
            with self.assertRaisesRegex(CoupledGateError, "unique and increasing"):
                read_coupled_run(run_dir)

    def test_force_factorial_is_encoded_without_collapse(self) -> None:
        config = {
            "geometry": {
                "endpoint_constant_force_pn": 0.07,
                "endpoint_tether_k_kj_per_mol_nm2": 20.0,
                "endpoint_separation_nm": 1000.0,
                "plane_enabled": True,
                "plane_z_nm": 0.0,
                "plane_k_kj_per_mol_nm2": 10.0,
                "body_force_pn": [0.0, 0.1, 0.0],
            }
        }
        protocol = _force_protocol(config)
        self.assertEqual(protocol["force_condition"], "constant_force")
        self.assertEqual(protocol["endpoint_condition"], "constant_force")
        self.assertEqual(protocol["surface_condition"], "plane")
        self.assertEqual(protocol["field_condition"], "body_force")

    def test_endpoint_frame_is_retained_as_out_of_domain(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run = read_coupled_run(make_coupled_run(Path(tmp) / "run"))
            endpoint_anchors = np.asarray(run.anchors_bead).copy()
            endpoint_anchors[:, 0] = 2
            endpoint_run = replace(run, anchors_bead=endpoint_anchors)
            rows = adapt_features(endpoint_run, self.cfg)
            self.assertEqual(len(rows), 5)
            self.assertTrue(all(row["out_of_domain"] is True for row in rows))
            self.assertTrue(all(row["rho"] == "" for row in rows))
            self.assertEqual(rows[0]["left"], 2)

    def test_cross_stage_fragments_never_open_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "10-open-chain-condensin-II" / "02-open-chain-polymer-calibration" / "outfile" / "p").mkdir(parents=True)
            (root / "10-open-chain-condensin-II" / "02-open-chain-polymer-calibration" / "outfile" / "p" / "polymer_trajectory.h5").touch()
            (root / "10-open-chain-condensin-II" / "03-motor-unit-tests" / "outfile" / "m").mkdir(parents=True)
            (root / "10-open-chain-condensin-II" / "03-motor-unit-tests" / "outfile" / "m" / "lef_trajectory.h5").touch()
            report = scan_coupled_gate(root)
            self.assertEqual(report["status"], "blocked")
            self.assertEqual(report["inventory"]["polymer_only_runs"], 1)
            self.assertEqual(report["inventory"]["motor_only_runs"], 1)


if __name__ == "__main__":
    unittest.main()
