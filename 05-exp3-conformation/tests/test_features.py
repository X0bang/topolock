from __future__ import annotations

import sys
import unittest
import json
import tempfile
from pathlib import Path

import numpy as np


STAGE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STAGE_DIR / "analysis"))

from feature_contract import (
    compute_features,
    constraint_energy,
    dihedral_angle,
    update_analysis_manifest,
)


class FeatureTests(unittest.TestCase):
    def test_analysis_manifest_records_and_updates_producers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            batch = Path(tmp) / "batch"
            batch.mkdir()
            source = batch / "source.py"
            source.write_text("print(1)\n")
            input_path = batch / "input.tsv"
            input_path.write_text("x\n1\n")
            output = batch / "output.json"
            output.write_text("{}\n")
            update_analysis_manifest(
                batch,
                producer="unit/v1",
                sources={"source.py": source},
                inputs={"input.tsv": input_path},
                outputs={"output.json": output},
            )
            manifest = json.loads((batch / "analysis_manifest.json").read_text())
            record = manifest["producers"]["unit/v1"]
            self.assertEqual(record["outputs"]["output.json"]["size"], 3)
            self.assertEqual(len(record["outputs"]["output.json"]["sha256"]), 64)

    def test_ranges_and_reflection_invariants(self) -> None:
        t = np.linspace(0, 2 * np.pi, 40, endpoint=False)
        coords = np.stack([8 * np.cos(t), 8 * np.sin(t), 0.4 * np.sin(3 * t)], axis=1)
        args = dict(
            gate=5,
            partner=25,
            partner_policy="fixed",
            ring=True,
            bp_per_bead=7.3,
            contour_step_nm=2.425,
            rho_radius_nm=7.5,
            contact_cutoff_nm=20.0,
            min_contour_separation_bp=73.0,
            tangent_half_window_bp=14.6,
        )
        a = compute_features(coords, **args)
        reflected = coords.copy()
        reflected[:, 2] *= -1
        b = compute_features(reflected, **args)
        for key in ("rho", "N_c", "alpha", "theta_G", "R_g"):
            self.assertAlmostEqual(a[key], b[key], places=12)
        self.assertEqual(a["chirality_sign"], -b["chirality_sign"])
        self.assertGreaterEqual(a["alpha"], 0)
        self.assertLessEqual(a["alpha"], np.pi / 2)

    def test_constraint_energy_at_target(self) -> None:
        coords = np.array([[0.0, 0, 0], [1.5, 0, 0], [1.5, 1, 0], [2.5, 1, 0]])
        energy = constraint_energy(
            coords,
            [{"kind": "bond", "atoms": [1, 2], "k": 3.0, "target": 1.5}],
        )
        self.assertAlmostEqual(energy, 0.0)

    def test_dihedral_energy_matches_lammps_charmm_form(self) -> None:
        coords = np.array(
            [[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
        )
        restraint = {
            "kind": "dihedral",
            "atoms": [1, 2, 3, 4],
            "k": 2.0,
            "target": 0.0,
            "multiplicity": 1,
        }
        phi = abs(dihedral_angle(*coords))
        expected = 2.0 * (1.0 + np.cos(phi))
        self.assertAlmostEqual(constraint_energy(coords, [restraint]), expected)


if __name__ == "__main__":
    unittest.main()
