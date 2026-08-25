from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np


STAGE_DIR = Path(__file__).resolve().parents[1]
PROJECT_ROOT = STAGE_DIR.parent
sys.path.insert(0, str(STAGE_DIR / "script"))
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

import config
import geometry
from topolock.datafile import read_data


class GeometryTests(unittest.TestCase):
    def test_crossing_mirror_is_distance_preserving(self) -> None:
        cfg = config.load_config(STAGE_DIR / "infile" / "05a_smoke.yaml")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            forced = geometry.prepare_geometry(root / "forced", cfg, family="forced_crossing", seed=7, config_hash="a" * 64)
            mirrored = geometry.prepare_geometry(root / "mirror", cfg, family="mirrored_crossing", seed=7, config_hash="a" * 64)
            xf = read_data(root / "forced" / "init.data").unwrapped()
            xm = read_data(root / "mirror" / "init.data").unwrapped()
            self.assertTrue(np.allclose(xf[:, :2], xm[:, :2]))
            self.assertTrue(np.allclose(xf[:, 2], -xm[:, 2]))
            self.assertEqual(forced["base_geometry_hash"], mirrored["base_geometry_hash"])
            self.assertEqual(forced["gate_bead_zero_based"], mirrored["gate_bead_zero_based"])
            self.assertEqual(forced["partner_bead_zero_based"], mirrored["partner_bead_zero_based"])
            f_targets = [r["target"] for r in forced["restraints"] if r["kind"] == "bond"]
            m_targets = [r["target"] for r in mirrored["restraints"] if r["kind"] == "bond"]
            self.assertEqual(f_targets, m_targets)
            self.assertEqual(
                [r["kind"] for r in forced["restraints"]], ["bond", "dihedral"]
            )
            self.assertEqual(forced["restraints"][-1]["target"], -mirrored["restraints"][-1]["target"])
            overlay = (root / "forced" / "geometry_restraints.lam").read_text()
            self.assertIn("5 40 1.2 1.2 dihedral", overlay)
            geometry.verify_geometry(root / "forced", "a" * 64)
            geometry.verify_geometry(root / "mirror", "a" * 64)

    def test_static_loop_uses_one_slip_link_contact(self) -> None:
        cfg = config.load_config(STAGE_DIR / "infile" / "05a_smoke.yaml")
        with tempfile.TemporaryDirectory() as tmp:
            meta = geometry.prepare_geometry(
                Path(tmp), cfg, family="static_loop", seed=11, config_hash="b" * 64
            )
            self.assertEqual(meta["loop_geometry"], "single_slip_link_contact")
            self.assertEqual(len(meta["restraints"]), 1)
            self.assertEqual(meta["restraints"][0]["kind"], "bond")
            self.assertEqual(meta["restraints"][0]["target"], 1.2)
            self.assertEqual(meta["restraints"][0]["k_start"], 5.0)
            self.assertEqual(meta["restraints"][0]["k"], 40.0)


if __name__ == "__main__":
    unittest.main()
