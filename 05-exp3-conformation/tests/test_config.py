from __future__ import annotations

import copy
import math
import sys
import unittest
from pathlib import Path


STAGE_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STAGE_DIR / "script"))

import config


class ConfigTests(unittest.TestCase):
    def setUp(self) -> None:
        self.cfg = config.load_config(STAGE_DIR / "infile" / "05a_smoke.yaml")

    def test_valid_and_canonical_hash(self) -> None:
        self.assertEqual(self.cfg["stage"], "exp3_conformation")
        self.assertEqual(config.sha256_json(self.cfg), config.sha256_json(copy.deepcopy(self.cfg)))

    def test_unknown_key_fails(self) -> None:
        bad = copy.deepcopy(self.cfg)
        bad["topo"]["angle_preference"] = 1
        with self.assertRaisesRegex(ValueError, "unknown"):
            config.validate_config(bad)

    def test_non_symmetric_placement_fails(self) -> None:
        bad = copy.deepcopy(self.cfg)
        bad["topo"]["placement"] = "max_density"
        with self.assertRaisesRegex(ValueError, "symmetric-rule"):
            config.validate_config(bad)

    def test_nonfinite_float_fails(self) -> None:
        bad = copy.deepcopy(self.cfg)
        bad["analysis"]["rho_radius_nm"] = math.nan
        with self.assertRaisesRegex(ValueError, "finite"):
            config.validate_config(bad)

    def test_restraint_start_must_not_exceed_stop(self) -> None:
        bad = copy.deepcopy(self.cfg)
        bad["geometry"]["distance_k_start_kbt_per_sigma2"] = 41.0
        with self.assertRaisesRegex(ValueError, "Kstart"):
            config.validate_config(bad)


if __name__ == "__main__":
    unittest.main()
