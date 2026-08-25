from __future__ import annotations

import copy
import unittest

from helpers import cloned_feature, load_features
from topolock_integration.contracts import validate_feature_record, validate_force_protocol
from topolock_integration.errors import ContractError


class FeatureContractTests(unittest.TestCase):
    def test_fixture_records_validate(self):
        for record in load_features():
            self.assertEqual(validate_feature_record(record)["data_class"], "synthetic")

    def test_schema_version_mismatch_rejected(self):
        record = cloned_feature()
        record["$schema"] = "topolock.integration.feature/v2"
        with self.assertRaises(ContractError):
            validate_feature_record(record)

    def test_unknown_field_rejected(self):
        record = cloned_feature()
        record["motor_speed"] = 100.0
        with self.assertRaises(ContractError):
            validate_feature_record(record)

    def test_loop_length_and_contour_order_are_semantic(self):
        record = cloned_feature()
        record["loop_geometry"]["loop_length_beads"] += 1
        with self.assertRaises(ContractError):
            validate_feature_record(record)
        record = cloned_feature()
        record["local"]["contour_indices"] = [70, 40]
        with self.assertRaises(ContractError):
            validate_feature_record(record)

    def test_force_protocols_are_mutually_classified(self):
        self.assertEqual(validate_force_protocol({"kind": "constant_force", "endpoint_force_pn": 0.07})["kind"], "constant_force")
        self.assertEqual(validate_force_protocol({"kind": "fixed_separation", "endpoint_separation_nm": 1000.0})["kind"], "fixed_separation")
        self.assertEqual(validate_force_protocol({"kind": "harmonic_endpoint_tethers", "trap_separation_nm": 1000.0, "tether_stiffness_kj_per_mol_nm2": 0.1})["kind"], "harmonic_endpoint_tethers")
        self.assertEqual(validate_force_protocol({"kind": "curtain_field", "body_force_pn": [0.1, 0.0, 0.0]})["kind"], "curtain_field")
        with self.assertRaises(ContractError):
            validate_force_protocol({"kind": "constant_force", "endpoint_force_pn": 0.07, "endpoint_separation_nm": 1000.0})

    def test_ctd_models_keep_distinct_axes(self):
        record = cloned_feature()
        record["ctd_state"] = {"mode": "implicit_spring", "bridge_count": 2, "n_prot": 20}
        with self.assertRaises(ContractError):
            validate_feature_record(record)
        record["ctd_state"] = {"mode": "explicit_particles", "bridge_count": 2, "k_off": 0.2}
        with self.assertRaises(ContractError):
            validate_feature_record(record)


if __name__ == "__main__":
    unittest.main()
