#!/usr/bin/env python3
"""Validate force-scan and matched-release protocol semantics."""

from __future__ import annotations

from copy import deepcopy
import unittest

from _support import fresh_bundle
from skeleton import (
    EXPECTED_RELEASE_BRANCHES,
    ValidationError,
    validate_force_protocol,
    validate_release_protocol,
)


class ProtocolTests(unittest.TestCase):
    def setUp(self) -> None:
        bundle = fresh_bundle()
        self.force = bundle["force_protocol"]
        self.release = bundle["release_protocol"]

    def test_constant_force_is_the_only_primary_protocol(self) -> None:
        validated = validate_force_protocol(self.force)
        self.assertEqual(validated["protocol_kind"], "constant_force")
        self.assertEqual(validated["force_unit"], "pN")
        self.assertEqual(
            validated["expected_direction"], "locking_decreases_with_force"
        )

    def test_fixed_distance_cannot_become_primary(self) -> None:
        invalid = deepcopy(self.force)
        invalid["protocol_kind"] = "fixed_endpoint_distance"
        with self.assertRaises(ValidationError):
            validate_force_protocol(invalid)

    def test_nuisance_control_cannot_enter_primary_scan(self) -> None:
        invalid = deepcopy(self.force)
        invalid["nuisance_controls"][0]["included_in_primary_scan"] = True
        with self.assertRaises(ValidationError):
            validate_force_protocol(invalid)

    def test_nuisance_control_label_cannot_hide_another_protocol(self) -> None:
        invalid = deepcopy(self.force)
        invalid["nuisance_controls"][0]["protocol_kind"] = "curtain_field"
        with self.assertRaises(ValidationError):
            validate_force_protocol(invalid)

    def test_force_grid_must_be_strictly_increasing(self) -> None:
        invalid = deepcopy(self.force)
        invalid["primary_force_points"][2]["value_pn"] = 0.06
        with self.assertRaises(ValidationError):
            validate_force_protocol(invalid)

    def test_release_branches_have_exact_preregistered_semantics(self) -> None:
        validated = validate_release_protocol(self.release)
        actual = {}
        for item in validated["branches"]:
            branch = dict(item)
            branch_id = branch.pop("branch_id")
            actual[branch_id] = branch
        self.assertEqual(actual, EXPECTED_RELEASE_BRANCHES)

    def test_release_requires_exact_matched_parent(self) -> None:
        invalid = deepcopy(self.release)
        invalid["matched_parent_contract"]["required_fields"].remove(
            "coordinate_sha256"
        )
        with self.assertRaises(ValidationError):
            validate_release_protocol(invalid)

    def test_release_rejects_ambiguous_ctd_off(self) -> None:
        invalid = deepcopy(self.release)
        invalid["branches"][3]["ctd_action"] = "off"
        with self.assertRaises(ValidationError):
            validate_release_protocol(invalid)

    def test_geometry_and_topology_readouts_remain_separate(self) -> None:
        validated = validate_release_protocol(self.release)
        self.assertIn("relaxation_time", validated["readouts"]["geometry"])
        self.assertIn("topology_persistence", validated["readouts"]["topology"])
        self.assertTrue(
            set(validated["readouts"]["geometry"]).isdisjoint(
                validated["readouts"]["topology"]
            )
        )


if __name__ == "__main__":
    unittest.main()
