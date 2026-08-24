#!/usr/bin/env python3
"""Validate the preregistered four-condition mechanism matrix."""

from __future__ import annotations

from copy import deepcopy
import unittest

from _support import fresh_bundle
from skeleton import (
    CONDITION_ORDER,
    EXPECTED_CONDITIONS,
    ValidationError,
    validate_base,
    validate_condition,
)


class FactorSwitchTests(unittest.TestCase):
    def setUp(self) -> None:
        self.bundle = fresh_bundle()
        self.conditions = {
            item["condition_id"]: item for item in self.bundle["conditions"]
        }

    def test_exact_mechanism_matrix(self) -> None:
        self.assertEqual(tuple(self.conditions), CONDITION_ORDER)
        for condition_id in CONDITION_ORDER:
            self.assertEqual(
                self.conditions[condition_id]["factors"],
                EXPECTED_CONDITIONS[condition_id],
            )

    def test_catalytic_dead_primary_arm_requires_passage_off(self) -> None:
        invalid = deepcopy(self.conditions["wt_catalytic_dead"])
        invalid["factors"]["passage"]["state"] = "barrier_high"
        invalid["factors"]["passage"]["barrier_high_sensitivity"] = True
        with self.assertRaises(ValidationError):
            validate_condition(invalid)

    def test_delta_ctd_primary_arm_requires_bridge_off(self) -> None:
        invalid = deepcopy(self.conditions["wt_delta_ctd"])
        invalid["factors"]["ctd_bridge"]["state"] = "weak"
        invalid["factors"]["ctd_bridge"]["ctd_k_off"] = "short_residence"
        with self.assertRaises(ValidationError):
            validate_condition(invalid)

    def test_eq_requires_frozen_zero_speed_motor(self) -> None:
        invalid = deepcopy(self.conditions["eq_wt"])
        invalid["factors"]["motor"]["state"] = "active_extrusion"
        invalid["factors"]["motor"]["speed"] = "upstream_frozen"
        with self.assertRaises(ValidationError):
            validate_condition(invalid)

    def test_ctd_residence_cannot_use_topo_rate(self) -> None:
        invalid = deepcopy(self.conditions["wt_wt"])
        invalid["factors"]["ctd_bridge"]["residence_parameter"] = "topo_rate"
        with self.assertRaises(ValidationError):
            validate_condition(invalid)

    def test_legacy_sphere_radius_is_forbidden(self) -> None:
        invalid = deepcopy(self.conditions["eq_wt"])
        invalid["factors"]["motor"]["sphere_radius"] = 10
        with self.assertRaises(ValidationError):
            validate_condition(invalid)

    def test_primary_groups_cannot_gain_per_condition_tuning(self) -> None:
        invalid = deepcopy(self.conditions["wt_wt"])
        invalid["factors"]["condition_specific_epsilon"] = 8.0
        with self.assertRaises(ValidationError):
            validate_condition(invalid)

    def test_shared_invariants_are_single_base_values(self) -> None:
        base = self.bundle["base"]
        validated = validate_base(base)
        for key in (
            "substrate_contract",
            "upstream_model_version",
            "force_protocol_id",
            "analysis_window",
        ):
            self.assertIn(key, validated["shared"])


if __name__ == "__main__":
    unittest.main()
