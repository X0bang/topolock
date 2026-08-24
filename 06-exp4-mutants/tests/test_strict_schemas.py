#!/usr/bin/env python3
"""Regression tests for strict types, duplicate keys, and frozen gateposts."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import tempfile
import unittest

from _support import fresh_bundle
from skeleton import (
    ValidationError,
    load_yaml,
    validate_base,
    validate_condition,
    validate_endpoint_record,
    validate_force_protocol,
    validate_release_protocol,
    validate_requirements,
)


class StrictSchemaTests(unittest.TestCase):
    def setUp(self) -> None:
        self.bundle = fresh_bundle()

    def test_yaml_duplicate_key_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "duplicate.yaml"
            path.write_text("schema_version: 1\nschema_version: 1\n", encoding="utf-8")
            with self.assertRaises(ValidationError):
                load_yaml(path)

    def test_boolean_never_satisfies_integer_schema_version(self) -> None:
        validators_and_values = [
            (validate_base, self.bundle["base"]),
            (validate_condition, self.bundle["conditions"][0]),
            (validate_force_protocol, self.bundle["force_protocol"]),
            (validate_release_protocol, self.bundle["release_protocol"]),
            (validate_requirements, self.bundle["upstream_requirements"]),
        ]
        for validator, value in validators_and_values:
            invalid = deepcopy(value)
            invalid["schema_version"] = True
            with self.subTest(validator=validator.__name__), self.assertRaises(ValidationError):
                validator(invalid)

    def test_boolean_seed_policy_version_is_rejected(self) -> None:
        invalid = deepcopy(self.bundle["base"])
        invalid["seed_policy"]["schema_version"] = True
        with self.assertRaises(ValidationError):
            validate_base(invalid)

    def test_upstream_requirement_cannot_move_gateposts(self) -> None:
        invalid = deepcopy(self.bundle["upstream_requirements"])
        invalid["contracts"][0]["required_gates"].pop("phase1_calibration")
        with self.assertRaises(ValidationError):
            validate_requirements(invalid)
        invalid = deepcopy(self.bundle["upstream_requirements"])
        invalid["model_version"] = "moving-target"
        with self.assertRaises(ValidationError):
            validate_requirements(invalid)

    def test_release_readouts_must_be_exact_typed_lists(self) -> None:
        invalid = deepcopy(self.bundle["release_protocol"])
        invalid["readouts"] = {"geometry": "x", "topology": "y"}
        with self.assertRaises(ValidationError):
            validate_release_protocol(invalid)

    def test_endpoint_boolean_schema_version_is_rejected(self) -> None:
        from _support import FIXTURE_ROOT
        import json

        record = json.loads(
            (FIXTURE_ROOT / "endpoint_topology_unavailable.jsonl").read_text(
                encoding="utf-8"
            )
        )
        record["schema_version"] = True
        with self.assertRaises(ValidationError):
            validate_endpoint_record(record)


if __name__ == "__main__":
    unittest.main()
