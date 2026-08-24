#!/usr/bin/env python3
"""Validate explicit unavailable topology endpoint semantics."""

from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest

from _support import FIXTURE_ROOT
from skeleton import (
    ValidationError,
    derive_seed,
    load_json,
    sha256_file,
    validate_endpoint_collection,
    validate_endpoint_record,
    write_dry_run,
)


class EndpointTests(unittest.TestCase):
    def setUp(self) -> None:
        line = (FIXTURE_ROOT / "endpoint_topology_unavailable.jsonl").read_text(
            encoding="utf-8"
        )
        self.record = json.loads(line)

    def test_unavailable_topology_fixture_is_valid(self) -> None:
        self.assertEqual(
            validate_endpoint_record(self.record)["topology"]["status"], "unavailable"
        )

    def test_unavailable_topology_cannot_contain_proxy_value(self) -> None:
        invalid = deepcopy(self.record)
        invalid["topology"]["durable_endpoint"] = False
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)

    def test_unavailable_topology_cannot_be_encoded_as_zero(self) -> None:
        invalid = deepcopy(self.record)
        invalid["topology"]["persistence"] = {}
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)

    def test_unavailable_geometry_cannot_contain_proxy_value(self) -> None:
        invalid = deepcopy(self.record)
        invalid["geometry"]["R_g"] = 0
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)

    def test_endpoint_provenance_hashes_are_strict(self) -> None:
        invalid = deepcopy(self.record)
        invalid["provenance"]["contract_sha256_by_stage"]["stage08"] = "not-a-hash"
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)

    def test_endpoint_seed_map_rejects_collision(self) -> None:
        invalid = deepcopy(self.record)
        invalid["provenance"]["seed_map"] = {"motor": 7, "analysis": 7}
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)

    def test_replica_id_is_nonnegative_integer(self) -> None:
        for value in (-1, 4, 999, 1.5, True):
            invalid = deepcopy(self.record)
            invalid["replica_id"] = value
            with self.subTest(value=value), self.assertRaises(ValidationError):
                validate_endpoint_record(invalid)

    def test_passage_can_be_available_while_topology_is_unavailable(self) -> None:
        record = deepcopy(self.record)
        record["passage"] = {
            "status": "available",
            "reason_code": None,
            "passage_count": 3,
            "event_stream_ref": "events/rep00.jsonl",
        }
        record["provenance"]["contract_sha256_by_stage"]["stage08"] = "d" * 64
        validated = validate_endpoint_record(record)
        self.assertEqual(validated["passage"]["passage_count"], 3)
        self.assertEqual(validated["topology"]["status"], "unavailable")

    def test_synthetic_unavailable_reason_propagates_without_values(self) -> None:
        record = deepcopy(self.record)
        for block in ("geometry", "passage", "topology"):
            record[block]["reason_code"] = "synthetic_upstream_contracts"
        self.assertEqual(validate_endpoint_record(record)["topology"]["status"], "unavailable")

    def test_matched_release_identity_requires_resolved_parent_hash(self) -> None:
        invalid = deepcopy(self.record)
        invalid.update(
            {
                "job_kind": "matched_release",
                "run_key": "release::wt_wt::ctd_remove::rep00",
                "branch_id": "ctd_remove",
                "parent_state_key": "parent::wt_wt::f007::rep00",
            }
        )
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)
        invalid["provenance"]["matched_parent_contract"] = {
            "pre_release_state_id": "parent::wt_wt::f007::rep00",
            "checkpoint_sha256": "9" * 64,
            "fork_time": 10,
            "coordinate_sha256": "8" * 64,
            "motor_state_sha256": "7" * 64,
            "ctd_state_sha256": "6" * 64,
            "passage_state_sha256": "5" * 64,
            "topology_state_sha256": "4" * 64,
            "rng_state_sha256": "3" * 64,
            "topology_status": "unavailable",
        }
        invalid["provenance"]["seed_map"] = {
            stream: derive_seed(60260823, invalid["run_key"], stream)
            for stream in ("motor", "passage", "ctd", "analysis", "release")
        }
        self.assertEqual(
            validate_endpoint_record(invalid)["branch_id"],
            "ctd_remove",
        )

    def test_matched_release_collection_requires_identical_parent_contract(self) -> None:
        records = []
        for branch_id in ("ctd_remove", "motor_off"):
            record = deepcopy(self.record)
            record.update(
                {
                    "job_kind": "matched_release",
                    "run_key": f"release::wt_wt::{branch_id}::rep00",
                    "branch_id": branch_id,
                    "parent_state_key": "parent::wt_wt::f007::rep00",
                }
            )
            record["provenance"]["matched_parent_contract"] = {
                "pre_release_state_id": "parent::wt_wt::f007::rep00",
                "checkpoint_sha256": "9" * 64,
                "fork_time": 10,
                "coordinate_sha256": "8" * 64,
                "motor_state_sha256": "7" * 64,
                "ctd_state_sha256": "6" * 64,
                "passage_state_sha256": "5" * 64,
                "topology_state_sha256": "4" * 64,
                "rng_state_sha256": "3" * 64,
                "topology_status": "unavailable",
            }
            record["provenance"]["seed_map"] = {
                stream: derive_seed(60260823, record["run_key"], stream)
                for stream in ("motor", "passage", "ctd", "analysis", "release")
            }
            records.append(validate_endpoint_record(record))
        validate_endpoint_collection(records)
        records[1]["provenance"]["matched_parent_contract"]["coordinate_sha256"] = "1" * 64
        with self.assertRaises(ValidationError):
            validate_endpoint_collection(records)

    def test_available_topology_has_typed_auditable_content(self) -> None:
        record = deepcopy(self.record)
        record["provenance"]["contract_sha256_by_stage"] = {
            "stage10": "b" * 64,
            "stage05": "c" * 64,
            "stage08": "d" * 64,
        }
        record["topology"] = {
            "status": "available",
            "reason_code": None,
            "global_topology_trajectory": [{"frame": 0, "state": "unknot"}],
            "durable_endpoint": False,
            "persistence": {
                "definition": "upstream_frozen",
                "observed_frames": 1,
                "persists_through_window": False,
            },
            "closure_audit": {
                "methods": [
                    "direct_bridging",
                    "stochastic_infinity",
                    "minimally_interfering",
                ],
                "disagreement": False,
            },
        }
        validate_endpoint_record(record)
        invalid = deepcopy(record)
        invalid["topology"]["global_topology_trajectory"] = [None]
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)
        invalid = deepcopy(record)
        invalid["topology"]["closure_audit"]["disagreement"] = "none"
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)

    def test_run_key_must_match_endpoint_identity(self) -> None:
        invalid = deepcopy(self.record)
        invalid["run_key"] = "force::eq_wt::f007::rep00"
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)

    def test_force_id_must_be_preregistered(self) -> None:
        invalid = deepcopy(self.record)
        invalid["force_id"] = "f999"
        invalid["run_key"] = "force::wt_wt::f999::rep00"
        with self.assertRaises(ValidationError):
            validate_endpoint_record(invalid)

    def test_endpoint_can_be_bound_to_verified_dry_run_context(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(
                output,
                contracts_dir=FIXTURE_ROOT / "upstream_ready",
                allow_synthetic=True,
            )
            plan = load_json(output / "plan.json")
            gate = load_json(output / "gate_report.json")
            summary = load_json(output / "dry_run_summary.json")
            source = load_json(output / "source_snapshot.json")
            record = deepcopy(self.record)
            for block in ("geometry", "passage", "topology"):
                record[block]["reason_code"] = "synthetic_upstream_contracts"
            record["provenance"].update(
                {
                    "config_sha256": sha256_file(output / "resolved_config.json"),
                    "plan_sha256": plan["plan_sha256"],
                    "source_tree_sha256": source["tree_sha256"],
                    "contract_sha256_by_stage": {
                        item["key"]: item["contract_sha256"]
                        for item in gate["contracts"]
                    },
                    "git_commit": summary["git"]["commit"],
                    "dirty_state": summary["git"]["dirty"],
                }
            )
            self.assertEqual(
                validate_endpoint_record(record, dry_run_dir=output)["run_key"],
                "force::wt_wt::f007::rep00",
            )

    def test_missing_context_requires_null_contract_hashes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(output)
            plan = load_json(output / "plan.json")
            summary = load_json(output / "dry_run_summary.json")
            source = load_json(output / "source_snapshot.json")
            record = deepcopy(self.record)
            record["provenance"].update(
                {
                    "config_sha256": sha256_file(output / "resolved_config.json"),
                    "plan_sha256": plan["plan_sha256"],
                    "source_tree_sha256": source["tree_sha256"],
                    "contract_sha256_by_stage": {
                        "stage10": None,
                        "stage05": None,
                        "stage08": None,
                    },
                    "git_commit": summary["git"]["commit"],
                    "dirty_state": summary["git"]["dirty"],
                }
            )
            validate_endpoint_record(record, dry_run_dir=output)
            record["provenance"]["contract_sha256_by_stage"]["stage10"] = "b" * 64
            with self.assertRaises(ValidationError):
                validate_endpoint_record(record, dry_run_dir=output)

    def test_context_rejects_forged_available_blocks(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(
                output,
                contracts_dir=FIXTURE_ROOT / "upstream_ready",
                allow_synthetic=True,
            )
            plan = load_json(output / "plan.json")
            gate = load_json(output / "gate_report.json")
            summary = load_json(output / "dry_run_summary.json")
            source = load_json(output / "source_snapshot.json")
            record = deepcopy(self.record)
            record["provenance"].update(
                {
                    "config_sha256": sha256_file(output / "resolved_config.json"),
                    "plan_sha256": plan["plan_sha256"],
                    "source_tree_sha256": source["tree_sha256"],
                    "contract_sha256_by_stage": {
                        item["key"]: item["contract_sha256"]
                        for item in gate["contracts"]
                    },
                    "git_commit": summary["git"]["commit"],
                    "dirty_state": summary["git"]["dirty"],
                }
            )
            available_blocks = {
                "geometry": {
                    "status": "available",
                    "reason_code": None,
                    "R_g": 1.0,
                    "extension": 1.0,
                    "loop_size": 1.0,
                    "N_c": 1.0,
                    "ctd_contacts": 1.0,
                    "relaxation_time": 1.0,
                },
                "passage": {
                    "status": "available",
                    "reason_code": None,
                    "passage_count": 1,
                    "event_stream_ref": "events/rep00.jsonl",
                },
                "topology": {
                    "status": "available",
                    "reason_code": None,
                    "global_topology_trajectory": [
                        {"frame": 0, "state": "unknot"}
                    ],
                    "durable_endpoint": False,
                    "persistence": {
                        "definition": "upstream_frozen",
                        "observed_frames": 1,
                        "persists_through_window": False,
                    },
                    "closure_audit": {
                        "methods": [
                            "direct_bridging",
                            "stochastic_infinity",
                            "minimally_interfering",
                        ],
                        "disagreement": False,
                    },
                },
            }
            for block_name, block in available_blocks.items():
                forged = deepcopy(record)
                forged[block_name] = block
                with self.subTest(block=block_name), self.assertRaises(ValidationError):
                    validate_endpoint_record(forged, dry_run_dir=output)


if __name__ == "__main__":
    unittest.main()
