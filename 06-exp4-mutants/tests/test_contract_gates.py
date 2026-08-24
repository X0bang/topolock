#!/usr/bin/env python3
"""Exercise missing, invalid, synthetic, and topology upstream gates."""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import tempfile
import unittest

from _support import FIXTURE_ROOT, fresh_bundle
from skeleton import endpoint_availability, evaluate_upstream_contracts, sha256_file


class ContractGateTests(unittest.TestCase):
    def setUp(self) -> None:
        self.requirements = fresh_bundle()["upstream_requirements"]

    def _copy_fixtures(self, target: Path) -> None:
        shutil.copytree(FIXTURE_ROOT / "upstream_ready", target, dirs_exist_ok=True)

    def _evaluate(self, directory: Path, *, allow_synthetic: bool = True) -> dict:
        return evaluate_upstream_contracts(
            self.requirements,
            contracts_dir=directory,
            allow_synthetic=allow_synthetic,
            shared_invariants=fresh_bundle()["base"]["shared"],
            force_protocol=fresh_bundle()["force_protocol"],
        )

    def _write_canonical_chain(
        self, repository: Path, *, topology_status: str = "pass"
    ) -> None:
        upstream_hashes = {}
        for requirement in self.requirements["contracts"]:
            key = requirement["key"]
            contract = json.loads(
                (
                    FIXTURE_ROOT
                    / "upstream_ready"
                    / requirement["fixture_filename"]
                ).read_text(encoding="utf-8")
            )
            payload_name = contract["artifacts"][0]["path"]
            payload = json.loads(
                (FIXTURE_ROOT / "upstream_ready" / payload_name).read_text(
                    encoding="utf-8"
                )
            )
            lineage = {
                dependency: upstream_hashes[dependency]
                for dependency in requirement["input_contracts"]
            }
            for document in (contract, payload):
                document["synthetic"] = False
                document["production_eligible"] = True
                document["input_contract_sha256"] = lineage
            contract.pop("fixture_id")
            contract.pop("fixture_schema_version")
            if key == "stage08":
                contract["topology_gate"]["status"] = topology_status
                payload["topology_gate"]["status"] = topology_status
                payload["topology_availability"] = (
                    "available" if topology_status == "pass" else "unavailable"
                )
            target = repository / requirement["repository_relative_path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            payload_path = target.parent / payload_name
            payload_path.write_text(json.dumps(payload), encoding="utf-8")
            contract["artifacts"][0]["sha256"] = sha256_file(payload_path)
            target.write_text(json.dumps(contract), encoding="utf-8")
            upstream_hashes[key] = sha256_file(target)

    def test_missing_real_upstreams_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            report = self._evaluate(Path(temporary), allow_synthetic=False)
        self.assertEqual(report["production_contract_gate"], "fail")
        self.assertFalse(report["structural_contracts_ready"])
        self.assertEqual(
            {item["key"] for item in report["contracts"] if item["status"] == "fail"},
            {"stage10", "stage05", "stage08"},
        )
        self.assertEqual(report["topology_endpoint"]["status"], "unavailable")

    def test_synthetic_fixtures_require_explicit_opt_in(self) -> None:
        report = self._evaluate(FIXTURE_ROOT / "upstream_ready", allow_synthetic=False)
        self.assertFalse(report["structural_contracts_ready"])
        self.assertEqual(report["production_contract_gate"], "fail")

    def test_synthetic_fixtures_validate_but_never_authorize_production(self) -> None:
        report = self._evaluate(FIXTURE_ROOT / "upstream_ready")
        self.assertTrue(report["structural_contracts_ready"])
        self.assertTrue(report["topology_gate_structurally_ready"])
        self.assertFalse(report["required_endpoints_ready"])
        self.assertTrue(report["synthetic_contracts_used"])
        self.assertEqual(report["topology_endpoint"]["status"], "unavailable")
        self.assertEqual(
            report["topology_endpoint"]["reason_code"],
            "synthetic_upstream_contracts",
        )
        self.assertEqual(report["production_contract_gate"], "fail")
        self.assertEqual(report["contract_path_mode"], "override_test_only")

    def test_forged_envelope_is_rejected_by_payload_attestation(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            upstream_hashes = {}
            for key in ("stage10", "stage05", "stage08"):
                path = root / f"{key}_contract.json"
                data = json.loads(path.read_text(encoding="utf-8"))
                data["synthetic"] = False
                data["production_eligible"] = True
                data.pop("fixture_id")
                data.pop("fixture_schema_version")
                data["input_contract_sha256"] = {
                    dependency: upstream_hashes[dependency]
                    for dependency in data["input_contract_sha256"]
                }
                path.write_text(json.dumps(data), encoding="utf-8")
                upstream_hashes[key] = sha256_file(path)
            report = self._evaluate(root)
        self.assertFalse(report["structural_contracts_ready"])
        self.assertFalse(report["synthetic_contracts_used"])
        self.assertEqual(report["production_contract_gate"], "fail")

    def test_fully_consistent_forged_override_remains_test_only(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            upstream_hashes = {}
            for key in ("stage10", "stage05", "stage08"):
                contract_path = root / f"{key}_contract.json"
                contract = json.loads(contract_path.read_text(encoding="utf-8"))
                payload_path = root / contract["artifacts"][0]["path"]
                payload = json.loads(payload_path.read_text(encoding="utf-8"))
                lineage = {
                    dependency: upstream_hashes[dependency]
                    for dependency in contract["input_contract_sha256"]
                }
                for document in (contract, payload):
                    document["synthetic"] = False
                    document["production_eligible"] = True
                    document["input_contract_sha256"] = lineage
                contract.pop("fixture_id")
                contract.pop("fixture_schema_version")
                payload_path.write_text(json.dumps(payload), encoding="utf-8")
                contract["artifacts"][0]["sha256"] = sha256_file(payload_path)
                contract_path.write_text(json.dumps(contract), encoding="utf-8")
                upstream_hashes[key] = sha256_file(contract_path)
            report = self._evaluate(root)
        self.assertTrue(report["structural_contracts_ready"])
        self.assertFalse(report["required_endpoints_ready"])
        self.assertEqual(report["production_contract_gate"], "fail")
        self.assertIn(
            "contract_path_override_cannot_authorize_production",
            report["production_block_reasons"],
        )
        availability = endpoint_availability(report)
        self.assertEqual(
            {availability[key]["status"] for key in ("geometry", "passage", "topology")},
            {"unavailable"},
        )
        self.assertEqual(
            availability["geometry"]["reason_code"],
            "contract_path_override_test_only",
        )

    def test_canonical_forged_envelope_cannot_hide_synthetic_payload(self) -> None:
        bundle = fresh_bundle()
        with tempfile.TemporaryDirectory() as temporary:
            repository = Path(temporary)
            upstream_hashes = {}
            for requirement in self.requirements["contracts"]:
                key = requirement["key"]
                source_contract = FIXTURE_ROOT / "upstream_ready" / requirement["fixture_filename"]
                contract = json.loads(source_contract.read_text(encoding="utf-8"))
                target = repository / requirement["repository_relative_path"]
                target.parent.mkdir(parents=True, exist_ok=True)
                payload_name = contract["artifacts"][0]["path"]
                shutil.copy2(FIXTURE_ROOT / "upstream_ready" / payload_name, target.parent / payload_name)
                contract["synthetic"] = False
                contract["production_eligible"] = True
                contract.pop("fixture_id")
                contract.pop("fixture_schema_version")
                contract["input_contract_sha256"] = {
                    dependency: upstream_hashes[dependency]
                    for dependency in requirement["input_contracts"]
                }
                target.write_text(json.dumps(contract), encoding="utf-8")
                upstream_hashes[key] = sha256_file(target)
            report = evaluate_upstream_contracts(
                self.requirements,
                repository_root=repository,
                shared_invariants=bundle["base"]["shared"],
                force_protocol=bundle["force_protocol"],
            )
        self.assertEqual(report["contract_path_mode"], "canonical_repository")
        self.assertFalse(report["structural_contracts_ready"])
        self.assertEqual(report["production_contract_gate"], "fail")

    def test_schema_version_mismatch_fails(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            path = root / "stage10_contract.json"
            data = json.loads(path.read_text(encoding="utf-8"))
            data["schema_versions"]["config"] = 99
            path.write_text(json.dumps(data), encoding="utf-8")
            report = self._evaluate(root)
        stage10 = next(item for item in report["contracts"] if item["key"] == "stage10")
        self.assertEqual(stage10["status"], "fail")
        self.assertIn("schema versions mismatch", stage10["detail"])

    def test_shared_invariant_and_force_hash_mismatches_fail(self) -> None:
        for field in ("shared_invariants_sha256", "force_protocol_sha256"):
            with self.subTest(field=field), tempfile.TemporaryDirectory() as temporary:
                root = Path(temporary)
                self._copy_fixtures(root)
                path = root / "stage10_contract.json"
                data = json.loads(path.read_text(encoding="utf-8"))
                data[field] = "0" * 64
                path.write_text(json.dumps(data), encoding="utf-8")
                report = self._evaluate(root)
                stage10 = next(
                    item for item in report["contracts"] if item["key"] == "stage10"
                )
                self.assertEqual(stage10["status"], "fail")

    def test_input_contract_lineage_mismatch_fails(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            path = root / "stage05_contract.json"
            data = json.loads(path.read_text(encoding="utf-8"))
            data["input_contract_sha256"]["stage10"] = "0" * 64
            path.write_text(json.dumps(data), encoding="utf-8")
            report = self._evaluate(root)
        stage05 = next(item for item in report["contracts"] if item["key"] == "stage05")
        self.assertEqual(stage05["status"], "fail")
        self.assertIn("lineage mismatch", stage05["detail"])

    def test_canonical_contract_symlink_escape_fails(self) -> None:
        bundle = fresh_bundle()
        with tempfile.TemporaryDirectory() as temporary:
            repository = Path(temporary) / "repository"
            outside = Path(temporary) / "outside.json"
            outside.write_text("{}", encoding="utf-8")
            target = repository / self.requirements["contracts"][0]["repository_relative_path"]
            target.parent.mkdir(parents=True)
            target.symlink_to(outside)
            report = evaluate_upstream_contracts(
                self.requirements,
                repository_root=repository,
                shared_invariants=bundle["base"]["shared"],
                force_protocol=bundle["force_protocol"],
            )
        stage10 = report["contracts"][0]
        self.assertEqual(stage10["reason_code"], "invalid_contract_path")

    def test_required_gate_failure_fails(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            path = root / "stage05_contract.json"
            data = json.loads(path.read_text(encoding="utf-8"))
            data["gates"]["domain_mask"] = "fail"
            path.write_text(json.dumps(data), encoding="utf-8")
            report = self._evaluate(root)
        stage05 = next(item for item in report["contracts"] if item["key"] == "stage05")
        self.assertEqual(stage05["status"], "fail")
        self.assertIn("failed required gates", stage05["detail"])

    def test_artifact_hash_mismatch_fails(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            payload = root / "stage08_payload.json"
            payload.write_text("{}\n", encoding="utf-8")
            report = self._evaluate(root)
        stage08 = next(item for item in report["contracts"] if item["key"] == "stage08")
        self.assertEqual(stage08["status"], "fail")
        self.assertIn("hash mismatch", stage08["detail"])

    def test_topology_gate_failure_marks_endpoint_unavailable(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            path = root / "stage08_contract.json"
            data = json.loads(path.read_text(encoding="utf-8"))
            data["topology_gate"]["status"] = "fail"
            payload_path = root / data["artifacts"][0]["path"]
            payload = json.loads(payload_path.read_text(encoding="utf-8"))
            payload["topology_gate"]["status"] = "fail"
            payload["topology_availability"] = "unavailable"
            payload_path.write_text(json.dumps(payload), encoding="utf-8")
            data["artifacts"][0]["sha256"] = sha256_file(payload_path)
            path.write_text(json.dumps(data), encoding="utf-8")
            report = self._evaluate(root)
        self.assertTrue(report["structural_contracts_ready"])
        self.assertFalse(report["topology_gate_structurally_ready"])
        self.assertEqual(report["topology_endpoint"]["status"], "unavailable")
        self.assertEqual(
            report["topology_endpoint"]["reason_code"],
            "open_chain_topology_gate_unmet",
        )
        self.assertEqual(report["production_contract_gate"], "fail")

    def test_real_stage08_events_can_pass_while_topology_gate_fails(self) -> None:
        bundle = fresh_bundle()
        with tempfile.TemporaryDirectory() as temporary:
            repository = Path(temporary)
            self._write_canonical_chain(repository, topology_status="fail")
            report = evaluate_upstream_contracts(
                self.requirements,
                repository_root=repository,
                shared_invariants=bundle["base"]["shared"],
                force_protocol=bundle["force_protocol"],
            )
        availability = endpoint_availability(report)
        self.assertTrue(report["structural_contracts_ready"])
        self.assertEqual(availability["geometry"]["status"], "available")
        self.assertEqual(availability["passage"]["status"], "available")
        self.assertEqual(availability["topology"]["status"], "unavailable")
        self.assertEqual(report["production_contract_gate"], "fail")

    def test_stage08_topology_gate_must_match_attestation(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            path = root / "stage08_contract.json"
            data = json.loads(path.read_text(encoding="utf-8"))
            data["topology_gate"]["status"] = "fail"
            path.write_text(json.dumps(data), encoding="utf-8")
            report = self._evaluate(root)
        stage08 = next(item for item in report["contracts"] if item["key"] == "stage08")
        self.assertEqual(stage08["status"], "fail")
        self.assertIn("topology_gate mismatch", stage08["detail"])

    def test_stage08_attested_availability_must_match_topology_gate(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self._copy_fixtures(root)
            contract_path = root / "stage08_contract.json"
            contract = json.loads(contract_path.read_text(encoding="utf-8"))
            payload_path = root / contract["artifacts"][0]["path"]
            payload = json.loads(payload_path.read_text(encoding="utf-8"))
            payload["topology_availability"] = "unavailable"
            payload_path.write_text(json.dumps(payload), encoding="utf-8")
            contract["artifacts"][0]["sha256"] = sha256_file(payload_path)
            contract_path.write_text(json.dumps(contract), encoding="utf-8")
            report = self._evaluate(root)
        stage08 = next(item for item in report["contracts"] if item["key"] == "stage08")
        self.assertEqual(stage08["status"], "fail")
        self.assertIn("topology_availability", stage08["detail"])

    def test_fixture_payload_hashes_are_current(self) -> None:
        for contract_path in sorted((FIXTURE_ROOT / "upstream_ready").glob("*_contract.json")):
            contract = json.loads(contract_path.read_text(encoding="utf-8"))
            for artifact in contract["artifacts"]:
                self.assertEqual(
                    sha256_file(contract_path.parent / artifact["path"]),
                    artifact["sha256"],
                )


if __name__ == "__main__":
    unittest.main()
