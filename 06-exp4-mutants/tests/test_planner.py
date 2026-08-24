#!/usr/bin/env python3
"""Validate deterministic expansion, seeds, release parents, and manifests."""

from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest

from _support import FIXTURE_ROOT, fresh_bundle
from skeleton import (
    _assemble_gate_report,
    build_artifact_manifest,
    canonical_json,
    endpoint_availability,
    evaluate_upstream_contracts,
    expand_plan,
    verify_artifact_manifest,
    write_dry_run,
    sha256_file,
)


class PlannerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.bundle = fresh_bundle()
        self.report = evaluate_upstream_contracts(
            self.bundle["upstream_requirements"],
            contracts_dir=FIXTURE_ROOT / "upstream_ready",
            allow_synthetic=True,
            shared_invariants=self.bundle["base"]["shared"],
            force_protocol=self.bundle["force_protocol"],
        )

    def test_expansion_is_deterministic(self) -> None:
        first = expand_plan(self.bundle, self.report)
        second = expand_plan(self.bundle, self.report)
        self.assertEqual(first, second)
        self.assertEqual(first["plan_sha256"], second["plan_sha256"])

    def test_job_counts_are_complete(self) -> None:
        plan = expand_plan(self.bundle, self.report)
        force = [job for job in plan["jobs"] if job["job_kind"] == "constant_force"]
        release = [job for job in plan["jobs"] if job["job_kind"] == "matched_release"]
        self.assertEqual(len(force), 4 * 4 * 4)
        self.assertEqual(len(release), 4 * 4 * 7)
        self.assertEqual(len(plan["jobs"]), 176)

    def test_every_seed_is_unique_and_reproducible(self) -> None:
        jobs = expand_plan(self.bundle, self.report)["jobs"]
        seeds = [seed for job in jobs for seed in job["seeds"].values()]
        self.assertEqual(len(seeds), len(set(seeds)))
        self.assertTrue(all(0 < seed < 2**31 - 1 for seed in seeds))

    def test_release_branches_share_one_parent_per_condition_replica(self) -> None:
        jobs = [
            job
            for job in expand_plan(self.bundle, self.report)["jobs"]
            if job["job_kind"] == "matched_release"
        ]
        grouped = {}
        for job in jobs:
            key = (job["condition_id"], job["replica_id"])
            grouped.setdefault(key, set()).add(job["parent_state_key"])
            self.assertEqual(job["matched_parent_contract"]["status"], "required_at_execution")
            self.assertTrue(
                all(
                    value is None
                    for value in job["matched_parent_contract"]["values"].values()
                )
            )
        self.assertEqual(len(grouped), 16)
        self.assertTrue(all(len(parent_keys) == 1 for parent_keys in grouped.values()))

    def test_retain_branch_never_reenables_mutant_factors(self) -> None:
        jobs = [
            job
            for job in expand_plan(self.bundle, self.report)["jobs"]
            if job["job_kind"] == "matched_release"
            and job["branch"]["branch_id"] == "retain_all"
        ]
        self.assertEqual(len(jobs), 16)
        for job in jobs:
            self.assertEqual(job["post_fork_factors"], job["parent_factors"])

    def test_release_actions_are_monotone_factor_shutdowns(self) -> None:
        jobs = [
            job
            for job in expand_plan(self.bundle, self.report)["jobs"]
            if job["job_kind"] == "matched_release"
        ]
        for job in jobs:
            parent = job["parent_factors"]
            child = job["post_fork_factors"]
            if parent["passage"]["state"] == "off":
                self.assertEqual(child["passage"]["state"], "off")
            if parent["ctd_bridge"]["state"] == "off":
                self.assertEqual(child["ctd_bridge"]["state"], "off")
            if parent["motor"]["state"] == "frozen_zero_speed":
                self.assertNotEqual(child["motor"]["state"], "active_extrusion")

    def test_dry_run_never_authorizes_production(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            summary = write_dry_run(
                output,
                contracts_dir=FIXTURE_ROOT / "upstream_ready",
                allow_synthetic=True,
            )
            self.assertFalse(summary["runs_md"])
            self.assertFalse(summary["imports_simulation_engine"])
            self.assertFalse(summary["production_authorized"])
            self.assertEqual(summary["planned_jobs"], 176)
            self.assertEqual(
                summary["endpoint_availability"]["topology"]["status"],
                "unavailable",
            )
            self.assertEqual(
                summary["endpoint_availability"]["geometry"]["status"],
                "unavailable",
            )
            self.assertEqual(
                summary["endpoint_availability"]["passage"],
                {
                    "status": "unavailable",
                    "reason_code": "synthetic_upstream_contracts",
                },
            )
            self.assertEqual(verify_artifact_manifest(output), [])
            manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["git"], manifest["git"])
            source = json.loads(
                (output / "source_snapshot.json").read_text(encoding="utf-8")
            )
            self.assertEqual(summary["source_tree_sha256"], source["tree_sha256"])
            self.assertIn("script/skeleton.py", source["files"])
            self.assertIn("infile/base.yaml", source["files"])
            self.assertFalse(
                any(path.startswith("outfile/") for path in source["files"])
            )

    def test_dry_run_refuses_to_overwrite_nonempty_output(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(
                output,
                contracts_dir=FIXTURE_ROOT / "upstream_ready",
                allow_synthetic=True,
            )
            with self.assertRaises(FileExistsError):
                write_dry_run(
                    output,
                    contracts_dir=FIXTURE_ROOT / "upstream_ready",
                    allow_synthetic=True,
                )

    def test_dry_run_refuses_preexisting_empty_output(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            output.mkdir()
            with self.assertRaises(FileExistsError):
                write_dry_run(
                    output,
                    contracts_dir=FIXTURE_ROOT / "upstream_ready",
                    allow_synthetic=True,
                )

    def test_manifest_detects_tampering(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(
                output,
                contracts_dir=FIXTURE_ROOT / "upstream_ready",
                allow_synthetic=True,
            )
            with (output / "matrix.jsonl").open("a", encoding="utf-8") as handle:
                handle.write("{}\n")
            errors = verify_artifact_manifest(output)
            self.assertIn("manifest file metadata differs from disk", errors)
            self.assertIn("matrix JSONL does not exactly equal plan jobs", errors)

    def test_semantic_verifier_detects_coordinated_matrix_rehash(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(
                output,
                contracts_dir=FIXTURE_ROOT / "upstream_ready",
                allow_synthetic=True,
            )
            matrix = output / "matrix.jsonl"
            matrix.write_text("{}\n", encoding="utf-8")
            manifest_path = output / "manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["files"]["matrix.jsonl"] = {
                "bytes": matrix.stat().st_size,
                "sha256": sha256_file(matrix),
            }
            manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
            errors = verify_artifact_manifest(output)
            self.assertNotIn("manifest file metadata differs from disk", errors)
            self.assertIn("matrix JSONL does not exactly equal plan jobs", errors)

    def test_manifest_boolean_schema_version_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(
                output,
                contracts_dir=FIXTURE_ROOT / "upstream_ready",
                allow_synthetic=True,
            )
            manifest_path = output / "manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["schema_version"] = True
            manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
            self.assertTrue(verify_artifact_manifest(output))

    def test_manifest_rejects_reordered_resolved_conditions(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(
                output,
                contracts_dir=FIXTURE_ROOT / "upstream_ready",
                allow_synthetic=True,
            )
            resolved_path = output / "resolved_config.json"
            resolved = json.loads(resolved_path.read_text(encoding="utf-8"))
            resolved["conditions"] = list(reversed(resolved["conditions"]))
            resolved_path.write_text(json.dumps(resolved), encoding="utf-8")
            self.assertTrue(verify_artifact_manifest(output))

    def test_manifest_recomputes_gate_aggregates(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(output)
            gate_path = output / "gate_report.json"
            gate = json.loads(gate_path.read_text(encoding="utf-8"))
            gate["production_contract_gate"] = "pass"
            gate["required_endpoints_ready"] = True
            gate_path.write_text(json.dumps(gate), encoding="utf-8")
            manifest_path = output / "manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["files"]["gate_report.json"] = {
                "bytes": gate_path.stat().st_size,
                "sha256": sha256_file(gate_path),
            }
            manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
            self.assertIn(
                "gate report aggregates do not derive from contract results",
                verify_artifact_manifest(output),
            )

    def test_available_canonical_blocks_require_live_contracts(self) -> None:
        forged_results = deepcopy(self.report["contracts"])
        for result in forged_results:
            result["synthetic"] = False
            result["production_eligible"] = True
        forged_results[-1]["topology_gate"]["status"] = "fail"
        forged_gate = _assemble_gate_report(
            self.bundle["upstream_requirements"],
            forged_results,
            override_used=False,
            shared_invariants_sha256=self.report["shared_invariants_sha256"],
            force_protocol_sha256=self.report["force_protocol_sha256"],
        )
        forged_availability = endpoint_availability(forged_gate)
        self.assertEqual(forged_gate["production_contract_gate"], "fail")
        self.assertEqual(forged_availability["geometry"]["status"], "available")
        self.assertEqual(forged_availability["passage"]["status"], "available")
        self.assertEqual(forged_availability["topology"]["status"], "unavailable")

        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "dry-run"
            write_dry_run(output)
            plan = expand_plan(self.bundle, forged_gate)
            (output / "gate_report.json").write_text(
                json.dumps(forged_gate, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            (output / "plan.json").write_text(
                json.dumps(plan, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            (output / "matrix.jsonl").write_text(
                "\n".join(canonical_json(job) for job in plan["jobs"]) + "\n",
                encoding="utf-8",
            )
            summary_path = output / "dry_run_summary.json"
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            summary["plan_sha256"] = plan["plan_sha256"]
            summary["endpoint_availability"] = forged_availability
            summary["production_block_reasons"] = [
                "session_scope_dry_run_only",
                "pre_release_states_unresolved",
                *forged_gate["production_block_reasons"],
            ]
            summary_path.write_text(
                json.dumps(summary, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            previous_manifest = json.loads(
                (output / "manifest.json").read_text(encoding="utf-8")
            )
            manifest = build_artifact_manifest(output)
            manifest.update(
                {
                    "created_at_utc": previous_manifest["created_at_utc"],
                    "plan_sha256": plan["plan_sha256"],
                    "synthetic_contracts_used": False,
                    "git": previous_manifest["git"],
                    "source_tree_sha256": previous_manifest["source_tree_sha256"],
                    "resolved_config_sha256": previous_manifest[
                        "resolved_config_sha256"
                    ],
                }
            )
            (output / "manifest.json").write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            self.assertIn(
                "available endpoints disagree with live canonical contracts",
                verify_artifact_manifest(output),
            )


if __name__ == "__main__":
    unittest.main()
