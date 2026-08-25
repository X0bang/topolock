from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import shutil
import sys
import tempfile
import unittest

from helpers import SCRIPT_DIR
import dry_run
from topolock_integration.provenance import sha256_file


def _rehash_output(root: Path, *names: str) -> None:
    provenance_path = root / "output-provenance.json"
    provenance = json.loads(provenance_path.read_text())
    for name in names:
        path = root / name
        provenance["artifacts"][name] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    provenance_path.write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    manifest_path = root / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    for name in (*names, "output-provenance.json"):
        path = root / name
        manifest["files"][name] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")


class DryRunTests(unittest.TestCase):
    def test_synthetic_end_to_end_is_explicit_and_fail_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "dry-run"
            summary = dry_run.run(out)
            restored = json.loads((out / "dry-run-summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary, restored)
            self.assertEqual(summary["data_class"], "synthetic")
            self.assertFalse(summary["scientific_result"])
            self.assertTrue(summary["deterministic_seeded_replay"])
            self.assertEqual(summary["topology"]["status"], "unavailable")
            self.assertFalse(summary["topology"]["knot_probability_emitted"])
            self.assertFalse(summary["real_data"]["admitted"])
            self.assertGreater(summary["executed_passages"], 0)
            events = (out / "passage-events.jsonl").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(events), summary["candidate_records"])
            self.assertTrue((out / "topolock_integration" / "integration.py").is_file())
            self.assertTrue((out / "schema" / "feature-v1.schema.json").is_file())
            self.assertTrue((out / "runtime-metadata.json").is_file())
            self.assertTrue((out / "verify_dry_run_bundle.py").is_file())
            dry_run.verify_dry_run_bundle(out)

    def test_bundle_verifies_in_isolated_subprocess_without_repository_imports(self):
        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory)
            out = workspace / "dry-run"
            dry_run.run(out)
            environment = os.environ.copy()
            environment["PYTHONPATH"] = ""
            completed = subprocess.run(
                [
                    sys.executable, "-I", "-B", str(out / "verify_dry_run_bundle.py"),
                    "--bundle", str(out),
                ],
                cwd=workspace,
                env=environment,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertIn("verified synthetic dry-run bundle", completed.stdout)

    def test_bundle_rejects_a_different_python_minor_as_incompatible(self):
        candidate = shutil.which("python3.10")
        if candidate is None or sys.version_info[:2] == (3, 10):
            self.skipTest("a different Python 3.10 runtime is unavailable")
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "dry-run"
            dry_run.run(out)
            completed = subprocess.run(
                [candidate, "-I", "-B", str(out / "verify_dry_run_bundle.py")],
                capture_output=True, text=True, check=False,
            )
            self.assertNotEqual(completed.returncode, 0)
            self.assertIn("runtime metadata is incompatible", completed.stderr)

    def test_isolated_bundle_verifier_rejects_tampering(self):
        with tempfile.TemporaryDirectory() as directory:
            workspace = Path(directory)
            out = workspace / "dry-run"
            dry_run.run(out)
            (out / "dry-run-summary.json").write_text("{}\n", encoding="utf-8")
            environment = os.environ.copy()
            environment["PYTHONPATH"] = ""
            completed = subprocess.run(
                [sys.executable, "-I", "-B", str(out / "verify_dry_run_bundle.py")],
                cwd=workspace,
                env=environment,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertNotEqual(completed.returncode, 0)
            self.assertIn("integrity mismatch", completed.stderr)

    def test_output_manifest_detects_tampering(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "dry-run"
            dry_run.run(out)
            (out / "dry-run-summary.json").write_text("{}\n", encoding="utf-8")
            with self.assertRaisesRegex(RuntimeError, "integrity"):
                dry_run.verify_dry_run_bundle(out)

    def test_output_manifest_cannot_omit_required_artifact(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "dry-run"
            dry_run.run(out)
            manifest = json.loads((out / "manifest.json").read_text())
            del manifest["files"]["passage-events.jsonl"]
            (out / "manifest.json").write_text(json.dumps(manifest) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(RuntimeError, "missing"):
                dry_run.verify_dry_run_bundle(out)

    def test_rehashed_forged_event_model_identity_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "dry-run"
            dry_run.run(out)
            event_path = out / "passage-events.jsonl"
            events = [json.loads(line) for line in event_path.read_text().splitlines()]
            for event in events:
                event["model_id"] = "forged-model"
            event_path.write_text(
                "".join(json.dumps(item, sort_keys=True, separators=(",", ":")) + "\n" for item in events),
                encoding="utf-8",
            )
            output_provenance_path = out / "output-provenance.json"
            output_provenance = json.loads(output_provenance_path.read_text())
            output_provenance["artifacts"]["passage-events.jsonl"] = {
                "bytes": event_path.stat().st_size, "sha256": sha256_file(event_path),
            }
            output_provenance_path.write_text(json.dumps(output_provenance, indent=2, sort_keys=True) + "\n")
            manifest_path = out / "manifest.json"
            manifest = json.loads(manifest_path.read_text())
            for name in ("passage-events.jsonl", "output-provenance.json"):
                path = out / name
                manifest["files"][name] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
            manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
            with self.assertRaisesRegex(RuntimeError, "model/provenance identity"):
                dry_run.verify_dry_run_bundle(out)

    def test_rehashed_forged_summary_claim_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "dry-run"
            dry_run.run(out)
            summary_path = out / "dry-run-summary.json"
            summary = json.loads(summary_path.read_text())
            summary.update({"data_class": "real", "scientific_result": True})
            summary["topology"].update({
                "status": "available", "knot_probability_emitted": True,
                "knot_type_emitted": True, "protease_resistant_claim_emitted": True,
            })
            summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            _rehash_output(out, "dry-run-summary.json")
            with self.assertRaisesRegex(RuntimeError, "summary|topology"):
                dry_run.verify_dry_run_bundle(out)

    def test_rehashed_integration_module_tamper_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "dry-run"
            dry_run.run(out)
            module = out / "topolock_integration" / "integration.py"
            module.write_text(module.read_text() + "# tampered\n", encoding="utf-8")
            _rehash_output(out, "topolock_integration/integration.py")
            with self.assertRaisesRegex(Exception, "source manifest|source_tree|covered"):
                dry_run.verify_dry_run_bundle(out)

    def test_nonempty_output_is_not_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            (out / "keep.txt").write_text("owned", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                dry_run.run(out)


if __name__ == "__main__":
    unittest.main()
