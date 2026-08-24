#!/usr/bin/env python3
"""Check fail-closed command-line behavior from an unrelated cwd."""

from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from _support import STAGE_ROOT
from dry_run import _require_outfile_destination


class CliBehaviorTests(unittest.TestCase):
    def test_dry_run_output_is_confined_to_outfile(self) -> None:
        accepted = _require_outfile_destination(Path("outfile/example"))
        self.assertEqual(accepted, (STAGE_ROOT / "outfile" / "example").resolve())
        with self.assertRaises(SystemExit):
            _require_outfile_destination(Path("../outside"))
        with self.assertRaises(SystemExit):
            _require_outfile_destination(Path("outfile"))

    def test_missing_real_contracts_return_nonzero_when_required(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            completed = subprocess.run(
                [
                    sys.executable,
                    str(STAGE_ROOT / "script" / "validate_schema.py"),
                    "--require-production-ready",
                ],
                cwd=temporary,
                capture_output=True,
                text=True,
                check=False,
            )
        self.assertEqual(completed.returncode, 2)
        self.assertIn('"production_contract_gate": "fail"', completed.stdout)

    def test_synthetic_contracts_cannot_satisfy_production_cli_gate(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            completed = subprocess.run(
                [
                    sys.executable,
                    str(STAGE_ROOT / "script" / "validate_schema.py"),
                    "--contracts-dir",
                    "tests/fixtures/upstream_ready",
                    "--allow-synthetic",
                    "--require-production-ready",
                ],
                cwd=temporary,
                capture_output=True,
                text=True,
                check=False,
            )
        self.assertEqual(completed.returncode, 2)
        self.assertIn("only accepts canonical repository contracts", completed.stderr)

    def test_empty_endpoint_jsonl_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "empty.jsonl"
            path.write_text("", encoding="utf-8")
            completed = subprocess.run(
                [
                    sys.executable,
                    str(STAGE_ROOT / "analysis" / "validate_endpoints.py"),
                    str(path),
                    "--schema-only",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
        self.assertEqual(completed.returncode, 2)
        self.assertIn("no records", completed.stderr)


if __name__ == "__main__":
    unittest.main()
