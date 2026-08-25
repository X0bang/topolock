from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_DIR = ROOT / "script"
sys.path.insert(0, str(SCRIPT_DIR))
FIXTURES = ROOT / "tests" / "fixtures"
PROJECT_ROOT = ROOT.parent

from topolock_integration.integration import PassageExecutionResult


def load_features() -> list[dict]:
    return [
        json.loads(line)
        for line in (FIXTURES / "features.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def load_model() -> dict:
    return json.loads((FIXTURES / "hazard-model.json").read_text(encoding="utf-8"))


def cloned_feature(index: int = 0) -> dict:
    return copy.deepcopy(load_features()[index])


class SyntheticExecutor:
    engine_id = "test-explicit-passage/v2"
    implementation_id = "test-explicit-passage/v2"
    source_artifact_sha256 = "68986dddef3a37f276e84ccd3848d4e4038cb1a2055477214eed01c56793e39a"
    provenance_ref = "synthetic-provenance-v1"

    def execute(self, global_state, contour_indices, *, operation_id):
        result = copy.deepcopy(global_state)
        result["count"] += 1
        result["last"] = [operation_id, list(contour_indices)]
        digest = lambda value: hashlib.sha256(
            json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
        ).hexdigest()
        receipt = {
            "$schema": "urn:topolock:integration:passage-execution-receipt:v1",
            "operation_id": operation_id, "operation_type": "explicit_strand_passage",
            "contour_indices": list(contour_indices),
            "before_state_sha256": digest(global_state), "after_state_sha256": digest(result),
            "engine": self.engine_id, "executor_implementation_id": self.implementation_id,
            "executor_source_sha256": self.source_artifact_sha256,
            "executor_provenance_ref": self.provenance_ref,
        }
        return PassageExecutionResult(result, receipt)
