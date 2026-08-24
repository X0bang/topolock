from __future__ import annotations

import copy
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_DIR = ROOT / "script"
sys.path.insert(0, str(SCRIPT_DIR))
FIXTURES = ROOT / "tests" / "fixtures"
PROJECT_ROOT = ROOT.parent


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
    engine_id = "test-explicit-passage/v1"

    def execute(self, global_state, contour_indices, *, operation_id):
        result = copy.deepcopy(global_state)
        result["count"] += 1
        result["last"] = [operation_id, list(contour_indices)]
        return result
