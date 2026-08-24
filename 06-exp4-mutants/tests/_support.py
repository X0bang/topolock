"""Shared helpers for the stage-06 hand-written unittest suite."""

from __future__ import annotations

from copy import deepcopy
import sys
from pathlib import Path


STAGE_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_ROOT = STAGE_ROOT / "script"
FIXTURE_ROOT = STAGE_ROOT / "tests" / "fixtures"
if str(SCRIPT_ROOT) not in sys.path:
    sys.path.insert(0, str(SCRIPT_ROOT))

from skeleton import load_bundle  # noqa: E402


def fresh_bundle() -> dict:
    """Load and copy the validated canonical input bundle."""

    return deepcopy(load_bundle(STAGE_ROOT))
