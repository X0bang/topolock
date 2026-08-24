"""Print the Phase-3 motor/resource plan without starting OpenMM."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.coupled import coupled_dry_run_from_path  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--config",
        type=Path,
        default=PROJECT_ROOT / "04-coupled-pilot/infile/coupled_pilot.yaml",
    )
    arguments = parser.parse_args()
    print(
        json.dumps(
            coupled_dry_run_from_path(arguments.config),
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
