#!/usr/bin/env python3
"""Portable standalone entry point for the bounded Phase-1 pilot."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.config import load_config  # noqa: E402
from condensin_ii.runner import (  # noqa: E402
    calibration_dry_run,
    run_calibration_pilot,
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        type=Path,
        default=PROJECT_ROOT
        / "02-open-chain-polymer-calibration"
        / "infile"
        / "calibration.yaml",
    )
    parser.add_argument("--out", type=Path)
    parser.add_argument("--max-blocks", type=int)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--initial-shape-run", type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    if args.dry_run:
        print(json.dumps(calibration_dry_run(config), indent=2, sort_keys=True))
        return 0
    output = args.out
    if output is None:
        output = PROJECT_ROOT / config.output.directory / config.output.run_name
    summary = run_calibration_pilot(
        args.config,
        output,
        max_blocks=args.max_blocks,
        initial_shape_run=args.initial_shape_run,
    )
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
