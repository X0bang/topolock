#!/usr/bin/env python3
"""Verify the synthetic dry-run bundle containing this script."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys


BUNDLE_DIR = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(BUNDLE_DIR))

from dry_run import verify_dry_run_bundle  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bundle", type=Path, default=BUNDLE_DIR,
        help="bundle root; defaults to the directory containing this verifier",
    )
    arguments = parser.parse_args()
    verify_dry_run_bundle(arguments.bundle)
    print(f"verified synthetic dry-run bundle: {arguments.bundle.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
