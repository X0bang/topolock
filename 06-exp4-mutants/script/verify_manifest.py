#!/usr/bin/env python3
"""Verify a dry-run artifact manifest without modifying it."""

from __future__ import annotations

import argparse
from pathlib import Path

from skeleton import STAGE_ROOT, verify_artifact_manifest


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    arguments = parser.parse_args()
    output = arguments.output
    if not output.is_absolute():
        output = STAGE_ROOT / output
    errors = verify_artifact_manifest(output)
    for error in errors:
        print(error)
    if not errors:
        print("manifest: OK")
    return int(bool(errors))


if __name__ == "__main__":
    raise SystemExit(main())
