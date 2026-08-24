#!/usr/bin/env python3
"""Validate future JSONL endpoints without computing scientific results."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys


STAGE_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STAGE_ROOT / "script"))

from skeleton import (  # noqa: E402
    ValidationError,
    parse_json_mapping,
    validate_endpoint_collection,
    validate_endpoint_record,
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("records", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--schema-only", action="store_true")
    mode.add_argument("--dry-run-dir", type=Path)
    arguments = parser.parse_args()
    count = 0
    records = []
    try:
        with arguments.records.open(encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, start=1):
                if not line.strip():
                    continue
                record = validate_endpoint_record(
                    parse_json_mapping(line, f"line {line_number}"),
                    dry_run_dir=arguments.dry_run_dir,
                )
                records.append(record)
                count += 1
    except (OSError, ValidationError) as exc:
        print(f"endpoint validation failed: {exc}", file=sys.stderr)
        return 2
    if count == 0:
        print("endpoint validation failed: no records", file=sys.stderr)
        return 2
    try:
        validate_endpoint_collection(records)
    except ValidationError as exc:
        print(f"endpoint validation failed: {exc}", file=sys.stderr)
        return 2
    print(f"endpoint records: {count} valid")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
