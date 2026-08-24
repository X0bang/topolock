#!/usr/bin/env python3
"""Scan the live step-10 gate and optionally extract a qualified coupled run."""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path


HERE = Path(__file__).resolve()
STAGE_DIR = HERE.parents[1]
PROJECT_ROOT = HERE.parents[2]
sys.path.insert(0, str(STAGE_DIR / "script"))
sys.path.insert(0, str(HERE.parent))

import config as cfgmod  # noqa: E402
from feature_contract import FEATURE_COLUMNS, MOTOR_EVENT_COLUMNS, write_tsv  # noqa: E402
from phase10_reader import (  # noqa: E402
    adapt_features,
    adapt_motor_events,
    read_coupled_run,
    scan_coupled_gate,
)


def _atomic_json(path: Path, value: object) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--feature-config", type=Path, default=STAGE_DIR / "infile" / "05a_pilot.yaml")
    parser.add_argument("--extract-run", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--require-real", action="store_true")
    args = parser.parse_args()
    cfg = cfgmod.load_config(args.feature_config)
    report = scan_coupled_gate(PROJECT_ROOT)
    report["checked_at_unix"] = time.time()
    report["feature_contract"] = "infile/feature-contract-v1.json"
    out_root = STAGE_DIR / "outfile"
    out_root.mkdir(parents=True, exist_ok=True)
    _atomic_json(out_root / "05b-gate-report.json", report)
    print(json.dumps(report, indent=2, ensure_ascii=False))
    if args.extract_run is None:
        return 2 if args.require_real and report["status"] != "open" else 0
    run = read_coupled_run(args.extract_run)
    rows = adapt_features(run, cfg)
    event_rows = adapt_motor_events(run)
    if args.output is None:
        output = out_root / f"05b-{run.run_dir.name}-features_v1.tsv"
        event_output = out_root / f"05b-{run.run_dir.name}-motor_events_v1.tsv"
    else:
        output = args.output
        event_output = output.with_suffix(".motor_events_v1.tsv")
    existing = [path for path in (output, event_output) if path.exists()]
    if existing:
        raise FileExistsError(f"refusing to overwrite extraction: {existing}")
    write_tsv(output, rows, FEATURE_COLUMNS)
    write_tsv(event_output, event_rows, MOTOR_EVENT_COLUMNS)
    print(
        f"wrote {len(rows)} feature rows to {output} and "
        f"{len(event_rows)} motor events to {event_output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
