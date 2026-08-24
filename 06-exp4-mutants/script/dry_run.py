#!/usr/bin/env python3
"""Create deterministic stage-06 dry-run artifacts; never launch simulation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from skeleton import STAGE_ROOT, write_dry_run


def _require_outfile_destination(output: Path) -> Path:
    candidate = output if output.is_absolute() else STAGE_ROOT / output
    candidate = candidate.resolve()
    outfile = (STAGE_ROOT / "outfile").resolve()
    try:
        candidate.relative_to(outfile)
    except ValueError as exc:
        raise SystemExit("--output must resolve inside 06-exp4-mutants/outfile") from exc
    if candidate == outfile:
        raise SystemExit("--output must name a new subdirectory inside outfile")
    return candidate


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--contracts-dir", type=Path)
    parser.add_argument("--allow-synthetic", action="store_true")
    arguments = parser.parse_args()
    output = _require_outfile_destination(arguments.output)
    contracts_dir = arguments.contracts_dir
    if contracts_dir is not None and not contracts_dir.is_absolute():
        contracts_dir = STAGE_ROOT / contracts_dir
    summary = write_dry_run(
        output,
        contracts_dir=contracts_dir,
        allow_synthetic=arguments.allow_synthetic,
    )
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
