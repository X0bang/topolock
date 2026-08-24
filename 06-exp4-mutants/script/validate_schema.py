#!/usr/bin/env python3
"""Validate stage-06 schemas and report upstream production gates."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from skeleton import (
    STAGE_ROOT,
    evaluate_upstream_contracts,
    load_bundle,
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--contracts-dir", type=Path)
    parser.add_argument("--allow-synthetic", action="store_true")
    parser.add_argument("--require-production-ready", action="store_true")
    arguments = parser.parse_args()
    if arguments.require_production_ready and (
        arguments.contracts_dir is not None or arguments.allow_synthetic
    ):
        parser.error(
            "--require-production-ready only accepts canonical repository contracts; "
            "overrides and synthetic inputs are test-only"
        )
    bundle = load_bundle(STAGE_ROOT)
    contracts_dir = arguments.contracts_dir
    if contracts_dir is not None and not contracts_dir.is_absolute():
        contracts_dir = STAGE_ROOT / contracts_dir
    report = evaluate_upstream_contracts(
        bundle["upstream_requirements"],
        contracts_dir=contracts_dir,
        allow_synthetic=arguments.allow_synthetic,
        shared_invariants=bundle["base"]["shared"],
        force_protocol=bundle["force_protocol"],
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    if arguments.require_production_ready and report["production_contract_gate"] != "pass":
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
