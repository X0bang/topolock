#!/usr/bin/env python3
"""Run a formal two-cycle uninterrupted-versus-resume equivalence probe."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

import h5py
import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.bridge_response import BridgeCandidate  # noqa: E402
from condensin_ii.config import load_config  # noqa: E402
from condensin_ii.coupled_resume import run_exact_resume_equivalence  # noqa: E402
from condensin_ii.provenance import (  # noqa: E402
    artifact_manifest,
    create_run_directory,
    runtime_metadata,
    snapshot_source_tree,
    write_json,
)


SOURCE_RUN = "G00-C0-shape-mcmc-rep00-8m-r1"
SOURCE_FRAME = 5734
CANDIDATE = BridgeCandidate("literature-r14-k1", 14.0, 1.0, hold_blocks=40)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run(output: Path, platform: str) -> dict[str, object]:
    source = (
        PROJECT_ROOT
        / "02-open-chain-polymer-calibration/outfile"
        / SOURCE_RUN
    )
    manifest_path = source / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    trajectory = source / "shape_samples.h5"
    record = manifest["files"]["shape_samples.h5"]
    if trajectory.stat().st_size != record["bytes"] or _sha256(trajectory) != record["sha256"]:
        raise ValueError("source trajectory differs from its committed manifest")
    with h5py.File(trajectory, "r") as handle:
        positions = np.asarray(handle["positions_nm"][SOURCE_FRAME], dtype=np.float64)
    destination = create_run_directory(output)
    snapshot_source_tree(PROJECT_ROOT, destination / "source_snapshot")
    protocol = {
        "schema_version": 1,
        "kind": "phase3_multicycle_exact_checkpoint_equivalence",
        "source_run": SOURCE_RUN,
        "source_frame": SOURCE_FRAME,
        "source_manifest_sha256": _sha256(manifest_path),
        "candidate": CANDIDATE.__dict__,
        "platform": platform,
        "total_cycles": 2,
        "split_after_cycles": 1,
        "pre_registered_gates": {
            "final_positions_array_equal": True,
            "maximum_absolute_position_difference_nm": 0.0,
            "main_crossings": 0,
            "resumed_suffix_crossings": 0,
            "suffix_parameter_work_exactly_equal": True,
        },
    }
    write_json(destination / "protocol.json", protocol)
    start = time.perf_counter()
    result = run_exact_resume_equivalence(
        positions,
        load_config(source / "config.yaml"),
        CANDIDATE,
        destination / "checkpoint",
        total_cycles=2,
        split_after_cycles=1,
        platform_name=platform,
        precision="mixed",
    )
    result.update(
        {
            "source_run": SOURCE_RUN,
            "source_frame": SOURCE_FRAME,
            "source_manifest_sha256": _sha256(manifest_path),
            "wall_seconds": time.perf_counter() - start,
            "status": "pass" if result["passed"] else "fail",
        }
    )
    write_json(destination / "report.json", result)
    metadata = runtime_metadata(PROJECT_ROOT)
    metadata.update(
        {
            "schema_version": 1,
            "kind": protocol["kind"],
            "platform": platform,
            "wall_seconds": result["wall_seconds"],
        }
    )
    write_json(destination / "metadata.json", metadata)
    write_json(destination / "manifest.json", artifact_manifest(destination))
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--platform", choices=("Reference", "CPU"), default="CPU")
    args = parser.parse_args(argv)
    report = run(args.out, args.platform)
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["passed"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
