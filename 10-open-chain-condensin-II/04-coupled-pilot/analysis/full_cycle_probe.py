#!/usr/bin/env python3
"""Run four independent, energy-limited 100-bp motor-cycle probes."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing
from pathlib import Path
import sys
import time

import h5py
import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.bridge_cycle import run_bridge_cycle_probe  # noqa: E402
from condensin_ii.bridge_response import BridgeCandidate  # noqa: E402
from condensin_ii.config import load_config  # noqa: E402
from condensin_ii.provenance import (  # noqa: E402
    artifact_manifest,
    create_run_directory,
    runtime_metadata,
    snapshot_source_tree,
    write_json,
)


SOURCES = (
    ("G00-C0-shape-mcmc-rep00-8m-r1", 5734),
    ("G00-C0-shape-mcmc-rep01-8m-r2", 15294),
    ("G00-C0-shape-mcmc-rep02-8m-r2", 8603),
    ("G00-C0-shape-mcmc-rep03-8m-r2", 2200),
)
CANDIDATE = BridgeCandidate(
    "literature-r14-k1", 14.0, 1.0, hold_blocks=40
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _worker(payload: tuple[str, int, int]) -> dict[str, object]:
    run_text, frame, seed = payload
    run = Path(run_text)
    manifest_path = run / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    trajectory = run / "shape_samples.h5"
    record = manifest["files"]["shape_samples.h5"]
    if (
        trajectory.stat().st_size != record["bytes"]
        or _sha256(trajectory) != record["sha256"]
    ):
        raise ValueError(f"source trajectory differs from manifest: {run.name}")
    with h5py.File(trajectory, "r") as handle:
        positions = np.asarray(handle["positions_nm"][frame], dtype=np.float64)
    result = run_bridge_cycle_probe(
        positions,
        load_config(run / "config.yaml"),
        CANDIDATE,
        integrator_seed=seed,
        platform_name="CPU",
        precision="mixed",
    )
    result.update(
        {
            "source_run": run.name,
            "source_frame": frame,
            "source_manifest_sha256": _sha256(manifest_path),
        }
    )
    return result


def run(output: Path, workers: int) -> dict[str, object]:
    if not 1 <= workers <= 4:
        raise ValueError("workers must lie in [1, 4]")
    base = PROJECT_ROOT / "02-open-chain-polymer-calibration/outfile"
    payloads = [
        (str(base / name), frame, 94_000 + replica)
        for replica, (name, frame) in enumerate(SOURCES)
    ]
    destination = create_run_directory(output)
    snapshot_source_tree(PROJECT_ROOT, destination / "source_snapshot")
    protocol = {
        "schema_version": 1,
        "kind": "phase3_energy_limited_full_100bp_motor_cycle_probe",
        "sources": [
            {"run_name": name, "frame": frame} for name, frame in SOURCES
        ],
        "candidate": CANDIDATE.__dict__,
        "motor_cycle": {
            "mode": "one_sided_left",
            "initial_pair": [1200, 1225],
            "step_size_bp": 100,
            "bp_per_bead": 20,
            "microsteps": 5,
            "crossfade_blocks_per_microstep": 10,
            "response_blocks_per_microstep": 40,
        },
        "pre_registered_gates": {
            "replicas_passing": "4/4",
            "crossing_count": 0,
            "maximum_bond_length_nm_strictly_below": 7.1,
            "positive_parameter_work_kbt_per_stage": 40.0,
            "completed_microsteps_per_replica": 5,
            "final_pair": [1195, 1225],
        },
        "workers": workers,
    }
    write_json(destination / "protocol.json", protocol)
    start = time.perf_counter()
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=context) as executor:
        results = list(executor.map(_worker, payloads, chunksize=1))
    wall_seconds = time.perf_counter() - start
    with (destination / "replicas.jsonl").open("x", encoding="utf-8") as handle:
        for result in results:
            handle.write(json.dumps(result, sort_keys=True, allow_nan=False) + "\n")
    passed = all(bool(result["passed"]) for result in results)
    report = {
        "schema_version": 1,
        "kind": protocol["kind"],
        "status": "pass" if passed else "fail",
        "replicas_passed": sum(bool(result["passed"]) for result in results),
        "replicas_expected": len(results),
        "crossing_count": sum(int(result["crossing_count"]) for result in results),
        "maximum_bond_length_nm": max(
            float(result["maximum_bond_length_nm"]) for result in results
        ),
        "maximum_positive_parameter_work_kbt": max(
            max(result["positive_parameter_work_kbt_by_stage"])
            for result in results
        ),
        "completed_microsteps": [
            int(result["completed_microsteps"]) for result in results
        ],
        "final_pairs": [result["pairs"][-1] for result in results],
        "wall_seconds": wall_seconds,
        "executor_kernel_validated": passed,
        "coupled_readiness": False,
        "interpretation": (
            "Pass validates a bounded one-cycle executor kernel. Control arms, "
            "checkpoint/resume, and multi-cycle 3D response remain pending."
        ),
    }
    write_json(destination / "report.json", report)
    metadata = runtime_metadata(PROJECT_ROOT)
    metadata.update(
        {
            "schema_version": 1,
            "kind": protocol["kind"],
            "workers": workers,
            "wall_seconds": wall_seconds,
            "platform": "CPU",
        }
    )
    write_json(destination / "metadata.json", metadata)
    write_json(destination / "manifest.json", artifact_manifest(destination))
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)
    report = run(args.out, args.workers)
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["status"] == "pass" else 2


if __name__ == "__main__":
    raise SystemExit(main())
