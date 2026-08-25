#!/usr/bin/env python3
"""Compare one active 100-bp cycle with duration- and index-matched controls."""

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
MODES = ("active", "static_bridge", "passive")
CANDIDATE = BridgeCandidate("literature-r14-k1", 14.0, 1.0, hold_blocks=40)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _worker(payload: tuple[str, int, str, int]) -> dict[str, object]:
    run_text, frame, mode, seed = payload
    run = Path(run_text)
    manifest_path = run / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    trajectory = run / "shape_samples.h5"
    record = manifest["files"]["shape_samples.h5"]
    if trajectory.stat().st_size != record["bytes"] or _sha256(trajectory) != record["sha256"]:
        raise ValueError(f"source trajectory differs from manifest: {run.name}")
    with h5py.File(trajectory, "r") as handle:
        positions = np.asarray(handle["positions_nm"][frame], dtype=np.float64)
    result = run_bridge_cycle_probe(
        positions,
        load_config(run / "config.yaml"),
        CANDIDATE,
        integrator_seed=seed,
        protocol_mode=mode,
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


def _last_value(result: dict[str, object], field: str) -> float:
    return float(result["observations"][-1][field])


def run(output: Path, workers: int) -> dict[str, object]:
    if not 1 <= workers <= 12:
        raise ValueError("workers must lie in [1, 12]")
    base = PROJECT_ROOT / "02-open-chain-polymer-calibration/outfile"
    payloads = [
        (str(base / name), frame, mode, 95_000 + mode_index * 100 + replica)
        for mode_index, mode in enumerate(MODES)
        for replica, (name, frame) in enumerate(SOURCES)
    ]
    destination = create_run_directory(output)
    snapshot_source_tree(PROJECT_ROOT, destination / "source_snapshot")
    protocol = {
        "schema_version": 1,
        "kind": "phase3_matched_full_cycle_control_matrix",
        "modes": list(MODES),
        "replicas_per_mode": len(SOURCES),
        "candidate": CANDIDATE.__dict__,
        "matched_dimensions": [
            "source_frame",
            "261_blocks",
            "virtual_anchor_index_schedule",
            "integrator_settings",
        ],
        "pre_registered_gates": {
            "all_replicas_numerically_safe": True,
            "crossing_count": 0,
            "maximum_bond_length_nm_strictly_below": 7.1,
            "active_final_anchor_mean_less_than_each_control": True,
        },
        "interpretation_boundary": (
            "Engineering/calibration frames are reused; this is an executor and "
            "response-specificity probe, not held-out scientific validation."
        ),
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
    summaries = {}
    for mode in MODES:
        group = [result for result in results if result["protocol_mode"] == mode]
        anchor = [_last_value(result, "active_anchor_distance_nm") for result in group]
        loop_rg = [_last_value(result, "loop_radius_of_gyration_nm") for result in group]
        summaries[mode] = {
            "replicas": len(group),
            "replicas_passed": sum(bool(result["passed"]) for result in group),
            "final_virtual_anchor_distance_nm": {
                "values": anchor,
                "mean": float(np.mean(anchor)),
                "sample_sd": float(np.std(anchor, ddof=1)),
            },
            "final_virtual_loop_radius_of_gyration_nm": {
                "values": loop_rg,
                "mean": float(np.mean(loop_rg)),
                "sample_sd": float(np.std(loop_rg, ddof=1)),
            },
        }
    active_anchor = summaries["active"]["final_virtual_anchor_distance_nm"]["mean"]
    response_specificity_passed = all(
        active_anchor < summaries[mode]["final_virtual_anchor_distance_nm"]["mean"]
        for mode in ("static_bridge", "passive")
    )
    numerical_passed = all(bool(result["passed"]) for result in results)
    report = {
        "schema_version": 1,
        "kind": protocol["kind"],
        "status": "pass" if numerical_passed and response_specificity_passed else "fail",
        "condition_summaries": summaries,
        "all_replicas_numerically_safe": numerical_passed,
        "response_specificity_passed": response_specificity_passed,
        "crossing_count": sum(int(result["crossing_count"]) for result in results),
        "maximum_bond_length_nm": max(float(result["maximum_bond_length_nm"]) for result in results),
        "wall_seconds": wall_seconds,
        "coupled_readiness": False,
        "interpretation": protocol["interpretation_boundary"],
    }
    write_json(destination / "report.json", report)
    metadata = runtime_metadata(PROJECT_ROOT)
    metadata.update({"schema_version": 1, "kind": protocol["kind"], "workers": workers, "wall_seconds": wall_seconds, "platform": "CPU"})
    write_json(destination / "metadata.json", metadata)
    write_json(destination / "manifest.json", artifact_manifest(destination))
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    report = run(args.out, args.workers)
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["status"] == "pass" else 2


if __name__ == "__main__":
    raise SystemExit(main())
