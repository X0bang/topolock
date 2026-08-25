#!/usr/bin/env python3
"""Run and audit energy-limited one-bead slip-link response probes."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import hashlib
import json
import math
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any

import h5py
import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.bridge_response import (  # noqa: E402
    BridgeCandidate,
    run_bridge_microstep_probe,
)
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
CANDIDATES = (
    BridgeCandidate("literature-r14-k1", 14.0, 1.0),
    BridgeCandidate("compact-r10-k2", 10.0, 2.0),
)
DOUBLING_LEVELS = (10, 20, 40, 80, 160, 320)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _verified_frame(run: Path, frame: int) -> tuple[np.ndarray, Any, str]:
    manifest_path = run / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    record = manifest["files"].get("shape_samples.h5")
    trajectory = run / "shape_samples.h5"
    if (
        not isinstance(record, dict)
        or trajectory.stat().st_size != record.get("bytes")
        or _sha256(trajectory) != record.get("sha256")
    ):
        raise ValueError(f"source trajectory differs from manifest: {run.name}")
    with h5py.File(trajectory, "r") as handle:
        if not 0 <= frame < handle["positions_nm"].shape[0]:
            raise ValueError(f"source frame is out of range: {run.name}:{frame}")
        positions = np.asarray(handle["positions_nm"][frame], dtype=np.float64)
    return positions, load_config(run / "config.yaml"), _sha256(manifest_path)


def _worker(
    payload: tuple[str, int, BridgeCandidate, int],
) -> dict[str, object]:
    run_text, frame, candidate, seed = payload
    run = Path(run_text)
    positions, config, manifest_sha = _verified_frame(run, frame)
    result = run_bridge_microstep_probe(
        positions,
        config,
        candidate,
        integrator_seed=seed,
        platform_name="CPU",
        precision="mixed",
    )
    result.update(
        {
            "source_run": run.name,
            "source_frame": frame,
            "source_manifest_sha256": manifest_sha,
        }
    )
    return result


def _window_mean(result: dict[str, object], level: int, field: str) -> float:
    observations = result["observations"]
    assert isinstance(observations, list)
    start = level // 2
    values = [
        float(row[field])
        for row in observations
        if row["stage"] == "hold" and start < int(row["stage_block"]) <= level
    ]
    if not values:
        raise ValueError(f"no hold observations for doubling level {level}")
    return float(np.mean(values))


def convergence_report(results: list[dict[str, object]]) -> dict[str, object]:
    """Compare disjoint late windows at successive doubling levels."""

    by_candidate: dict[str, list[dict[str, object]]] = {}
    for result in results:
        candidate = result["candidate"]
        assert isinstance(candidate, dict)
        by_candidate.setdefault(str(candidate["candidate_id"]), []).append(result)
    report: dict[str, object] = {}
    fields = ("new_anchor_distance_nm", "loop_radius_of_gyration_nm")
    for candidate_id, group in sorted(by_candidate.items()):
        levels: list[dict[str, object]] = []
        previous: dict[str, float] | None = None
        consecutive = 0
        for level in DOUBLING_LEVELS:
            statistics: dict[str, object] = {}
            current_means: dict[str, float] = {}
            passed_changes = []
            for field in fields:
                replica_values = [_window_mean(item, level, field) for item in group]
                mean = float(np.mean(replica_values))
                current_means[field] = mean
                relative_change = (
                    abs(mean - previous[field]) / max(abs(previous[field]), 1e-12)
                    if previous is not None
                    else None
                )
                if relative_change is not None:
                    passed_changes.append(relative_change <= 0.10)
                statistics[field] = {
                    "replica_window_means": replica_values,
                    "mean": mean,
                    "sample_sd": (
                        float(np.std(replica_values, ddof=1))
                        if len(replica_values) > 1
                        else None
                    ),
                    "relative_change_from_previous_level": relative_change,
                }
            level_passed = bool(passed_changes) and all(passed_changes)
            consecutive = consecutive + 1 if level_passed else 0
            levels.append(
                {
                    "hold_blocks": level,
                    "window_blocks_exclusive_inclusive": [level // 2, level],
                    "observables": statistics,
                    "relative_change_gate_passed": level_passed,
                    "consecutive_pass_count": consecutive,
                }
            )
            previous = current_means
        parameter_gate = all(bool(item["passed"]) for item in group)
        convergence_passed = parameter_gate and consecutive >= 2
        report[candidate_id] = {
            "replicas": len(group),
            "all_energy_safety_probes_passed": parameter_gate,
            "levels": levels,
            "required_consecutive_doublings": 2,
            "relative_change_tolerance": 0.10,
            "convergence_passed": convergence_passed,
            "selected_blocks_per_microstep": (
                next(
                    (
                        int(level["hold_blocks"])
                        for level in levels
                        if int(level["consecutive_pass_count"]) >= 2
                    ),
                    None,
                )
                if convergence_passed
                else None
            ),
        }
    return report


def run_probe(output: Path, *, workers: int) -> dict[str, object]:
    if not 1 <= workers <= 8:
        raise ValueError("workers must lie in [1, 8]")
    base = PROJECT_ROOT / "02-open-chain-polymer-calibration/outfile"
    payloads = [
        (str(base / run_name), frame, candidate, 93_000 + candidate_index * 100 + replica)
        for candidate_index, candidate in enumerate(CANDIDATES)
        for replica, (run_name, frame) in enumerate(SOURCES)
    ]
    destination = create_run_directory(output)
    snapshot_source_tree(PROJECT_ROOT, destination / "source_snapshot")
    protocol = {
        "schema_version": 2,
        "kind": "phase3_energy_limited_bridge_microstep_response_probe",
        "sources": [
            {"run_name": run_name, "frame": frame} for run_name, frame in SOURCES
        ],
        "candidates": [asdict(candidate) for candidate in CANDIDATES],
        "doubling_levels": list(DOUBLING_LEVELS),
        "workers": workers,
        "pre_registered_gates": {
            "capture_recheck_nm": 14.0,
            "cumulative_componentwise_positive_parameter_work_kbt_per_microstep": 40.0,
            "crossing_count": 0,
            "maximum_bond_length_nm_strictly_below": 7.1,
            "relative_observable_change": 0.10,
            "consecutive_doublings": 2,
        },
    }
    write_json(destination / "protocol.json", protocol)
    wall_start = time.perf_counter()
    if workers == 1:
        results = [_worker(payload) for payload in payloads]
    else:
        context = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=workers, mp_context=context) as executor:
            results = list(executor.map(_worker, payloads, chunksize=1))
    wall_seconds = time.perf_counter() - wall_start
    convergence = convergence_report(results)
    with (destination / "replicas.jsonl").open("x", encoding="utf-8") as handle:
        for result in results:
            handle.write(json.dumps(result, sort_keys=True, allow_nan=False) + "\n")
    selected = [
        candidate_id
        for candidate_id, audit in convergence.items()
        if bool(audit["convergence_passed"])
    ]
    report = {
        "schema_version": 2,
        "kind": protocol["kind"],
        "status": "pass" if selected else "not_converged",
        "replica_count": len(results),
        "all_replicas_completed": all(bool(result["passed"]) for result in results),
        "convergence": convergence,
        "passing_candidates": selected,
        "preferred_candidate": (
            "literature-r14-k1" if "literature-r14-k1" in selected else None
        ),
        "candidate_selection_rule": (
            "Prefer the 14-nm literature-motivated closed-state length when it "
            "passes all pre-registered gates; retain r0=10 nm only as a compact "
            "sensitivity condition."
        ),
        "wall_seconds": wall_seconds,
        "coupled_readiness": False,
        "interpretation": (
            "A passing candidate selects a bounded one-bead microstep response "
            "time. Full 100-bp motor execution and held-out controls remain pending."
        ),
    }
    write_json(destination / "report.json", report)
    metadata = runtime_metadata(PROJECT_ROOT)
    metadata.update(
        {
            "schema_version": 2,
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
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    report = run_probe(args.out, workers=args.workers)
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["status"] == "pass" else 2


if __name__ == "__main__":
    raise SystemExit(main())
