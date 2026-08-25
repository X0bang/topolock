"""Immutable, parallel execution of the targeted collision stress matrix."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import json
import multiprocessing
import os
from pathlib import Path
import platform
import sys
import time
from typing import Any, Iterable, Literal, Sequence

from .collision_challenge import (
    CollisionChallengeResult,
    CollisionChallengeSpec,
    collision_matrix_gate,
    production_collision_model,
    run_collision_challenge,
)
from .provenance import (
    artifact_manifest,
    create_run_directory,
    runtime_metadata,
    snapshot_source_tree,
    write_json,
)


PROJECT_ROOT = Path(__file__).resolve().parents[2]


def build_collision_matrix_specs(
    *,
    angles_degrees: Sequence[float] = (15.0, 30.0, 45.0, 60.0, 90.0),
    impact_speeds_nm_per_ps: Sequence[float] = (0.5, 1.5, 3.0),
    timesteps_femtoseconds: Sequence[float] = (10.0, 5.0),
    replicates_per_cell: int = 20,
    seed_base: int = 71_000,
) -> tuple[CollisionChallengeSpec, ...]:
    """Build paired-seed baseline/half-timestep challenges."""

    if (
        not isinstance(replicates_per_cell, int)
        or isinstance(replicates_per_cell, bool)
        or replicates_per_cell < 1
    ):
        raise ValueError("replicates_per_cell must be a positive integer")
    if not isinstance(seed_base, int) or isinstance(seed_base, bool) or seed_base < 1:
        raise ValueError("seed_base must be a positive integer")
    specifications: list[CollisionChallengeSpec] = []
    for timestep in timesteps_femtoseconds:
        for angle_index, angle in enumerate(angles_degrees):
            for speed_index, speed in enumerate(impact_speeds_nm_per_ps):
                cell = angle_index * len(impact_speeds_nm_per_ps) + speed_index
                for replicate in range(replicates_per_cell):
                    specification = CollisionChallengeSpec(
                        angle_degrees=float(angle),
                        impact_speed_nm_per_ps=float(speed),
                        timestep_femtoseconds=float(timestep),
                        seed=seed_base + cell * replicates_per_cell + replicate,
                    )
                    specification.validate()
                    specifications.append(specification)
    return tuple(specifications)


def _run_payload(
    payload: tuple[
        CollisionChallengeSpec,
        Literal["Reference", "CPU", "CUDA"],
        int,
        Literal["single", "mixed", "double"],
    ],
) -> CollisionChallengeResult:
    spec, platform_name, device_index, precision = payload
    return run_collision_challenge(
        spec,
        platform_name=platform_name,
        device_index=device_index,
        precision=precision,
    )


def _ordered_results(
    specs: Sequence[CollisionChallengeSpec],
    *,
    platform_name: Literal["Reference", "CPU", "CUDA"],
    device_index: int,
    precision: Literal["single", "mixed", "double"],
    workers: int,
) -> list[CollisionChallengeResult]:
    payloads = [
        (spec, platform_name, device_index, precision)
        for spec in specs
    ]
    if workers == 1:
        return [_run_payload(payload) for payload in payloads]
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=context) as executor:
        return list(executor.map(_run_payload, payloads, chunksize=1))


def _cell_summaries(results: Iterable[CollisionChallengeResult]) -> list[dict[str, Any]]:
    cells: dict[tuple[float, float, float], list[CollisionChallengeResult]] = {}
    for result in results:
        key = (
            float(result.spec["timestep_femtoseconds"]),
            float(result.spec["angle_degrees"]),
            float(result.spec["impact_speed_nm_per_ps"]),
        )
        cells.setdefault(key, []).append(result)
    summaries = []
    for (timestep, angle, speed), group in sorted(cells.items()):
        summaries.append(
            {
                "timestep_femtoseconds": timestep,
                "angle_degrees": angle,
                "impact_speed_nm_per_ps": speed,
                "trials": len(group),
                "failed_trials": sum(not result.passed for result in group),
                "crossings": sum(result.crossing_count for result in group),
                "minimum_intersegment_bead_distance_nm": min(
                    result.minimum_intersegment_bead_distance_nm for result in group
                ),
                "minimum_segment_distance_nm": min(
                    result.minimum_segment_distance_nm for result in group
                ),
                "maximum_bond_length_nm": max(
                    result.maximum_bond_length_nm for result in group
                ),
                "maximum_potential_energy_kj_per_mol": max(
                    result.maximum_potential_energy_kj_per_mol for result in group
                ),
                "mean_elapsed_seconds": sum(
                    result.elapsed_seconds for result in group
                ) / len(group),
            }
        )
    return summaries


def run_collision_matrix(
    output_dir: str | Path,
    *,
    specs: Sequence[CollisionChallengeSpec] | None = None,
    platform_name: Literal["Reference", "CPU", "CUDA"] = "CPU",
    device_index: int = 0,
    precision: Literal["single", "mixed", "double"] = "mixed",
    workers: int = 8,
    required_trials_per_timestep: int = 299,
) -> dict[str, Any]:
    """Run and archive a complete collision matrix in a new directory."""

    if not isinstance(workers, int) or isinstance(workers, bool) or not 1 <= workers <= 24:
        raise ValueError("workers must lie in [1, 24]")
    if platform_name == "CUDA" and workers != 1:
        raise ValueError("CUDA collision execution requires workers=1 per device")
    selected = tuple(specs or build_collision_matrix_specs())
    if not selected:
        raise ValueError("at least one collision specification is required")
    destination = create_run_directory(output_dir)
    snapshot_source_tree(PROJECT_ROOT, destination / "source_snapshot")
    protocol = {
        "schema_version": 1,
        "kind": "phase1_targeted_segment_collision_matrix",
        "model": asdict(production_collision_model()),
        "specifications": [asdict(spec) for spec in selected],
        "platform": platform_name,
        "device_index": device_index,
        "precision": precision,
        "workers": workers,
        "required_trials_per_timestep": required_trials_per_timestep,
        "target_upper_failure_probability": 0.01,
        "statistical_unit": "independently_seeded_directed_segment_collision",
    }
    write_json(destination / "protocol.json", protocol)
    wall_start = time.perf_counter()
    results = _ordered_results(
        selected,
        platform_name=platform_name,
        device_index=device_index,
        precision=precision,
        workers=workers,
    )
    wall_seconds = time.perf_counter() - wall_start
    gate = collision_matrix_gate(
        results,
        required_trials_per_timestep=required_trials_per_timestep,
    )
    with (destination / "trials.jsonl").open("x", encoding="utf-8") as handle:
        for result in results:
            handle.write(json.dumps(asdict(result), sort_keys=True, allow_nan=False) + "\n")
    report = {
        "schema_version": 1,
        "kind": "phase1_targeted_segment_collision_matrix",
        "status": "pass" if gate.passed else "fail",
        "gate": asdict(gate),
        "cell_summaries": _cell_summaries(results),
        "wall_seconds": wall_seconds,
        "aggregate_trial_seconds": sum(result.elapsed_seconds for result in results),
        "parallel_speedup": (
            sum(result.elapsed_seconds for result in results) / wall_seconds
            if wall_seconds > 0
            else None
        ),
        "hard_core_proof": False,
        "production_gate_replacement_complete": gate.passed,
        "coupled_readiness": False,
        "interpretation": (
            "This replaces passive 300-tau_R crossing exposure with independent "
            "directed collision challenges. Coupled readiness additionally requires "
            "fail-closed runtime enforcement and motor-response convergence."
        ),
    }
    write_json(destination / "report.json", report)
    metadata = runtime_metadata(PROJECT_ROOT)
    metadata.update(
        {
            "schema_version": 1,
            "kind": report["kind"],
            "requested_platform": platform_name,
            "actual_platforms": sorted({result.actual_platform for result in results}),
            "workers": workers,
            "wall_seconds": wall_seconds,
            "process_id": os.getpid(),
            "python_executable": sys.executable,
            "python_implementation": platform.python_implementation(),
            "trial_count": len(results),
        }
    )
    write_json(destination / "metadata.json", metadata)
    write_json(destination / "manifest.json", artifact_manifest(destination))
    return report
