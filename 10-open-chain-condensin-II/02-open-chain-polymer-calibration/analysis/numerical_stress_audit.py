#!/usr/bin/env python3
"""Separate detector cadence/timestep stress gate for completed burn-in runs."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.calibration import (  # noqa: E402
    bond_length_statistics,
    fit_persistence_length,
    tangent_correlation,
)
from condensin_ii.config import load_config  # noqa: E402
from condensin_ii.convergence import polymer_observable_series  # noqa: E402
from condensin_ii.hdf5io import read_polymer_trajectory  # noqa: E402
from condensin_ii.numerical_safety import synthetic_crossing_gate_dict  # noqa: E402


REQUIRED = (
    "polymer_trajectory.h5",
    "analysis_summary.json",
    "metadata.json",
    "summary.json",
    "config.yaml",
    "crossing_events.tsv",
)
ANALYSIS_CODE_FILES = (
    Path(__file__),
    PROJECT_ROOT / "src/condensin_ii/calibration.py",
    PROJECT_ROOT / "src/condensin_ii/config.py",
    PROJECT_ROOT / "src/condensin_ii/convergence.py",
    PROJECT_ROOT / "src/condensin_ii/crossing.py",
    PROJECT_ROOT / "src/condensin_ii/hdf5io.py",
    PROJECT_ROOT / "src/condensin_ii/numerical_safety.py",
)


class StressAuditError(ValueError):
    """Raised for corrupt, incomplete, or unpaired stress runs."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json(path: Path) -> dict[str, Any]:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise StressAuditError(f"{path.name} must contain a JSON object")
    return value


def _read(run: Path) -> dict[str, Any]:
    manifest_path = run / "manifest.json"
    if not manifest_path.is_file():
        raise StressAuditError(f"run {run.name!r} has no final manifest")
    files = _json(manifest_path).get("files")
    if not isinstance(files, dict):
        raise StressAuditError("manifest files record is missing")
    for relative in REQUIRED:
        path = run / relative
        record = files.get(relative)
        if (
            not isinstance(record, dict)
            or not path.is_file()
            or path.stat().st_size != record.get("bytes")
            or _sha256(path) != record.get("sha256")
        ):
            raise StressAuditError(f"artifact differs from final manifest: {relative}")
    config = load_config(run / "config.yaml")
    trajectory = read_polymer_trajectory(run / "polymer_trajectory.h5")
    positions = np.asarray(trajectory.positions_nm, dtype=np.float64)
    time_fs = (
        np.asarray(trajectory.md_block, dtype=np.float64)
        * config.dynamics.md_steps_per_block
        * config.dynamics.timestep_femtoseconds
    )
    analysis = _json(run / "analysis_summary.json")
    metadata = _json(run / "metadata.json")
    late = positions[-max(4, len(positions) // 2) :]
    bonds = bond_length_statistics(late)
    tangent = tangent_correlation(late, max_separation_beads=20)
    persistence = fit_persistence_length(tangent, mean_bond_length_nm=bonds.mean_nm)
    observables = polymer_observable_series(late)
    return {
        "run_name": run.name,
        "source_manifest_sha256": _sha256(manifest_path),
        "config": config,
        "positions": positions,
        "time_fs": time_fs,
        "analysis": analysis,
        "metadata": metadata,
        "bond": bonds,
        "persistence": persistence,
        "observable_means": {name: float(np.mean(value)) for name, value in observables.items()},
    }


def _relative(first: float, second: float) -> float:
    return abs(first - second) / max(abs(first), abs(second), np.finfo(float).tiny)


def audit_numerical_stress(
    coarse_dir: str | Path,
    cadence_half_dir: str | Path,
    timestep_half_dir: str | Path,
) -> dict[str, Any]:
    """Evaluate sensitivity, exact cadence pairing, and timestep robustness."""

    coarse = _read(Path(coarse_dir).resolve())
    cadence = _read(Path(cadence_half_dir).resolve())
    timestep = _read(Path(timestep_half_dir).resolve())
    reasons: list[str] = []
    synthetic = synthetic_crossing_gate_dict()
    if not synthetic["passed"]:
        reasons.append("synthetic crossing detector sensitivity gate failed")
    coarse_config = coarse["config"]
    cadence_config = cadence["config"]
    timestep_config = timestep["config"]
    if (
        cadence_config.dynamics.timestep_femtoseconds
        != coarse_config.dynamics.timestep_femtoseconds
    ):
        raise StressAuditError("cadence pair uses different timesteps")
    if (
        2 * cadence_config.dynamics.md_steps_per_block
        != coarse_config.dynamics.md_steps_per_block
    ):
        raise StressAuditError("cadence-half run does not halve MD steps per CCD interval")
    if (
        2 * timestep_config.dynamics.timestep_femtoseconds
        != coarse_config.dynamics.timestep_femtoseconds
    ):
        raise StressAuditError("timestep-half run does not halve the integrator timestep")
    totals = [item["time_fs"][-1] for item in (coarse, cadence, timestep)]
    if max(totals) != min(totals):
        raise StressAuditError("stress runs have different total simulated durations")
    source_names = [
        item["metadata"].get("initialization", {}).get("shape_sampler", {}).get("source_run_name")
        for item in (coarse, cadence, timestep)
    ]
    if len(set(source_names)) != 1 or source_names[0] is None:
        raise StressAuditError("stress runs do not share one verified shape checkpoint")

    common_times, coarse_index, cadence_index = np.intersect1d(
        coarse["time_fs"], cadence["time_fs"], return_indices=True
    )
    if len(common_times) != len(coarse["time_fs"]):
        raise StressAuditError("cadence-half output does not cover every coarse sample time")
    displacement = coarse["positions"][coarse_index] - cadence["positions"][cadence_index]
    cadence_rms_nm = float(np.sqrt(np.mean(displacement * displacement)))
    cadence_max_nm = float(np.max(np.abs(displacement)))
    cadence_path_match = cadence_rms_nm <= 1e-5 and cadence_max_nm <= 1e-4
    if not cadence_path_match:
        reasons.append("cadence-halving changed the matched stochastic trajectory")

    for label, item in (("coarse", coarse), ("cadence_half", cadence), ("timestep_half", timestep)):
        if item["analysis"].get("crossing_count") != 0:
            reasons.append(f"{label} run contains a detected crossing")
        if item["analysis"].get("bond_limit_violation_intervals") != 0:
            reasons.append(f"{label} run contains a bond-limit violation")

    comparisons: dict[str, dict[str, float | bool]] = {}
    observable_limits = {
        "radius_of_gyration_nm": 0.05,
        "Q1_norm_nm": 0.10,
        "Q2_norm_nm": 0.10,
        "Q3_norm_nm": 0.10,
        "mean_adjacent_tangent_dot": 0.02,
    }
    for name, limit in observable_limits.items():
        first = coarse["observable_means"][name]
        second = timestep["observable_means"][name]
        absolute = abs(first - second)
        metric = absolute if name == "mean_adjacent_tangent_dot" else _relative(first, second)
        passed = metric <= limit
        comparisons[name] = {
            "coarse_mean": first,
            "half_timestep_mean": second,
            "absolute_difference": absolute,
            "relative_difference": _relative(first, second),
            "evaluated_metric": metric,
            "limit": limit,
            "passed": passed,
        }
        if not passed:
            reasons.append(f"timestep-halving changes {name} beyond tolerance")
    bond_difference = _relative(coarse["bond"].mean_nm, timestep["bond"].mean_nm)
    persistence_difference = _relative(
        coarse["persistence"].value, timestep["persistence"].value
    )
    if bond_difference > 0.005:
        reasons.append("timestep-halving changes mean bond length by more than 0.5%")
    if persistence_difference > 0.20:
        reasons.append("timestep-halving changes persistence length by more than 20%")
    unique_reasons = list(dict.fromkeys(reasons))
    return {
        "schema_version": 1,
        "kind": "phase1_numerical_stress_audit",
        "read_only": True,
        "analysis_script_sha256": _sha256(Path(__file__)),
        "analysis_code_files_sha256": {
            str(path.resolve().relative_to(PROJECT_ROOT)): _sha256(path)
            for path in ANALYSIS_CODE_FILES
        },
        "runs": {
            "coarse": coarse["run_name"],
            "cadence_half": cadence["run_name"],
            "timestep_half": timestep["run_name"],
        },
        "run_manifests_sha256": {
            "coarse": coarse["source_manifest_sha256"],
            "cadence_half": cadence["source_manifest_sha256"],
            "timestep_half": timestep["source_manifest_sha256"],
        },
        "synthetic_detector_gate": synthetic,
        "cadence_halving": {
            "common_sample_count": len(common_times),
            "rms_coordinate_difference_nm": cadence_rms_nm,
            "maximum_coordinate_difference_nm": cadence_max_nm,
            "trajectory_match": cadence_path_match,
            "coarse_crossings": coarse["analysis"]["crossing_count"],
            "fine_crossings": cadence["analysis"]["crossing_count"],
        },
        "timestep_halving": {
            "observable_comparisons": comparisons,
            "relative_mean_bond_difference": bond_difference,
            "coarse_persistence_length_nm": coarse["persistence"].value,
            "half_timestep_persistence_length_nm": timestep["persistence"].value,
            "relative_persistence_difference": persistence_difference,
        },
        "status": "pass" if not unique_reasons else "fail",
        "reasons": unique_reasons,
        "no_crossing_300_tau_gate_evaluated": False,
        "coupled_readiness": False,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coarse", required=True, type=Path)
    parser.add_argument("--cadence-half", required=True, type=Path)
    parser.add_argument("--timestep-half", required=True, type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    try:
        report = audit_numerical_stress(args.coarse, args.cadence_half, args.timestep_half)
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.out is not None:
            with args.out.open("x", encoding="utf-8") as handle:
                handle.write(text)
        sys.stdout.write(text)
    except (StressAuditError, FileExistsError, OSError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
