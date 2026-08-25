#!/usr/bin/env python3
"""Audit shape-sampler convergence followed by FENE Langevin burn-in."""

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


REQUIRED = (
    "polymer_trajectory.h5",
    "analysis_summary.json",
    "metadata.json",
    "summary.json",
    "config.yaml",
)
ANALYSIS_CODE_FILES = (
    Path(__file__),
    PROJECT_ROOT / "src/condensin_ii/calibration.py",
    PROJECT_ROOT / "src/condensin_ii/config.py",
    PROJECT_ROOT / "src/condensin_ii/convergence.py",
    PROJECT_ROOT / "src/condensin_ii/hdf5io.py",
)


class StagedAuditError(ValueError):
    """Raised for mutable, corrupt, or incompatible burn-in runs."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json(path: Path) -> dict[str, Any]:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise StagedAuditError(f"{path.name} must contain a JSON object")
    return value


def _verify(run: Path) -> None:
    manifest_path = run / "manifest.json"
    if not manifest_path.is_file():
        raise StagedAuditError(f"run {run.name!r} has no final manifest")
    files = _json(manifest_path).get("files")
    if not isinstance(files, dict):
        raise StagedAuditError("manifest files record is missing")
    for relative in REQUIRED:
        path = run / relative
        record = files.get(relative)
        if (
            not isinstance(record, dict)
            or not path.is_file()
            or path.stat().st_size != record.get("bytes")
            or _sha256(path) != record.get("sha256")
        ):
            raise StagedAuditError(f"artifact differs from final manifest: {relative}")


def _one_burnin(run: Path, index: int) -> dict[str, Any]:
    _verify(run)
    config = load_config(run / "config.yaml")
    summary = _json(run / "summary.json")
    analysis = _json(run / "analysis_summary.json")
    metadata = _json(run / "metadata.json")
    if summary.get("status") not in {"pilot_complete", "resumed_pilot_complete"}:
        raise StagedAuditError(f"run {run.name!r} is not a complete calibration pilot")
    initialization = metadata.get("initialization", {})
    if initialization.get("method") != "fixed_bond_canonical_shape_checkpoint":
        raise StagedAuditError("burn-in did not start from a verified shape checkpoint")
    trajectory = read_polymer_trajectory(run / "polymer_trajectory.h5")
    positions = np.asarray(trajectory.positions_nm, dtype=np.float64)
    if len(positions) < 8:
        raise StagedAuditError("burn-in trajectory has fewer than eight frames")
    dynamic = positions[1:]
    late = dynamic[-max(4, len(dynamic) // 4) :]
    bond = bond_length_statistics(dynamic)
    late_bond = bond_length_statistics(late)
    tangent = tangent_correlation(late, max_separation_beads=20)
    persistence = fit_persistence_length(
        tangent,
        mean_bond_length_nm=late_bond.mean_nm,
    )
    observable = polymer_observable_series(positions)
    initial_values = {name: float(values[0]) for name, values in observable.items()}
    late_values = {
        name: float(np.mean(values[-max(4, len(values) // 4) :]))
        for name, values in observable.items()
    }
    return {
        "replica_id": f"replica_{index:03d}",
        "run_name": run.name,
        "source_manifest_sha256": _sha256(run / "manifest.json"),
        "frames": len(positions),
        "completed_blocks": int(trajectory.md_block[-1]),
        "timestep_femtoseconds": config.dynamics.timestep_femtoseconds,
        "collision_rate_per_picosecond": config.dynamics.collision_rate_per_picosecond,
        "target_bond_length_nm": config.polymer.bond_length_nm,
        "target_persistence_length_nm": config.polymer.persistence_length_nm,
        "maximum_allowed_bond_length_nm": (
            config.polymer.bond_length_nm + config.polymer.maximum_bond_extension_nm
        ),
        "bond_length": asdict(bond),
        "late_persistence_length": asdict(persistence),
        "initial_observables": initial_values,
        "late_observables": late_values,
        "crossing_count": int(analysis["crossing_count"]),
        "bond_limit_violation_intervals": int(analysis["bond_limit_violation_intervals"]),
        "maximum_observed_bond_length_nm": float(analysis["maximum_observed_bond_length_nm"]),
        "shape_sampler": initialization["shape_sampler"],
    }


def audit_staged_equilibration(
    shape_audit_path: str | Path,
    burnin_dirs: list[str | Path],
) -> dict[str, Any]:
    """Combine an immutable shape gate with four independent burn-in runs."""

    shape_audit = _json(Path(shape_audit_path))
    reasons: list[str] = []
    if shape_audit.get("kind") != "fixed_bond_shape_sampler_multichain_audit":
        raise StagedAuditError("unexpected shape audit kind")
    if shape_audit.get("status") != "pass":
        reasons.append("fixed-bond multi-chain shape gate has not passed")
    if len(burnin_dirs) < 4:
        reasons.append("at least four independent Langevin burn-in runs are required")
    replicas = [_one_burnin(Path(path).resolve(), index) for index, path in enumerate(burnin_dirs)]
    source_runs = {
        item["shape_sampler"]["source_run_name"] for item in replicas
    }
    if len(source_runs) != len(replicas):
        reasons.append("burn-in runs do not use distinct shape-sampler sources")
    for item in replicas:
        if item["crossing_count"] != 0:
            reasons.append(f"{item['replica_id']} contains a detected crossing")
        if item["bond_limit_violation_intervals"] != 0:
            reasons.append(f"{item['replica_id']} contains a bond-limit violation")
        if item["maximum_observed_bond_length_nm"] >= item["maximum_allowed_bond_length_nm"]:
            reasons.append(f"{item['replica_id']} reaches the configured bond limit")
        bond_error = abs(
            item["bond_length"]["mean_nm"] - item["target_bond_length_nm"]
        ) / item["target_bond_length_nm"]
        if bond_error > 0.005:
            reasons.append(f"{item['replica_id']} mean bond differs by more than 0.5%")
        persistence = item["late_persistence_length"]["value"]
        relative_lp_error = abs(persistence - item["target_persistence_length_nm"]) / item[
            "target_persistence_length_nm"
        ]
        if relative_lp_error > 0.2:
            reasons.append(f"{item['replica_id']} late persistence differs by more than 20%")

    drift: dict[str, dict[str, float | bool]] = {}
    names = tuple(replicas[0]["initial_observables"])
    for name in names:
        initial = np.asarray([item["initial_observables"][name] for item in replicas])
        late = np.asarray([item["late_observables"][name] for item in replicas])
        absolute = float(abs(np.mean(late) - np.mean(initial)))
        relative = absolute / max(abs(float(np.mean(initial))), np.finfo(float).tiny)
        limit = 0.02 if name == "mean_adjacent_tangent_dot" else (
            0.10 if name == "radius_of_gyration_nm" else 0.15
        )
        metric = absolute if name == "mean_adjacent_tangent_dot" else relative
        passed = metric <= limit
        drift[name] = {
            "initial_ensemble_mean": float(np.mean(initial)),
            "late_ensemble_mean": float(np.mean(late)),
            "absolute_drift": absolute,
            "relative_drift": relative,
            "evaluated_metric": metric,
            "limit": limit,
            "passed": passed,
        }
        if not passed:
            reasons.append(f"{name} ensemble drift exceeds its predeclared limit")
    unique_reasons = list(dict.fromkeys(reasons))
    return {
        "schema_version": 1,
        "kind": "phase1_staged_equilibration_audit",
        "read_only": True,
        "analysis_script_sha256": _sha256(Path(__file__)),
        "analysis_code_files_sha256": {
            str(path.resolve().relative_to(PROJECT_ROOT)): _sha256(path)
            for path in ANALYSIS_CODE_FILES
        },
        "shape_audit_name": Path(shape_audit_path).name,
        "shape_audit_sha256": _sha256(Path(shape_audit_path)),
        "shape_audit_status": shape_audit.get("status"),
        "replica_count": len(replicas),
        "replicas": replicas,
        "ensemble_drift": drift,
        "status": "pass" if not unique_reasons else "insufficient",
        "reasons": unique_reasons,
        "scope": "fixed-bond canonical shapes plus FENE radial Langevin burn-in",
        "relaxation_time_selected": False,
        "no_crossing_300_tau_gate_evaluated": False,
        "coupled_readiness": False,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape-audit", type=Path, required=True)
    parser.add_argument("burnin_dirs", nargs="+")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    try:
        report = audit_staged_equilibration(args.shape_audit, args.burnin_dirs)
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.out is not None:
            with args.out.open("x", encoding="utf-8") as handle:
                handle.write(text)
        sys.stdout.write(text)
    except (StagedAuditError, FileExistsError, OSError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
