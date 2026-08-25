#!/usr/bin/env python3
"""Audit local contact exposure and the soft-core geometric crossing criterion."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.config import load_config  # noqa: E402
from condensin_ii.hdf5io import read_polymer_trajectory  # noqa: E402
from condensin_ii.numerical_safety import synthetic_crossing_gate_dict  # noqa: E402
from condensin_ii.polymer import model_from_config  # noqa: E402
from condensin_ii.topology_safety import (  # noqa: E402
    geometric_uncrossability_gate,
    local_contact_statistics,
)


REQUIRED = (
    "polymer_trajectory.h5",
    "analysis_summary.json",
    "metadata.json",
    "summary.json",
    "config.yaml",
    "crossing_diagnostics.tsv",
    "crossing_events.tsv",
)
ANALYSIS_CODE_FILES = (
    Path(__file__),
    PROJECT_ROOT / "src/condensin_ii/config.py",
    PROJECT_ROOT / "src/condensin_ii/crossing.py",
    PROJECT_ROOT / "src/condensin_ii/hdf5io.py",
    PROJECT_ROOT / "src/condensin_ii/numerical_safety.py",
    PROJECT_ROOT / "src/condensin_ii/polymer.py",
    PROJECT_ROOT / "src/condensin_ii/topology_safety.py",
)


class LocalTopologyAuditError(ValueError):
    """Raised for mutable, corrupt, or physically incompatible inputs."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json(path: Path) -> dict[str, Any]:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise LocalTopologyAuditError(f"{path.name} must contain a JSON object")
    return value


def _verify(run: Path) -> tuple[dict[str, Any], str]:
    manifest_path = run / "manifest.json"
    if not manifest_path.is_file():
        raise LocalTopologyAuditError(f"run {run.name!r} has no final manifest")
    manifest = _json(manifest_path)
    files = manifest.get("files")
    if not isinstance(files, dict):
        raise LocalTopologyAuditError("manifest files record is missing")
    for relative in REQUIRED:
        path = run / relative
        record = files.get(relative)
        if (
            not isinstance(record, dict)
            or not path.is_file()
            or path.stat().st_size != record.get("bytes")
            or _sha256(path) != record.get("sha256")
        ):
            raise LocalTopologyAuditError(f"artifact differs from final manifest: {relative}")
    return manifest, _sha256(manifest_path)


def _one_run(run: Path) -> tuple[dict[str, Any], Any, Any]:
    _, manifest_sha = _verify(run)
    config = load_config(run / "config.yaml")
    model = model_from_config(config)
    trajectory = read_polymer_trajectory(run / "polymer_trajectory.h5")
    statistics = local_contact_statistics(trajectory.positions_nm, model)
    gate = geometric_uncrossability_gate(statistics, model)
    analysis = _json(run / "analysis_summary.json")
    metadata = _json(run / "metadata.json")
    with (run / "crossing_diagnostics.tsv").open(newline="", encoding="utf-8") as handle:
        diagnostics = list(csv.DictReader(handle, delimiter="\t"))
    if len(diagnostics) != int(_json(run / "summary.json")["blocks"]):
        raise LocalTopologyAuditError("crossing diagnostic interval count is incomplete")
    candidate_pairs = sum(int(row["candidate_pairs"]) for row in diagnostics)
    minimum_segment_distance = min(float(row["minimum_distance_nm"]) for row in diagnostics)
    return (
        {
            "run_name": run.name,
            "manifest_sha256": manifest_sha,
            "requested_platform": metadata.get("requested_platform"),
            "actual_platform": metadata.get("actual_platform"),
            "completed_md_steps": metadata.get("completed_md_steps"),
            "throughput_md_steps_per_second": metadata.get("throughput_md_steps_per_second"),
            "crossing_count": int(analysis["crossing_count"]),
            "bond_limit_violation_intervals": int(analysis["bond_limit_violation_intervals"]),
            "segment_ccd_intervals": len(diagnostics),
            "swept_aabb_candidate_pair_intervals": candidate_pairs,
            "minimum_segment_distance_nm": minimum_segment_distance,
            "local_contact_statistics": asdict(statistics),
            "geometric_gate": asdict(gate),
        },
        config,
        model,
    )


def audit_local_topology(run_dirs: list[str | Path]) -> dict[str, Any]:
    """Aggregate completed runs without treating correlated frames as iid trials."""

    if not run_dirs:
        raise LocalTopologyAuditError("at least one run is required")
    loaded = [_one_run(Path(path).resolve()) for path in run_dirs]
    runs = [item[0] for item in loaded]
    configs = [item[1] for item in loaded]
    models = [item[2] for item in loaded]
    reference = models[0]
    comparable = all(model == reference for model in models[1:])
    if not comparable:
        raise LocalTopologyAuditError("runs do not use one identical PolymerModel")
    reasons: list[str] = []
    synthetic = synthetic_crossing_gate_dict()
    if not synthetic["passed"]:
        reasons.append("synthetic crossing detector gate failed")
    for run in runs:
        if run["crossing_count"] != 0:
            reasons.append(f"{run['run_name']} contains a detected crossing")
        if run["bond_limit_violation_intervals"] != 0:
            reasons.append(f"{run['run_name']} contains a bond-limit violation")
        if not run["geometric_gate"]["observed_geometric_criterion_passed"]:
            reasons.append(f"{run['run_name']} violates the observed geometric criterion")

    contacts = sum(
        run["local_contact_statistics"]["wca_contact_pair_frames"] for run in runs
    )
    critical = sum(
        run["local_contact_statistics"]["critical_pair_frames"] for run in runs
    )
    total_steps = sum(int(run["completed_md_steps"]) for run in runs)
    total_intervals = sum(run["segment_ccd_intervals"] for run in runs)
    total_candidate_pairs = sum(
        run["swept_aabb_candidate_pair_intervals"] for run in runs
    )
    unique_reasons = list(dict.fromkeys(reasons))
    return {
        "schema_version": 1,
        "kind": "phase1_local_topology_exposure_audit",
        "read_only": True,
        "analysis_script_sha256": _sha256(Path(__file__)),
        "analysis_code_files_sha256": {
            str(path.resolve().relative_to(PROJECT_ROOT)): _sha256(path)
            for path in ANALYSIS_CODE_FILES
        },
        "runs": runs,
        "synthetic_detector_gate": synthetic,
        "aggregate": {
            "run_count": len(runs),
            "total_md_steps": total_steps,
            "segment_ccd_intervals": total_intervals,
            "swept_aabb_candidate_pair_intervals": total_candidate_pairs,
            "wca_contact_pair_frames": contacts,
            "critical_pair_frames": critical,
            "minimum_nonadjacent_bead_distance_nm": min(
                run["local_contact_statistics"]["minimum_nonadjacent_bead_distance_nm"]
                for run in runs
            ),
            "minimum_segment_distance_nm": min(
                run["minimum_segment_distance_nm"] for run in runs
            ),
            "crossing_count": sum(run["crossing_count"] for run in runs),
            "zero_event_upper95_per_wca_contact_pair_frame": (
                -math.log(0.05) / contacts if contacts > 0 else None
            ),
        },
        "status": "pass_empirical" if not unique_reasons else "fail",
        "reasons": unique_reasons,
        "hard_core_proof": False,
        "statistical_caveat": (
            "Saved contact frames are correlated and are not iid Poisson trials; "
            "the reported per-contact upper bound is descriptive until a "
            "decorrelation rule and production exposure target are preregistered."
        ),
        "replacement_300_tau_gate_evaluated": False,
        "coupled_readiness": False,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dirs", nargs="+", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        report = audit_local_topology(args.run_dirs)
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        with args.out.open("x", encoding="utf-8") as handle:
            handle.write(text)
        sys.stdout.write(text)
    except (FileExistsError, LocalTopologyAuditError, OSError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
