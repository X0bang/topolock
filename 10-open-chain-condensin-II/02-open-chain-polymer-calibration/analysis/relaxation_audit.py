#!/usr/bin/env python3
"""Read-only convergence audit for completed Phase-1 calibration runs.

The script accepts one or more immutable run directories.  A directory is
considered complete only when its final ``manifest.json`` exists and the
manifest-covered analysis inputs still match their recorded sizes and hashes.
It never evaluates the production crossing gate; a converged relaxation time
is only an exposure-planning input.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict, is_dataclass
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any, Callable

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.calibration import (  # noqa: E402
    CalibrationError,
    bond_length_statistics,
    estimate_tau_r,
    fit_persistence_length,
    internal_mode_autocorrelation,
    radius_of_gyration_autocorrelation,
    tangent_correlation,
)
from condensin_ii.hdf5io import read_polymer_trajectory  # noqa: E402


AUDIT_SCHEMA_VERSION = 1
REQUIRED_ARTIFACTS = (
    "polymer_trajectory.h5",
    "crossing_diagnostics.tsv",
    "crossing_events.tsv",
    "analysis_summary.json",
    "metadata.json",
    "summary.json",
)
OBSERVABLES = ("Q1", "Q2", "Q3", "radius_of_gyration")
WINDOWS = ("full", "first_half", "second_half")


class AuditError(ValueError):
    """Raised when a run is incomplete, mutable, or incompatible."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AuditError(f"cannot read valid JSON from {path.name}: {exc}") from exc
    if not isinstance(value, dict):
        raise AuditError(f"{path.name} must contain a JSON object")
    return value


def _safe_artifact(run_dir: Path, relative: str) -> Path:
    relative_path = Path(relative)
    if relative_path.is_absolute() or ".." in relative_path.parts:
        raise AuditError(f"unsafe artifact path in manifest: {relative!r}")
    path = run_dir / relative_path
    if not path.is_file():
        raise AuditError(f"manifest artifact is missing: {relative}")
    try:
        path.resolve().relative_to(run_dir.resolve())
    except ValueError as exc:
        raise AuditError(f"manifest artifact escapes run directory: {relative!r}") from exc
    return path


def _verify_completed_run(run_dir: Path) -> dict[str, dict[str, Any]]:
    if not run_dir.is_dir():
        raise AuditError(f"run directory does not exist: {run_dir}")
    manifest_path = run_dir / "manifest.json"
    if not manifest_path.is_file():
        raise AuditError(
            f"run {run_dir.name!r} has no final manifest.json; refusing a possibly active run"
        )
    manifest = _load_json(manifest_path)
    files = manifest.get("files")
    if not isinstance(files, dict):
        raise AuditError("manifest.json must contain a files object")

    records: dict[str, dict[str, Any]] = {}
    for relative in REQUIRED_ARTIFACTS:
        record = files.get(relative)
        if not isinstance(record, dict):
            raise AuditError(f"manifest does not cover required artifact: {relative}")
        expected_bytes = record.get("bytes")
        expected_hash = record.get("sha256")
        if (
            not isinstance(expected_bytes, int)
            or isinstance(expected_bytes, bool)
            or expected_bytes < 0
            or not isinstance(expected_hash, str)
            or len(expected_hash) != 64
        ):
            raise AuditError(f"invalid manifest record for {relative}")
        path = _safe_artifact(run_dir, relative)
        if path.stat().st_size != expected_bytes or _sha256(path) != expected_hash:
            raise AuditError(f"artifact differs from final manifest: {relative}")
        records[relative] = record
    return records


def _jsonable(value: Any) -> Any:
    if is_dataclass(value):
        value = asdict(value)
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, np.generic):
        return _jsonable(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def _attempt(operation: Callable[[], Any]) -> dict[str, Any]:
    try:
        return {"status": "computed", "value": _jsonable(operation())}
    except (CalibrationError, ValueError) as exc:
        return {
            "status": "insufficient_data",
            "error_type": type(exc).__name__,
            "error": str(exc),
        }


def _frame_windows(n_frames: int) -> dict[str, slice]:
    midpoint = n_frames // 2
    return {
        "full": slice(0, n_frames),
        "first_half": slice(0, midpoint),
        "second_half": slice(midpoint, n_frames),
    }


def _relaxation_fit(
    positions_nm: np.ndarray,
    md_block: np.ndarray,
    observable: str,
) -> Any:
    if observable.startswith("Q"):
        autocorrelation = internal_mode_autocorrelation(
            positions_nm,
            md_block,
            mode_number=int(observable[1:]),
        )
    else:
        autocorrelation = radius_of_gyration_autocorrelation(positions_nm, md_block)
    return estimate_tau_r(autocorrelation)


def _persistence_fit(positions_nm: np.ndarray) -> Any:
    bond = bond_length_statistics(positions_nm)
    correlation = tangent_correlation(
        positions_nm,
        max_separation_beads=min(20, positions_nm.shape[1] - 2),
    )
    return fit_persistence_length(correlation, mean_bond_length_nm=bond.mean_nm)


def _radius_of_gyration_nm(positions_nm: np.ndarray) -> np.ndarray:
    centered = positions_nm - np.mean(positions_nm, axis=1, keepdims=True)
    return np.sqrt(np.mean(np.sum(centered * centered, axis=2), axis=1))


def _read_tsv(path: Path) -> list[dict[str, str]]:
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))
    except OSError as exc:
        raise AuditError(f"cannot read {path.name}: {exc}") from exc


def _finite_column(rows: list[dict[str, str]], name: str) -> list[float]:
    values: list[float] = []
    for row in rows:
        try:
            value = float(row[name])
        except (KeyError, TypeError, ValueError) as exc:
            raise AuditError(f"invalid {name!r} column in crossing diagnostics") from exc
        if math.isfinite(value):
            values.append(value)
    return values


def _crossing_summary(run_dir: Path, analysis: dict[str, Any]) -> dict[str, Any]:
    diagnostics = _read_tsv(run_dir / "crossing_diagnostics.tsv")
    events = _read_tsv(run_dir / "crossing_events.tsv")
    try:
        interval_crossings = sum(int(row["crossing_count"]) for row in diagnostics)
        candidate_pairs = sum(int(row["candidate_pairs"]) for row in diagnostics)
    except (KeyError, TypeError, ValueError) as exc:
        raise AuditError("invalid count columns in crossing_diagnostics.tsv") from exc
    if interval_crossings != len(events):
        raise AuditError(
            "crossing_events.tsv count disagrees with crossing_diagnostics.tsv"
        )
    analysis_count = analysis.get("crossing_count")
    if analysis_count != len(events):
        raise AuditError("analysis_summary crossing_count disagrees with event table")
    minimum_distances = _finite_column(diagnostics, "minimum_distance_nm")
    maximum_bonds = _finite_column(diagnostics, "max_bond_length_nm")
    return {
        "intervals": len(diagnostics),
        "events": len(events),
        "candidate_pairs": candidate_pairs,
        "minimum_segment_distance_nm": min(minimum_distances, default=None),
        "maximum_observed_bond_length_nm": max(maximum_bonds, default=None),
        "configured_maximum_bond_length_nm": analysis.get(
            "configured_maximum_bond_length_nm"
        ),
        "bond_limit_violation_intervals": analysis.get(
            "bond_limit_violation_intervals"
        ),
    }


def _audit_one(run_dir: Path, index: int) -> dict[str, Any]:
    _verify_completed_run(run_dir)
    analysis = _load_json(run_dir / "analysis_summary.json")
    metadata = _load_json(run_dir / "metadata.json")
    summary = _load_json(run_dir / "summary.json")
    if summary.get("status") != "pilot_complete":
        raise AuditError(f"run {run_dir.name!r} is not marked pilot_complete")
    trajectory = read_polymer_trajectory(run_dir / "polymer_trajectory.h5")
    positions = np.asarray(trajectory.positions_nm, dtype=np.float64)
    blocks = np.asarray(trajectory.md_block, dtype=np.int64)
    windows = _frame_windows(len(positions))

    fits: dict[str, dict[str, Any]] = {name: {} for name in OBSERVABLES}
    window_spans: dict[str, int] = {}
    for window_name, selection in windows.items():
        window_positions = positions[selection]
        window_blocks = blocks[selection]
        window_spans[window_name] = (
            int(window_blocks[-1] - window_blocks[0]) if len(window_blocks) > 1 else 0
        )
        for observable in OBSERVABLES:
            fits[observable][window_name] = _attempt(
                lambda p=window_positions, b=window_blocks, o=observable: _relaxation_fit(
                    p, b, o
                )
            )

    first = windows["first_half"]
    second = windows["second_half"]
    radius = _radius_of_gyration_nm(positions)
    bond = bond_length_statistics(positions)
    return {
        "replica_id": f"replica_{index:03d}",
        "run_name": run_dir.name,
        "config_sha256": trajectory.config_sha256,
        "n_frames": len(positions),
        "n_beads": positions.shape[1],
        "md_block_start": int(blocks[0]),
        "md_block_end": int(blocks[-1]),
        "window_span_blocks": window_spans,
        "relaxation_fits": fits,
        "persistence_length_nm": {
            "early": _attempt(lambda: _persistence_fit(positions[first])),
            "late": _attempt(lambda: _persistence_fit(positions[second])),
        },
        "radius_of_gyration_nm": {
            "initial_frame": float(radius[0]),
            "final_frame": float(radius[-1]),
            "early_mean": float(np.mean(radius[first])),
            "late_mean": float(np.mean(radius[second])),
        },
        "bond_length_nm": _jsonable(bond),
        "crossing_and_bond_diagnostics": _crossing_summary(run_dir, analysis),
        "recorded_platform": metadata.get("actual_platform"),
        "recorded_condition": metadata.get("condition"),
    }


def _computed_fit(replica: dict[str, Any], observable: str, window: str) -> dict[str, Any] | None:
    result = replica["relaxation_fits"][observable][window]
    if result.get("status") != "computed":
        return None
    value = result.get("value")
    return value if isinstance(value, dict) else None


def _convergence_selection(replicas: list[dict[str, Any]]) -> dict[str, Any]:
    reasons: list[str] = []
    if len(replicas) < 2:
        reasons.append("at least two independent replicas are required")

    conservative_upper_bounds: list[float] = []
    replica_candidates: list[float] = []
    for replica in replicas:
        candidate_values: list[float] = []
        for observable in OBSERVABLES:
            values: dict[str, float] = {}
            for window in WINDOWS:
                fit = _computed_fit(replica, observable, window)
                if fit is None:
                    reasons.append(
                        f"{replica['replica_id']} {observable} {window} fit is unavailable"
                    )
                    continue
                value = fit.get("value")
                value_ci = fit.get("value_ci")
                r_squared = fit.get("r_squared")
                if (
                    not isinstance(value, (int, float))
                    or not math.isfinite(value)
                    or value <= 0.0
                    or not isinstance(r_squared, (int, float))
                    or r_squared < 0.8
                ):
                    reasons.append(
                        f"{replica['replica_id']} {observable} {window} fit quality is insufficient"
                    )
                    continue
                if (
                    not isinstance(value_ci, list)
                    or len(value_ci) != 2
                    or not isinstance(value_ci[1], (int, float))
                    or not math.isfinite(value_ci[1])
                ):
                    reasons.append(
                        f"{replica['replica_id']} {observable} {window} upper CI is not finite"
                    )
                    continue
                span = replica["window_span_blocks"][window]
                if span < 6.0 * value:
                    reasons.append(
                        f"{replica['replica_id']} {observable} {window} spans fewer "
                        "than six fitted tau"
                    )
                values[window] = float(value)
                if window in ("full", "second_half"):
                    conservative_upper_bounds.append(float(value_ci[1]))
            if all(window in values for window in WINDOWS):
                half_ratio = max(values["first_half"], values["second_half"]) / min(
                    values["first_half"], values["second_half"]
                )
                full_late_ratio = max(values["full"], values["second_half"]) / min(
                    values["full"], values["second_half"]
                )
                if half_ratio > 2.0 or full_late_ratio > 2.0:
                    reasons.append(
                        f"{replica['replica_id']} {observable} window estimates "
                        "differ by more than 2x"
                    )
                candidate_values.extend((values["full"], values["second_half"]))

        early = replica["persistence_length_nm"]["early"]
        late = replica["persistence_length_nm"]["late"]
        if early.get("status") != "computed" or late.get("status") != "computed":
            reasons.append(f"{replica['replica_id']} early/late persistence fit is unavailable")
        else:
            early_lp = early["value"]["value"]
            late_lp = late["value"]["value"]
            if max(early_lp, late_lp) / min(early_lp, late_lp) > 1.25:
                reasons.append(
                    f"{replica['replica_id']} early/late persistence differs by more than 25%"
                )

        radius = replica["radius_of_gyration_nm"]
        relative_rg_drift = abs(radius["late_mean"] - radius["early_mean"]) / max(
            abs(radius["late_mean"]), np.finfo(float).tiny
        )
        if relative_rg_drift > 0.1:
            reasons.append(f"{replica['replica_id']} early/late mean Rg differs by more than 10%")
        if candidate_values:
            replica_candidates.append(max(candidate_values))

    if len(replica_candidates) == len(replicas) and len(replica_candidates) > 1:
        if max(replica_candidates) / min(replica_candidates) > 1.5:
            reasons.append("replica conservative tau estimates differ by more than 1.5x")
    else:
        reasons.append("not every replica supplies a conservative tau candidate")

    unique_reasons = list(dict.fromkeys(reasons))
    sufficient = not unique_reasons and bool(conservative_upper_bounds)
    selected_tau = max(conservative_upper_bounds) if sufficient else None
    return {
        "status": "sufficient" if sufficient else "insufficient",
        "selected_tau_blocks": selected_tau,
        "selection_basis": (
            "maximum finite 95% upper CI from full and second-half fits across "
            "Q1/Q2/Q3/Rg and all replicas"
        ),
        "criteria": {
            "minimum_replicas": 2,
            "required_observables": list(OBSERVABLES),
            "required_windows": list(WINDOWS),
            "minimum_r_squared": 0.8,
            "minimum_window_span_in_fitted_tau": 6.0,
            "maximum_within_replica_window_ratio": 2.0,
            "maximum_between_replica_tau_ratio": 1.5,
            "maximum_early_late_persistence_ratio": 1.25,
            "maximum_relative_early_late_rg_drift": 0.1,
        },
        "reasons": unique_reasons,
    }


def audit_runs(run_dirs: list[str | Path]) -> dict[str, Any]:
    """Audit completed immutable run directories without mutating them."""

    if not run_dirs:
        raise AuditError("at least one run directory is required")
    resolved = [Path(path).resolve() for path in run_dirs]
    if len(set(resolved)) != len(resolved):
        raise AuditError("duplicate run directories are not allowed")
    replicas = [_audit_one(path, index) for index, path in enumerate(resolved)]
    bead_counts = {replica["n_beads"] for replica in replicas}
    if len(bead_counts) != 1:
        raise AuditError("replicas have incompatible bead counts")

    selection = _convergence_selection(replicas)
    total_blocks = sum(
        replica["md_block_end"] - replica["md_block_start"] for replica in replicas
    )
    total_crossings = sum(
        replica["crossing_and_bond_diagnostics"]["events"] for replica in replicas
    )
    total_candidate_pairs = sum(
        replica["crossing_and_bond_diagnostics"]["candidate_pairs"]
        for replica in replicas
    )
    total_bond_violations = sum(
        replica["crossing_and_bond_diagnostics"]["bond_limit_violation_intervals"]
        for replica in replicas
        if isinstance(
            replica["crossing_and_bond_diagnostics"]["bond_limit_violation_intervals"],
            int,
        )
    )
    observed_maxima = [
        replica["crossing_and_bond_diagnostics"]["maximum_observed_bond_length_nm"]
        for replica in replicas
        if replica["crossing_and_bond_diagnostics"]["maximum_observed_bond_length_nm"]
        is not None
    ]
    bond_samples = sum(replica["bond_length_nm"]["n_samples"] for replica in replicas)
    weighted_bond_mean = sum(
        replica["bond_length_nm"]["mean_nm"] * replica["bond_length_nm"]["n_samples"]
        for replica in replicas
    ) / bond_samples
    selected_tau = selection["selected_tau_blocks"]
    exposure = total_blocks / selected_tau if selected_tau is not None else None
    return {
        "schema_version": AUDIT_SCHEMA_VERSION,
        "kind": "phase1_relaxation_convergence_audit",
        "read_only": True,
        "replica_count": len(replicas),
        "replicas": replicas,
        "aggregate": {
            "observed_chain_time_blocks": total_blocks,
            "crossing_count": total_crossings,
            "crossing_candidate_pairs": total_candidate_pairs,
            "bond_limit_violation_intervals": total_bond_violations,
            "maximum_observed_bond_length_nm": max(observed_maxima, default=None),
            "sample_weighted_mean_bond_length_nm": weighted_bond_mean,
            "selected_exposure_chain_tau": exposure,
        },
        "relaxation_exposure_selection": selection,
        "production_gate_evaluated": False,
        "production_gate_passed": None,
        "production_gate_note": (
            "This audit only checks relaxation-window convergence and reports observed "
            "crossings. It does not validate CCD cadence/sensitivity or evaluate the "
            ">=300 tau_R Poisson production gate."
        ),
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dirs", nargs="+", help="completed immutable Phase-1 run dirs")
    parser.add_argument(
        "--out",
        type=Path,
        help="also write JSON to a new file; existing files are never overwritten",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        report = audit_runs(args.run_dirs)
        text = json.dumps(_jsonable(report), indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.out is not None:
            with args.out.open("x", encoding="utf-8") as handle:
                handle.write(text)
        sys.stdout.write(text)
    except (AuditError, FileExistsError, OSError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
