#!/usr/bin/env python3
"""Fail-closed artifact, hash, control, feature, and resume audit for 05a."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np


HERE = Path(__file__).resolve()
STAGE_DIR = HERE.parents[1]
PROJECT_ROOT = HERE.parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))
sys.path.insert(0, str(STAGE_DIR / "script"))
sys.path.insert(0, str(HERE.parent))

from topolock import datafile, paths  # noqa: E402

import config as cfgmod  # noqa: E402
import geometry as geomod  # noqa: E402
import run_05a  # noqa: E402
from feature_contract import (  # noqa: E402
    FEATURE_COLUMNS,
    HAZARD_COLUMNS,
    dihedral_angle,
    update_analysis_manifest,
)


GEOMETRY_OCCUPANCY_MIN = 0.80
GEOMETRY_HALF_OCCUPANCY_MIN = 0.70


def _angle_distance(value: float, target: float) -> float:
    return abs((value - target + math.pi) % (2 * math.pi) - math.pi)


def _restraint_satisfied(
    coords: np.ndarray,
    restraint: dict[str, Any],
    *,
    contact_target: float,
    contact_cutoff_sigma: float,
) -> bool:
    ids = [int(value) - 1 for value in restraint["atoms"]]
    target = float(restraint["target"])
    if restraint["kind"] == "bond":
        distance = float(np.linalg.norm(coords[ids[0]] - coords[ids[1]]))
        if math.isclose(target, contact_target, rel_tol=0.0, abs_tol=1e-12):
            return distance < contact_cutoff_sigma
        return abs(distance - target) <= 0.75
    if restraint["kind"] == "angle":
        a = coords[ids[0]] - coords[ids[1]]
        b = coords[ids[2]] - coords[ids[1]]
        theta = math.acos(
            float(np.clip(np.dot(a, b) / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))
        )
        return _angle_distance(theta, math.radians(target)) <= math.radians(30)
    if restraint["kind"] == "dihedral":
        phi = dihedral_angle(*(coords[index] for index in ids))
        phase = int(restraint.get("multiplicity", 1)) * phi - math.radians(target)
        # CHARMM-form K*(1+cos(phase)) is minimized at phase=pi.
        return _angle_distance(phase, math.pi) <= math.radians(30)
    raise ValueError(f"unknown restraint kind: {restraint['kind']!r}")


def _read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def _part_numbers(run_dir: Path, base: str) -> list[int]:
    numbers = []
    for path in datafile.run_parts(run_dir, base):
        match = re.search(r"\.part(\d+)\.", path.name)
        numbers.append(int(match.group(1)) if match else 0)
    return numbers


def _audit_run(run_dir: Path, record: dict[str, Any], cfg: dict[str, Any]) -> dict[str, Any]:
    errors: list[str] = []
    warnings: list[str] = []
    required = (
        "config.resolved.json",
        "run_plan.json",
        "geometry.json",
        "init.data",
        "setup_geometry.lam",
        "geometry_restraints.lam",
        "spec.json",
        "traj.lammpstrj",
        "topo_log.tsv",
        "passage_log.tsv",
        "checkpoint.json",
        "checkpoint_artifact.json",
        "provenance.json",
        "source_snapshot_manifest.json",
        "features_v1.tsv",
        "hazard_v1.tsv",
    )
    missing = [name for name in required if not (run_dir / name).is_file()]
    if not datafile.run_parts(run_dir, "passage_summary.json"):
        missing.append("passage_summary.json (any part)")
    if missing:
        errors.append(f"missing required artifacts: {missing}")
        return {"tag": record["tag"], "passed": False, "errors": errors, "warnings": warnings}
    try:
        plan = run_05a._verify_run(run_dir)
        run_05a._verify_checkpoint_record(run_dir)
        geometry = geomod.verify_geometry(run_dir, plan["config_hash"])
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
        errors.append(f"provenance/hash audit failed: {exc}")
        return {"tag": record["tag"], "passed": False, "errors": errors, "warnings": warnings}
    try:
        resolved = run_05a._verify_resolved(run_dir)
        if resolved.get("base_config") != cfg:
            errors.append("resolved base config differs from archived batch config")
        init_coords = datafile.read_data(run_dir / "init.data").unwrapped()
        if geomod._coords_hash(init_coords) != geometry["initial_geometry_hash"]:
            errors.append("init.data coordinates no longer match geometry hash")
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
        errors.append(f"resolved/init geometry audit failed: {exc}")
    for key in (
        "tag",
        "family",
        "block_id",
        "seed",
        "topo_enabled",
        "passage_every",
        "role",
    ):
        if record.get(key) != plan.get(key):
            errors.append(f"manifest/run-plan mismatch in {key}")
    try:
        provenance = json.loads(
            (run_dir / "provenance.json").read_text(encoding="utf-8")
        )
        if provenance.get("contract") != "topolock.05a.provenance/v1":
            errors.append("provenance contract mismatch")
        if provenance.get("config_hash") != plan["config_hash"]:
            errors.append("provenance config hash mismatch")
        if provenance.get("geometry_hash") != geometry["geometry_hash"]:
            errors.append("provenance geometry hash mismatch")
        artifacts = provenance.get("artifacts")
        if not isinstance(artifacts, dict) or not artifacts:
            errors.append("provenance artifact inventory is missing")
        else:
            for name, expected in artifacts.items():
                artifact = run_dir / name
                if not artifact.is_file():
                    errors.append(f"provenance artifact is missing: {name}")
                    continue
                if expected.get("size") != artifact.stat().st_size:
                    errors.append(f"provenance artifact size mismatch: {name}")
                if expected.get("sha256") != run_05a._sha256(artifact):
                    errors.append(f"provenance artifact SHA256 mismatch: {name}")
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
        errors.append(f"provenance inventory audit failed: {exc}")
    if record["status"] not in {"done", "skipped_complete"}:
        errors.append(f"manifest status is {record['status']!r}")

    for base in (
        datafile.TRAJ_FILE,
        datafile.TOPO_LOG_FILE,
        datafile.PASSAGE_LOG_FILE,
    ):
        numbers = _part_numbers(run_dir, base)
        if numbers and numbers != list(range(numbers[-1] + 1)):
            errors.append(f"{base} part numbers are not contiguous: {numbers}")
    try:
        trajectory = datafile.read_run_trajectory(run_dir)
        topo_log = datafile.read_run_topo_log(run_dir)
        events = datafile.read_run_passage_log(run_dir)
        summary = datafile.read_run_passage_summary(run_dir)
    except (OSError, ValueError, KeyError) as exc:
        errors.append(f"part-aware reader failed: {exc}")
        return {"tag": record["tag"], "passed": False, "errors": errors, "warnings": warnings}
    n_prod = int(plan["run_spec"]["n_prod"])
    seg_len = int(plan["run_spec"]["topo_seg_len"])
    if int(trajectory.steps[-1]) != n_prod:
        errors.append(f"last trajectory step {trajectory.steps[-1]} != n_prod {n_prod}")
    if np.any(np.diff(trajectory.steps) <= 0):
        errors.append("merged trajectory is not strictly increasing")
    expected_topo_rows = n_prod // int(plan["run_spec"]["chunk"]) + 1
    if len(topo_log) != expected_topo_rows:
        errors.append(f"topo log rows {len(topo_log)} != {expected_topo_rows}")
    summary_parts = datafile.run_parts(run_dir, "passage_summary.json")
    trajectory_parts = datafile.run_parts(run_dir, datafile.TRAJ_FILE)
    if len(summary_parts) == len(trajectory_parts):
        if int(summary.get("n_events", -1)) != len(events):
            errors.append("passage summary/event log count mismatch")
    else:
        # A SIGTERM can leave a flushed event log and checkpoint but no
        # end-of-part summary. The sparse event log is the authority; this is
        # precisely why it carries # start_step boundaries.
        warnings.append(
            f"only {len(summary_parts)}/{len(trajectory_parts)} part summaries; "
            "event count validated from merged passage logs"
        )
    type4 = np.count_nonzero(trajectory.types == 4, axis=1)
    if plan["topo_enabled"]:
        if not np.all(type4 == seg_len):
            errors.append(f"topo-on type-4 count is not always {seg_len}")
        expected_beads = np.sort(
            np.asarray(geometry["topo_beads_zero_based"], dtype=int)
        )
        for frame_types in trajectory.types:
            if not np.array_equal(np.nonzero(frame_types == 4)[0], expected_beads):
                errors.append("topo-on type-4 beads differ from preregistered static gate")
                break
        if not np.all(topo_log["loc"] == int(geometry["topo_loc_zero_based"])):
            errors.append("topo log loc differs from preregistered static gate")
        if np.any(topo_log["moved"][1:] != 0):
            errors.append("static topo placement moved after initialization")
    elif np.any(type4):
        errors.append("topo-off trajectory contains type-4 soft beads")
    if not plan["topo_enabled"] and len(events):
        errors.append(f"topo-off control detected {len(events)} passages")

    feature_header, features = _read_tsv(run_dir / "features_v1.tsv")
    hazard_header, hazards = _read_tsv(run_dir / "hazard_v1.tsv")
    if tuple(feature_header) != FEATURE_COLUMNS:
        errors.append("features_v1.tsv header differs from frozen contract")
    if tuple(hazard_header) != HAZARD_COLUMNS:
        errors.append("hazard_v1.tsv header differs from frozen contract")
    exposure = sum(float(row["exposure_time"]) for row in features)
    expected_exposure = n_prod - int(cfg["analysis"]["burn_in_steps"])
    if exposure != expected_exposure:
        errors.append(f"feature exposure {exposure} != expected {expected_exposure}")
    raw_rows = [row for row in hazards if int(row["debounce_steps"]) == 0]
    if len(raw_rows) != 1:
        errors.append("hazard table must have exactly one raw row")
    else:
        eligible = events[
            (events["step_curr"] > int(cfg["analysis"]["burn_in_steps"]))
            & (events["step_curr"] <= n_prod)
        ]
        if int(raw_rows[0]["n_pass"]) != len(eligible):
            errors.append("raw hazard count does not equal part-aware event count")
    for row in features:
        values = [
            float(row[name])
            for name in ("rho", "N_c", "theta_G", "R_g", "constraint_energy")
        ]
        if not all(math.isfinite(value) for value in values):
            errors.append("feature table contains non-finite geometry values")
            break
        if row["alpha_valid"] == "True":
            if row["alpha"] == "" or not 0 <= float(row["alpha"]) <= math.pi / 2 + 1e-12:
                errors.append("valid alpha falls outside [0,pi/2]")
                break
        elif row["alpha"] != "":
            errors.append("invalid alpha must be encoded as NA")
            break
        if not 0 <= float(row["theta_G"]) <= math.pi + 1e-12:
            errors.append("theta_G falls outside [0,pi]")
            break
    energies = [float(row["constraint_energy"]) for row in features]
    if geometry["restraints"] and max(energies, default=0.0) > 1e4:
        warnings.append("constraint energy exceeds 1e4 kBT in an exposure frame")

    fidelity: dict[str, Any] = {"gate_required": bool(geometry["restraints"])}
    if geometry["restraints"]:
        contact_cutoff_sigma = float(cfg["analysis"]["contact_cutoff_nm"]) / float(
            cfg["chain"]["sigma_nm"]
        )
        contact_target = float(cfg["geometry"]["contact_distance_sigma"])
        frame_valid = []
        restraint_valid: list[list[bool]] = [
            [] for _ in geometry["restraints"]
        ]
        contact_valid = []
        partner_distances = []
        for row in features:
            source_frame = int(row["source_frame"])
            coords = trajectory.coords[source_frame]
            satisfied = [
                _restraint_satisfied(
                    coords,
                    restraint,
                    contact_target=contact_target,
                    contact_cutoff_sigma=contact_cutoff_sigma,
                )
                for restraint in geometry["restraints"]
            ]
            for index, value in enumerate(satisfied):
                restraint_valid[index].append(value)
            frame_valid.append(all(satisfied))
            distance_text = row["alpha_partner_distance"]
            if distance_text:
                distance = float(distance_text)
                partner_distances.append(distance)
                contact_valid.append(distance < float(cfg["analysis"]["contact_cutoff_nm"]))
        occupancy = float(np.mean(frame_valid))
        restraint_occupancies = [
            float(np.mean(values)) for values in restraint_valid
        ]
        minimum_restraint_occupancy = min(restraint_occupancies)
        midpoint = max(1, len(frame_valid) // 2)
        first_restraint_occupancies = [
            float(np.mean(values[:midpoint])) for values in restraint_valid
        ]
        second_restraint_occupancies = [
            float(np.mean(values[midpoint:])) for values in restraint_valid
        ]
        first_occupancy = min(first_restraint_occupancies)
        second_occupancy = min(second_restraint_occupancies)
        contact_occupancy = float(np.mean(contact_valid)) if contact_valid else math.nan
        stationarity_relative = math.nan
        if len(partner_distances) >= 4:
            first_median = float(np.median(partner_distances[:midpoint]))
            second_median = float(np.median(partner_distances[midpoint:]))
            stationarity_relative = abs(first_median - second_median) / max(
                abs(first_median), 1e-12
            )
        fidelity.update(
            {
                "all_restraint_occupancy": occupancy,
                "restraint_occupancies": restraint_occupancies,
                "minimum_restraint_occupancy": minimum_restraint_occupancy,
                "first_half_occupancy": first_occupancy,
                "second_half_occupancy": second_occupancy,
                "first_half_restraint_occupancies": first_restraint_occupancies,
                "second_half_restraint_occupancies": second_restraint_occupancies,
                "central_contact_occupancy": contact_occupancy,
                "partner_distance_stationarity_relative": stationarity_relative,
            }
        )
        # Gate each preregistered restraint separately. Requiring every
        # restraint to be inside tolerance in the *same* frame compounds
        # otherwise independent endpoint fluctuations and makes the pass
        # probability shrink mechanically with the number of restraints.
        if minimum_restraint_occupancy < GEOMETRY_OCCUPANCY_MIN:
            errors.append(
                "minimum individual-restraint occupancy "
                f"{minimum_restraint_occupancy:.3f} < {GEOMETRY_OCCUPANCY_MIN:.2f}"
            )
        if min(first_occupancy, second_occupancy) < GEOMETRY_HALF_OCCUPANCY_MIN:
            errors.append("realized geometry is not stationary across exposure halves")
        if geometry["family"] in {"static_loop", "forced_crossing", "mirrored_crossing"}:
            if not math.isfinite(contact_occupancy) or contact_occupancy < GEOMETRY_OCCUPANCY_MIN:
                errors.append(
                    f"central contact occupancy {contact_occupancy:.3f} < {GEOMETRY_OCCUPANCY_MIN:.2f}"
                )
        if math.isfinite(stationarity_relative) and stationarity_relative > 0.25:
            errors.append(
                f"partner-distance drift {stationarity_relative:.3f} exceeds 0.25"
            )
    logs = sorted(run_dir.glob("worker.part*.log"))
    if not logs:
        errors.append("worker part log is missing")
    return {
        "tag": record["tag"],
        "passed": not errors,
        "errors": errors,
        "warnings": warnings,
        "n_parts": len(datafile.run_parts(run_dir, datafile.TRAJ_FILE)),
        "last_step": int(trajectory.steps[-1]),
        "n_passages": len(events),
        "feature_rows": len(features),
        "constraint_energy_median_kbt": float(np.median(energies)),
        "geometry_fidelity": fidelity,
        "geometry_hash": geometry["geometry_hash"],
        "base_geometry_hash": geometry["base_geometry_hash"],
        "gate": geometry["gate_bead_zero_based"],
        "partner": geometry["partner_bead_zero_based"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch")
    args = parser.parse_args()
    batch_dir = paths.batch_dir(cfgmod.STAGE, args.batch)
    cfg = cfgmod.load_config(batch_dir / "config.yaml")
    manifest = json.loads((batch_dir / "manifest.json").read_text(encoding="utf-8"))
    batch_errors: list[str] = []
    if manifest.get("contract") != run_05a.MANIFEST_CONTRACT:
        batch_errors.append("batch manifest contract mismatch")
    if manifest.get("stage") != cfgmod.STAGE or manifest.get("batch") != batch_dir.name:
        batch_errors.append("batch manifest stage/batch mismatch")
    archived = batch_dir / str(manifest.get("archived_config", ""))
    if not archived.is_file():
        batch_errors.append("batch archived config is missing")
    elif manifest.get("archived_config_sha256") != run_05a._sha256(archived):
        batch_errors.append("batch archived config SHA256 mismatch")
    runs = [_audit_run(batch_dir / record["tag"], record, cfg) for record in manifest["runs"]]
    errors = batch_errors + [
        f"{run['tag']}: {error}" for run in runs for error in run["errors"]
    ]

    # Initial forced/mirror pairs must be exact distance-preserving interventions.
    plans = {
        run["tag"]: json.loads((batch_dir / run["tag"] / "run_plan.json").read_text())
        for run in runs
    }
    mirror_checks = []
    for role in {plans[run["tag"]]["role"] for run in runs}:
        blocks = {
            plans[run["tag"]]["block_id"]
            for run in runs
            if plans[run["tag"]]["role"] == role
        }
        for block in blocks:
            forced = next(
                (
                    run
                    for run in runs
                    if plans[run["tag"]]["family"] == "forced_crossing"
                    and plans[run["tag"]]["role"] == role
                    and plans[run["tag"]]["block_id"] == block
                ),
                None,
            )
            mirrored = next(
                (
                    run
                    for run in runs
                    if plans[run["tag"]]["family"] == "mirrored_crossing"
                    and plans[run["tag"]]["role"] == role
                    and plans[run["tag"]]["block_id"] == block
                ),
                None,
            )
            if forced and mirrored:
                passed = (
                    forced.get("base_geometry_hash") == mirrored.get("base_geometry_hash")
                    and forced.get("gate") == mirrored.get("gate")
                    and forced.get("partner") == mirrored.get("partner")
                )
                mirror_checks.append({"role": role, "block_id": block, "passed": passed})
                if not passed:
                    errors.append(f"mirror invariant failed for role={role}, block={block}")
    topo_off = sum(
        run.get("n_passages", 0)
        for run in runs
        if plans[run["tag"]]["role"] == "topo_off_control"
    )
    report = {
        "contract": "topolock.05a.artifact_report/v1",
        "batch": args.batch,
        "passed": not errors,
        "runs_passed": sum(run["passed"] for run in runs),
        "runs_total": len(runs),
        "topo_off_passages": topo_off,
        "topo_off_gate_pass": topo_off == 0,
        "mirror_checks": mirror_checks,
        "errors": errors,
        "warnings": [f"{run['tag']}: {warning}" for run in runs for warning in run["warnings"]],
        "runs": runs,
    }
    (batch_dir / "artifact_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    lines = [
        f"# Artifact report: {args.batch}",
        "",
        f"Overall: **{'PASS' if report['passed'] else 'FAIL'}**; runs {report['runs_passed']}/{report['runs_total']}; topo-off passages {topo_off}.",
        "",
        "| run | pass | parts | passages | feature rows | median constraint energy (kBT) |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for run in runs:
        lines.append(
            f"| `{run['tag']}` | {run['passed']} | {run.get('n_parts', '')} | "
            f"{run.get('n_passages', '')} | {run.get('feature_rows', '')} | "
            f"{run.get('constraint_energy_median_kbt', float('nan')):.6g} |"
        )
    if errors:
        lines.extend(["", "## Errors", ""] + [f"- {error}" for error in errors])
    (batch_dir / "artifact_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    update_analysis_manifest(
        batch_dir,
        producer="check_artifacts/v1",
        sources={"analysis/check_artifacts.py": HERE},
        inputs={
            "config.yaml": batch_dir / "config.yaml",
            "manifest.json": batch_dir / "manifest.json",
            "features_v1.tsv": batch_dir / "features_v1.tsv",
            "hazard_v1.tsv": batch_dir / "hazard_v1.tsv",
        },
        outputs={
            "artifact_report.json": batch_dir / "artifact_report.json",
            "artifact_report.md": batch_dir / "artifact_report.md",
        },
    )
    print(json.dumps({key: report[key] for key in ("batch", "passed", "runs_passed", "runs_total", "topo_off_passages", "errors")}, indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
