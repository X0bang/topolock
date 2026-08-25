#!/usr/bin/env python3
"""Extract frozen v1 features and local passage hazards from a 05a batch."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import chi2


HERE = Path(__file__).resolve()
STAGE_DIR = HERE.parents[1]
PROJECT_ROOT = HERE.parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(STAGE_DIR / "script"))

from topolock import datafile, paths  # noqa: E402

import config as cfgmod  # noqa: E402
from feature_contract import (  # noqa: E402
    FEATURE_COLUMNS,
    FORMAT,
    HAZARD_COLUMNS,
    NC_DEFINITION,
    RHO_DEFINITION,
    SCHEMA_VERSION,
    compute_features,
    constraint_energy,
    update_analysis_manifest,
    write_tsv,
)


def _poisson_interval(count: int, exposure: float) -> tuple[float, float, str]:
    if exposure <= 0:
        raise ValueError("exposure must be positive")
    if count == 0:
        return 0.0, float(0.5 * chi2.ppf(0.95, 2) / exposure), "poisson_one_sided_95"
    lower = float(0.5 * chi2.ppf(0.025, 2 * count) / exposure)
    upper = float(0.5 * chi2.ppf(0.975, 2 * (count + 1)) / exposure)
    return lower, upper, "poisson_exact_two_sided_95"


def _debounce(events: np.ndarray, delta: int) -> np.ndarray:
    if delta <= 0 or len(events) < 2:
        return events
    keep = np.ones(len(events), dtype=bool)
    last: dict[tuple[int, int], int] = {}
    order = np.argsort(events["step_curr"], kind="stable")
    keep[:] = False
    for index in order:
        key = tuple(sorted((int(events["i"][index]), int(events["j"][index]))))
        step = int(events["step_curr"][index])
        if key not in last or step - last[key] >= delta:
            keep[index] = True
            last[key] = step
    return events[keep]


def _part_boundaries(run_dir: Path) -> list[tuple[int, int]]:
    boundaries: list[tuple[int, int]] = []
    for segment, path in enumerate(datafile.run_parts(run_dir, datafile.TRAJ_FILE)):
        try:
            first = int(datafile.read_dump(path, max_frames=1).steps[0])
        except ValueError:
            continue
        boundaries.append((first, segment))
    return sorted(boundaries)


def _segment_for_step(boundaries: list[tuple[int, int]], step: int) -> int:
    eligible = [segment for start, segment in boundaries if start <= step]
    return eligible[-1] if eligible else 0


def _extract_run(run_dir: Path, cfg: dict[str, Any]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    plan = json.loads((run_dir / "run_plan.json").read_text(encoding="utf-8"))
    geometry = json.loads((run_dir / "geometry.json").read_text(encoding="utf-8"))
    trajectory = datafile.read_run_trajectory(run_dir)
    if len(trajectory) < 1 or np.any(np.diff(trajectory.steps) <= 0):
        raise ValueError(f"{run_dir}: trajectory steps are not strictly increasing")
    if trajectory.n_atoms != int(cfg["chain"]["n_beads"]):
        raise ValueError(f"{run_dir}: trajectory bead count disagrees with config")
    events = datafile.read_run_passage_log(run_dir)
    burn_in = int(cfg["analysis"]["burn_in_steps"])
    n_prod = int(plan["run_spec"]["n_prod"])
    if int(trajectory.steps[-1]) < n_prod:
        raise ValueError(f"{run_dir}: incomplete trajectory {trajectory.steps[-1]} < {n_prod}")
    boundaries = _part_boundaries(run_dir)
    sigma_nm = float(cfg["chain"]["sigma_nm"])
    bp_per_bead = float(cfg["chain"]["bp_per_bead"])
    contour_step_nm = float(cfg["chain"]["bond_length_sigma"]) * sigma_nm
    gate = int(geometry["gate_bead_zero_based"])
    partner = int(geometry["partner_bead_zero_based"])

    feature_rows: list[dict[str, Any]] = []
    burn_matches = np.nonzero(trajectory.steps == burn_in)[0]
    if len(burn_matches) != 1:
        raise ValueError(
            f"{run_dir}: feature extraction requires exactly one frame at burn-in {burn_in}"
        )
    burn_index = int(burn_matches[0])
    partner_policy = (
        "nearest_eligible"
        if plan["family"] in {"random_globule", "local_bend"}
        else "fixed"
    )
    for current_index in range(burn_index + 1, len(trajectory.steps)):
        source_frame = current_index - 1
        start = int(trajectory.steps[source_frame])
        step = int(trajectory.steps[current_index])
        coords_sigma = trajectory.coords[source_frame]
        exposure = step - start
        in_window = events[
            (events["step_curr"] > start) & (events["step_curr"] <= step)
        ]
        metrics = compute_features(
            coords_sigma * sigma_nm,
            gate=gate,
            partner=partner,
            partner_policy=partner_policy,
            ring=True,
            bp_per_bead=bp_per_bead,
            contour_step_nm=contour_step_nm,
            rho_radius_nm=float(cfg["analysis"]["rho_radius_nm"]),
            contact_cutoff_nm=float(cfg["analysis"]["contact_cutoff_nm"]),
            min_contour_separation_bp=float(
                cfg["analysis"]["min_contour_separation_bp"]
            ),
            tangent_half_window_bp=float(cfg["analysis"]["tangent_half_window_bp"]),
        )
        restraint_energy = constraint_energy(coords_sigma, geometry["restraints"])
        provenance = {
            "run": run_dir.name,
            "run_plan_hash": plan["run_plan_hash"],
            "geometry_hash": geometry["geometry_hash"],
            "source": "part-aware topolock.datafile readers",
            "feature_time": "interval_start",
            "exposure_interval": [start, step],
        }
        selected_partner = metrics["alpha_partner"]
        design_partner = metrics["design_partner"]
        feature_rows.append(
            {
                "schema_version": SCHEMA_VERSION,
                "source_kind": "05a_static",
                "tag": plan["tag"],
                "geometry_id": plan["family"],
                "condition_id": f"05a-{plan['family']}",
                "motor_activity": "static_control",
                "bridge_present": False,
                "topo_enabled": bool(plan["topo_enabled"]),
                "block_id": int(plan["block_id"]),
                "replica_id": int(plan["block_id"]),
                "time": start,
                "time_unit": "MD_step",
                "motor_mode": "static_control",
                "configured_motor_mode": "off",
                "motor_mode_realized": "off",
                "motor_speed": 0.0,
                "motor_speed_unit": "bead/MD_step",
                "left": gate,
                "right": design_partner if design_partner is not None else "",
                "left_role": "gate_anchor",
                "right_role": "partner_anchor",
                "left_intake": 0,
                "right_intake": 0,
                "total_intake": 0,
                "update_id": 0,
                "event_id": "",
                "event_type": "",
                "bound": True,
                "motor_status": "static",
                "loop_length": (
                    metrics["contour_separation"]
                    if metrics["contour_separation"] is not None
                    else ""
                ),
                "loop_length_unit": "bp",
                "force_condition": "none",
                "force_value": "",
                "force_unit": "",
                "endpoint_condition": "none",
                "endpoint_detail": {},
                "surface_condition": "none",
                "surface_detail": {},
                "field_condition": "none",
                "field_detail": {},
                "rho": metrics["rho"],
                "rho_unit": "nm^-2",
                "rho_definition_id": RHO_DEFINITION,
                "N_c": metrics["N_c"],
                "N_c_definition_id": NC_DEFINITION,
                "alpha": metrics["alpha"],
                "alpha_unit": "radian",
                "alpha_valid": metrics["alpha_valid"],
                "alpha_partner": selected_partner if selected_partner is not None else "",
                "alpha_partner_distance": (
                    metrics["alpha_partner_distance"]
                    if metrics["alpha_partner_distance"] is not None
                    else ""
                ),
                "alpha_partner_distance_unit": "nm",
                "alpha_partner_source": partner_policy,
                "chirality_sign": metrics["chirality_sign"],
                "theta_G": metrics["theta_G"],
                "theta_G_unit": "radian",
                "contour_separation": metrics["contour_separation"],
                "contour_separation_unit": "bp",
                "loop_geometry": geometry["loop_geometry"],
                "R_g": metrics["R_g"],
                "R_g_unit": "nm",
                "constraint_energy": restraint_energy,
                "constraint_energy_unit": "kBT",
                "ctd_state": "none",
                "exposure_time": exposure,
                "exposure_unit": "MD_step",
                "n_pass": len(in_window),
                "nu_pass": len(in_window) / exposure,
                "nu_pass_unit": "event/MD_step",
                "source_frame": source_frame,
                "source_md_block": "",
                "resume_segment": _segment_for_step(boundaries, start),
                "seed": int(plan["seed"]),
                "seed_detail": {
                    "geometry": int(plan["seed"]),
                    "topo_python": int(plan["seed"]),
                    "langevin_base": int(plan["seed"]),
                },
                "config_hash": plan["config_hash"],
                "provenance": provenance,
                "out_of_domain": "not_evaluated",
            }
        )

    if not feature_rows:
        raise ValueError(f"{run_dir}: no feature exposure remains after burn-in")
    total_exposure = n_prod - burn_in
    eligible = events[
        (events["step_curr"] > burn_in) & (events["step_curr"] <= n_prod)
    ]
    hazard_rows: list[dict[str, Any]] = []
    for debounce in (0, int(cfg["analysis"]["debounce_steps"])):
        counted = _debounce(eligible, debounce)
        count = len(counted)
        lower, upper, method = _poisson_interval(count, total_exposure)
        hazard_rows.append(
            {
                "schema_version": SCHEMA_VERSION,
                "source_kind": "05a_static",
                "tag": plan["tag"],
                "geometry_id": plan["family"],
                "role": plan["role"],
                "block_id": int(plan["block_id"]),
                "seed": int(plan["seed"]),
                "config_hash": plan["config_hash"],
                "debounce_steps": debounce,
                "n_pass": count,
                "exposure_time": total_exposure,
                "exposure_unit": "MD_step",
                "nu_pass": count / total_exposure,
                "nu_pass_unit": "event/MD_step",
                "ci_lower": lower,
                "ci_upper": upper,
                "ci_method": method,
                "zero_event": count == 0,
                "provenance": {
                    "run": run_dir.name,
                    "passage_reader": "read_run_passage_log",
                    "debounce": "same unordered bond pair, greedy minimum spacing",
                },
            }
        )
    return feature_rows, hazard_rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch")
    args = parser.parse_args()
    batch_dir = paths.batch_dir(cfgmod.STAGE, args.batch)
    cfg = cfgmod.load_config(batch_dir / "config.yaml")
    manifest = json.loads((batch_dir / "manifest.json").read_text(encoding="utf-8"))
    feature_rows: list[dict[str, Any]] = []
    hazard_rows: list[dict[str, Any]] = []
    for record in manifest["runs"]:
        if record["status"] not in {"done", "skipped_complete"}:
            raise ValueError(f"batch has non-complete run {record['tag']}: {record['status']}")
        run_features, run_hazards = _extract_run(batch_dir / record["tag"], cfg)
        write_tsv(batch_dir / record["tag"] / "features_v1.tsv", run_features, FEATURE_COLUMNS)
        write_tsv(batch_dir / record["tag"] / "hazard_v1.tsv", run_hazards, HAZARD_COLUMNS)
        feature_rows.extend(run_features)
        hazard_rows.extend(run_hazards)
    write_tsv(batch_dir / "features_v1.tsv", feature_rows, FEATURE_COLUMNS)
    write_tsv(batch_dir / "hazard_v1.tsv", hazard_rows, HAZARD_COLUMNS)
    summary = {
        "format": FORMAT,
        "schema_version": SCHEMA_VERSION,
        "batch": args.batch,
        "runs": len(manifest["runs"]),
        "feature_rows": len(feature_rows),
        "hazard_rows": len(hazard_rows),
        "total_raw_passages": sum(
            int(row["n_pass"]) for row in hazard_rows if row["debounce_steps"] == 0
        ),
        "topo_off_raw_passages": sum(
            int(row["n_pass"])
            for row in hazard_rows
            if row["debounce_steps"] == 0 and row["role"] == "topo_off_control"
        ),
    }
    (batch_dir / "feature_extraction_report.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    outputs = {
        "features_v1.tsv": batch_dir / "features_v1.tsv",
        "hazard_v1.tsv": batch_dir / "hazard_v1.tsv",
        "feature_extraction_report.json": batch_dir / "feature_extraction_report.json",
    }
    for record in manifest["runs"]:
        for name in ("features_v1.tsv", "hazard_v1.tsv"):
            outputs[f"{record['tag']}/{name}"] = batch_dir / record["tag"] / name
    update_analysis_manifest(
        batch_dir,
        producer="extract_05a/v1",
        sources={
            "analysis/extract_05a.py": HERE,
            "analysis/feature_contract.py": HERE.parent / "feature_contract.py",
        },
        inputs={
            "config.yaml": batch_dir / "config.yaml",
            "manifest.json": batch_dir / "manifest.json",
        },
        outputs=outputs,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
