#!/usr/bin/env python3
"""Outcome-blind matched-control and family hazard analysis for 05a."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import chi2


HERE = Path(__file__).resolve()
STAGE_DIR = HERE.parents[1]
PROJECT_ROOT = HERE.parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))
sys.path.insert(0, str(STAGE_DIR / "script"))

from topolock import paths  # noqa: E402

import config as cfgmod  # noqa: E402
from feature_contract import update_analysis_manifest  # noqa: E402


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(path: Path, rows: list[dict[str, Any]], columns: list[str]) -> None:
    from io import StringIO

    buffer = StringIO(newline="")
    writer = csv.DictWriter(buffer, columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(buffer.getvalue(), encoding="utf-8")
    os.replace(tmp, path)


def _exact(count: int, exposure: float) -> tuple[float, float]:
    if count == 0:
        return 0.0, float(0.5 * chi2.ppf(0.95, 2) / exposure)
    return (
        float(0.5 * chi2.ppf(0.025, 2 * count) / exposure),
        float(0.5 * chi2.ppf(0.975, 2 * (count + 1)) / exposure),
    )


def _relative(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-12)


def _optional_float(value: str) -> float | None:
    if value in {"", "None", "nan"}:
        return None
    parsed = float(value)
    return parsed if math.isfinite(parsed) else None


def _bootstrap(
    counts: np.ndarray,
    exposures: np.ndarray,
    *,
    samples: int,
    seed: int,
) -> tuple[float, float]:
    if len(counts) < 2:
        return math.nan, math.nan
    rng = np.random.default_rng(seed)
    draws = np.empty(samples, dtype=float)
    for index in range(samples):
        picked = rng.integers(0, len(counts), len(counts))
        draws[index] = counts[picked].sum() / exposures[picked].sum()
    return tuple(float(value) for value in np.quantile(draws, [0.025, 0.975]))


def _chirality_occupancy(rows: list[dict[str, str]]) -> dict[str, Any]:
    valid = [row for row in rows if row["alpha_valid"] == "True"]
    signs = [int(row["chirality_sign"]) for row in valid if row["chirality_sign"] != ""]
    fractions = {
        str(sign): (signs.count(sign) / len(signs) if signs else 0.0)
        for sign in (-1, 0, 1)
    }
    dominant = max((-1, 1), key=lambda sign: fractions[str(sign)]) if signs else 0
    return {
        "alpha_valid_fraction": len(valid) / len(rows) if rows else 0.0,
        "sign_fractions": fractions,
        "dominant_sign": dominant,
        "dominant_fraction": fractions.get(str(dominant), 0.0),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch")
    args = parser.parse_args()
    batch_dir = paths.batch_dir(cfgmod.STAGE, args.batch)
    cfg = cfgmod.load_config(batch_dir / "config.yaml")
    feature_rows = _read(batch_dir / "features_v1.tsv")
    hazard_rows = _read(batch_dir / "hazard_v1.tsv")

    # Matching is fixed before any counted event: use the first lagged at-risk
    # frame, never a production median that could be changed by earlier passages.
    first_rows: dict[str, dict[str, str]] = {}
    rows_by_tag: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in sorted(feature_rows, key=lambda item: (item["tag"], float(item["time"]))):
        first_rows.setdefault(row["tag"], row)
        rows_by_tag[row["tag"]].append(row)
    features_by_tag: dict[str, dict[str, float | None]] = {
        tag: {
            name: _optional_float(row[name])
            for name in (
                "rho",
                "N_c",
                "alpha",
                "theta_G",
                "contour_separation",
                "R_g",
                "constraint_energy",
            )
        }
        for tag, row in first_rows.items()
    }

    family_rows: list[dict[str, Any]] = []
    sparse_families: list[str] = []
    debounce_values = sorted({int(row["debounce_steps"]) for row in hazard_rows})
    for debounce in debounce_values:
        selected = [
            row
            for row in hazard_rows
            if int(row["debounce_steps"]) == debounce and row["role"] == "primary"
        ]
        by_family: dict[str, list[dict[str, str]]] = defaultdict(list)
        for row in selected:
            by_family[row["geometry_id"]].append(row)
        for family in cfg["families"]:
            rows = by_family.get(family, [])
            if not rows:
                continue
            counts = np.array([int(row["n_pass"]) for row in rows], dtype=int)
            exposures = np.array([float(row["exposure_time"]) for row in rows])
            count = int(counts.sum())
            exposure = float(exposures.sum())
            rate = count / exposure
            exact_low, exact_high = _exact(count, exposure)
            boot_low, boot_high = _bootstrap(
                counts,
                exposures,
                samples=int(cfg["analysis"]["bootstrap_samples"]),
                seed=(
                    int(cfg["seed_base"])
                    + 900_000
                    + list(cfg["families"]).index(family)
                    + debounce
                ),
            )
            if debounce == 0 and count < 20:
                sparse_families.append(family)
            family_rows.append(
                {
                    "schema_version": 1,
                    "debounce_steps": debounce,
                    "geometry_id": family,
                    "n_runs": len(rows),
                    "n_pass": count,
                    "exposure_time": exposure,
                    "nu_pass": rate,
                    "poisson_ci_lower": exact_low,
                    "poisson_ci_upper": exact_high,
                    "cluster_bootstrap_ci_lower": boot_low,
                    "cluster_bootstrap_ci_upper": boot_high,
                    "inference_gate": "sparse_only" if count < 20 else "pilot_rate_scale_only",
                }
            )
    family_columns = list(family_rows[0]) if family_rows else []
    _write(batch_dir / "family_hazard_v1.tsv", family_rows, family_columns)

    raw = [row for row in hazard_rows if int(row["debounce_steps"]) == 0]
    primary = [row for row in raw if row["role"] == "primary"]

    reference = {
        int(row["block_id"]): row
        for row in primary
        if row["geometry_id"] == "random_globule"
    }
    pair_rows: list[dict[str, Any]] = []
    tolerances = cfg["analysis"]
    contrast_nuisance_features = {
        "static_loop": ("rho", "N_c", "alpha", "theta_G", "contour_separation", "R_g"),
        "local_bend": ("rho", "N_c", "alpha", "contour_separation", "R_g"),
        "forced_crossing": ("rho", "N_c", "theta_G", "contour_separation", "R_g"),
        "mirrored_crossing": ("rho", "N_c", "theta_G", "contour_separation", "R_g"),
    }
    for row in primary:
        family = row["geometry_id"]
        if family == "random_globule":
            continue
        block = int(row["block_id"])
        if block not in reference:
            continue
        ref = reference[block]
        a = features_by_tag[row["tag"]]
        b = features_by_tag[ref["tag"]]
        raw_checks = {
            "rho": lambda: _relative(float(a["rho"]), float(b["rho"]))
            <= float(tolerances["match_rho_relative"]),
            "N_c": lambda: abs(float(a["N_c"]) - float(b["N_c"]))
            <= float(tolerances["match_N_c_absolute"]),
            "alpha": lambda: abs(float(a["alpha"]) - float(b["alpha"]))
            <= float(tolerances["match_alpha_rad"]),
            "theta_G": lambda: abs(float(a["theta_G"]) - float(b["theta_G"]))
            <= float(tolerances["match_theta_G_rad"]),
            "contour_separation": lambda: abs(
                float(a["contour_separation"]) - float(b["contour_separation"])
            )
            <= 2.0 * float(cfg["chain"]["bp_per_bead"]),
            "R_g": lambda: _relative(float(a["R_g"]), float(b["R_g"]))
            <= float(tolerances["match_R_g_relative"]),
        }
        checks = {}
        for name in contrast_nuisance_features[family]:
            checks[name] = (
                False
                if a[name] is None or b[name] is None
                else bool(raw_checks[name]())
            )
        rate = float(row["nu_pass"])
        ref_rate = float(ref["nu_pass"])
        pair_rows.append(
            {
                "schema_version": 1,
                "block_id": block,
                "geometry_id": family,
                "tag": row["tag"],
                "reference_tag": ref["tag"],
                "match_pass": all(checks.values()),
                "match_checks": json.dumps(checks, sort_keys=True, separators=(",", ":")),
                "rho_delta": float(a["rho"]) - float(b["rho"]),
                "N_c_delta": float(a["N_c"]) - float(b["N_c"]),
                "alpha_delta": (
                    float(a["alpha"]) - float(b["alpha"])
                    if a["alpha"] is not None and b["alpha"] is not None
                    else math.nan
                ),
                "theta_G_delta": float(a["theta_G"]) - float(b["theta_G"]),
                "contour_separation_delta": (
                    float(a["contour_separation"])
                    - float(b["contour_separation"])
                    if a["contour_separation"] is not None
                    and b["contour_separation"] is not None
                    else math.nan
                ),
                "R_g_delta": float(a["R_g"]) - float(b["R_g"]),
                "constraint_energy_delta": float(a["constraint_energy"])
                - float(b["constraint_energy"]),
                "nu_pass": rate,
                "reference_nu_pass": ref_rate,
                "paired_rate_difference": rate - ref_rate,
                "paired_rate_ratio": rate / ref_rate if ref_rate > 0 else "",
            }
        )
    pair_columns = list(pair_rows[0]) if pair_rows else []
    _write(batch_dir / "matched_pairs_v1.tsv", pair_rows, pair_columns)

    # Mirror comparison remains a parity QC. It is not evidence for a preferred rule.
    mirror_pairs = []
    forced = {
        int(row["block_id"]): row
        for row in primary
        if row["geometry_id"] == "forced_crossing"
    }
    mirrored = {
        int(row["block_id"]): row
        for row in primary
        if row["geometry_id"] == "mirrored_crossing"
    }
    for block in sorted(set(forced) & set(mirrored)):
        left, right = forced[block], mirrored[block]
        fa = features_by_tag[left["tag"]]
        ma = features_by_tag[right["tag"]]
        mirror_checks = {
            "rho": _relative(float(fa["rho"]), float(ma["rho"]))
            <= float(tolerances["match_rho_relative"]),
            "N_c": abs(float(fa["N_c"]) - float(ma["N_c"]))
            <= float(tolerances["match_N_c_absolute"]),
            "theta_G": abs(float(fa["theta_G"]) - float(ma["theta_G"]))
            <= float(tolerances["match_theta_G_rad"]),
            "R_g": _relative(float(fa["R_g"]), float(ma["R_g"]))
            <= float(tolerances["match_R_g_relative"]),
            "alpha": (
                fa["alpha"] is not None
                and ma["alpha"] is not None
                and abs(float(fa["alpha"]) - float(ma["alpha"]))
                <= float(tolerances["match_alpha_rad"])
            ),
            "contour_separation": (
                fa["contour_separation"] is not None
                and ma["contour_separation"] is not None
                and abs(
                    float(fa["contour_separation"])
                    - float(ma["contour_separation"])
                )
                <= 2.0 * float(cfg["chain"]["bp_per_bead"])
            ),
        }
        forced_chirality = _chirality_occupancy(rows_by_tag[left["tag"]])
        mirrored_chirality = _chirality_occupancy(rows_by_tag[right["tag"]])
        parity_gate_pass = (
            all(mirror_checks.values())
            and
            forced_chirality["alpha_valid_fraction"] >= 0.80
            and mirrored_chirality["alpha_valid_fraction"] >= 0.80
            and forced_chirality["dominant_fraction"] >= 0.70
            and mirrored_chirality["dominant_fraction"] >= 0.70
            and forced_chirality["dominant_sign"]
            == -mirrored_chirality["dominant_sign"]
        )
        mirror_pairs.append(
            {
                "block_id": block,
                "forced_rate": float(left["nu_pass"]),
                "mirrored_rate": float(right["nu_pass"]),
                "difference": float(left["nu_pass"]) - float(right["nu_pass"]),
                "ratio": (
                    float(left["nu_pass"]) / float(right["nu_pass"])
                    if float(right["nu_pass"]) > 0
                    else None
                ),
                "unsigned_feature_match": all(mirror_checks.values()),
                "match_checks": mirror_checks,
                "forced_chirality": forced_chirality,
                "mirrored_chirality": mirrored_chirality,
                "parity_gate_pass": parity_gate_pass,
            }
        )

    control_events = sum(
        int(row["n_pass"]) for row in raw if row["role"] == "topo_off_control"
    )
    cadence_summary = []
    for family in cfg["cadence_sensitivity"]["families"]:
        sensitivity = [
            row
            for row in raw
            if row["role"] == "cadence_sensitivity" and row["geometry_id"] == family
        ]
        baseline = [
            row
            for row in primary
            if row["geometry_id"] == family and int(row["block_id"]) == 0
        ]
        if sensitivity and baseline:
            s_count = sum(int(row["n_pass"]) for row in sensitivity)
            s_exp = sum(float(row["exposure_time"]) for row in sensitivity)
            b_count = sum(int(row["n_pass"]) for row in baseline)
            b_exp = sum(float(row["exposure_time"]) for row in baseline)
            cadence_summary.append(
                {
                    "geometry_id": family,
                    "primary_every": int(cfg["passage"]["every"]),
                    "sensitivity_every": int(cfg["cadence_sensitivity"]["every"]),
                    "primary_rate": b_count / b_exp,
                    "sensitivity_rate": s_count / s_exp,
                    "rate_ratio": (s_count / s_exp) / (b_count / b_exp) if b_count else None,
                    "primary_zero": b_count == 0,
                    "paired_seed": int(sensitivity[0]["seed"]) == int(baseline[0]["seed"]),
                    "interpretation": (
                        "same-seed paired dynamics; detector cadence is the only "
                        "planned difference, with event identity audited separately"
                    ),
                }
            )
    report = {
        "contract": "topolock.05a.matched_control_report/v1",
        "batch": args.batch,
        "matching_is_outcome_blind": True,
        "matching_covariate_time": "first lagged at-risk frame before counted exposure",
        "contrast_nuisance_features": contrast_nuisance_features,
        "matched_pairs": len(pair_rows),
        "matched_pairs_passing": sum(row["match_pass"] for row in pair_rows),
        "match_coverage": (
            sum(row["match_pass"] for row in pair_rows) / len(pair_rows) if pair_rows else 0.0
        ),
        "topo_off_passages": control_events,
        "topo_off_gate_pass": control_events == 0,
        "sparse_families": sparse_families,
        "inference_boundary": (
            "bounded pilot only; sparse families retain exact intervals and are not mechanism claims"
        ),
        "mirror_pairs": mirror_pairs,
        "mirror_parity_gate_pass": (
            all(pair["parity_gate_pass"] for pair in mirror_pairs)
            if mirror_pairs
            else None
        ),
        "cadence_sensitivity": cadence_summary,
    }
    report_path = batch_dir / "matched_control_report.json"
    tmp = report_path.with_name(report_path.name + ".tmp")
    tmp.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(tmp, report_path)
    update_analysis_manifest(
        batch_dir,
        producer="matched_controls/v1",
        sources={"analysis/matched_controls.py": HERE},
        inputs={
            "config.yaml": batch_dir / "config.yaml",
            "features_v1.tsv": batch_dir / "features_v1.tsv",
            "hazard_v1.tsv": batch_dir / "hazard_v1.tsv",
        },
        outputs={
            "family_hazard_v1.tsv": batch_dir / "family_hazard_v1.tsv",
            "matched_pairs_v1.tsv": batch_dir / "matched_pairs_v1.tsv",
            "matched_control_report.json": report_path,
        },
    )
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if control_events == 0 and report["mirror_parity_gate_pass"] is not False else 1


if __name__ == "__main__":
    raise SystemExit(main())
