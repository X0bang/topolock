#!/usr/bin/env python3
"""Compare same-seed passage cadence sensitivity runs against primary runs."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path


HERE = Path(__file__).resolve()
STAGE_DIR = HERE.parents[1]
PROJECT_ROOT = HERE.parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))
sys.path.insert(0, str(STAGE_DIR / "script"))

from topolock import datafile, paths  # noqa: E402

import config as cfgmod  # noqa: E402
from feature_contract import update_analysis_manifest  # noqa: E402


RATE_RELATIVE_TOLERANCE = 0.10
EVENT_IDENTITY_RECALL_MIN = 0.95


def _eligible_events(run_dir: Path, burn_in: int):
    events = datafile.read_run_passage_log(run_dir)
    return events[events["step_curr"] > burn_in]


def _event_identity_recall(primary, sensitivity, step_tolerance: int) -> float:
    if len(primary) == 0:
        return 1.0 if len(sensitivity) == 0 else 0.0
    used: set[int] = set()
    matched = 0
    for event in primary:
        pair = tuple(sorted((int(event["i"]), int(event["j"]))))
        step = int(event["step_curr"])
        candidates = [
            index
            for index, candidate in enumerate(sensitivity)
            if index not in used
            and tuple(sorted((int(candidate["i"]), int(candidate["j"])))) == pair
            and int(candidate["sign"]) == int(event["sign"])
            and abs(int(candidate["step_curr"]) - step) <= step_tolerance
        ]
        if candidates:
            chosen = min(
                candidates,
                key=lambda index: abs(int(sensitivity[index]["step_curr"]) - step),
            )
            used.add(chosen)
            matched += 1
    return matched / len(primary)


def _raw(batch: Path, role: str) -> dict[tuple[str, int], dict[str, str]]:
    with (batch / "hazard_v1.tsv").open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return {
            (row["geometry_id"], int(row["block_id"])): row
            for row in rows
            if row["role"] == role and int(row["debounce_steps"]) == 0
        }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary_batch")
    parser.add_argument("sensitivity_batch")
    args = parser.parse_args()
    primary_dir = paths.batch_dir(cfgmod.STAGE, args.primary_batch)
    sensitivity_dir = paths.batch_dir(cfgmod.STAGE, args.sensitivity_batch)
    primary = _raw(primary_dir, "primary")
    sensitivity = _raw(sensitivity_dir, "cadence_sensitivity")
    primary_cfg = cfgmod.load_config(primary_dir / "config.yaml")
    burn_in = int(primary_cfg["analysis"]["burn_in_steps"])
    primary_every = int(primary_cfg["passage"]["every"])
    comparisons = []
    errors = []
    for key, srow in sorted(sensitivity.items()):
        if key not in primary:
            errors.append(f"no primary row for {key}")
            continue
        prow = primary[key]
        family, block = key
        pgeom = json.loads(
            (primary_dir / prow["tag"] / "geometry.json").read_text(encoding="utf-8")
        )
        sgeom = json.loads(
            (sensitivity_dir / srow["tag"] / "geometry.json").read_text(encoding="utf-8")
        )
        invariants = {
            "same_seed": int(prow["seed"]) == int(srow["seed"]),
            "same_base_geometry": pgeom["base_geometry_hash"] == sgeom["base_geometry_hash"],
            "same_gate": pgeom["gate_bead_zero_based"] == sgeom["gate_bead_zero_based"],
            "same_partner": pgeom["partner_bead_zero_based"] == sgeom["partner_bead_zero_based"],
        }
        if not all(invariants.values()):
            errors.append(f"cadence pair invariant failed for {key}: {invariants}")
        prate = float(prow["nu_pass"])
        srate = float(srow["nu_pass"])
        rate_relative_difference = abs(srate - prate) / max(prate, 1e-300)
        identity_recall = _event_identity_recall(
            _eligible_events(primary_dir / prow["tag"], burn_in),
            _eligible_events(sensitivity_dir / srow["tag"], burn_in),
            primary_every,
        )
        cadence_gate_pass = (
            rate_relative_difference <= RATE_RELATIVE_TOLERANCE
            and identity_recall >= EVENT_IDENTITY_RECALL_MIN
        )
        if not cadence_gate_pass:
            errors.append(
                f"cadence scientific gate failed for {key}: "
                f"relative_rate_difference={rate_relative_difference:.3f}, "
                f"event_identity_recall={identity_recall:.3f}"
            )
        comparisons.append(
            {
                "geometry_id": family,
                "block_id": block,
                "primary_tag": prow["tag"],
                "sensitivity_tag": srow["tag"],
                "primary_seed": int(prow["seed"]),
                "sensitivity_seed": int(srow["seed"]),
                "primary_rate": prate,
                "sensitivity_rate": srate,
                "rate_ratio": srate / prate if prate else None,
                "relative_rate_difference": rate_relative_difference,
                "event_identity_recall": identity_recall,
                "rate_relative_tolerance": RATE_RELATIVE_TOLERANCE,
                "event_identity_recall_min": EVENT_IDENTITY_RECALL_MIN,
                "cadence_gate_pass": cadence_gate_pass,
                "invariants": invariants,
            }
        )
    report = {
        "contract": "topolock.05a.cadence_comparison/v1",
        "primary_batch": args.primary_batch,
        "sensitivity_batch": args.sensitivity_batch,
        "passed": not errors,
        "errors": errors,
        "comparisons": comparisons,
        "interpretation": "same-seed observational cadence sensitivity; ratios diagnose aliasing and are not geometry effects",
    }
    report_path = sensitivity_dir / "cadence_comparison.json"
    report_path.write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    update_analysis_manifest(
        sensitivity_dir,
        producer="cadence_compare/v1",
        sources={"analysis/cadence_compare.py": HERE},
        inputs={
            "primary/features_v1.tsv": primary_dir / "features_v1.tsv",
            "primary/hazard_v1.tsv": primary_dir / "hazard_v1.tsv",
            "sensitivity/features_v1.tsv": sensitivity_dir / "features_v1.tsv",
            "sensitivity/hazard_v1.tsv": sensitivity_dir / "hazard_v1.tsv",
        },
        outputs={"cadence_comparison.json": report_path},
    )
    print(json.dumps(report, indent=2))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
