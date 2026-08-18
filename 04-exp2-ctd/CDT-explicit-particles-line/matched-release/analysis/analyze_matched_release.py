#!/usr/bin/env python3
"""Analyze paired compaction and release kinetics for the matched-release branches."""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path

import numpy as np
import yaml


SCRIPT = Path(__file__).resolve()
MATCH_DIR = SCRIPT.parents[1]
LINE_DIR = SCRIPT.parents[2]
STAGE_DIR = SCRIPT.parents[3]
PROJECT_ROOT = SCRIPT.parents[4]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

from topolock import datafile as df  # noqa: E402


BRANCHES = ("retain", "binding_off", "remove")
SQRT_5_OVER_3 = np.sqrt(5.0 / 3.0)


def _match_out() -> Path:
    override = os.environ.get("TOPOLOCK_OUT") or os.environ.get("TOPOLOCK_RUNS")
    if not override:
        return MATCH_DIR / "outfile"
    return (Path(override).expanduser().resolve() / STAGE_DIR.name / LINE_DIR.name /
            MATCH_DIR.name)


def _read_named_trajectory(run_dir: Path, base: str) -> df.Trajectory:
    parts = df.run_parts(run_dir, base)
    if not parts:
        raise FileNotFoundError(f"{run_dir}: no {base}")
    blocks: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    for path in parts:
        trajectory = df.read_dump(path)
        start = int(trajectory.steps[0])
        blocks = [
            (steps[steps < start], types[steps < start], coords[steps < start])
            for steps, types, coords in blocks
        ]
        blocks.append((trajectory.steps, trajectory.types, trajectory.coords))
    return df.Trajectory(*(np.concatenate(items) for items in zip(*blocks)))


def _radius_of_gyration(coords: np.ndarray) -> np.ndarray:
    centred = coords - coords.mean(axis=1, keepdims=True)
    return np.sqrt(np.mean(np.sum(centred * centred, axis=2), axis=1))


def _phi_eff(rg: np.ndarray, n_beads: int) -> np.ndarray:
    return n_beads / (8.0 * (SQRT_5_OVER_3 * rg) ** 3)


def _contact_counts(dna: np.ndarray, protein: np.ndarray, box_lengths: np.ndarray,
                    cutoff: float) -> tuple[np.ndarray, np.ndarray]:
    contacts = np.zeros(len(dna), dtype=np.int64)
    bound = np.zeros(len(dna), dtype=np.int64)
    cutoff2 = cutoff * cutoff
    for frame, (dcoords, pcoords) in enumerate(zip(dna, protein)):
        delta = dcoords[:, None, :] - pcoords[None, :, :]
        delta -= box_lengths * np.rint(delta / box_lengths)
        hit = np.sum(delta * delta, axis=2) < cutoff2
        contacts[frame] = int(np.count_nonzero(hit))
        bound[frame] = int(np.count_nonzero(np.any(hit, axis=0)))
    return contacts, bound


def _release_time(steps: np.ndarray, rg: np.ndarray, *, threshold: float,
                  persistence_steps: int) -> int | None:
    for index, step in enumerate(steps):
        stop = int(np.searchsorted(steps, step + persistence_steps, side="left"))
        if stop < len(steps) and np.all(rg[index:stop + 1] >= threshold):
            return int(step)
    return None


def _relative_drift(values: np.ndarray) -> float:
    if len(values) < 2:
        return 0.0
    x = np.arange(len(values), dtype=float)
    fit = np.polyfit(x, values, 1)
    start, stop = np.polyval(fit, [0, len(values) - 1])
    return float((stop - start) / np.mean(values))


def analyze(batch: str, config_path: Path) -> dict:
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    analysis_cfg = cfg["analysis"]
    threshold = float(analysis_cfg["control_rg_q1"])
    persistence = int(analysis_cfg["persistence_steps"])
    late_fraction = float(analysis_cfg["late_fraction"])
    batch_dir = _match_out() / batch

    trajectories = {
        branch: df.read_run_trajectory(batch_dir / branch) for branch in BRANCHES
    }
    reference_steps = trajectories["retain"].steps
    for branch, trajectory in trajectories.items():
        if not np.array_equal(trajectory.steps, reference_steps):
            raise ValueError(f"{branch}: DNA time grid differs from retain")
        if trajectory.n_atoms != 1000:
            raise ValueError(f"{branch}: expected 1000 DNA beads, got {trajectory.n_atoms}")
        if np.any((trajectory.types == 4) | (trajectory.types == 5)):
            raise ValueError(f"{branch}: soft topo bead survived into release trajectory")

    initial = trajectories["retain"].coords[0]
    initial_dna_maxdiff = {
        branch: float(np.max(np.abs(trajectory.coords[0] - initial)))
        for branch, trajectory in trajectories.items()
    }
    if any(value != 0.0 for value in initial_dna_maxdiff.values()):
        raise ValueError(f"initial DNA coordinates are not identical: {initial_dna_maxdiff}")

    source_spec = json.loads((batch_dir / "retain" / "spec.json").read_text(encoding="utf-8"))
    source_data = Path(source_spec["data_file"])
    if not source_data.is_absolute():
        source_data = PROJECT_ROOT / source_data
    box_lengths = np.diff(df.read_data(source_data).box, axis=1).reshape(3)
    cutoff = float(source_spec["prot_cut"])

    protein_trajectories = {}
    for branch in ("retain", "binding_off"):
        trajectory = _read_named_trajectory(batch_dir / branch, "traj_prot.lammpstrj")
        if not np.array_equal(trajectory.steps, reference_steps):
            raise ValueError(f"{branch}: protein time grid differs from DNA")
        if trajectory.n_atoms != 30:
            raise ValueError(f"{branch}: expected 30 proteins, got {trajectory.n_atoms}")
        protein_trajectories[branch] = trajectory
    protein_initial_maxdiff = float(np.max(np.abs(
        protein_trajectories["retain"].coords[0] -
        protein_trajectories["binding_off"].coords[0]
    )))
    if protein_initial_maxdiff != 0.0:
        raise ValueError(f"initial protein coordinates differ by {protein_initial_maxdiff}")

    start_step = int(reference_steps[0])
    rows = []
    summaries = {}
    for branch, trajectory in trajectories.items():
        rg = _radius_of_gyration(trajectory.coords)
        phi = _phi_eff(rg, trajectory.n_atoms)
        if branch == "remove":
            contacts = np.zeros(len(trajectory), dtype=np.int64)
            bound = np.zeros(len(trajectory), dtype=np.int64)
        else:
            contacts, bound = _contact_counts(
                trajectory.coords, protein_trajectories[branch].coords,
                box_lengths, cutoff,
            )
        release_abs = _release_time(
            trajectory.steps, rg, threshold=threshold, persistence_steps=persistence
        )
        late_n = max(2, int(np.ceil(len(rg) * late_fraction)))
        summaries[branch] = {
            "n_frames": len(trajectory),
            "step_start": int(trajectory.steps[0]),
            "step_end": int(trajectory.steps[-1]),
            "rg_initial_sigma": float(rg[0]),
            "rg_final_sigma": float(rg[-1]),
            "rg_late_mean_sigma": float(np.mean(rg[-late_n:])),
            "rg_late_sd_sigma": float(np.std(rg[-late_n:], ddof=1)),
            "rg_late_relative_drift": _relative_drift(rg[-late_n:]),
            "phi_initial": float(phi[0]),
            "phi_final": float(phi[-1]),
            "contacts_initial": int(contacts[0]),
            "contacts_final": int(contacts[-1]),
            "bound_proteins_initial": int(bound[0]),
            "bound_proteins_final": int(bound[-1]),
            "rg_auc_sigma_steps": float(np.trapezoid(rg, trajectory.steps)),
            "release_step_absolute": release_abs,
            "release_elapsed_steps": None if release_abs is None else release_abs - start_step,
            "right_censored": release_abs is None,
        }
        for index, step in enumerate(trajectory.steps):
            rows.append({
                "branch": branch,
                "step": int(step),
                "elapsed_step": int(step - start_step),
                "rg_sigma": float(rg[index]),
                "phi_eff": float(phi[index]),
                "contacts": int(contacts[index]),
                "bound_proteins": int(bound[index]),
            })

    table_path = batch_dir / "matched_release.tsv"
    with table_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    result = {
        "batch": batch,
        "source_step": start_step,
        "release_definition": {
            "rg_threshold_sigma": threshold,
            "persistence_steps": persistence,
            "reference": "B-transition N_prot=0 ensemble Q1",
        },
        "paired_initial_state": {
            "dna_max_abs_difference": initial_dna_maxdiff,
            "retain_vs_binding_off_protein_max_abs_difference": protein_initial_maxdiff,
        },
        "branches": summaries,
        "outputs": {"timeseries": table_path.name},
    }
    summary_path = batch_dir / "matched_release_summary.json"
    summary_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", default="MR30-rep04")
    parser.add_argument(
        "--config", type=Path,
        default=MATCH_DIR / "infile" / "matched_release.yaml",
    )
    args = parser.parse_args()
    result = analyze(args.batch, args.config.resolve())
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
