#!/usr/bin/env python
"""Topology observables on a bounded periodic-snapshot grid.

This is the Brackley-line alternative to event-adjacent typing.  Explicit
binders generated 10^5--10^6 detected recrossings per run, making storage and
typing of every event both impractical and scientifically unhelpful.  The MD
and soft-topo dynamics are unchanged; only the observer is periodic.

Definitions (all operational, because states between snapshots are unknown):

* ``ever_durable``: first sampled knotted state followed by ``persist`` steps
  with no sampled unknot.  It is a first-passage statistic and may later untie.
* ``endpoint_resistant``: every sampled state in ``[T-persist, T]`` is knotted.
  This is the closest model-side analogue of the experiment's fixed-time
  protease-resistant fraction.  It is the primary endpoint.
* ``late_occupancy``: knotted fraction of snapshots after ``burn_in``.

Do not call these event-level rates: transitions shorter than ``dump_every``
are intentionally unresolved.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from topolock import driver, observables as ob, paths  # noqa: E402

STAGE = "exp2_ctd"


def read_labels(path: Path) -> dict[int, str]:
    out: dict[int, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        step, label = line.split("\t", 1)
        out[int(step)] = label.strip()
    return out


def first_durable(labels: dict[int, str], persist: int) -> float:
    steps = np.array(sorted(labels), dtype=int)
    unknot = np.array([ob.is_unknotted(labels[int(s)]) for s in steps], dtype=bool)
    if steps.size == 0 or not unknot[0]:
        return math.nan
    for i, step in enumerate(steps):
        if unknot[i]:
            continue
        end = int(step + persist)
        window = (steps >= step) & (steps <= end)
        if steps[window][-1] >= end and np.all(~unknot[window]):
            return float(step)
    return math.nan


def endpoint_resistant(labels: dict[int, str], persist: int, horizon: int) -> bool:
    steps = np.array(sorted(labels), dtype=int)
    if steps.size == 0 or horizon < persist or steps[-1] < horizon:
        return False
    window = (steps >= horizon - persist) & (steps <= horizon)
    sampled = steps[window]
    if sampled.size == 0 or sampled[0] > horizon - persist:
        return False
    return bool(np.all([
        not ob.is_unknotted(labels[int(s)]) for s in steps[window]
    ]))


def wilson(k: int, n: int, z: float = 1.95996398454) -> tuple[float, float]:
    if n == 0:
        return math.nan, math.nan
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return mid - half, mid + half


def read_phi(batch_dir: Path) -> dict[str, float]:
    path = batch_dir / "compaction.tsv"
    if not path.exists():
        return {}
    with path.open(encoding="utf-8") as fh:
        rows = csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t")
        return {r["tag"]: float(r["phi_eff"]) for r in rows}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch", required=True)
    ap.add_argument("--persist", type=int, default=100_000)
    ap.add_argument("--burn-in", type=int, default=2_000_000)
    ap.add_argument("--dense-threshold", type=float, default=0.005)
    args = ap.parse_args()

    bdir = paths.batch_dir(STAGE, args.batch)
    manifest = json.loads((bdir / "manifest.json").read_text(encoding="utf-8"))
    line = manifest.get("line")
    phi = read_phi(bdir)
    by_cell: dict[tuple[int, float], list[dict]] = defaultdict(list)
    refused = []

    for run in sorted(p for p in bdir.iterdir() if (p / "spec.json").exists()):
        cache = run / "traj_labels.tsv"
        if not cache.exists():
            refused.append(f"{run.name}: missing traj_labels.tsv")
            continue
        spec = json.loads((run / "spec.json").read_text(encoding="utf-8"))
        labels = read_labels(cache)
        horizon = int(spec["n_prod"])
        expected = horizon // int(spec["dump_every"]) + 1
        if len(labels) < 0.95 * expected or 0 not in labels or horizon not in labels:
            refused.append(f"{run.name}: incomplete periodic labels ({len(labels)}/{expected})")
            continue
        ax = driver.run_axes(spec, line)
        steps = np.array(sorted(labels), dtype=int)
        late = steps >= args.burn_in
        occupancy = float(np.mean([
            not ob.is_unknotted(labels[int(s)]) for s in steps[late]
        ]))
        first = first_durable(labels, args.persist)
        row = {
            "tag": run.name, "a1": int(ax["a1"]), "a2": float(ax["a2"]),
            "n_labels": len(labels), "first_durable": first,
            "ever_durable": bool(np.isfinite(first)),
            "endpoint_resistant": endpoint_resistant(labels, args.persist, horizon),
            "late_occupancy": occupancy, "phi_eff": phi.get(run.name, math.nan),
            "dense": bool(phi.get(run.name, -math.inf) >= args.dense_threshold),
            "horizon": horizon,
        }
        row["labels"] = labels
        by_cell[(row["a1"], row["a2"])].append(row)

    if refused:
        raise SystemExit("refused runs:\n" + "\n".join(refused))
    if not by_cell:
        raise SystemExit("no usable periodic labels")

    a1n = "N_bridge" if line == "restraint" else "N_prot"
    a2n = "k_off" if line == "restraint" else "eps_P"
    print(f"batch={args.batch} line={line} persist={args.persist} burn_in={args.burn_in}")
    print(f"{a1n:>9}{a2n:>8}{'n':>4}{'ever':>7}{'endpoint':>10}{'95% CI':>17}"
          f"{'late_occ':>11}{'dense':>8}{'median_first':>14}")

    summaries = []
    run_rows = []
    curve_rows = []
    for key, rows in sorted(by_cell.items()):
        n = len(rows)
        ever = sum(r["ever_durable"] for r in rows)
        endpoint = sum(r["endpoint_resistant"] for r in rows)
        lo, hi = wilson(endpoint, n)
        first = [r["first_durable"] for r in rows if r["ever_durable"]]
        summary = {
            "a1": key[0], "a2": key[1], "n": n, "n_ever": ever,
            "n_endpoint": endpoint, "p_endpoint": endpoint / n,
            "p_endpoint_lo": lo, "p_endpoint_hi": hi,
            "late_occupancy_mean": float(np.mean([r["late_occupancy"] for r in rows])),
            "dense_fraction": float(np.mean([r["dense"] for r in rows])),
            "median_first_observed": float(np.median(first)) if first else math.nan,
        }
        summaries.append(summary)
        print(f"{key[0]:9d}{key[1]:8.3g}{n:4d}{ever:4d}/{n:<2d}{endpoint:6d}/{n:<3d}"
              f" [{lo:5.2f},{hi:5.2f}]{summary['late_occupancy_mean']:11.3f}"
              f"{summary['dense_fraction']:8.3f}{summary['median_first_observed']:14.0f}")
        for r in rows:
            run_rows.append({k: v for k, v in r.items() if k != "labels"})
        common_steps = sorted(set.intersection(*(set(r["labels"]) for r in rows)))
        for step in common_steps:
            positive = sum(endpoint_resistant(r["labels"], args.persist, step) for r in rows)
            curve_rows.append({"a1": key[0], "a2": key[1], "step": step,
                               "n": n, "n_resistant": positive,
                               "p_resistant": positive / n})

    def write_tsv(path: Path, rows: list[dict]) -> None:
        cols = list(rows[0])
        with path.open("w", encoding="utf-8", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            wr.writeheader(); wr.writerows(rows)

    write_tsv(bdir / "periodic_topology_runs.tsv", run_rows)
    write_tsv(bdir / "periodic_topology_summary.tsv", summaries)
    write_tsv(bdir / "periodic_p_res.tsv", curve_rows)
    print(f"wrote {paths.rel(bdir / 'periodic_topology_summary.tsv')} and run/curve tables")
    return 0


if __name__ == "__main__":
    sys.exit(main())
