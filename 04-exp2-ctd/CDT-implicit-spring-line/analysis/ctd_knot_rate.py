#!/usr/bin/env python
"""Pool durable knot creation/removal rates on a step-04 parameter grid.

Unlike ``knot_rate.py`` (which consumes step 03 and groups by confinement
``phi``), this entry point consumes this line's ``outfile/<batch>`` and groups
by the two axes recorded in the batch manifest:

* restraint: ``(N_bridge, k_off)``
* Brackley: ``(N_prot, eps_P)``

Rates use dwell time as denominator.  Counts are pooled before division; taking
the mean of per-replica rates would silently drop replicas with zero events.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

_LINE_ROOT = Path(__file__).resolve().parents[1]
_PROJECT = Path(__file__).resolve().parents[3]
if "TOPOLOCK_STAGE_OUT" not in os.environ:
    _external_out = os.environ.get("TOPOLOCK_OUT") or os.environ.get("TOPOLOCK_RUNS")
    _line_out = (Path(_external_out).expanduser() / "04-exp2-ctd" / _LINE_ROOT.name
                 if _external_out else _LINE_ROOT / "outfile")
    os.environ["TOPOLOCK_STAGE_OUT"] = str(_line_out.resolve())
sys.path.insert(0, str(_PROJECT / "lib"))
from topolock import driver, observables as ob, paths  # noqa: E402

STAGE = "exp2_ctd"


def read_labels(run: Path) -> tuple[dict[int, str], bool]:
    labels: dict[int, str] = {}
    from_frames = None
    for line in (run / "knot_labels.tsv").read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            if "from_frames" in line:
                from_frames = int(line.split()[-1])
            continue
        p = line.split("\t")
        if len(p) >= 2:
            try:
                labels[int(p[0])] = p[1].strip()
            except ValueError:
                pass
    return labels, from_frames is None or len(labels) >= 0.9 * from_frames


def batch_line(bdir: Path) -> str | None:
    manifest = bdir / "manifest.json"
    if not manifest.exists():
        return None
    return json.loads(manifest.read_text(encoding="utf-8")).get("line")


def collect(bdir: Path) -> tuple[dict[tuple[int, float], list[dict]], list[str]]:
    cells: dict[tuple[int, float], list[dict]] = {}
    refused: list[str] = []
    line = batch_line(bdir)
    for run in sorted(p for p in bdir.iterdir() if (p / "spec.json").is_file()):
        spec = json.loads((run / "spec.json").read_text(encoding="utf-8"))
        if not spec.get("topo_enabled", True):
            continue
        if not (run / "knot_labels.tsv").exists():
            refused.append(f"{run.name}: missing knot_labels.tsv")
            continue
        labels, complete = read_labels(run)
        if not complete:
            refused.append(f"{run.name}: incomplete/subsampled labels")
            continue
        ax = driver.run_axes(spec, line)
        key = (int(ax["a1"]), float(ax["a2"]))
        cells.setdefault(key, []).append({"tag": run.name, "labels": labels})
    return cells, refused


def pooled(runs: list[dict], burn_in: int, persist: int) -> dict:
    out = {"n_create": 0, "n_remove": 0, "T_unknot": 0,
           "T_knotted": 0, "n_censored": 0}
    for run in runs:
        one = ob.knot_rates(run["labels"], burn_in=burn_in, persist=persist)
        for key in out:
            out[key] += one[key]
    out["k_create"] = out["n_create"] / out["T_unknot"] if out["T_unknot"] else math.nan
    out["k_remove"] = out["n_remove"] / out["T_knotted"] if out["T_knotted"] else math.nan
    return out


def bootstrap(runs: list[dict], burn_in: int, persist: int, n_boot: int,
              seed: int = 20260816) -> tuple[float, float]:
    if len(runs) < 2 or n_boot <= 0:
        return math.nan, math.nan
    rng = np.random.default_rng(seed)
    # state_timeline 是昂贵部分，只对每个真实副本算一次；bootstrap 只重采样
    # 充分统计量。否则 2000×16 次重复 debounce 会把秒级分析拖成数十分钟。
    stats = [ob.knot_rates(run["labels"], burn_in=burn_in, persist=persist)
             for run in runs]
    values = []
    for _ in range(n_boot):
        sample = [stats[i] for i in rng.integers(0, len(stats), len(stats))]
        n_create = sum(x["n_create"] for x in sample)
        t_unknot = sum(x["T_unknot"] for x in sample)
        k = n_create / t_unknot * 1e6 if t_unknot else math.nan
        if np.isfinite(k):
            values.append(k)
    return tuple(np.quantile(values, [0.025, 0.975])) if values else (math.nan, math.nan)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch", default="")
    ap.add_argument("--persist", type=int, default=1000)
    ap.add_argument("--burn-in", type=int, default=0)
    ap.add_argument("--persist-scan", type=int, nargs="*", default=[0, 1000, 10000])
    ap.add_argument("--bootstrap", type=int, default=2000)
    args = ap.parse_args()

    batch = args.batch or paths.latest_batch(STAGE)
    bdir = paths.batch_dir(STAGE, batch)
    cells, refused = collect(bdir)
    if refused:
        raise SystemExit("refused runs:\n" + "\n".join(refused))
    if not cells:
        raise SystemExit("no usable runs")

    line = batch_line(bdir) or "restraint"
    a1n, a2n = (("N_bridge", "k_off") if line == "restraint"
                else ("N_prot", "eps_P"))
    print(f"batch={paths.rel(bdir)} line={line} persist={args.persist} burn_in={args.burn_in}")
    print(f"{a1n:>9}{a2n:>9}{'rep':>5}{'create':>8}{'remove':>8}"
          f"{'T_un':>12}{'T_kn':>12}{'k_create/M':>13}{'95% CI':>22}{'k_remove/M':>13}")
    rows = []
    for (a1, a2), runs in sorted(cells.items()):
        stat = pooled(runs, args.burn_in, args.persist)
        lo, hi = bootstrap(runs, args.burn_in, args.persist, args.bootstrap)
        row = {"a1": a1, "a2": a2, "n_runs": len(runs), **stat,
               "k_create_lo": lo, "k_create_hi": hi}
        rows.append(row)
        print(f"{a1:9d}{a2:9.3g}{len(runs):5d}{stat['n_create']:8d}{stat['n_remove']:8d}"
              f"{stat['T_unknot']:12d}{stat['T_knotted']:12d}{stat['k_create']*1e6:13.3f}"
              f" [{lo:7.3f},{hi:7.3f}]{stat['k_remove']*1e6:13.3f}")

    print("\npersistence sensitivity: k_create per 1e6 steps")
    print(f"{a1n:>9}{a2n:>9}" + "".join(f" d={d:<7}" for d in args.persist_scan))
    for (a1, a2), runs in sorted(cells.items()):
        vals = [pooled(runs, args.burn_in, d)["k_create"] * 1e6
                for d in args.persist_scan]
        print(f"{a1:9d}{a2:9.3g}" + "".join(f" {v:9.3f}" for v in vals))

    out = bdir / "ctd_knot_rate.tsv"
    cols = ["a1", "a2", "n_runs", "n_create", "n_remove", "T_unknot",
            "T_knotted", "k_create", "k_remove", "k_create_lo", "k_create_hi"]
    with out.open("w", encoding="utf-8") as fh:
        fh.write(f"# line={line} a1={a1n} a2={a2n} persist={args.persist} burn_in={args.burn_in}\n")
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")
    print(f"\nwrote {paths.rel(out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
