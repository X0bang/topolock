#!/usr/bin/env python
"""Brackley 线的第一个物理探针：(N_prot, eps_P) 的哪一块把 N=1000 的环压实？

这是显式模型版的 `probe_compact.py` + `probe_hold.py` 二合一。测三件事：

  1. **R_g(t)** —— 压不压得实，以及**到没到稳态**（前半段 vs 后半段的漂移）。
     restraint 线在这条上栽过：N=200 条桥"压得更紧"但一直在继续致密化，
     漂移 −16%，那不是能拿来做生产的态。判据同样取 **|漂移| <= 5%**。
  2. **结合蛋白数** —— 盒子里放 M 个，真正贴在链上的只是一小部分（盒子 ±80 sigma
     很空）。这条决定"要放多少个才够"，也是浓度轴的实际标定。
  3. **涌现价数** —— 一个蛋白同时抓住**几段**链（不是几个珠子）。
     Brackley (JPCM 32:314002, 2020) 的结论是价数 1 完全不压实、>= 2 才有 BIA，
     所以这是判断"压实是不是真的来自 bridging"的直接证据。
     ⚠️ 按**连续段**数，不是按珠子数：一条链穿过 1.8 sigma 的球，光是穿过去
     就贡献约 2*1.8/0.97 ≈ 3.7 个珠子，按珠子数会把价数虚报三四倍。

跑法（lammps 环境）：

    "${LAMMPS_PY}" .../probe_brackley_compact.py --jobs 12
    "${LAMMPS_PY}" .../probe_brackley_compact.py --worker <tag>   # 内部用

**topo 段关掉**（`topo_enabled=False`）：这一轮只问"蛋白压不压得实"，
让 strand passage 掺进来会把压实与拓扑变化搅在一起。
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "lib"))

from topolock import build_ring, datafile as df, driver, paths  # noqa: E402

OUT = Path(__file__).resolve().parent / "brackley_compact"
FF = paths.PROJECT_ROOT / "forcefield" / "ff_brackley2013.lam"

N = 1000
N_EQUIL = 300_000       # 蛋白从均匀撒点扩散到平衡分布要 ~1.1e5 步，给三倍余量
N_PROD = 3_000_000
DUMP = 100_000
SEED = 20260815

# 轴。M 的上限受"盒子太空"支配：±80 sigma 的盒子 4.1e6 sigma^3，
# 链只占约 3%，所以自由蛋白的绝大多数根本碰不到链 —— 这是**物理**，不是浪费，
# 但意味着要放得比"想要几个结合"多一个量级。
M_LIST = [200, 600, 1500, 3000]
EPS_LIST = [3.0, 4.0, 6.0]      # k_BT。Brackley 2013 的 BIA 起始在 3-4 附近

# --grid 覆盖用。第一轮粗扫的结论（见 plan.md §11.7）是**压得太狠** ——
# phi_eff 到了 0.20-0.28，比 03 能用的上限 0.03 高一个量级，那里 P_knot 饱和到 1、
# 体系不回无结态、P_create 没有分母。所以细扫要往**低**走，不是往高走。
_GRID = None


def tags():
    if _GRID is not None:
        for m, e in _GRID:
            yield f"M{m}_eps{e:g}", m, e
        return
    for m in M_LIST:
        for e in EPS_LIST:
            yield f"M{m}_eps{e:g}", m, e


def spec_of(tag: str, m: int, eps: float) -> driver.RunSpec:
    return driver.RunSpec(
        stage="exp2_ctd", tag=tag,
        data_file=OUT / tag / "init.data", n_beads=N, seed=SEED + m * 10 + int(eps),
        ff_include=FF,
        prot_n=m, prot_eps=eps, prot_cut=1.8,
        topo_enabled=False, topo_placement="random",
        n_equil=N_EQUIL, n_prod=N_PROD, chunk=1000, dump_every=DUMP,
        passage_every=None,          # 这一轮不测穿越，省 11% 吞吐
    )


# ---------------------------------------------------------------------------
def worker(tag: str) -> int:
    m, eps = next((mm, ee) for t, mm, ee in tags() if t == tag)
    d = OUT / tag
    d.mkdir(parents=True, exist_ok=True)
    if not (d / "init.data").exists():
        ring = build_ring.build_plain_ring(N, d / "ring.data", seed=SEED + m)
        build_ring.add_proteins(ring, d / "init.data", n_prot=m, seed=SEED + m)
    t0 = time.time()
    driver.run_simulation(spec_of(tag, m, eps), d, verbose=False, resume=True)
    (d / "wall.json").write_text(json.dumps({"seconds": time.time() - t0}))
    return 0


# ---------------------------------------------------------------------------
def rg_series(traj) -> np.ndarray:
    x = traj.coords
    return np.sqrt(((x - x.mean(1, keepdims=True)) ** 2).sum(-1).mean(-1))


def valence(xd: np.ndarray, xp: np.ndarray, cut: float = 1.8):
    """每个蛋白抓住的**连续链段**数，以及有接触的蛋白数。

    连续段：把 cutoff 内的珠子序号排序后按间隔 > 1 切开，环上首尾相连的那一段
    要合并（否则一段跨过 bead 0 的接触会被算成两段）。
    """
    n = len(xd)
    n_seg = np.zeros(len(xp), dtype=int)
    for k, p in enumerate(xp):
        idx = np.flatnonzero(((xd - p) ** 2).sum(1) < cut * cut)
        if idx.size == 0:
            continue
        cuts = np.flatnonzero(np.diff(idx) > 1)
        s = cuts.size + 1
        if s > 1 and idx[0] == 0 and idx[-1] == n - 1:
            s -= 1                      # 环闭合：首尾其实是同一段
        n_seg[k] = s
    return n_seg


def report() -> int:
    rows = []
    for tag, m, eps in tags():
        d = OUT / tag
        if not df.run_parts(d, df.TRAJ_FILE):
            rows.append((tag, m, eps, None, None, None, None, None, None))
            continue
        t = df.read_run_trajectory(d)
        rg = rg_series(t)
        h = len(rg) // 2
        drift = (rg[h:].mean() - rg[:h].mean()) / rg[:h].mean() * 100
        # phi_eff 与 03 / restraint 线同尺：N / (8 * (sqrt(5/3) R_g)^3)
        R = np.sqrt(5 / 3) * rg[h:].mean()
        phi = N / (8 * R ** 3)
        tp = df.read_dump(d / "traj_prot.lammpstrj")
        seg = valence(t.coords[-1], tp.coords[-1])
        bound = int((seg > 0).sum())
        val = float(seg[seg > 0].mean()) if bound else 0.0
        wall = json.loads((d / "wall.json").read_text())["seconds"] if (d / "wall.json").exists() else float("nan")
        rows.append((tag, m, eps, float(rg[0]), float(rg[h:].mean()), drift, phi,
                     bound, val, wall))

    print(f"\n{'tag':<16}{'M':>6}{'eps':>6}{'Rg_0':>8}{'Rg_late':>9}"
          f"{'drift%':>9}{'phi_eff':>9}{'bound':>7}{'valence':>9}{'wall_s':>9}")
    print("-" * 88)
    for r in rows:
        if r[3] is None:
            print(f"{r[0]:<16}{r[1]:>6}{r[2]:>6.1f}   (no data)")
            continue
        tag, m, eps, rg0, rgl, drift, phi, bound, val, wall = r
        flag = "" if abs(drift) <= 5 else "  <- 未稳"
        print(f"{tag:<16}{m:>6}{eps:>6.1f}{rg0:>8.2f}{rgl:>9.2f}{drift:>9.1f}"
              f"{phi:>9.4f}{bound:>7d}{val:>9.2f}{wall:>9.0f}{flag}")
    (OUT / "summary.json").write_text(json.dumps(
        [dict(zip(("tag", "M", "eps", "rg_0", "rg_late", "drift_pct", "phi_eff",
                   "n_bound", "valence", "wall_s"), r)) for r in rows],
        indent=2), encoding="utf-8")
    print(f"\n-> {OUT / 'summary.json'}")
    return 0


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--worker", default=None)
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--grid", default=None,
                    help="覆盖格点，形如 '250:3,300:3,150:3.5'（M:eps）")
    ap.add_argument("--out", default=None, help="输出子目录名（默认 brackley_compact）")
    a = ap.parse_args()
    global _GRID, OUT
    if a.grid:
        _GRID = [(int(s.split(":")[0]), float(s.split(":")[1]))
                 for s in a.grid.split(",") if s.strip()]
    if a.out:
        OUT = Path(__file__).resolve().parent / a.out
    if a.worker:
        return worker(a.worker)
    if a.report:
        return report()

    OUT.mkdir(parents=True, exist_ok=True)
    todo = [t for t, _, _ in tags()]
    print(f"{len(todo)} runs, {a.jobs} concurrent, "
          f"{N_EQUIL + N_PROD:,} steps each -> {OUT}")

    env = {**os.environ, "OMP_NUM_THREADS": "1"}

    extra = ([] if not a.grid else ["--grid", a.grid]) + \
            ([] if not a.out else ["--out", a.out])

    def launch(tag):
        log = OUT / f"{tag}.log"
        with open(log, "w") as fh:
            r = subprocess.run([sys.executable, __file__, "--worker", tag, *extra],
                               stdout=fh, stderr=subprocess.STDOUT, env=env)
        print(f"  {'ok ' if r.returncode == 0 else 'FAIL'} {tag}", flush=True)
        return r.returncode

    t0 = time.time()
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        rc = list(ex.map(launch, todo))
    print(f"\n{sum(x == 0 for x in rc)}/{len(rc)} ok in "
          f"{(time.time() - t0) / 60:.1f} min")
    return report()


if __name__ == "__main__":
    raise SystemExit(main())
