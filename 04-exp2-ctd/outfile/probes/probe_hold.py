#!/usr/bin/env python
"""维持阈值：多少条桥才**攥得住**已经压实的团？

这是 04 的地基，先前三次标定失败都栽在没搞清楚它 ——
我一直默认"制备一下就有个压实的团"，而实测 50 条桥**揉得成但攥不住**
（R_g 从 15 松回 18-21，四个 K 都一样）。在一个正在松开的体系上测任何量都测不准。

**成核**（需要多少桥才能从散开态塌下去）与**维持**（需要多少桥才能不松回去）
是两件事，滞后体系里尤其如此。这里测的是**维持**。

做法：从已制备的压实构型出发（`cK<K>_s<seed>.data`，由 probe_K.py --prepare 生成，
制备用 200 条桥），保持 `N` 条桥、**无外力**跑 2e6 步，每 1e5 步记一次 R_g。

判据 —— **必须看轨迹，不能只看末值**：

    稳住   : 后半段的 R_g 均值与前半段之差 < 5%，且绝对值接近制备值（约 15）
    松回去 : R_g 单调上行，末值接近自由链（约 25）
    还在动 : 前后半段差 > 5% —— **这种情况下这个 N 不能用来做生产**，
             无论它末值落在哪，因为采样窗口内它不是稳态

用法：
    python probe_hold.py <K> <N> <seed>
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np

ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10")
sys.path.insert(0, str(ROOT / "lib"))
from lammps import lammps
from topolock.ctd import BridgeSet

FF = ROOT / "forcefield"
N_BEADS = 1000
HERE = Path(__file__).resolve().parent
T_HOLD, CHUNK, SAMPLE_EVERY = 2_000_000, 1000, 100


def main(K: float, N: int, seed: int) -> None:
    data = HERE / f"cK{K:g}_s{seed}.data"
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none"]); c = lmp.command
    for s in ["units lj", "atom_style angle", "atom_modify map array", "boundary p p p",
              "neighbor 1.2 bin", "neigh_modify every 1 delay 1 check yes"]:
        c(s)
    for v, val in [("Temp", 1.0), ("tdamp", 1.0), ("seedthermo", seed + 900),
                   ("softA", 2.0), ("softMem", 20.0)]:
        c(f"variable {v} equal {val}")
    c(f"read_data {data} nocoeff")
    c(f"include {FF}/ff_nar2022.lam")
    c("compute rg all gyration")
    c("thermo 100000000")

    bs = BridgeSet(n_bridge=N, r_bind=1.5, k=K, r0=1.0, k_off=0.02, min_sep=10)
    rng = np.random.default_rng(seed + 900)
    traj = []
    for cyc in range(T_HOLD // CHUNK):
        c(f"run {CHUNK} pre yes post no")
        x = np.array(lmp.gather_atoms("x", 1, 3)).reshape(-1, 3)
        ids = np.array(lmp.gather_atoms("id", 0, 1))
        xyz = np.empty_like(x); xyz[ids - 1] = x
        for cc in bs.update(xyz, rng, cyc * CHUNK)[0]:
            c(cc)
        if cyc % SAMPLE_EVERY == 0:
            traj.append(lmp.extract_compute("rg", 0, 0))
    traj.append(lmp.extract_compute("rg", 0, 0))
    lmp.close()

    half = len(traj) // 2
    a, b = float(np.mean(traj[:half])), float(np.mean(traj[half:]))
    drift = (b - a) / a
    print(f"HOLD\t{K:g}\t{N}\t{seed}\t{a:.3f}\t{b:.3f}\t{drift:+.4f}\t"
          + ",".join(f"{g:.2f}" for g in traj), flush=True)


if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
