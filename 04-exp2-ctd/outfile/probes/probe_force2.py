#!/usr/bin/env python
"""b7 重做版 · 桥的抗张力标定（对上 Wu et al. 的 1.5 pN）。

第一版（probe_force.py）无结论：R_g 随张力**不单调**（2.96 pN 比 1.50 pN 还紧），
根因是**没弛豫到平台就取样**。四处修正：

  1. 🔴 **必须先做制备**（先 200 条桥强压，再降到目标条数）。体系在
     N∈[25,75] 上**双稳**，不制备就落在**亚稳的伸展相**里 —— 那不是要测的东西。
     第一版没做这一步。
  2. **每档多个种子**，报均值 ± 标准误（单次实现的 R_g 涨落有 ±3 sigma 量级）。
  3. **恒力下先弛豫再取样**，取时间平均而不是末值。
  4. 🔴 **换观测量：R_g_perp（垂直于拉伸方向的回转半径分量）**。
     R_g 本身在拉伸下必然变大（链被拉长），分不清"团散了"和"团被拉长了"；
     沿 x 拉时 R_g_perp^2 = <y^2+z^2>（对质心）**只反映团散没散**。
     两个对跖珠的 extension 更差 —— 它在 0.41 pN 就从 28.5 跳到 50.7，
     那测的是局部被拽出来。

单位：sigma = 2.5 nm 时 1 eps/sigma = 4.114/2.5 = **1.646 pN**，
所以要对上的 **1.5 pN = 0.911 eps/sigma**。

⚠️ 环特有的修正：环被两点拉开时力由**两条并联链股**分担，施加力 = 2 x 每股张力。
Wu 的底物是线性 DNA、单股承全力。

两段式（制备很贵，所以只做一次、各张力复用）：

    python probe_force2.py --prepare <seed>          -> compacted_s<seed>.data
    python probe_force2.py --arm <seed> <tension>    -> 一行结果
"""
from __future__ import annotations
import sys, time
from pathlib import Path
import numpy as np

ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10")
sys.path.insert(0, str(ROOT / "lib"))
from lammps import lammps
from topolock.ctd import BridgeSet
from topolock.build_ring import build_plain_ring

FF = ROOT / "forcefield"
N = 1000
PN = 4.114 / 2.5
HERE = Path(__file__).resolve().parent

N_TARGET, K = 50, 10.0
N_STRONG, T_FREE, T_STRONG = 200, 500_000, 1_500_000
T_EQ, T_SAMPLE, CHUNK = 1_000_000, 500_000, 1000


def boot(seed, data, nocoeff=False):
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none"]); c = lmp.command
    for s in ["units lj", "atom_style angle", "atom_modify map array", "boundary p p p",
              "neighbor 1.2 bin", "neigh_modify every 1 delay 1 check yes"]:
        c(s)
    for v, val in [("Temp", 1.0), ("tdamp", 1.0), ("seedthermo", seed),
                   ("softA", 2.0), ("softMem", 20.0)]:
        c(f"variable {v} equal {val}")
    c(f"read_data {data}" + (" nocoeff" if nocoeff else ""))
    c(f"include {FF}/ff_nar2022.lam")
    c("thermo 100000000")
    return lmp


def xyz_of(lmp):
    x = np.array(lmp.gather_atoms("x", 1, 3)).reshape(-1, 3)
    ids = np.array(lmp.gather_atoms("id", 0, 1))
    o = np.empty_like(x); o[ids - 1] = x
    return o


def rg_perp(xyz, axis=0):
    """垂直于拉伸方向的回转半径分量 —— 只反映团散没散。"""
    c = xyz - xyz.mean(axis=0)
    keep = [k for k in range(3) if k != axis]
    return float(np.sqrt((c[:, keep] ** 2).sum(axis=1).mean()))


def cycle(lmp, bs, rng, steps, step0, sample=False):
    out = []
    for cyc in range(steps // CHUNK):
        lmp.command(f"run {CHUNK} pre yes post no")
        x = xyz_of(lmp)
        if bs is not None:
            for cc in bs.update(x, rng, step0 + cyc * CHUNK)[0]:
                lmp.command(cc)
        if sample and cyc % 20 == 0:
            out.append(rg_perp(x))
    return out


def prepare(seed):
    """自由弛豫 -> 200 条桥强压 -> 存构型（桥全拆，同 driver 的制备段）。"""
    tmp = HERE / f"_init_s{seed}.data"
    build_plain_ring(N, tmp, seed=seed)
    lmp = boot(seed, tmp)
    rng = np.random.default_rng(seed)
    cycle(lmp, None, rng, T_FREE, 0)
    bs = BridgeSet(n_bridge=N_STRONG, r_bind=1.5, k=K, r0=1.0, k_off=0.02, min_sep=10)
    cycle(lmp, bs, rng, T_STRONG, T_FREE)
    for fid in list(bs.live):
        lmp.command(f"unfix {fid}")
    out = HERE / f"compacted_s{seed}.data"
    lmp.command(f"write_data {out}")
    print(f"prepared seed={seed}  R_g_perp={rg_perp(xyz_of(lmp)):.2f}  -> {out.name}", flush=True)
    lmp.close()


def arm(seed, tension):
    lmp = boot(seed + 7000, HERE / f"compacted_s{seed}.data", nocoeff=True)
    bs = BridgeSet(n_bridge=N_TARGET, r_bind=1.5, k=K, r0=1.0, k_off=0.02, min_sep=10)
    rng = np.random.default_rng(seed + 7000)
    if tension:
        lmp.command("group pullA id 1")
        lmp.command(f"group pullB id {N // 2 + 1}")
        lmp.command(f"fix fA pullA addforce {-2 * tension} 0.0 0.0")
        lmp.command(f"fix fB pullB addforce {2 * tension} 0.0 0.0")
    cycle(lmp, bs, rng, T_EQ, 0)                       # 恒力下弛豫
    s = cycle(lmp, bs, rng, T_SAMPLE, T_EQ, sample=True)   # 再取样
    print(f"ARM\t{seed}\t{tension:.3f}\t{np.mean(s):.4f}\t{np.std(s):.4f}\t{len(bs.live)}",
          flush=True)
    lmp.close()


if __name__ == "__main__":
    if sys.argv[1] == "--prepare":
        prepare(int(sys.argv[2]))
    elif sys.argv[1] == "--arm":
        arm(int(sys.argv[2]), float(sys.argv[3]))
