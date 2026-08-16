#!/usr/bin/env python
"""b7 第三次 · 二维扫 (K, 张力)，把桥的刚度 K 钉下来。

**要同时满足的两条实验约束**：

  (a) **能压实**  —— Wu et al.：topo IIα 单独就能触发聚合物塌缩（Hill n = 10）
  (b) **1.5 pN 抗得住** —— 同一篇：压实"working against a DNA tension of up to 1.5 pN"

K 太大 -> (a) 满足但 (b) 太硬（K=10 实测屈服 3–6 pN，偏硬 2–4 倍）；
K 太小 -> (b) 满足但可能 (a) 压不实。**若两条真的不能同时满足，那本身是结论** ——
说明各向同性谐振子桥这个形式不够，要换势的形式或承认 K 与 N_bridge 有约束曲线。

单位：sigma = 2.5 nm -> 1 eps/sigma = 1.646 pN，**1.5 pN = 0.911 eps/sigma**。
⚠️ 环被两点拉开时力由两条并联链股分担，施加力 = 2 x 每股张力。

🔴 **两个观测量，用在不同地方，别混**（第二次尝试时我把方向写反过一次）：

  * `R_g`      —— **f=0 时**判断压不压得实。小 = 压实（约 13），大 = 散开（约 25）。
  * `R_g_perp` —— **有张力时**判断团散没散。紧致球各向同性，R_g_perp ≈ sqrt(2/3)·R_g
                 **很大**；被拉成沿 x 的线时 y,z 铺展趋近 0，**很小**。
                 **所以有张力下「下降」才是团散开。**
    ⚠️ f=0 时 R_g_perp 不能这么读 —— 那时没有取向，散开的线团 R_g_perp 反而更大。

判读（每个 K）：
    rho = R_g_perp(1.5 pN) / R_g_perp(0)
    rho ~ 1        -> 1.5 pN 撼不动，太硬（K=10 现在就是这样）
    rho << 1       -> 1.5 pN 就散掉，太软
    目标：rho 略低于 1，且 2.96 pN 明显把它打下去（"抗到 1.5 pN 为止"）

用法（两段式，制备很贵所以各张力复用）：
    python probe_K.py --prepare <K> <seed>
    python probe_K.py --arm     <K> <seed> <tension>
"""
from __future__ import annotations
import sys, tempfile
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

N_TARGET, N_STRONG = 50, 200
T_FREE, T_STRONG = 500_000, 1_500_000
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


def rgs(xyz, axis=0):
    """返回 (R_g, R_g_perp)。axis 是拉伸方向。"""
    c = xyz - xyz.mean(axis=0)
    keep = [k for k in range(3) if k != axis]
    return (float(np.sqrt((c ** 2).sum(axis=1).mean())),
            float(np.sqrt((c[:, keep] ** 2).sum(axis=1).mean())))


def mk(n, K):
    return BridgeSet(n_bridge=n, r_bind=1.5, k=K, r0=1.0, k_off=0.02, min_sep=10)


def cycle(lmp, bs, rng, steps, step0, sample=False):
    out = []
    for cyc in range(steps // CHUNK):
        lmp.command(f"run {CHUNK} pre yes post no")
        x = xyz_of(lmp)
        if bs is not None:
            for cc in bs.update(x, rng, step0 + cyc * CHUNK)[0]:
                lmp.command(cc)
        if sample and cyc % 20 == 0:
            out.append(rgs(x))
    return out


def prepare(K, seed):
    tmp = HERE / f"_i_K{K:g}_s{seed}.data"
    build_plain_ring(N, tmp, seed=seed)
    lmp = boot(seed, tmp); rng = np.random.default_rng(seed)
    cycle(lmp, None, rng, T_FREE, 0)
    bs = mk(N_STRONG, K)
    cycle(lmp, bs, rng, T_STRONG, T_FREE)
    for fid in list(bs.live):
        lmp.command(f"unfix {fid}")
    out = HERE / f"cK{K:g}_s{seed}.data"
    lmp.command(f"write_data {out}")
    rg, rgp = rgs(xyz_of(lmp))
    print(f"PREP\t{K:g}\t{seed}\t{rg:.3f}\t{rgp:.3f}", flush=True)
    lmp.close()
    tmp.unlink(missing_ok=True)


def arm(K, seed, tension):
    lmp = boot(seed + 7000, HERE / f"cK{K:g}_s{seed}.data", nocoeff=True)
    bs = mk(N_TARGET, K); rng = np.random.default_rng(seed + 7000)
    if tension:
        lmp.command("group pullA id 1")
        lmp.command(f"group pullB id {N // 2 + 1}")
        lmp.command(f"fix fA pullA addforce {-2 * tension} 0.0 0.0")
        lmp.command(f"fix fB pullB addforce {2 * tension} 0.0 0.0")
    cycle(lmp, bs, rng, T_EQ, 0)
    s = cycle(lmp, bs, rng, T_SAMPLE, T_EQ, sample=True)
    rg = float(np.mean([a for a, _ in s])); rgp = float(np.mean([b for _, b in s]))
    print(f"ARM\t{K:g}\t{seed}\t{tension:.3f}\t{rg:.3f}\t{rgp:.3f}\t{len(bs.live)}",
          flush=True)
    lmp.close()


if __name__ == "__main__":
    if sys.argv[1] == "--prepare":
        prepare(float(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1] == "--arm":
        arm(float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]))
