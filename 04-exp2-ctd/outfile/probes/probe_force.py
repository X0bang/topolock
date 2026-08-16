#!/usr/bin/env python
"""b7 · 桥的断裂力标定：对上 Wu et al. 的 1.5 pN。

实验读数（bioRxiv 2024.10.15.618281）：topo IIα 介导的 DNA 压实**抗张力可达
1.5 pN** —— 也就是说在 1.5 pN 的拉伸下凝聚态还在，再高就散。

单位换算：LJ 单位下力的单位是 eps/sigma。T=1 时 eps = k_BT，而 sigma = 2.5 nm，
所以 1 eps/sigma = 4.114 pN·nm / 2.5 nm = **1.646 pN**，于是

    1.5 pN = 0.911 eps/sigma      <- 这就是要对上的阈值

做法（对上实验的协议，不是对上某个单条桥的断裂力）：
  1. 先用 N_bridge 条桥把自由环压实（无外壁）；
  2. 存下压实构型；
  3. 对每个拉伸力 f，从同一个压实构型出发，给两个对跖珠子加 ±f 的恒力，
     跑一段，测**两珠间距（extension）**与 R_g。
  4. 找 extension 开始暴涨的那个 f —— 那就是模型的 yield force。

⚠️ 为什么不测"单条桥的断裂力"：`fix restrain` 是纯谐振子，**没有 cutoff，
永远拉不断**。抗张力是**集体**性质（桥的条数 × 刚度 × 重组速率），
而 Wu 测的也正是集体性质。
"""
from __future__ import annotations
import sys, time, json
from pathlib import Path
import numpy as np

ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10")
sys.path.insert(0, str(ROOT / "lib"))
from lammps import lammps
from topolock.ctd import BridgeSet

DATA = ROOT / "external/topo2-lammps-implementation/0.InitialConfigurations/Eq.5_1.N1000.data"
FF   = ROOT / "forcefield"
N    = 1000
PN_PER_EPS_SIGMA = 4.114 / 2.5      # sigma = 2.5 nm

def start(seed, data=DATA):
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none"])
    c = lmp.command
    for s in ["units lj", "atom_style angle", "atom_modify map array", "boundary p p p",
              "neighbor 1.2 bin", "neigh_modify every 1 delay 1 check yes"]:
        c(s)
    for v, val in [("Temp", 1.0), ("tdamp", 1.0), ("seedthermo", seed),
                   ("softA", 2.0), ("softMem", 20.0)]:
        c(f"variable {v} equal {val}")
    # ⚠️ LAMMPS 自带的 write_data 会写出 Bond Coeffs，而本项目的力场是在
    # read_data **之后**才 include 的（setup/ff 两半，见 driver._setup_commands），
    # 重读时 bond_style 还没定义 -> "Must define bond_style before Bond Coeffs"。
    # nocoeff 让 read_data 忽略这些段，力场仍由后面的 include 给。
    c(f"read_data {data}" + ("" if data is DATA else " nocoeff"))
    c(f"include {FF}/ff_nar2022.lam")
    c("compute rg all gyration")
    c("thermo 1000000")
    return lmp

def coords(lmp):
    x = np.array(lmp.gather_atoms("x", 1, 3)).reshape(-1, 3)
    ids = np.array(lmp.gather_atoms("id", 0, 1))
    out = np.empty_like(x); out[ids - 1] = x
    return out

def cycle_bridges(lmp, bs, rng, n_cycles, chunk=1000, force=None, sample=None):
    """跑 n_cycles 个周期，每个周期末尾按 cycle 边界增删桥（ctd.py 约束 A）。"""
    A, B = 0, N // 2                      # 对跖的两个珠子
    if force is not None:
        lmp.command(f"group pullA id {A+1}")
        lmp.command(f"group pullB id {B+1}")
        lmp.command(f"fix fA pullA addforce {-force} 0.0 0.0")
        lmp.command(f"fix fB pullB addforce {force} 0.0 0.0")
    out = []
    for cyc in range(n_cycles):
        lmp.command(f"run {chunk} pre yes post no")
        xyz = coords(lmp)
        cmds, _ = bs.update(xyz, rng, cyc * chunk)
        for c in cmds:
            lmp.command(c)
        if sample and cyc % sample == 0:
            out.append((cyc * chunk, lmp.extract_compute("rg", 0, 0),
                        float(np.linalg.norm(xyz[A] - xyz[B])), len(bs.live)))
    xyz = coords(lmp)
    return out, lmp.extract_compute("rg", 0, 0), float(np.linalg.norm(xyz[A] - xyz[B]))

def mk_bs(n_bridge, K):
    return BridgeSet(n_bridge=n_bridge, r_bind=1.5, k=K, r0=1.0, k_off=0.02,
                     min_sep=10, max_force=300.0)

if __name__ == "__main__":
    N_BRIDGE = int(sys.argv[1]) if len(sys.argv) > 1 else 50
    K        = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0
    compacted = Path(f"compacted_N{N_BRIDGE}_K{K:g}.data")

    if not compacted.exists():
        print(f"[压实] N_bridge={N_BRIDGE} K={K}", flush=True)
        lmp = start(1234)
        bs = mk_bs(N_BRIDGE, K)
        t0 = time.time()
        _, rg, ext = cycle_bridges(lmp, bs, np.random.default_rng(1), 2500)
        # 存构型前先把桥全拆掉：write_data 不存 fix，留着也没用，
        # 而且下一段要从干净状态重新建桥（born_step 才有意义）
        for fid in list(bs.live):
            lmp.command(f"unfix {fid}")
        lmp.command(f"write_data {compacted}")
        print(f"  R_g={rg:.2f}  ext={ext:.2f}  {time.time()-t0:.0f}s", flush=True)
        lmp.close()

    # 🔴 环被两点拉开时，施加力由**两条并联链股**分担 -> 每股张力 = f_app / 2。
    # Wu 的底物是线性 DNA、单股承全力，所以要按**每股张力**对齐，不是按施加力。
    print(f"\n{'张力(eps/sig)':>13}{'张力(pN)':>10}{'施加力':>8}{'R_g':>8}{'extension':>11}{'活桥':>6}")
    rows = []
    for f in [0.0, 0.25, 0.5, 0.911, 1.8, 3.6]:      # f = 每股张力
        lmp = start(999, data=compacted)
        bs = mk_bs(N_BRIDGE, K)
        _, rg, ext = cycle_bridges(lmp, bs, np.random.default_rng(7), 600,
                                   force=2.0 * f if f else None)
        n_live = len(bs.live)
        lmp.close()
        print(f"{f:13.3f}{f*PN_PER_EPS_SIGMA:10.2f}{2*f:8.2f}{rg:8.2f}{ext:11.2f}{n_live:6d}", flush=True)
        rows.append({"tension_eps_sigma": f, "tension_pN": f*PN_PER_EPS_SIGMA,
                     "f_applied": 2*f,
                     "rg": rg, "ext": ext, "n_live": n_live})
    Path(f"probe_force_N{N_BRIDGE}_K{K:g}.json").write_text(json.dumps(rows, indent=1))
    print("\n阈值判读：extension 开始暴涨的那个 f 就是 yield force；"
          "要对上实验就让它落在 0.911 eps/sigma (= 1.5 pN) 附近。")
