#!/usr/bin/env python
"""证伪探针：N 条动态桥联能不能把 N=1000 的自由环压实？

不动仓库任何文件。直接驱动 LAMMPS，模拟 driver 将来的主循环形态：
    run chunk -> 掷骰子断桥 -> 找候选 -> 建桥 -> 下一个 chunk（pre yes）

测的是 R_g(t) 与最终填充分数 phi_eff。若压不动，"去掉 confinement 让桥联自己压实"
这条路就要重新设计，不必再写生产代码。
"""
from __future__ import annotations
import sys, time, json
from pathlib import Path
import numpy as np

ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10")
sys.path.insert(0, str(ROOT / "lib"))
from lammps import lammps

DATA = ROOT / "external/topo2-lammps-implementation/0.InitialConfigurations/Eq.5_1.N1000.data"
FF   = ROOT / "forcefield"
N    = 1000

def build(seed: int):
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none"])
    c = lmp.command
    # setup 的等价物 + map array（fix restrain 需要）
    for s in ["units lj", "atom_style angle", "atom_modify map array", "boundary p p p",
              "neighbor 1.2 bin", "neigh_modify every 1 delay 1 check yes"]:
        c(s)
    for v, val in [("Temp", 1.0), ("tdamp", 1.0), ("seedthermo", seed),
                   ("softA", 2.0), ("softMem", 20.0)]:
        c(f"variable {v} equal {val}")
    c(f"read_data {DATA}")
    c(f"include {FF}/ff_nar2022.lam")
    c("compute rg all gyration")
    c("thermo 100000")
    return lmp

def coords(lmp) -> np.ndarray:
    x = np.array(lmp.gather_atoms("x", 1, 3)).reshape(-1, 3)
    ids = np.array(lmp.gather_atoms("id", 0, 1))
    out = np.empty_like(x); out[ids - 1] = x
    return out

def candidates(xyz, r_bind, min_sep, rng, k=1):
    """在 r_bind 内、沿链间隔 > min_sep 的珠对里**均匀随机**抽 k 对（对称规则）。

    用 numpy cell list，避免 O(N^2)（实测朴素法 36.7 ms/次，占 chunk 的 23%）。
    """
    n = len(xyz)
    lo = xyz.min(0)
    cell = np.floor((xyz - lo) / r_bind).astype(np.int64)
    # 把 3D 格坐标压成一维键，再按键排序分组
    key = (cell[:, 0] * 73856093) ^ (cell[:, 1] * 19349663) ^ (cell[:, 2] * 83492791)
    order = np.argsort(key, kind="stable")
    key_s = key[order]
    starts = np.flatnonzero(np.r_[True, key_s[1:] != key_s[:-1]])
    groups = np.split(order, starts[1:])
    lut = {key_s[s]: g for s, g in zip(starts, groups)}
    shifts = np.array([(a, b, c_) for a in (-1, 0, 1) for b in (-1, 0, 1) for c_ in (-1, 0, 1)])
    pairs = []
    for i in rng.permutation(n):
        ci = cell[i]
        near = []
        for sh in shifts:
            kk = ((ci[0] + sh[0]) * 73856093) ^ ((ci[1] + sh[1]) * 19349663) ^ ((ci[2] + sh[2]) * 83492791)
            g = lut.get(kk)
            if g is not None:
                near.append(g)
        if not near:
            continue
        j = np.concatenate(near)
        sep = np.abs(j - i); sep = np.minimum(sep, n - sep)
        j = j[sep > min_sep]
        if j.size == 0:
            continue
        d = np.linalg.norm(xyz[j] - xyz[i], axis=1)
        j = j[d < r_bind]
        if j.size == 0:
            continue
        pairs.append((int(i), int(rng.choice(j))))
        if len(pairs) >= k:
            break
    return pairs

def run(n_bridge, K=10.0, r0=1.0, r_bind=1.5, k_off=0.02, min_sep=10,
        n_cycles=3000, chunk=1000, seed=12345):
    rng = np.random.default_rng(seed)
    lmp = build(seed)
    live: dict[str, tuple[int, int, int]] = {}
    nid = 0
    traj = []
    t0 = time.time()
    for cyc in range(n_cycles):
        lmp.command(f"run {chunk} pre yes post no")
        if cyc % 100 == 0:
            rg = lmp.extract_compute("rg", 0, 0)
            traj.append((cyc * chunk, rg, len(live)))
        if n_bridge == 0:
            continue
        # 断桥
        for fid in [f for f in live if rng.random() < k_off]:
            lmp.command(f"unfix {fid}")
            del live[fid]
        # 建桥（补到 n_bridge）
        need = n_bridge - len(live)
        if need > 0:
            xyz = coords(lmp)
            used = {b for _, (i, j, _) in live.items() for b in (i, j)}
            for (i, j) in candidates(xyz, r_bind, min_sep, rng, k=need * 3):
                if len(live) >= n_bridge:
                    break
                if i in used or j in used:      # 价数上限：每个珠子最多进一条桥
                    continue
                d = np.linalg.norm(xyz[i] - xyz[j])
                if 2 * K * abs(d - r0) > 300:   # 断链保护（实测 ~1140 eps/sigma 拉爆 FENE）
                    continue
                nid += 1
                fid = f"ctd{nid}"
                lmp.command(f"fix {fid} all restrain bond {i+1} {j+1} {K} {K} {r0}")
                live[fid] = (i, j, cyc * chunk)
                used |= {i, j}
    rg = lmp.extract_compute("rg", 0, 0)
    traj.append((n_cycles * chunk, rg, len(live)))
    wall = time.time() - t0
    xyz = coords(lmp)
    lmp.close()
    return {"n_bridge": n_bridge, "rg_final": rg, "n_live": len(live),
            "traj": traj, "wall_s": wall,
            "phi_eff": N / (8 * (np.sqrt(5/3) * rg) ** 3)}

if __name__ == "__main__":
    ns = [int(a) for a in sys.argv[1:]] or [0, 25, 50, 100]
    out = []
    print(f"{'N_bridge':>9}{'R_g 末':>9}{'phi_eff':>10}{'活桥':>6}{'墙钟s':>8}   R_g 轨迹（每 1e5 步）")
    for n in ns:
        r = run(n)
        out.append(r)
        tr = " ".join(f"{g:.1f}" for _, g, _ in r["traj"][::10])
        print(f"{n:9d}{r['rg_final']:9.2f}{r['phi_eff']:10.4f}{r['n_live']:6d}{r['wall_s']:8.0f}   {tr}")
    Path("probe_compact.json").write_text(json.dumps(out, indent=1))
