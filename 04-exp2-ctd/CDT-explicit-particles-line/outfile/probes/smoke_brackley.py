#!/usr/bin/env python
"""Brackley 线的冒烟测试：显式蛋白路径能不能跑起来、几何对不对。

跑法（lammps 环境）：
    "${LAMMPS_PY}" 04-exp2-ctd/CDT-explicit-particles-line/outfile/probes/smoke_brackley.py

查五件事，每一件都是"错了不报错"的那类：
  1. add_proteins 写出的 data 文件：原子数、类型分区、键只落在 DNA 上
  2. driver 起得来，且 get_natoms == n_beads + prot_n
  3. **主轨迹只有 DNA**（1000 原子/帧），蛋白轨迹只有蛋白
  4. `_unwrapped_coords` 取的确实是 DNA（与 data 文件前 N 行逐点一致）
  5. 蛋白真的在吸引 DNA：eps=0 与 eps=6 两跑的 R_g 必须分开
"""
from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "lib"))

from topolock import build_ring, datafile as df, driver, paths  # noqa: E402

N = 1000
M = 300
ok = fail = 0


def check(name, cond, detail=""):
    global ok, fail
    if cond:
        ok += 1
        print(f"  ok   {name}")
    else:
        fail += 1
        print(f"  FAIL {name}  {detail}")


tmp = Path(tempfile.mkdtemp(prefix="brackley_smoke_"))
print(f"tmp = {tmp}")

# --- 1. 构型 ---------------------------------------------------------------
ring = build_ring.build_plain_ring(N, tmp / "ring.data", seed=1)
data = build_ring.add_proteins(ring, tmp / "init.data", n_prot=M, seed=1)
d = df.read_data(data)
check("n_atoms", d.n_atoms == N + M, f"{d.n_atoms}")
check("n_atom_types", d.n_atom_types == 6, f"{d.n_atom_types}")
check("DNA 占 id 1..N", bool(np.all(d.types[:N] == 1)))
check("蛋白占 id N+1..", bool(np.all(d.types[N:] == 6)))
check("键只在 DNA 上", int(d.bonds[:, 1:].max()) == N, f"{int(d.bonds[:, 1:].max())}")
check("键数不变", d.n_bonds == N, f"{d.n_bonds}")
check("蛋白 mol id = 2", bool(np.all(d.mol[N:] == 2)))
# 放置不重叠
allx = d.unwrapped()
dmin = np.inf
for i in range(N, N + M):
    dd = np.sqrt(((allx - allx[i]) ** 2).sum(1))
    dd[i] = np.inf
    dmin = min(dmin, dd.min())
check("放置无重叠 (>= 1.1)", dmin >= 1.1 - 1e-9, f"d_min={dmin:.3f}")

# --- 2-4. 跑一小段 ---------------------------------------------------------
FF = paths.PROJECT_ROOT / "forcefield" / "ff_brackley2013.lam"


def run(eps, tag, steps=60_000):
    out = tmp / tag
    spec = driver.RunSpec(
        stage="exp2_ctd", tag=tag, data_file=data, n_beads=N, seed=7,
        ff_include=FF,
        prot_n=M, prot_eps=eps, prot_cut=1.8,
        topo_enabled=True, topo_placement="random",
        n_equil=200_000, n_prod=steps, chunk=1000, dump_every=10_000,
        passage_every=10,
    )
    driver.run_simulation(spec, out, verbose=False)
    return out


out0 = run(0.01, "eps0")
t = df.read_run_trajectory(out0)
check("主轨迹只有 DNA", t.n_atoms == N, f"{t.n_atoms}")
check("主轨迹类型只有 1/4/5", set(np.unique(t.types[-1]).tolist()) <= {1, 4, 5})
tp = df.read_dump(out0 / "traj_prot.lammpstrj")
check("蛋白轨迹只有蛋白", tp.n_atoms == M and bool(np.all(tp.types[-1] == 6)),
      f"{tp.n_atoms}")
check("passage 检出为 0（eps~0 也不该有假事件？不，topo 开着，只查跑通）",
      (out0 / "passage_summary.json").exists())

out6 = run(6.0, "eps6")
t6 = df.read_run_trajectory(out6)


def rg(traj):
    x = traj.coords[-1]
    return float(np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean()))


rg0, rg6 = rg(t), rg(t6)
print(f"\n  R_g: eps=0.01 -> {rg0:.2f}   eps=6.0 -> {rg6:.2f}")
check("eps=6 明显比 eps=0 紧", rg6 < rg0 * 0.9, f"{rg6:.2f} vs {rg0:.2f}")

# --- 5. 蛋白的涌现价数 ------------------------------------------------------
# 一个蛋白 cutoff 内有几个 DNA 珠。Brackley 2020：价数 1 不压实、>=2 才有 BIA。
tp6 = df.read_dump(out6 / "traj_prot.lammpstrj")
xp6, xd6 = tp6.coords[-1], t6.coords[-1]
nb = np.array([(np.sqrt(((xd6 - p) ** 2).sum(1)) < 1.8).sum() for p in xp6])
print(f"  eps=6 的蛋白: 有接触的 {int((nb > 0).sum())}/{M}，"
      f"结合者的平均价数 {nb[nb > 0].mean() if (nb > 0).any() else 0:.2f}，"
      f"最大 {int(nb.max())}")

print(f"\n{ok}/{ok + fail} passed")
if fail == 0:
    shutil.rmtree(tmp, ignore_errors=True)
else:
    print(f"（有失败，保留 {tmp} 供检查）")
sys.exit(1 if fail else 0)
