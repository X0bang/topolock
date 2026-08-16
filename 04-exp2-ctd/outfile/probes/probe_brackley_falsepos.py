#!/usr/bin/env python
"""Brackley 线的**验收第一条**：显式蛋白会不会制造假阳性穿越？

判据（措辞照 CLAUDE.md，别写成 "B_topo = 0"）：

    topo 段关掉 + 有蛋白  ->  **检出 0 次穿越**

topo 关时全链留在 type 1 的硬核 WCA 上，物理上不可能发生穿越，
所以检出任何一次都是检测器的假阳性。蛋白是 04 新引入的几何机制，
它有没有把两段 DNA 拉得太近、让 `passage.py` 的 CCD 判据误报，只能靠这条查。

🔴 **必须一起跑反向对照**（topo 开 + 同样的蛋白）：只看到第一行的 0
而不验证检测器还活着，那个 0 什么都不说明 —— 一个永远返回 0 的检测器
也能通过。这是 restraint 线当初立下的规矩，照抄。

跑法（lammps 环境）：
    "${LAMMPS_PY}" .../probe_brackley_falsepos.py
"""
from __future__ import annotations

import json
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "lib"))

from topolock import build_ring, driver, paths  # noqa: E402

N, M, EPS = 1000, 500, 3.0
N_EQUIL, PREP, PROD = 300_000, 500_000, 300_000
FF = paths.PROJECT_ROOT / "forcefield" / "ff_brackley2013.lam"

tmp = Path(tempfile.mkdtemp(prefix="brackley_fp_"))
print(f"tmp = {tmp}\nM={M} eps={EPS}  equil={N_EQUIL:,} prep={PREP:,} prod={PROD:,}\n")

ring = build_ring.build_plain_ring(N, tmp / "ring.data", seed=99)
data = build_ring.add_proteins(ring, tmp / "init.data", n_prot=M, seed=99)

rows = []
for topo_on in (False, True):
    tag = "topo_on" if topo_on else "topo_off"
    d = tmp / tag
    spec = driver.RunSpec(
        stage="exp2_ctd", tag=tag, data_file=data, n_beads=N, seed=99,
        ff_include=FF,
        prot_n=M, prot_eps=EPS, prot_cut=1.8,
        prot_eps_prep=6.0, prot_prep_steps=PREP,
        topo_enabled=topo_on, topo_placement="random",
        n_equil=N_EQUIL, n_prod=PROD, chunk=1000, dump_every=100_000,
        passage_every=10, passage_min_sep=3,
    )
    driver.run_simulation(spec, d, verbose=False)
    s = json.loads((d / "passage_summary.json").read_text())
    rows.append((tag, s["n_intervals"], s["n_events"]))
    print(f"  {tag:<9} 取样区间 {s['n_intervals']:>7,}   **检出穿越 {s['n_events']:>5}**")

off = next(r for r in rows if r[0] == "topo_off")
on = next(r for r in rows if r[0] == "topo_on")
ok = off[2] == 0 and on[2] > 0
print(f"\n验收第一条：{'✅ 通过' if ok else '❌ 未通过'}"
      f"   （topo off 检出 {off[2]}，必须为 0；topo on 检出 {on[2]}，必须 > 0）")
if not ok:
    print(f"（保留 {tmp} 供检查）")
else:
    shutil.rmtree(tmp, ignore_errors=True)
sys.exit(0 if ok else 1)
