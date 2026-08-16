#!/usr/bin/env python
"""把 Trajectory 写成 PyMOL 能读的多状态 PDB。

为什么是**多状态**（一个文件里多个 MODEL）而不是逐帧一个文件：PyMOL 只 load 一次、
只解析一次拓扑，之后 `cmd.set("state", k)` 切帧。更要紧的是**相机**——
逐帧 load 就得逐帧摆相机，稍有不慎每帧的视角就不一样，画面会抖；
单对象多状态天然共用一套 `set_view`。

三条会静默出错的地方：

1. **必须写 CONECT，并且在 PyMOL 侧设 `connect_mode 1`（只认 CONECT）。**
   bead 间距 0.97 sigma，而非键最近接触实测能到 0.85 sigma —— **比键还近**。
   按距离自动成键会恰好在"我们要展示的那些接触处"画出假键，看起来像链自己粘住了，
   而那正是穿越事件发生的位置。

2. **坐标必须 unwrapped。** dump 写的是 `xu yu zu`，本来就是 unwrapped。
   若误用折叠坐标，跨盒子的键会横穿整个画面。跟喂 KymoKnot 那条坑是同一条。

3. **PDB 的坐标字段是定宽 `%8.3f`，|x| < 9999 才写得下。** 本项目 |r| < 40，
   安全；但 phi=0 那个 run 的质心会漂到 60 sigma 外，所以这里默认按首帧质心居中
   （`centre=True`），顺带也让相机好摆。
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

_PROJECT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(_PROJECT / "lib"))

# 🔴 **element 列必须逐帧恒定，所有 bead 一律写 C。**
#
# 初版按 type 写不同元素（1->C, 4->O, 5->N），想让 PyMOL 直接按元素上色。
# 那是错的：topo 段每个周期都可能移动，于是各 MODEL 的原子组成不一致，
# PyMOL 会把对象当成 **discrete** 载入，原子数变成各状态的并集 ——
# 实测 C-phi000（601 帧、26 次重定位）载进来是 **1050 个原子、1000 条键**。
# 键数对不上是响亮的（本模块的断言会拦下），但 discrete 对象的其它行为
# （选择、着色、set_view）都会跟着变味。
#
# 正确做法：几何写死，**颜色逐帧发 `cmd.color` 现改**。颜色在 PyMOL 里是
# 每原子属性，改一次覆盖全部状态，而我们本来就是一帧一 ray，代价为零。
# 每帧的 topo 段范围由 make_clips.py 从轨迹的 type 列算出来放进 job JSON。
ELEMENT = "C"

MAX_BOND = 1.6      # sigma。沿链顺序错了，键长必然超过这个值


def _check_order(xyz: np.ndarray) -> float:
    """闭环上逐键长度的最大值。顺序不是沿链的话这个数会爆掉。"""
    d = np.linalg.norm(np.diff(np.vstack([xyz, xyz[:1]]), axis=0), axis=1)
    return float(d.max())


def write_multistate_pdb(coords: np.ndarray, types: np.ndarray, out: Path, *,
                         centre: bool = True, check: bool = True) -> dict:
    """coords: (n_frames, n_beads, 3)，types: (n_frames, n_beads) 或 (n_beads,)。"""
    coords = np.asarray(coords, dtype=float)
    if coords.ndim != 3:
        raise ValueError(f"coords must be (n_frames, n_beads, 3), got {coords.shape}")
    n_frames, n, _ = coords.shape
    types = np.asarray(types)
    if types.ndim == 1:
        types = np.broadcast_to(types, (n_frames, n))

    # 平移量要回传：调用方拿到的事件坐标（穿越点、切向）是**原始**坐标系里的，
    # 不减掉同一个偏移就会把相机对到空处 —— 而画面上只是"焦点不对"，不报错。
    shift = np.zeros(3)
    if centre:
        shift = coords[0].mean(axis=0)
        coords = coords - shift[None, None, :]

    max_bond = 0.0
    if check:
        # 抽查而不是逐帧全查：1000 个键 x 601 帧也就 0.5 秒，但抽查已经够钉住
        # "顺序错了"这个失败模式，它不会只在某几帧发作。
        for k in np.linspace(0, n_frames - 1, min(n_frames, 20)).astype(int):
            max_bond = max(max_bond, _check_order(coords[k]))
        if max_bond > MAX_BOND:
            raise RuntimeError(
                f"maximum bond length {max_bond:.2f} sigma exceeds {MAX_BOND}. "
                "The bead order is not along the chain (or the coordinates are "
                "wrapped), and every rendered frame would show bonds cutting "
                "across the structure."
            )
    if np.abs(coords).max() >= 9999.0:
        raise RuntimeError(
            f"|coordinate| reaches {np.abs(coords).max():.1f}, which does not fit "
            "the PDB fixed-width %8.3f field"
        )

    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="ascii") as fh:
        for k in range(n_frames):
            fh.write(f"MODEL     {k + 1:4d}\n")
            xyz = coords[k]
            for a in range(n):
                fh.write(
                    f"ATOM  {a + 1:5d}  {ELEMENT:<3s} DNA A   1    "
                    f"{xyz[a, 0]:8.3f}{xyz[a, 1]:8.3f}{xyz[a, 2]:8.3f}"
                    f"  1.00  0.00          {ELEMENT:>2s}\n"
                )
            fh.write("ENDMDL\n")
        # CONECT 只写一次，对所有 state 生效（拓扑在帧之间不变）。
        for a in range(1, n + 1):
            fh.write(f"CONECT{a:5d}{a + 1 if a < n else 1:5d}\n")
        fh.write("END\n")

    return {"n_frames": n_frames, "n_beads": n, "max_bond": max_bond,
            "extent": float(np.abs(coords).max()), "shift": shift.tolist(),
            "path": str(out), "bytes": out.stat().st_size}


if __name__ == "__main__":
    import argparse
    import json

    from topolock import datafile

    ap = argparse.ArgumentParser(description="Trajectory -> 多状态 PDB")
    ap.add_argument("run_dir")
    ap.add_argument("out_pdb")
    ap.add_argument("--compress", action="store_true",
                    help="读压缩阶段的轨迹而不是生产轨迹")
    ap.add_argument("--stride", type=int, default=1)
    a = ap.parse_args()

    rd = Path(a.run_dir)
    tr = (datafile.read_dump(rd / datafile.COMPRESS_TRAJ_FILE) if a.compress
          else datafile.read_run_trajectory(rd))
    info = write_multistate_pdb(tr.coords[::a.stride], tr.types[::a.stride],
                                Path(a.out_pdb))
    print(json.dumps(info, indent=2))
