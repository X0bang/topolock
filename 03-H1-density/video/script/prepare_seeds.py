#!/usr/bin/env python
"""从 C-fine 批次的末帧生成 B/C 两段动画的起始构型。

为什么不从头跑：那三个 run 已经压好笼子、已经跑过 1.6e7 步，画面里演的就是
`C-fine` 那些统计数字描述的同一个稳态。从 `Eq.5_1.N1000.data` 重来的话，前几百万步
都在退结瞬态里 —— 而那正是统计时当作 burn-in 丢掉的一段。

用法（lammps 或 md_analysis 环境都行，本脚本不 import lammps）：

    "${LAMMPS_PY}" 03-H1-density/video/script/prepare_seeds.py
    "${LAMMPS_PY}" 03-H1-density/video/script/prepare_seeds.py --batch C-fine --check-only

两条**必须**做的处理，漏掉任何一条都会静默出错：

1. **原子类型全部重置为 1。** 末帧带着当时的 type 4/5，而 driver 的 state=None
   路径调 `topo_segment.set_commands(..., recycle=False)` —— 那条路径只发
   `set atom lo*hi type 4`，**不清理旧的 4/5**。链上于是多出一段软核段和一段
   20 k_BT 段，要等两个周期后 `recycle=True` 才被吸收掉。另外残留的 type 4 会让
   `driver._plan_resume` 的段回读数出 100 个 bead 而不是 50 个，将来 --resume 直接炸。

2. **最近非键接触的硬断言。** 这是第 1 条的反作用，且是本脚本存在的主要理由：
   末帧是在 `pair_style soft`（A=2 k_BT）下产生的，topo 段可以深度互穿；改成
   type 1 之后同一对距离要按硬核 WCA 算，而 E(1-1) @ r=0.5 sigma = 16129 k_BT。
   初速度又是 0（`data_from_frame` 显式置 None，driver 只在 resume 的 frame 分支
   才发 `velocity all create`），能量全部转成一次爆发式加速 —— 轻则链"抽一下"
   （**静默**，画面看着只像热涨落偏大），重则 Bad FENE bond。

   实测 `topo_R16.09_rep00` 的 161 帧：最小非键间距 0.475 sigma，`< 0.95` 的帧占
   66.5%，`< 0.80` 占 24.8%。末帧碰巧干净是运气，不是设计。所以这里逐帧往前退，
   取第一个满足阈值的帧，并把用了第几帧记进 seed 的元数据。
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

# parents[0] = video/script, [1] = video, [2] = <stage>, [3] = <project>
_PROJECT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(_PROJECT / "lib"))

from topolock import datafile, paths  # noqa: E402

# 动画三段里需要起始构型的两段，共用同一批 run。
# key = seed 名字，value = (C-fine 里的 run tag, 笼子半径 or None)
SEED_RUNS: dict[str, tuple[str, float | None]] = {
    "phi000": ("topo_Rinf_rep00", None),
    "phi015": ("topo_R20.27_rep00", 20.27),
    "phi030": ("topo_R16.09_rep00", 16.09),
}

# 排除沿环相邻对之后，最近非键接触的下限。0.95 sigma 处 WCA 约 1.5 k_BT，
# 跟热能同量级，不会造成爆发式加速。（0.80 已经是 44 k_BT，0.50 是 16129。）
MIN_NONBONDED = 0.95

# 沿链间隔多少个键以内不算"非键接触"。键长 0.97，弯曲时次近邻可以到 1.5 左右，
# 隔 2 个键就已经是自由的了。
BOND_EXCLUDE = 2


def min_nonbonded_distance(xyz: np.ndarray, *, exclude: int = BOND_EXCLUDE) -> float:
    """闭环上排除沿链近邻之后的最近接触距离。

    用 cKDTree 做，N=1000 时一帧不到 10 ms。没有 scipy 的话退回全对距离矩阵
    （1000x1000 也就 8 MB，慢一点但结果一样）—— lammps 环境没有 scipy，
    而本脚本两个环境都要能跑。
    """
    n = len(xyz)
    idx = np.arange(n)
    try:
        from scipy.spatial import cKDTree

        tree = cKDTree(xyz)
        pairs = tree.query_pairs(r=2.0, output_type="ndarray")
        if len(pairs) == 0:
            return float("inf")
        i, j = pairs[:, 0], pairs[:, 1]
    except ImportError:
        d2 = ((xyz[:, None, :] - xyz[None, :, :]) ** 2).sum(-1)
        i, j = np.triu_indices(n, k=1)
        keep = d2[i, j] < 4.0
        i, j = i[keep], j[keep]
        if len(i) == 0:
            return float("inf")

    # 闭环上的沿链间隔：min(|i-j|, n-|i-j|)
    sep = np.abs(i - j)
    sep = np.minimum(sep, n - sep)
    free = sep > exclude
    if not free.any():
        return float("inf")
    d = np.linalg.norm(xyz[i[free]] - xyz[j[free]], axis=1)
    del idx
    return float(d.min())


def pick_frame(traj, *, threshold: float = MIN_NONBONDED,
               max_back: int = 40) -> tuple[int, float]:
    """从末帧往前找第一个非键接触达标的帧。返回 (帧下标, 该帧的最近非键距离)。"""
    n = len(traj.steps)
    for back in range(min(max_back, n)):
        k = n - 1 - back
        d = min_nonbonded_distance(traj.coords[k])
        if d >= threshold:
            return k, d
    raise RuntimeError(
        f"none of the last {min(max_back, n)} frames has a minimum non-bonded "
        f"contact >= {threshold} sigma. Resetting all atom types to 1 would put "
        "the chain deep in the WCA core and the first timestep would blow up. "
        "Either lower the threshold deliberately or push the chain apart with a "
        "short `fix nve/limit` run first."
    )


def build_seed(run_dir: Path, out_file: Path, *, radius: float | None,
               threshold: float = MIN_NONBONDED) -> dict:
    """从一个 run 的轨迹生成 seed data 文件，返回元数据。"""
    template = datafile.read_data(paths.TOPO2_INIT_DIR / "Eq.5_1.N1000.data")
    traj = datafile.read_run_trajectory(run_dir)
    k, dmin = pick_frame(traj, threshold=threshold)

    df = datafile.data_from_frame(template, traj, k)
    # ⚠️ 这一句不能省，理由见模块 docstring 第 1 条。
    df = replace(df, types=np.ones_like(df.types))

    xu = traj.coords[k]
    meta = {
        "source_run": paths.rel(run_dir),
        "frame_index": int(k),
        "frame_from_end": int(len(traj.steps) - 1 - k),
        "source_step": int(traj.steps[k]),
        "min_nonbonded": dmin,
        "min_nonbonded_threshold": threshold,
        "types_reset_to": 1,
        "sphere_radius": radius,
        "max_r_from_origin": float(np.linalg.norm(xu, axis=1).max()),
        "rg": float(np.sqrt(((xu - xu.mean(0)) ** 2).sum(-1).mean())),
    }

    # 笼子固定在原点，而 compress_steps=0 时 driver 不会 displace_atoms 到质心。
    # `fix wall/region ... side in` 见到球外的原子就直接 ERROR，所以这里先验。
    if radius is not None:
        if meta["max_r_from_origin"] >= radius:
            raise RuntimeError(
                f"{run_dir.name}: frame {k} reaches |r| = "
                f"{meta['max_r_from_origin']:.2f} from the origin but the cage is "
                f"R = {radius}. `fix wall/region ... side in` errors out on any atom "
                "outside the region, and with compress_steps=0 the driver never "
                "re-centres the chain."
            )

    out_file.parent.mkdir(parents=True, exist_ok=True)
    datafile.write_data(df, out_file)
    return meta


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default="C-fine",
                    help="从哪个批次的 run 取末帧（默认 C-fine）")
    ap.add_argument("--out", default=None,
                    help="seed 输出目录（默认 <stage>/video/outfile/seeds）")
    ap.add_argument("--threshold", type=float, default=MIN_NONBONDED,
                    help=f"最近非键接触下限，sigma（默认 {MIN_NONBONDED}）")
    ap.add_argument("--check-only", action="store_true",
                    help="只报告每个 run 各帧的接触距离，不写文件")
    args = ap.parse_args()

    video_dir = Path(__file__).resolve().parents[1]
    batch_dir = paths.outfile_dir("h1_density") / args.batch
    out_dir = Path(args.out) if args.out else video_dir / "outfile" / "seeds"

    if not batch_dir.is_dir():
        print(f"batch not found: {paths.rel(batch_dir)}", file=sys.stderr)
        return 1

    metas: dict[str, dict] = {}
    for name, (tag, radius) in SEED_RUNS.items():
        run_dir = batch_dir / tag
        if not run_dir.is_dir():
            print(f"run not found: {paths.rel(run_dir)}", file=sys.stderr)
            return 1

        if args.check_only:
            traj = datafile.read_run_trajectory(run_dir)
            ds = [min_nonbonded_distance(traj.coords[len(traj.steps) - 1 - b])
                  for b in range(min(10, len(traj.steps)))]
            ok = sum(d >= args.threshold for d in ds)
            print(f"{name:8s} {tag:20s} last-10-frames min-nonbonded: "
                  f"{' '.join(f'{d:.3f}' for d in ds)}  -> {ok}/10 pass")
            continue

        meta = build_seed(run_dir, out_dir / f"{name}.data",
                          radius=radius, threshold=args.threshold)
        metas[name] = meta
        print(f"{name:8s} <- {tag:20s} frame -{meta['frame_from_end']} "
              f"(step {meta['source_step']})  min-nonbonded {meta['min_nonbonded']:.3f}  "
              f"max|r| {meta['max_r_from_origin']:.2f}  Rg {meta['rg']:.2f}")

    if not args.check_only:
        (out_dir / "seeds.json").write_text(
            json.dumps(metas, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"\nwrote {len(metas)} seeds + seeds.json to {paths.rel(out_dir)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
