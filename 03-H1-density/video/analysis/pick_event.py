#!/usr/bin/env python
"""从 B 段的 run 里挑一次适合做特写的穿越事件。

用法（分析环境）：

    "${ANALYSIS_PY}" 03-H1-density/video/analysis/pick_event.py
    "${ANALYSIS_PY}" 03-H1-density/video/analysis/pick_event.py --list

输出 `outfile/B-passage/chosen_event.json`，供渲染脚本读取。

四条判据（video_plan.md §3 B）。前三条是画面质量，第四条是**必须**的：

1. **孤立**：事件前后各 `--window` 帧内该 run 没有别的穿越。两次穿越挤在一个镜头里
   看不出哪次是哪次。
2. **不成对**：`passage_log` 里同一对 (i, j) 相邻两条、sign 相反的记录是同一次穿越
   在边界上来回抖（实测 φ=0.03 的 run 里 980/990 与 990/1000 就是一对）。
   这种要么整体取、要么跳过，不能只取其中一条当"一次穿越"。
3. **姿态**：穿越时 bead i 与 j 的连线不能太贴近镜头轴，否则正对着看什么都看不见。
   这里只输出几何量，镜头方向由渲染脚本按"穿越平面的法向"反推，见下。
4. 🔴 **topo 段在窗口内不许跳。** `topo_rate=0.1`、`chunk=1000`，±2000 步 = 4 个周期，
   窗口内至少跳一次的概率 1−0.9⁴ ≈ 34%。跳跃时橙色段整体瞬移、旧段同时变深红，
   画面上像是"链自己在变色"，把"一次穿越"的叙事彻底搅乱。

关于镜头方向：穿越是"一段链扫过的面被另一段刺穿"。最好的视角是**沿该面内**看，
即视线垂直于 (j 段的切向 x 穿越位移) 这个法向。所以这里顺带输出：
  - `seg_i_tangent`：bead i 附近的链切向
  - `seg_j_tangent`：bead j 附近的链切向
  - `crossing_point`：两段最接近处的中点，镜头的 look-at 目标
渲染脚本把相机放在 `normalize(cross(tangent_i, tangent_j))` 方向上，
两股链就一横一竖摆在画面里，穿越动作正对观众。
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

# parents[0] = video/analysis, [1] = video, [2] = <stage>, [3] = <project>
_PROJECT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(_PROJECT / "lib"))

from topolock import datafile, paths  # noqa: E402

DEFAULT_WINDOW = 200          # 事件前后各取多少帧（dump_every=10 -> ±2000 步）
TANGENT_HALF = 5              # 算切向时沿链各取多少个 bead


def _pair_key(ev) -> tuple[int, int]:
    return (int(min(ev["i"], ev["j"])), int(max(ev["i"], ev["j"])))


def _group_pairs(log: np.ndarray) -> list[list[int]]:
    """把 passage_log 里"同一对 bead、时间相邻、sign 相反"的记录归成一组。

    这些是同一次穿越在检测边界上来回抖出来的（980->990 sign=+1，
    990->1000 sign=-1），当成两次独立事件会把 B 段的镜头切在半路上。
    """
    groups: list[list[int]] = []
    used = set()
    for a in range(len(log)):
        if a in used:
            continue
        grp = [a]
        used.add(a)
        for b in range(a + 1, len(log)):
            if b in used:
                continue
            if _pair_key(log[b]) != _pair_key(log[a]):
                continue
            # 时间上必须紧邻（一个取样间隔之内）
            if int(log[b]["step_prev"]) - int(log[grp[-1]]["step_curr"]) > 0:
                break
            grp.append(b)
            used.add(b)
        groups.append(grp)
    return groups


def _tangent(coords: np.ndarray, k: int, half: int = TANGENT_HALF) -> np.ndarray:
    """bead k 处的链切向。闭环，所以下标取模。"""
    n = len(coords)
    a, b = coords[(k - half) % n], coords[(k + half) % n]
    v = b - a
    nv = np.linalg.norm(v)
    return v / nv if nv > 0 else np.array([0.0, 0.0, 1.0])


def analyse(run_dir: Path, *, window: int) -> list[dict]:
    """列出所有候选事件并逐条打分。"""
    log = datafile.read_run_passage_log(run_dir)
    if len(log) == 0:
        raise RuntimeError(f"{paths.rel(run_dir)}: no passage events recorded")
    topo = datafile.read_run_topo_log(run_dir)
    traj = datafile.read_run_trajectory(run_dir)
    step_of_frame = {int(s): k for k, s in enumerate(traj.steps)}
    dump_every = int(traj.steps[1] - traj.steps[0]) if len(traj.steps) > 1 else 1
    half_steps = window * dump_every

    groups = _group_pairs(log)
    out: list[dict] = []
    for grp in groups:
        first, last = log[grp[0]], log[grp[-1]]
        s0, s1 = int(first["step_prev"]), int(last["step_curr"])
        centre = (s0 + s1) // 2

        lo, hi = centre - half_steps, centre + half_steps
        # 判据 1：窗口内不许有别的组
        others = [g for g in groups if g is not grp
                  and lo <= int(log[g[0]]["step_prev"]) <= hi]
        # 判据 4：窗口内 topo 段不许跳
        in_win = topo[(topo["step"] >= lo) & (topo["step"] <= hi)]
        moved = int(in_win["moved"].sum())

        # 姿态：取事件发生那一帧的两段切向
        frame = step_of_frame.get(s1)
        geom: dict = {}
        if frame is not None:
            xyz = traj.coords[frame]
            i, j = int(first["i"]), int(first["j"])
            ti, tj = _tangent(xyz, i), _tangent(xyz, j)
            cross = np.cross(ti, tj)
            ncross = float(np.linalg.norm(cross))
            geom = {
                "frame": frame,
                "crossing_point": ((xyz[i] + xyz[j]) / 2).tolist(),
                "seg_i_tangent": ti.tolist(),
                "seg_j_tangent": tj.tolist(),
                # 两段切向的夹角正弦。接近 0 表示两股链几乎平行 ——
                # 那种构型下"穿过去"在任何视角都看不清楚。
                "tangent_sin": ncross,
                "camera_dir": (cross / ncross).tolist() if ncross > 1e-6 else None,
                "separation": float(np.linalg.norm(xyz[i] - xyz[j])),
            }

        out.append({
            "records": [int(g) for g in grp],
            "n_records": len(grp),
            "step_first": s0,
            "step_last": s1,
            "centre_step": centre,
            "i": int(first["i"]),
            "j": int(first["j"]),
            "signs": [int(log[g]["sign"]) for g in grp],
            "isolated": len(others) == 0,
            "n_other_events_in_window": len(others),
            "topo_moves_in_window": moved,
            "window_steps": [lo, hi],
            "ok": len(others) == 0 and moved == 0 and geom.get("tangent_sin", 0) > 0.5,
            **geom,
        })
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", default=None, help="run 目录（默认 video/outfile/B-passage）")
    ap.add_argument("--window", type=int, default=DEFAULT_WINDOW,
                    help=f"事件前后各取多少帧（默认 {DEFAULT_WINDOW}）")
    ap.add_argument("--list", action="store_true", help="列出全部候选，不写文件")
    args = ap.parse_args()

    video_dir = Path(__file__).resolve().parents[1]
    run_dir = Path(args.run) if args.run else video_dir / "outfile" / "B-passage"
    cands = analyse(run_dir, window=args.window)

    good = [c for c in cands if c["ok"]]
    print(f"{len(cands)} passage groups, {len(good)} pass all four criteria\n")
    print(f"{'step':>8s} {'i':>5s} {'j':>5s} {'recs':>4s} {'isol':>5s} "
          f"{'moves':>5s} {'sin':>5s} {'sep':>5s}  ok")
    for c in cands:
        print(f"{c['centre_step']:>8d} {c['i']:>5d} {c['j']:>5d} {c['n_records']:>4d} "
              f"{str(c['isolated']):>5s} {c['topo_moves_in_window']:>5d} "
              f"{c.get('tangent_sin', float('nan')):>5.2f} "
              f"{c.get('separation', float('nan')):>5.2f}  "
              f"{'YES' if c['ok'] else ''}")

    if args.list:
        return 0
    if not good:
        print("\nno event passes all four criteria. Either widen the run "
              "(more steps -> more events) or relax --window.", file=sys.stderr)
        return 1

    # 在合格的里面挑两段切向最接近垂直的那个：穿越动作在画面上最舒展。
    best = max(good, key=lambda c: c["tangent_sin"])
    out = run_dir / "chosen_event.json"
    out.write_text(json.dumps(best, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nchose step {best['centre_step']} (beads {best['i']}/{best['j']}, "
          f"tangent_sin {best['tangent_sin']:.2f}) -> {paths.rel(out)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
