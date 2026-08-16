#!/usr/bin/env python
"""零机时检验：**打上结的那一刻 `R_g` 会不会收缩？**

来历：结型与链尺寸是耦合的（打结的环比无结的更紧凑）。这条耦合先前被用来
排除一个解释（"穿越在净解结 -> 团胀开"），但它反过来给出一个**可检验的预言**，
而且检验它**不需要新跑 MD** —— 轨迹和结型标签都已经在盘上。

若能看到，那是一条**独立于 `B_topo`** 的证据：穿越确实在改变构象状态，
而不只是在改变一个拓扑标签。

🔴 为什么必须用 `passage_frames.f32` 而不是 `traj.lammpstrj`：
主轨迹的取样间隔是 `dump_every` = 10^5 步，而 `knot_labels.tsv` 是**事件级**
（穿越前后各一帧，间隔 10 步）。拿 10^5 的轨迹去对 10^1 的标签，
"打结那一刻"会被抹掉五个数量级 —— 什么都看不见，而且不报错。
`passage_frames` 存的正是事件相邻构型，两者**步数逐一对齐**。

配对方式：对每一次 **UN -> 有结** 的转变，取转变**前**那一帧与**后**那一帧的
`R_g`，做配对比较（同一条链、相隔 10 步，所以热涨落几乎完全抵消）。
反过来的 **有结 -> UN** 一并统计，作为对称性检查 —— 若打结让链收缩，
解结就该让链舒张，两个方向的符号必须相反。**只看一个方向说明不了因果。**

跑法（分析环境）：
    "${ANALYSIS_PY}" .../probe_rg_at_knot.py --batch P-pilot
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "lib"))

from topolock import datafile as df, driver, knot_typing as kt, paths  # noqa: E402

STAGE = "exp2_ctd"


def rg(x: np.ndarray) -> float:
    return float(np.sqrt(((x - x.mean(0)) ** 2).sum(1).mean()))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", default="")
    a = ap.parse_args()
    bdir = paths.batch_dir(STAGE, a.batch or paths.latest_batch(STAGE))
    print(f"批次: {paths.rel(bdir)}")

    cells: dict[tuple, dict] = {}
    for run in sorted(p for p in bdir.iterdir() if (p / "spec.json").is_file()):
        spec = json.loads((run / "spec.json").read_text())
        if not spec.get("topo_enabled", True):
            continue
        if not (run / "knot_labels.tsv").exists():
            continue
        labels = kt.knot_labels(run, force=False)
        if len(labels) < 4:
            continue
        try:
            steps, coords = df.read_run_passage_frames(run)
        except (OSError, ValueError) as e:
            print(f"  跳过 {run.name}: {e}")
            continue
        # 步 -> R_g。passage_frames 与 knot_labels 是同一批帧，按步号对齐。
        rgs = {int(s): rg(coords[k]) for k, s in enumerate(steps)}

        ax = driver.run_axes(spec)
        key = (ax["line"], ax["a1"], ax["a2"])
        c = cells.setdefault(key, {"knot": [], "unknot": [], "runs": 0,
                                   "a1n": ax["a1_name"], "a2n": ax["a2_name"]})
        c["runs"] += 1

        ss = sorted(labels)
        for s_prev, s_curr in zip(ss, ss[1:]):
            if s_prev not in rgs or s_curr not in rgs:
                continue
            # 只取相邻的事件帧对（间隔 = passage_every），别跨过大段时间
            if s_curr - s_prev > 100:
                continue
            was_un = labels[s_prev] in ("UN", "0_1")
            is_un = labels[s_curr] in ("UN", "0_1")
            d = rgs[s_curr] - rgs[s_prev]
            if was_un and not is_un:
                c["knot"].append(d)
            elif is_un and not was_un:
                c["unknot"].append(d)

    if not cells:
        print("没有可用的 run（要先跑过 first_passage.py 生成 knot_labels.tsv）")
        return 1

    k0 = next(iter(cells))
    a1n, a2n = cells[k0]["a1n"], cells[k0]["a2n"]
    print(f"\n{a1n:>9}{a2n:>8}{'run':>5}"
          f"{'n(打结)':>9}{'ΔR_g 打结':>12}{'n(解结)':>9}{'ΔR_g 解结':>12}{'判读':>10}")
    print("-" * 78)
    out = []
    for key in sorted(cells, key=lambda k: (k[1], k[2])):
        c = cells[key]
        kn, un = np.array(c["knot"]), np.array(c["unknot"])
        mk = kn.mean() if kn.size else np.nan
        mu = un.mean() if un.size else np.nan
        # 判读要求**两个方向符号相反**，只看一个方向说明不了因果
        verdict = "—"
        if kn.size > 5 and un.size > 5:
            verdict = "✅ 反号" if (mk < 0 < mu) else ("❌ 同号" if mk * mu > 0 else "—")
        print(f"{key[1]:>9}{key[2]:>8.3g}{c['runs']:>5}"
              f"{kn.size:>9}{mk:>12.4f}{un.size:>9}{mu:>12.4f}{verdict:>10}")
        out.append({"a1": key[1], "a2": key[2], "n_runs": c["runs"],
                    "n_knot": int(kn.size), "d_rg_knot": float(mk),
                    "n_unknot": int(un.size), "d_rg_unknot": float(mu),
                    "verdict": verdict})

    print("\n判读：**要求两个方向符号相反** —— 打结让链收缩（ΔR_g < 0）、"
          "解结让链舒张（ΔR_g > 0）。")
    print("只看打结那一列是负的说不了因果：任何让 R_g 下降的过程都会顺带"
          "提高打结概率，那是反向的因果。")
    print("⚠️ 相邻事件帧只隔 10 步，单次穿越对 R_g（约 10-25 σ）的影响是 10^-2 σ 量级，"
          "所以看的是**均值的符号与显著性**，不是单次的大小。")
    # =======================================================================
    # 第二问：**平衡版** —— 有结的构型是不是本来就比无结的更紧凑？
    # =======================================================================
    # 🔴 上面那个"瞬时版"其实问不出东西，理由是物理的不是统计的：
    # 相邻事件帧只隔 10 步，而 R_g 的弛豫时标是 10^4-10^5 步 —— 差四个数量级。
    # 一次穿越改的是拓扑，链的尺寸要过好几个弛豫时间才跟上。
    # 所以正确的问法不是"打结那一瞬 R_g 动没动"，而是
    # **"标着有结的那些帧，R_g 是不是系统性地小于标着无结的帧"**。
    #
    # 用主轨迹（dump_every = 10^5，远大于弛豫时标，帧间近似独立）+ traj_labels，
    # 并且**在同一条 run 内部配对** —— 跨 run 比会把副本之间的构型差异
    # （种子、制备落点）全算进来，那是最大的混杂项。
    print("\n" + "=" * 78)
    print("平衡版：有结帧 vs 无结帧的 R_g（**同一条 run 内**配对，跨 run 不可比）")
    print("=" * 78)
    eq: dict[tuple, list] = {}
    for run in sorted(p for p in bdir.iterdir() if (p / "spec.json").is_file()):
        spec = json.loads((run / "spec.json").read_text())
        if not spec.get("topo_enabled", True) or not (run / "traj_labels.tsv").exists():
            continue
        lab = {}
        for line in (run / "traj_labels.tsv").read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            s, v = line.split("\t")
            lab[int(s)] = v
        traj = df.read_run_trajectory(run)
        knot, un = [], []
        for k, s in enumerate(traj.steps):
            v = lab.get(int(s))
            if v is None:
                continue
            (un if v in ("UN", "0_1") else knot).append(rg(traj.coords[k]))
        if len(knot) < 3 or len(un) < 3:
            continue                     # 这条 run 没有两种状态，配不了对
        ax = driver.run_axes(spec)
        eq.setdefault((ax["a1"], ax["a2"]), []).append(
            (run.name, np.mean(knot), np.mean(un), len(knot), len(un)))

    if not eq:
        print("没有一条 run 同时有 >=3 帧有结和 >=3 帧无结 —— 配不了对。")
        print("这本身是个结果：体系要么全程打结、要么全程无结，")
        print("那正是 φ 过高（P_knot 饱和到 1）或过低的表现。")
    else:
        print(f"\n{a1n:>9}{a2n:>8}{'run':>5}{'R_g|有结':>11}{'R_g|无结':>11}"
              f"{'Δ':>9}{'一致':>7}")
        print("-" * 62)
        for key in sorted(eq):
            g = eq[key]
            d = np.array([x[1] - x[2] for x in g])
            same = int((d < 0).sum())
            print(f"{key[0]:>9}{key[1]:>8.3g}{len(g):>5}"
                  f"{np.mean([x[1] for x in g]):>11.3f}"
                  f"{np.mean([x[2] for x in g]):>11.3f}{d.mean():>9.3f}"
                  f"{same:>4}/{len(g)}")
            out.append({"kind": "equilibrium", "a1": key[0], "a2": key[1],
                        "n_runs": len(g), "d_rg": float(d.mean()),
                        "n_negative": same})
        print("\n预言是 Δ < 0（有结更紧凑）。'一致'列 = 有几条 run 的 Δ 是负的 —— "
              "看**符号在 run 之间稳不稳**，比看均值大小重要。")

    p = Path(__file__).resolve().parent / "rg_at_knot.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n写出: {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
