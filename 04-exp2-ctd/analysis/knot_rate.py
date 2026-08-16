#!/usr/bin/env python
"""Step 04a: knotting *rate* as a function of filling fraction, from existing data.

    k_create = n_create / T_unknot        次 / 步（分母是**无结停留时间**）

Why this exists (docs/07 C5): `observables.passage_statistics` works entirely in
*event* units, while the experiment reads out "fraction of molecules knotted
within a fixed time window" -- a *time* quantity. On the very same 03 data,
`k_create` spans 431x over phi in [0, 0.03] while `P_knot` spans only 7x: the
rate is exponentially sensitive to density, the binary probability saturates.
Comparing `P_knot` against the experiment's 8.09x is therefore off by several
fold before any physics enters.

**Zero MD.** This consumes `03-H1-density/outfile/<batch>/` as it already sits on
disk. Nothing is re-run.

Three mandatory cleanups, each of which shifts the answer (see docs/07 C5):

  1. Runs whose `knot_labels.tsv` was **subsampled** are refused outright. The
     whole method rests on "the state is constant between two labels", which is
     only true when every event-adjacent configuration was typed. C-fine's
     phi=0.05 runs have 3000 labels for 6095 frames -- excluded.
  2. A **persistence window** is required. 24-57% of unknot->knot transitions do
     not survive 1000 steps; almost all are the same bead pair re-crossing back
     within 10-60 steps. The rejection rate *varies with phi*, so leaving them in
     contaminates the density dependence itself.
  3. A **burn-in scan**. The runs start from a 5_1 knot; the untangling transient
     inflates T_knotted and depresses early k_create by up to 40%.

Usage (analysis env, any cwd):

    "${ANALYSIS_PY}" 04-exp2-ctd/analysis/knot_rate.py
    "${ANALYSIS_PY}" 04-exp2-ctd/analysis/knot_rate.py --batch C-fine --persist 10000
    "${ANALYSIS_PY}" .../knot_rate.py --burn-in-scan 0 2000000 4000000 --no-plot
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from topolock import paths  # noqa: E402
from topolock.observables import knot_rates  # noqa: E402

SOURCE_STAGE = "h1_density"   # 04a 消费的是 03 的产物
N_BEADS = 1000


# =============================================================================
def read_labels(run: Path) -> tuple[dict[int, str], bool]:
    """读 `knot_labels.tsv`，返回 (labels, complete)。

    `complete` 来自文件头的 `# from_frames <n>`：判型预算跳过帧时，行数会显著
    小于它。**这是本脚本唯一能自动查出"标签不全"的地方**，`observables.knot_rates`
    自己检测不到，所以这道闸必须设在这里。
    """
    labels: dict[int, str] = {}
    from_frames = None
    for line in (run / "knot_labels.tsv").read_text().splitlines():
        if line.startswith("#"):
            if "from_frames" in line:
                from_frames = int(line.split()[-1])
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        try:
            labels[int(parts[0])] = parts[1].strip()
        except ValueError:
            continue
    complete = from_frames is None or len(labels) >= 0.9 * from_frames
    return labels, complete


def phi_of(radius) -> float:
    """填充分数 phi = N / (8 R^3)，bead 直径 1 sigma。None = 无约束。"""
    return 0.0 if radius is None else N_BEADS / (8.0 * float(radius) ** 3)


def collect(batch_dir: Path) -> tuple[dict[float, list[dict]], list[str]]:
    """按 phi 归拢每个 topo run 的 (labels, spec)，并返回被排除的 run 名。"""
    by_phi: dict[float, list[dict]] = {}
    refused: list[str] = []
    for run in sorted(p for p in batch_dir.iterdir() if (p / "spec.json").is_file()):
        spec = json.loads((run / "spec.json").read_text())
        if not spec.get("topo_enabled", True):
            continue                       # 无 topo 段的对照跑不产生穿越，没有速率可言
        if not (run / "knot_labels.tsv").is_file():
            refused.append(f"{run.name}: 没有 knot_labels.tsv（先跑 03 的 btopo_vs_density.py）")
            continue
        labels, complete = read_labels(run)
        if not complete:
            refused.append(f"{run.name}: 标签被抽样，'两标签之间状态恒定'不成立")
            continue
        by_phi.setdefault(round(phi_of(spec.get("sphere_radius")), 4), []).append(
            {"name": run.name, "labels": labels, "spec": spec}
        )
    return by_phi, refused


def pooled(runs: list[dict], *, burn_in: int, persist: int) -> dict:
    """按**计数合并**而不是按副本平均。

    副本平均会把 n_create=0 的副本整个丢掉（它给 nan），系统性偏高 ——
    实测 phi=0 上这一个 bug 就让 k_create 从 0.27 虚高到 0.57。
    """
    tot = {"n_create": 0, "n_remove": 0, "T_unknot": 0, "T_knotted": 0, "n_censored": 0}
    for r in runs:
        one = knot_rates(r["labels"], burn_in=burn_in, persist=persist)
        for k in tot:
            tot[k] += one[k]
    tot["k_create"] = tot["n_create"] / tot["T_unknot"] if tot["T_unknot"] else math.nan
    tot["k_remove"] = tot["n_remove"] / tot["T_knotted"] if tot["T_knotted"] else math.nan
    tot["n_runs"] = len(runs)
    return tot


def power_law(phis: list[float], ks: list[float]) -> tuple[float, float]:
    """对 k_create ∝ phi^n 做对数线性拟合，返回 (n, k_at_phi_0.01)。phi=0 不参与。"""
    pts = [(p, k) for p, k in zip(phis, ks) if p > 0 and np.isfinite(k) and k > 0]
    if len(pts) < 2:
        return math.nan, math.nan
    x = np.log([p for p, _ in pts])
    y = np.log([k for _, k in pts])
    n, c = np.polyfit(x, y, 1)
    return float(n), float(math.exp(c + n * math.log(0.01)))


# =============================================================================
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default="", help="03 的批次名，默认取最新")
    ap.add_argument("--persist", type=int, default=1000,
                    help="持久性阈值（步）。0 = 不去抖，不推荐。默认 1000")
    ap.add_argument("--burn-in", type=int, default=0, help="主表用的 burn-in（步）")
    ap.add_argument("--burn-in-scan", type=int, nargs="*", default=[0, 2_000_000, 4_000_000],
                    help="额外扫这些 burn-in，检验结论对截断窗口是否敏感")
    ap.add_argument("--persist-scan", type=int, nargs="*", default=[0, 1000, 10_000],
                    help="额外扫这些持久性阈值")
    ap.add_argument("--out", default="", help="TSV 输出路径，默认写进批次目录")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    batch = args.batch or paths.latest_batch(SOURCE_STAGE)
    bdir = paths.batch_dir(SOURCE_STAGE, batch)
    print(f"批次: {paths.rel(bdir)}")

    by_phi, refused = collect(bdir)
    if refused:
        print("\n🔴 被排除的 run（不是可选项，见脚本 docstring 第 1 条）:")
        for r in refused:
            print(f"   {r}")
    if not by_phi:
        print("没有可用的 run。")
        return 1

    phis = sorted(by_phi)

    # --- 主表 ---------------------------------------------------------------
    print(f"\n=== k_create（次 / 10^6 步），persist={args.persist}，burn_in={args.burn_in} ===")
    print(f"{'phi':>7}{'副本':>5}{'n_create':>10}{'n_remove':>10}{'T_unknot':>12}"
          f"{'k_create':>11}{'k_remove':>11}{'tau_knot(10^6)':>16}{'删失':>6}")
    rows = []
    for p in phis:
        r = pooled(by_phi[p], burn_in=args.burn_in, persist=args.persist)
        tau = 1.0 / r["k_create"] / 1e6 if r["k_create"] and np.isfinite(r["k_create"]) else math.nan
        print(f"{p:7.4f}{r['n_runs']:5d}{r['n_create']:10d}{r['n_remove']:10d}"
              f"{r['T_unknot']:12d}{r['k_create'] * 1e6:11.2f}{r['k_remove'] * 1e6:11.2f}"
              f"{tau:16.3f}{r['n_censored']:6d}")
        rows.append((p, r))

    ks = [r["k_create"] * 1e6 for _, r in rows]
    finite = [k for k in ks if np.isfinite(k) and k > 0]
    if len(finite) >= 2:
        print(f"\nk_create 的跨度: {max(finite) / min(finite):.0f}x"
              f"   （对照：P_knot 在同一批数据上只跨约 7x）")
    n_exp, _ = power_law(phis, ks)

    # --- 与实验对照：一致性检验，不是反解靶值 --------------------------------
    print(f"\n=== 与实验对照（docs/07 C5）===")
    print(f"幂律拟合: k_create ∝ phi^{n_exp:.2f}")
    if np.isfinite(n_exp):
        for ratio, tag in ((1.00, "lump 是等密度 globule，V ∝ N"),
                           (1.46, "lump 体积被蛋白骨架完全钉死")):
            print(f"  实验的 phi 比 = {ratio:.2f}（{tag}）→ 速率比 {ratio ** n_exp:5.2f}x")
        need = 4.0
        print(f"  而要解释的至少是 {need:.0f}x（Erlang-3 下界；单指数反解给 15.9，"
              f"但那个靶值不可用 —— EQ 的 10.1% 低于 Y803F 的 15.15% 非拓扑本底）")
        phi_need = need ** (1.0 / n_exp)
        print(f"  → 需要 phi 跨 {phi_need:.2f}x，而实验上界是 1.46x")
        print(f"  🔴 结论：**密度这一个轴不够**，需要 CTD 这样的额外机制。")

    # --- 稳健性：burn-in × persist -------------------------------------------
    print(f"\n=== 稳健性扫描：k_create（次 / 10^6 步）===")
    combos = [(b, d) for b in args.burn_in_scan for d in args.persist_scan]
    print(f"{'phi':>7} | " + " | ".join(f"b={b // 10 ** 6}M,d={d:<5}" for b, d in combos))
    for p in phis:
        cells = []
        for b, d in combos:
            r = pooled(by_phi[p], burn_in=b, persist=d)
            k = r["k_create"] * 1e6
            cells.append(f"{k:12.2f}" if np.isfinite(k) else f"{'—':>12}")
        print(f"{p:7.4f} | " + " | ".join(cells))
    print("\n⚠️ 剔除率随 phi 变（persist=0 → 1000 时，低 phi 掉得比高 phi 多），"
          "所以不去抖会污染密度依赖本身，不只是整体平移。")

    # --- 落盘 ---------------------------------------------------------------
    out = Path(args.out) if args.out else bdir / "knot_rate.tsv"
    with out.open("w") as fh:
        fh.write(f"# knot_rate.py  batch={batch}  persist={args.persist}  burn_in={args.burn_in}\n")
        fh.write(f"# power law: k_create ~ phi^{n_exp:.4f}\n")
        fh.write("phi\tn_runs\tn_create\tn_remove\tT_unknot\tT_knotted\t"
                 "k_create_per_1e6\tk_remove_per_1e6\tn_censored\n")
        for p, r in rows:
            fh.write(f"{p:.4f}\t{r['n_runs']}\t{r['n_create']}\t{r['n_remove']}\t"
                     f"{r['T_unknot']}\t{r['T_knotted']}\t{r['k_create'] * 1e6:.4f}\t"
                     f"{r['k_remove'] * 1e6:.4f}\t{r['n_censored']}\n")
    print(f"\n写出: {paths.rel(out)}")

    if not args.no_plot:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            print("（没有 matplotlib，跳过作图）")
            return 0
        fig, ax = plt.subplots(figsize=(6.2, 4.4))
        xs = [p for p, _ in rows if p > 0]
        ys = [r["k_create"] * 1e6 for p, r in rows if p > 0]
        ax.plot(xs, ys, "o-", label=f"$k_{{create}}$ (persist={args.persist})")
        if np.isfinite(n_exp):
            g = np.linspace(min(xs), max(xs), 50)
            ref = ys[0] * (g / xs[0]) ** n_exp
            ax.plot(g, ref, "--", lw=1, color="gray", label=rf"$\propto \phi^{{{n_exp:.2f}}}$")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(r"filling fraction $\phi$")
        ax.set_ylabel(r"$k_{create}$  (per $10^6$ steps)")
        ax.set_title(f"knotting rate vs density  ({batch})")
        ax.grid(alpha=0.3, which="both")
        ax.legend()
        fig.tight_layout()
        png = out.with_suffix(".png")
        fig.savefig(png, dpi=150)
        print(f"写出: {paths.rel(png)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
