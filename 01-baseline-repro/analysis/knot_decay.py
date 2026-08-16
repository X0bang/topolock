#!/usr/bin/env python
"""Primary observable for step 01: knot decay 5_1 -> 3_1 -> unknot (plan.md 5.2).

Must run in the md_analysis environment (matplotlib required; the lammps
environment has no scipy either). `knots` and `datafile` are pure-compute or
subprocess wrappers and import fine in both environments.

    "${ANALYSIS_PY}" 01-baseline-repro/analysis/knot_decay.py
    "${ANALYSIS_PY}" .../knot_decay.py --tags static_rep00 random_rep00
    "${ANALYSIS_PY}" .../knot_decay.py --compare-stride

Outputs:

    outfile/<batch>/<tag>/knot_series.tsv    per frame: frame step adet1 adet2 label
    outfile/<batch>/knot_decay.tsv           P(5_1)/P(3_1)/P(unknot) per placement
    outfile/<batch>/first_unknot.tsv         per replica: first frame scored unknot
    outfile/<batch>/knot_decay.png           two panels, see plot()

Knot identification is expensive (~5.1 s per knotted frame, ~0.015 s per
unknot frame), so an existing knot_series.tsv is reused unless --force.

Statistics key on the (adet1, adet2) pair, never on the string label:
KymoKnot's lookup mislabels composite knots as prime ones (3_1#3_1 -> 8_20).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

_PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_PROJECT / "lib"))

from topolock import datafile, knots, paths  # noqa: E402

STAGE = "baseline_repro"

# 判型的固定参数。跟结果一起记进 knot_series.tsv 的表头 —— chunk_size 会影响
# KymoKnot 的 PRNG 流，进而让结区边界抖几个 bead（结型不变），必须可追溯。
CHUNK_SIZE = 200
SEED = 12345
MEMLEN = knots.DEFAULT_MEMLEN          # 200；别用 KymoKnot 自己的默认值 1000（1.75 GB）

# 关心的三个结型，以 Alexander 行列式对为准。顺序即绘图顺序。
TRACKED: list[tuple[str, tuple[int, int]]] = [
    ("5_1", (5, 31)),
    ("3_1", (3, 7)),
    ("unknot", knots.UNKNOT),
]

# 色盲安全配色，且**亮度按拓扑复杂度单调排**——转成灰度后四类仍然分得开，
# 这张图的信息主要靠"深浅"传达，不依赖色相。括号里是相对亮度（0–255）：
#     other(45) < 5_1(112) < 3_1(163) < unknot(224)，两两至少差 50
# ⚠️ 初版把 other 设成 Okabe-Ito 的 #CC79A7，灰度亮度 142，跟 3_1 的 163 只差 21,
#    灰度预览里两者糊成一片。改配色前先算亮度，别只看彩色版好不好看。
COLORS = {
    "other":  "#332288",   # 深蓝紫（Tol）：比 5_1 更复杂的杂项，最深
    "5_1":    "#D55E00",   # vermillion
    "3_1":    "#E69F00",   # orange
    "unknot": "#DDE1E6",   # light gray：末态，让打结区自己跳出来
}
# 图例顺序按级联叙事 5_1 → 3_1 → unknot 排，other 作为附注放最后
RASTER_ORDER = ["5_1", "3_1", "unknot", "other"]

# 两组 placement：颜色 + marker 双重编码，灰度下也分得开
GROUP_STYLE = {
    "random": {"color": "#0072B2", "marker": "o"},
    "static": {"color": "#D55E00", "marker": "s"},
}
GROUP_ORDER = ["random", "static"]


# --------------------------------------------------------------------------- #
# 逐 run 判型
# --------------------------------------------------------------------------- #

def load_frames(d: Path) -> tuple[np.ndarray, np.ndarray]:
    """读一个 run 的轨迹，返回 (steps, coords)，coords 已按 contour 顺序重排。

    喂给 KymoKnot 的点必须沿链顺序。上游那个 data 文件恰好满足 contour == atom id
    1..N，**但这不是 LAMMPS data 文件的普遍性质**（Atoms 段本身就不保证按 id 排），
    所以这里不假设，一律显式按 `contour_order()` 重排。
    """
    spec = json.loads((d / "spec.json").read_text(encoding="utf-8"))
    traj = datafile.read_run_trajectory(d)

    df = datafile.read_data(paths.TOPO2_INIT_DIR / Path(spec["data_file"]).name)
    order = df.contour_order() - 1                    # atom id (1-based) -> 下标
    if not np.array_equal(order, np.arange(len(order))):
        print(f"  note {d.name}: contour order differs from atom id order, "
              f"reordered along bonds")
    return traj.steps, traj.coords[:, order, :]


def series_path(d: Path) -> Path:
    return d / "knot_series.tsv"


def compute_series(d: Path, *, force: bool, max_stride: int | None) -> np.ndarray:
    """判型并写 knot_series.tsv；已有且帧数对得上就直接复用。"""
    out = series_path(d)
    steps, coords = load_frames(d)

    if out.exists() and not force:
        got = read_series(out)
        if len(got) == len(steps):
            print(f"  {d.name}: reusing {paths.rel(out)} ({len(got)} frames)")
            return got
        print(f"  {d.name}: existing series has {len(got)} frames but trajectory "
              f"has {len(steps)}, recomputing")

    print(f"  {d.name}: identifying {len(steps)} frames ...", flush=True)
    frames = knots.identify_trajectory(
        list(coords), chunk_size=CHUNK_SIZE,
        seed=SEED, memlen=MEMLEN, max_stride=max_stride,
    )

    lines = [
        f"# chunk_size={CHUNK_SIZE} seed={SEED} memlen={MEMLEN} "
        f"max_stride={'default' if max_stride is None else max_stride}",
        "frame\tstep\tadet1\tadet2\tlabel",
    ]
    for fr, step in zip(frames, steps):
        p = fr.primary
        a1, a2 = (p.adet1, p.adet2) if p else (0, 0)
        lines.append(f"{fr.index}\t{int(step)}\t{a1}\t{a2}\t{fr.label}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")

    warn = {p.composite_warning for fr in frames if (p := fr.primary)} - {None}
    for w in sorted(warn):
        print(f"    warning {d.name}: {w}")
    return read_series(out)


_SERIES_DTYPE = np.dtype([("frame", "i8"), ("step", "i8"),
                          ("adet1", "i8"), ("adet2", "i8"), ("label", "U16")])


def read_series(p: Path) -> np.ndarray:
    """读 knot_series.tsv。

    手写解析而不用 `np.genfromtxt(..., names=[...])`：显式给 names 时 genfromtxt
    **不会**跳过表头行，会把 "frame step adet1 ..." 当成一行数据读进来（曾经因此
    多出一帧）。这里顺带把列名对不上也变成硬错误。
    """
    rows = [ln.split("\t") for ln in p.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.startswith("#")]
    head, body = rows[0], rows[1:]
    if head != list(_SERIES_DTYPE.names):
        raise ValueError(f"{p}: column names are {head}, "
                         f"expected {list(_SERIES_DTYPE.names)}")
    return np.array([(int(a), int(b), int(c), int(d), e) for a, b, c, d, e in body],
                    dtype=_SERIES_DTYPE)


# --------------------------------------------------------------------------- #
# 聚合
# --------------------------------------------------------------------------- #

def classify(rows: np.ndarray) -> np.ndarray:
    """(adet1, adet2) -> TRACKED 里的名字，认不出的归 "other"。"""
    out = np.full(len(rows), "other", dtype=object)
    for name, (a1, a2) in TRACKED:
        out[(rows["adet1"] == a1) & (rows["adet2"] == a2)] = name
    return out


def aggregate(runs: dict[str, list[tuple[str, np.ndarray]]]) -> dict[str, dict]:
    """按 placement 在同一帧序号上对副本取平均，得每个结型的占比曲线。

    同时保留**逐副本**的状态矩阵和 tag —— n=8 这种样本量下，图上要直接摊开每个
    副本，而不是只画一条平均曲线（8 个副本的占比只能取 0, 1/8, …, 1 九个值，
    画成折线看着像剧烈震荡，其实全是离散化假象）。
    """
    agg: dict[str, dict] = {}
    for placement, tagged in runs.items():
        tagged = sorted(tagged)
        tags = [t for t, _ in tagged]
        series = [s for _, s in tagged]
        n = min(len(s) for s in series)
        if any(len(s) != n for s in series):
            print(f"  note [{placement}]: replicas have unequal frame counts, "
                  f"truncated to {n}")
        steps = series[0]["step"][:n]
        kinds = np.stack([classify(s)[:n] for s in series])      # (n_rep, n_frame)
        agg[placement] = {
            "steps": steps,
            "n_rep": len(series),
            "tags": tags,
            "kinds": kinds,
            "frac": {name: (kinds == name).mean(axis=0)
                     for name, _ in TRACKED + [("other", (0, 0))]},
        }
    return agg


def first_unknot(agg: dict[str, dict]) -> dict[str, dict]:
    """每个副本第一次判成 unknot 的步数；始终没解开的记为删失（censored）。

    这是「static 比 random 慢多少」的直接测量量，比"占比曲线的半衰期"更干净：
    半衰期受 dump 间隔和重新打结的往返污染，首达时间只看第一次到达。
    ⚠️ 分辨率就是 dump_every —— 第一帧就 unknot 的副本只能说"≤ 一个 dump 间隔"。
    """
    out: dict[str, dict] = {}
    for placement, a in agg.items():
        times, censored = [], []
        for row in a["kinds"]:
            idx = np.flatnonzero(row == "unknot")
            if len(idx):
                times.append(float(a["steps"][idx[0]]))
                censored.append(False)
            else:                        # 跑完整条轨迹都没解开
                times.append(float(a["steps"][-1]))
                censored.append(True)
        out[placement] = {"times": np.array(times),
                          "censored": np.array(censored),
                          "median": float(np.median(times))}
    return out


def write_table(agg: dict[str, dict], out: Path) -> None:
    names = [n for n, _ in TRACKED] + ["other"]
    lines = ["placement\tn_rep\tframe\tstep\t" + "\t".join(f"P_{n}" for n in names)]
    for placement, a in agg.items():
        for i, step in enumerate(a["steps"]):
            vals = "\t".join(f"{a['frac'][n][i]:.4f}" for n in names)
            lines.append(f"{placement}\t{a['n_rep']}\t{i}\t{int(step)}\t{vals}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_first_unknot(agg: dict[str, dict], fp: dict[str, dict], out: Path) -> None:
    """逐副本的首次解结时间。图 b 画的就是这张表，别人要复核不用重跑判型。"""
    lines = ["placement\ttag\tfirst_unknot_step\tcensored"]
    for placement in sorted(fp):
        f = fp[placement]
        for tag, t, c in zip(agg[placement]["tags"], f["times"], f["censored"]):
            lines.append(f"{placement}\t{tag}\t{int(t)}\t{int(c)}")
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"table   {paths.rel(out)}")


def _pretty(name: str) -> str:
    """`5_1` -> mathtext 的 $5_1$，图上才是正规的结型记法（下标 1）。

    直接写 `5_1` 在 matplotlib 里是普通文本，下划线又细又贴底，
    远看就是 "5 1"。
    """
    head, sep, tail = name.partition("_")
    return f"${head}_{{{tail}}}$" if sep else name


def _beeswarm(values: np.ndarray, width: float = 0.30) -> np.ndarray:
    """把取值相同的点在纵向摊开，避免重叠。确定性，不用随机抖动。

    n=8 且分辨率是一个 dump 间隔，重复值很常见（random 组有 4 个副本都落在
    第一帧）。随机抖动每次跑出来位置都不一样，图没法复现，所以按秩摊开。
    """
    off = np.zeros(len(values))
    for v in np.unique(values):
        idx = np.flatnonzero(values == v)
        if len(idx) > 1:
            off[idx] = np.linspace(-width, width, len(idx))
    return off


def plot(agg: dict[str, dict], fp: dict[str, dict], out: Path) -> None:
    """两个面板，一个面板一个论点。

    a：逐副本的拓扑状态光栅 —— 每个副本一行，摊开全部 n=8×2，
       直接看得到 5_1 → 3_1 → unknot 的级联和两组的快慢差别。
    b：首次解结时间的逐点图 —— 把 a 里的"快慢"量化成一个数。

    刻意不画"占比 vs 时间"的折线：8 个副本的占比只有 9 个可能取值，
    折线的锯齿是离散化假象，会被读成物理涨落。
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    groups = [g for g in GROUP_ORDER if g in agg] + \
             [g for g in sorted(agg) if g not in GROUP_ORDER]

    fig, (ax, bx) = plt.subplots(
        # 6.5 in = 简报正文宽（A4 减 2×2.2cm 边距）。按最终尺寸出图，
        # LaTeX 里 width=\textwidth 放置就不做二次缩放 —— matplotlib 的
        # 字号是绝对 pt，缩放多少字就小多少。
        2, 1, figsize=(6.5, 4.9), height_ratios=[3.0, 1.25],
        constrained_layout=True,
    )

    # --- a：逐副本状态光栅 ------------------------------------------------
    code = {name: i for i, name in enumerate(RASTER_ORDER)}
    cmap = ListedColormap([COLORS[n] for n in RASTER_ORDER])
    norm = BoundaryNorm(np.arange(len(RASTER_ORDER) + 1) - 0.5, cmap.N)

    rows, ylabels, bands = [], [], []
    for g in groups:
        start = len(rows)
        for tag, kinds in zip(agg[g]["tags"], agg[g]["kinds"]):
            rows.append([code[k] for k in kinds])
            ylabels.append(tag.rsplit("_", 1)[-1])       # rep00 -> rep00
        bands.append((g, start, len(rows)))

    steps_mu = agg[groups[0]]["steps"] / 1e6
    half = (steps_mu[1] - steps_mu[0]) / 2 if len(steps_mu) > 1 else 0.5
    xedges = np.concatenate([steps_mu - half, [steps_mu[-1] + half]])
    yedges = np.arange(len(rows) + 1)

    ax.pcolormesh(xedges, yedges, np.array(rows), cmap=cmap, norm=norm)
    ax.set_ylim(len(rows), 0)                            # 第一个副本在最上面
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels(ylabels, fontsize=6)
    ax.set_xlim(xedges[0], xedges[-1])
    # 不设 ylabel：组名已经在轴外竖排，再加一个 "replica" 会跟它挤在一起
    ax.set_title("a  topology of every replica", loc="left", fontsize=9, pad=20)

    # 组间分隔 + 组名。组名放轴外，不压数据
    for g, lo, hi in bands:
        if lo:
            ax.axhline(lo, color="white", lw=2.5)
        ax.text(-0.105, (lo + hi) / 2, g, transform=ax.get_yaxis_transform(),
                rotation=90, va="center", ha="center", fontsize=8, fontweight="bold")

    # 图例压在标题下面一行：title 的 pad 已经把位置腾出来了
    ax.legend(handles=[Patch(facecolor=COLORS[n], label=_pretty(n))
                       for n in RASTER_ORDER],
              loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, frameon=False,
              fontsize=8, handlelength=1.1, columnspacing=1.4)

    # --- b：首次解结时间 ---------------------------------------------------
    for i, g in enumerate(groups):
        t = fp[g]["times"] / 1e6
        cens = fp[g]["censored"]
        st = GROUP_STYLE.get(g, {"color": "#666666", "marker": "o"})
        y = i + _beeswarm(t)
        bx.scatter(t[~cens], y[~cens], s=26, marker=st["marker"],
                   facecolor=st["color"], edgecolor="white", linewidth=0.6, zorder=3)
        # 删失点：空心 + 右向箭头，明确"至少这么久"，不是一个测到的值
        for xc, yc in zip(t[cens], y[cens]):
            bx.scatter([xc], [yc], s=30, marker=st["marker"], facecolor="none",
                       edgecolor=st["color"], linewidth=1.1, zorder=3)
            bx.annotate("", xy=(xc * 1.9, yc), xytext=(xc * 1.05, yc),
                        arrowprops=dict(arrowstyle="->", color=st["color"], lw=1.0))
        med = fp[g]["median"] / 1e6
        bx.plot([med, med], [i - 0.42, i + 0.42], color=st["color"], lw=2.2, zorder=2)
        bx.text(med * 1.15, i - 0.46, f"{med:g}", color=st["color"],
                fontsize=8, fontweight="bold", va="bottom")

    bx.set_yticks(range(len(groups)))
    bx.set_yticklabels([f"{g}\n(n={agg[g]['n_rep']})" for g in groups], fontsize=8)
    bx.set_ylim(len(groups) - 0.5, -0.5)
    bx.set_xscale("log")
    bx.set_xlim(0.6, 260)
    bx.set_xlabel(r"MD steps / $10^6$")
    bx.grid(axis="x", alpha=0.25)
    bx.set_title("b  first frame scored as unknot (bar = median)",
                 loc="left", fontsize=9)
    # 空心 = 删失。图例放右上角 —— 那片是空的，random 的点只到 3
    cens_marker = GROUP_STYLE.get(
        next((g for g in groups if fp[g]["censored"].any()), ""), {}).get("marker", "o")
    if any(fp[g]["censored"].any() for g in groups):
        bx.legend(handles=[Line2D([], [], marker=cens_marker, ls="none", mfc="none",
                                  mec="#444444", label="open: no unknot within the run")],
                  loc="upper right", fontsize=7, frameon=False)

    ax.set_xlabel(r"MD steps / $10^6$")
    fig.suptitle("Knot decay", fontsize=11, fontweight="bold")
    fig.savefig(out, dpi=200)
    print(f"figure  {paths.rel(out)}")
    return fig


# --------------------------------------------------------------------------- #
# -s 标定
# --------------------------------------------------------------------------- #

def compare_stride(dirs: list[Path]) -> int:
    """plan.md §5.3：对同一批帧比较 `-s -1` 与默认的结型序列是否逐帧一致。

    `-s -1` 快约 42 倍，但结区定位明显失真。01 只要结型不要定位，所以原则上
    能用——但"定位失真会不会连带影响判型"没人测过，切过去之前必须自己比一次。
    """
    print("max_stride calibration: default vs -1 "
          "(knot type only, knot boundaries not compared)")
    bad = 0
    for d in dirs:
        _, coords = load_frames(d)
        kw = dict(chunk_size=CHUNK_SIZE, seed=SEED, memlen=MEMLEN)
        ref = knots.identify_trajectory(list(coords), max_stride=None, **kw)
        fast = knots.identify_trajectory(list(coords), max_stride=-1, **kw)
        key = lambda fr: (fr.primary.adet1, fr.primary.adet2) if fr.primary else None
        diff = [(i, key(a), key(b))
                for i, (a, b) in enumerate(zip(ref, fast)) if key(a) != key(b)]
        bad += len(diff)
        mark = "identical" if not diff else f"{len(diff)}/{len(ref)} frames differ"
        print(f"  {d.name}: {len(ref)} frames, {mark}")
        for i, a, b in diff[:5]:
            print(f"      frame {i}: default {a} vs -s -1 {b}")
    print("\nresult: " + ("-s -1 matches the default on these frames; safe for "
                          "analyses that need only the knot type"
                          if not bad else
                          "-s -1 changes the knot type; do not use it, "
                          "keep the default stride"))
    return 0 if not bad else 1


# --------------------------------------------------------------------------- #

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default=None,
                    help="batch name (default: most recent); table and figure are "
                         "written into that batch directory")
    ap.add_argument("--tags", nargs="*", default=None,
                    help="only process these tags (default: all)")
    ap.add_argument("--force", action="store_true",
                    help="recompute an existing knot_series.tsv")
    ap.add_argument("--max-stride", type=int, default=None,
                    help="value passed to KymoKnot -s (default: its own N/50)")
    ap.add_argument("--compare-stride", action="store_true",
                    help="calibration only: compare default vs -s -1 knot series, "
                         "no figure")
    args = ap.parse_args()

    try:
        batch = paths.check_batch_name(args.batch) if args.batch else paths.latest_batch(STAGE)
    except (FileNotFoundError, ValueError) as exc:
        print(exc)
        return 1
    root = paths.batch_dir(STAGE, batch)
    print(f"batch  {batch}  ->  {paths.rel(root)}")
    dirs = sorted(d for d in root.iterdir() if (d / "spec.json").exists()) \
        if root.exists() else []
    if args.tags:
        want = set(args.tags)
        dirs = [d for d in dirs if d.name in want]
    if not dirs:
        print(f"no run containing spec.json found under {paths.rel(root)}; "
              f"run script/run_baseline_repro.py first")
        return 1

    if args.compare_stride:
        return compare_stride(dirs)

    print(f"identifying knots in {len(dirs)} runs: "
          f"{', '.join(d.name for d in dirs)}")
    runs: dict[str, list[tuple[str, np.ndarray]]] = {}
    for d in dirs:
        placement = json.loads((d / "spec.json").read_text(encoding="utf-8"))["topo_placement"]
        runs.setdefault(placement, []).append(
            (d.name, compute_series(d, force=args.force, max_stride=args.max_stride)))

    agg = aggregate(runs)
    fp = first_unknot(agg)

    table = root / "knot_decay.tsv"
    write_table(agg, table)
    print(f"table   {paths.rel(table)}")
    write_first_unknot(agg, fp, root / "first_unknot.tsv")
    plot(agg, fp, root / "knot_decay.png")

    # 主判据速览：首帧 / 末帧的结型占比，以及首次解结时间
    print("\nknot fractions (first frame -> last frame)")
    for placement, a in sorted(agg.items()):
        parts = [f"{n}: {a['frac'][n][0]:.2f} -> {a['frac'][n][-1]:.2f}"
                 for n, _ in TRACKED]
        print(f"  {placement:<8} n={a['n_rep']}  " + "   ".join(parts))

    print("\nfirst frame scored as unknot (MD steps)")
    for placement in sorted(fp):
        f = fp[placement]
        n_cens = int(f["censored"].sum())
        note = f", {n_cens} still knotted at the end" if n_cens else ""
        print(f"  {placement:<8} median {f['median']:.3g}{note}")
    if len(fp) == 2:
        (g1, f1), (g2, f2) = sorted(fp.items(), key=lambda kv: kv[1]["median"])
        print(f"  ratio    {g2}/{g1} = {f2['median'] / f1['median']:.1f}x")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
