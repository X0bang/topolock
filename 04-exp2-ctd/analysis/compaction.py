#!/usr/bin/env python
"""Step 04b: how much do the CTD bridges actually compact the ring?

phi is an **input** in step 03 (the confining sphere radius) but a **measurement**
here -- there is no wall, the compaction has to come from the bridges themselves.
This script pins down that measurement and the bridge bookkeeping that goes with it.

🔴 The definition of phi_eff, written down once so it can be cited:

    R_eq   = sqrt(5/3) * R_g            equivalent-sphere radius
    phi_eff = N / (8 * R_eq^3)          same formula as step 03's phi

`R_eq` is the radius of a *uniformly filled* sphere with the same radius of
gyration (for a uniform ball, R_g^2 = 3/5 R^2). That choice is what makes
`phi_eff` directly comparable with 03's `phi = N / (8 R^3)`, where R was the wall
radius and the chain filled it. Any other convention breaks the comparison with
`03-H1-density/outfile/C-fine/`, which is the whole point of measuring it.

⚠️ A globule is not uniform, so `phi_eff` is a *coarse* density. It is fine for
placing a run on 03's phi axis; it is **not** a local density and must not be used
as one. Local density around the catalytic segment is a separate quantity.

Probe result (2026-08-14, `scratchpad/probe_compact.py`, 3e6 steps each):

    N_bridge     0      25      50     100
    R_g       25.49   19.11   15.53   13.29
    phi_eff   0.0035  0.0083  0.0155  0.0248

which spans exactly the range where 03 measured B_topo changing sign and
k_create spanning 362x.

Usage (analysis env, any cwd):

    "${ANALYSIS_PY}" 04-exp2-ctd/analysis/compaction.py --batch A-smoke
    "${ANALYSIS_PY}" .../compaction.py --batch B-tier --burn-in 200000 --no-plot
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from topolock import driver  # noqa: E402
from topolock import datafile as df  # noqa: E402
from topolock import paths  # noqa: E402

STAGE = "exp2_ctd"


def batch_line(bdir: Path) -> str | None:
    """从批次的 `manifest.json` 读它属于哪条线。没有 manifest 或没写就返回 None。

    🔴 这是**唯一权威的来源**：两条线的对照档都是 `prot_n = 0`，光看每个 run 的
    spec.json 分不出来（见 `driver.run_axes` 的说明）。restraint 线的老批次
    manifest 里没有 `line` 字段，返回 None 让 run_axes 按 spec 猜 —— 那条线上
    猜是对的。
    """
    m = bdir / "manifest.json"
    if not m.exists():
        return None
    try:
        return json.loads(m.read_text(encoding="utf-8")).get("line")
    except (ValueError, OSError):
        return None



# =============================================================================
def radius_of_gyration(coords: np.ndarray) -> float:
    """R_g，坐标必须是 **unwrapped** 的（折叠坐标会把跨盒子的链算成两团）。"""
    c = coords - coords.mean(axis=0)
    return float(np.sqrt((c ** 2).sum(axis=1).mean()))


def phi_eff(rg: float, n_beads: int) -> float:
    """等效球填充分数。定义见模块 docstring —— **改这里就等于换了一把尺**。"""
    r_eq = math.sqrt(5.0 / 3.0) * rg
    return n_beads / (8.0 * r_eq ** 3)


def bridge_stats(run: Path, *, chunk: int) -> dict:
    """从 `ctd_log.tsv` 反算**实测**的驻留时间，与名义值 chunk/k_off 对照。

    为什么要对照：`k_off` 是每 cycle 的断开概率，名义 tau_res = chunk / k_off。
    但实测会偏低 —— 桥也可能因为**候选耗尽**而补不上，或者在续跑点被丢弃
    （`restore_commands` 对拉过头的桥会拒绝重发）。两者差得多就说明
    tau_res 这个轴没有真的被控制住，那是 04 的主轴，不能含糊。
    """
    log = df.read_run_ctd_log(run)
    out = {"n_form": 0, "n_break": 0, "tau_res_measured": math.nan,
           "tau_res_p50": math.nan, "n_bridge_mean": math.nan}
    if log.size == 0:
        return out
    breaks = log[log["action"] == "break"]
    out["n_form"] = int((log["action"] == "form").sum())
    out["n_break"] = int(breaks.size)
    if breaks.size:
        ages = breaks["age"].astype(float)
        # 只有**断掉的**桥才有完整寿命；跑到最后还活着的是右删失，不进平均
        out["tau_res_measured"] = float(ages.mean())
        out["tau_res_p50"] = float(np.median(ages))
    # 任意时刻的活桥数 = 累计建 - 累计断，按步取平均
    order = np.argsort(log["step"], kind="stable")
    delta = np.where(log["action"][order] == "form", 1, -1)
    live = np.cumsum(delta)
    steps = log["step"][order].astype(float)
    if steps.size > 1:
        dt = np.diff(steps)
        out["n_bridge_mean"] = float((live[:-1] * dt).sum() / dt.sum()) if dt.sum() else math.nan
    return out


def scan_run(run: Path, *, burn_in: int, line: str | None = None) -> dict | None:
    spec = json.loads((run / "spec.json").read_text())
    traj = df.read_run_trajectory(run)
    keep = [k for k, s in enumerate(traj.steps) if s >= burn_in]
    if not keep:
        return None
    rgs = np.array([radius_of_gyration(traj.coords[k]) for k in keep])
    half = max(1, len(rgs) // 2)
    early = float(rgs[:half].mean())
    late = float(rgs[half:].mean()) if half < len(rgs) else float(rgs[-1])
    n = int(spec["n_beads"])
    ax = driver.run_axes(spec, line)
    row = {
        "tag": run.name,
        "topo_enabled": bool(spec.get("topo_enabled", True)),
        # 🔴 两条线共用本脚本，扫描轴不一样（见 driver.run_axes 的说明）。
        # 照抄 ctd_n_bridge 会让 Brackley 批次全部塌进 (0,0) 一格，不报错但结论全错。
        "line": ax["line"],
        "a1_name": ax["a1_name"],
        "a2_name": ax["a2_name"],
        "n_bridge": ax["a1"],
        "k_off": ax["a2"],
        "tau_res_nominal": ax["tau_res"],
        "n_frames": len(keep),
        "rg_mean": float(rgs.mean()),
        "rg_sd": float(rgs.std(ddof=1)) if rgs.size > 1 else 0.0,
        "rg_last": float(rgs[-1]),
        "rg_drift_pct": (late - early) / early * 100.0 if early else math.nan,
        "phi_eff": phi_eff(float(rgs.mean()), n),
    }
    row.update(bridge_stats(run, chunk=int(spec["chunk"])))
    return row


# =============================================================================
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default="", help="批次名，默认取最新")
    ap.add_argument("--burn-in", type=int, default=0,
                    help="丢掉这一步之前的帧（塌缩瞬态）。默认 0，先看完整轨迹再定")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    batch = args.batch or paths.latest_batch(STAGE)
    bdir = paths.batch_dir(STAGE, batch)
    print(f"批次: {paths.rel(bdir)}   burn_in={args.burn_in}")

    rows = []
    line = batch_line(bdir)          # 权威来源，见 batch_line 的说明
    for run in sorted(p for p in bdir.iterdir() if (p / "spec.json").is_file()):
        r = scan_run(run, burn_in=args.burn_in, line=line)
        if r is None:
            print(f"  跳过 {run.name}：burn_in 之后没有帧")
            continue
        rows.append(r)
    if not rows:
        print("没有可用的 run。")
        return 1

    a1n, a2n = rows[0]["a1_name"], rows[0]["a2_name"]
    if len({r["line"] for r in rows}) > 1:
        raise SystemExit("这个批次里混了两条线的 run —— 扫描轴不可比，分开成两个批次")
    print(f"\n{'tag':<26}{a1n[:5]:>5}{a2n:>8}{'R_g':>8}{'±sd':>7}{'drift%':>8}"
          f"{'phi_eff':>9}{'tau_res 名义':>12}{'实测':>9}{'活桥均值':>9}")
    for r in rows:
        print(f"{r['tag']:<26}{r['n_bridge']:>5}{r['k_off']:>8.3f}"
              f"{r['rg_mean']:>8.2f}{r['rg_sd']:>7.2f}{r['rg_drift_pct']:>8.1f}"
              f"{r['phi_eff']:>9.4f}"
              f"{r['tau_res_nominal']:>12.0f}{r['tau_res_measured']:>9.0f}"
              f"{r['n_bridge_mean']:>9.1f}")

    # --- 按 (N_bridge, k_off) 合并副本 --------------------------------------
    print(f"\n=== 按格子合并（副本平均）===")
    print(f"{a1n:>9}{a2n:>8}{'副本':>5}{'R_g':>8}{'phi_eff':>9}"
          f"{'tau_res 实测/名义':>18}")
    cells: dict[tuple[int, float], list[dict]] = {}
    for r in rows:
        # topo-off 是检测器自检，不是扫描格点的统计副本。逐 run 表仍保留它，
        # 方便核对压实程度；但不能把它混进生产格子的副本平均（否则 16 会变 18）。
        if not r["topo_enabled"]:
            continue
        cells.setdefault((r["n_bridge"], r["k_off"]), []).append(r)
    for (nb, ko) in sorted(cells):
        g = cells[(nb, ko)]
        rg = float(np.mean([x["rg_mean"] for x in g]))
        tm = [x["tau_res_measured"] for x in g if np.isfinite(x["tau_res_measured"])]
        tn = g[0]["tau_res_nominal"]
        ratio = (np.mean(tm) / tn) if tm and np.isfinite(tn) else math.nan
        print(f"{nb:>9}{ko:>8.3f}{len(g):>5}{rg:>8.2f}"
              f"{phi_eff(rg, 1000):>9.4f}{ratio:>18.2f}")
    if rows[0]["line"] == "restraint":
        print("\n⚠️ tau_res 实测/名义**明显小于 1** 就说明 tau_res 这个轴没被控制住"
              "（候选耗尽补不上桥，或续跑点丢桥）。那是 restraint 线的主轴，不能含糊。")
    else:
        print("\n⚠️ Brackley 线没有 tau_res 参数；生产格点还须检查逐 run |drift|<=5%，"
              "不能只看副本平均 phi_eff。")

    out = bdir / "compaction.tsv"
    cols = ["tag", "topo_enabled", "line", "a1_name", "a2_name",
            "n_bridge", "k_off", "tau_res_nominal", "n_frames", "rg_mean",
            "rg_sd", "rg_last", "rg_drift_pct", "phi_eff", "n_form", "n_break",
            "tau_res_measured", "tau_res_p50", "n_bridge_mean"]
    with out.open("w") as fh:
        fh.write(f"# compaction.py  batch={batch}  burn_in={args.burn_in}\n")
        fh.write("# phi_eff = N / (8 * (sqrt(5/3) * R_g)^3)   见脚本 docstring\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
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
        for ko in sorted({r["k_off"] for r in rows}):
            g = sorted((r for r in rows if r["k_off"] == ko), key=lambda r: r["n_bridge"])
            ax.plot([r["n_bridge"] for r in g], [r["phi_eff"] for r in g], "o-",
                    label=rf"{a2n} = {ko:g}")
        ax.axhspan(0.005, 0.03, alpha=0.12, color="tab:green",
                   label="03 测过的 φ 区间")
        ax.set_xlabel("number of CTD bridges" if rows[0]["line"] == "restraint"
                      else "number of explicit proteins")
        ax.set_ylabel(r"$\phi_{eff}$")
        ax.set_title(f"bridge-driven compaction  ({batch})")
        ax.grid(alpha=0.3)
        ax.legend()
        fig.tight_layout()
        png = out.with_suffix(".png")
        fig.savefig(png, dpi=150)
        print(f"写出: {paths.rel(png)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
