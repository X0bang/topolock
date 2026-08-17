#!/usr/bin/env python
"""Step 04: first-passage time to a *durable* knot, with right-censoring.

This is 04's main observable. Two reasons it is not `B_topo` (docs/07 C5):

  1. The experiment reads out **the fraction of molecules knotted within a fixed
     window** -- a time quantity. On 03's own data `k_create` spans 362x over
     phi in [0, 0.03] while the steady-state `P_knot` spans only 7x, so comparing
     probabilities against the experiment's 8.09x is off by several fold before
     any physics enters.
  2. CTD's mechanism *is* kinetic. The paper's words: "the long residence time
     imposed by the CTD". `tau_res` is a time parameter; measuring its effect
     with a steady-state probability is the wrong instrument.

Output is `P_res(t)` -- the fraction of replicas that have acquired a durable
knot by step t. That is **directly comparable** with the experiment's
protease-resistant fraction, with no back-solving. ⚠️ Do **not** invert it into
a rate ratio to compare against `k_WT/k_EQ ~ 15.9`: that target is unusable
(EQ's 10.1% sits *below* the 15.15% non-topological background measured on the
catalytically dead Y803F, so the ratio has no upper bound). See docs/07 C5.

🔴 Two things that will silently corrupt the answer if skipped:

  1. **A persistence window is mandatory.** 24-57% of unknot->knot transitions
     do not survive 1000 steps; almost all are the same bead pair re-crossing
     back within 10-60 steps. The rejection rate *varies with density*, so
     leaving them in contaminates the very dependence being measured. And the
     experiment reads out a knot that survives deproteination -- a 30-step
     self-crossing would never count as positive.
  2. **Censoring must be carried, not dropped.** A replica that never knots
     within `n_prod` is a right-censored observation, not a missing one.
     Dropping those biases the mean downwards without any warning.

Usage (analysis env, any cwd):

    "${ANALYSIS_PY}" 04-exp2-ctd/CDT-implicit-spring-line/analysis/first_passage.py --batch A-smoke
    "${ANALYSIS_PY}" .../first_passage.py --batch B-tier --persist 10000
    "${ANALYSIS_PY}" .../first_passage.py --batch B-tier --persist-scan 0 1000 10000
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

_LINE_ROOT = Path(__file__).resolve().parents[1]
_PROJECT = Path(__file__).resolve().parents[3]
if "TOPOLOCK_STAGE_OUT" not in os.environ:
    _external_out = os.environ.get("TOPOLOCK_OUT") or os.environ.get("TOPOLOCK_RUNS")
    _line_out = (Path(_external_out).expanduser() / "04-exp2-ctd" / _LINE_ROOT.name
                 if _external_out else _LINE_ROOT / "outfile")
    os.environ["TOPOLOCK_STAGE_OUT"] = str(_line_out.resolve())
sys.path.insert(0, str(_PROJECT / "lib"))
from topolock import driver  # noqa: E402
from topolock import knot_typing as kt  # noqa: E402
from topolock import observables as ob  # noqa: E402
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
def first_passage(labels: dict[int, str], *, horizon: int, persist: int
                  ) -> tuple[float, bool]:
    """返回 (首达时间, 是否右删失)。

    "首达"= 第一次判为有结、**且 `persist` 步之内没有再回到无结**。
    找不到就返回 `(horizon, True)` —— 右删失，不是缺失。

    ⚠️ 起点默认是 **step 0**（生产段起点，链此时是无结的）。若初态就已经有结，
    这个 run 不该进首达统计，函数返回 `(0.0, False)` 并由调用方剔除。
    """
    tl = ob.state_timeline(labels)
    if not tl:
        return float(horizon), True
    if not tl[0][1]:                      # 起点就不是无结
        return 0.0, False
    for k in range(len(tl) - 1):
        if not (tl[k][1] and not tl[k + 1][1]):
            continue
        t = tl[k + 1][0]
        if persist <= 0:
            return float(t), False
        deadline = t + persist
        if tl[-1][0] < deadline:          # 观测不足以判断持久性
            break
        if all(not u for s, u in tl[k + 2:] if s < deadline):
            return float(t), False
    return float(horizon), True


def kaplan_meier(times: np.ndarray, events: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """右删失数据的生存函数 S(t)。`events=True` 表示观测到了首达。

    返回 (时间点, S)。`P_res(t) = 1 - S(t)`，那才是与实验直接可比的量。
    """
    t, e = np.asarray(times, float), np.asarray(events, bool)
    ts, s, alive = [0.0], [1.0], len(t)
    cur = 1.0
    # 同一时刻的 events 必须作为一组处理，随后再移除 censoring；逐行处理会让
    # tied event/censor 的结果依赖输入顺序。
    for ti in np.unique(t):
        at = t == ti
        d = int(np.sum(e[at]))
        c = int(np.sum(~e[at]))
        if d:
            cur *= (alive - d) / alive if alive > 0 else 1.0
            ts.append(float(ti)); s.append(cur)
        alive -= d + c
    return np.array(ts), np.array(s)


def km_median(times: np.ndarray, events: np.ndarray) -> float:
    """Kaplan–Meier median；若 S(t) 从未降到 0.5，返回 NaN（不是删掉 censor 后取中位）。"""
    ts, s = kaplan_meier(times, events)
    hit = np.flatnonzero(s <= 0.5)
    return float(ts[hit[0]]) if hit.size else math.nan


def exp_mle(times: np.ndarray, events: np.ndarray) -> float:
    """带右删失的指数模型 MLE：`tau = sum(t_i) / n_events`。

    ⚠️ 只是一个**汇总数**，不是模型选择的结论。03 的现存数据实测首达分布
    **不是单指数**（CV 1.11–1.39，单指数是 1.00；mean/median 1.7–2.5，单指数 1.44），
    这与"多步串联机制有 lag"一致，也正是计划文档六节的**预测 1**。
    所以报 tau 的同时必须报 CV，别只给一个 tau 让人误以为是泊松过程。
    """
    n = int(events.sum())
    return float(times.sum() / n) if n else math.nan


# =============================================================================
def scan(bdir: Path, *, persist: int, type_timeout: float, type_budget: float,
         max_intervals: int, force: bool, no_type: bool,
         quiet: bool = False) -> list[dict]:
    rows: list[dict] = []
    bad: list[str] = []
    line = batch_line(bdir)          # 权威来源，见 batch_line 的说明
    for run in sorted(p for p in bdir.iterdir() if (p / "spec.json").is_file()):
        spec = json.loads((run / "spec.json").read_text())
        if not spec.get("topo_enabled", True):
            continue                       # topo-off 是检测器自检，没有首达可言
        if not no_type:
            # 判型一律走子进程（rayon 会开满全部核心，这是 13 人共享的机器）。
            kt.type_run(run, timeout=type_timeout, max_intervals=max_intervals,
                        force=force, budget_s=type_budget)
        labels = ({} if (run / kt.TIMEOUT_MARK).exists()
                  else kt.knot_labels(run, force=False))
        t, censored = first_passage(labels, horizon=int(spec["n_prod"]), persist=persist)
        # 🔴 起点就已经打结的 run **必须剔除**，不能当成 t_first=0。
        # 04 的设计是从 build_plain_ring 的无结环起跑，所以这只会在两种情况下发生：
        # (a) 误用了上游的 Eq.5_1 打结构型；(b) 制备段就把结打上了。
        # 两种都是配置错误，静默留着会把中位数直接拉到 0。
        if t == 0.0 and not censored:
            bad.append(run.name)
            continue
        # 🔴 两条线共用本脚本，扫描轴不一样：restraint 线是 (N_bridge, k_off)，
        # Brackley 线是 (N_prot, eps_P)。`driver.run_axes` 是唯一的判别处 ——
        # 照抄 `ctd_n_bridge` 会让 Brackley 批次全部塌进 (0, 0) 那一格，
        # **不报错、图照画、结论全错**。列名保持 n_bridge/k_off 不变（下游已在用），
        # 含义由 `line` / `a1_name` / `a2_name` 三列说明。
        ax = driver.run_axes(spec, line)
        rows.append({
            "tag": run.name,
            "line": ax["line"],
            "a1_name": ax["a1_name"],
            "a2_name": ax["a2_name"],
            "n_bridge": ax["a1"],
            "k_off": ax["a2"],
            "tau_res": ax["tau_res"],
            "prep": int(spec.get("ctd_prep_steps", 0) or spec.get("prot_prep_steps", 0)),
            "n_labels": len(labels),
            "t_first": t,
            "censored": bool(censored),
            "horizon": int(spec["n_prod"]),
        })
    if bad and not quiet:
        print(f"  🔴 剔除 {len(bad)} 个**初态就已打结**的 run（首达无定义）："
              f"{', '.join(bad[:6])}{' …' if len(bad) > 6 else ''}", file=sys.stderr)
        print("     04 应当从 build_plain_ring 的无结环起跑 —— 检查 chain.init_config "
              "是不是误用了上游的 Eq.5_1 构型。", file=sys.stderr)
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default="")
    ap.add_argument("--persist", type=int, default=1000,
                    help="持久性窗口（步）。0 = 不过滤，**不推荐**，见 docstring")
    ap.add_argument("--persist-scan", type=int, nargs="*", default=[0, 1000, 10000],
                    help="额外扫这些窗口，检验结论对它不敏感")
    ap.add_argument("--type-timeout", type=float, default=600.0)
    ap.add_argument("--type-budget", type=float, default=300.0)
    ap.add_argument("--max-typed-intervals", type=int, default=20000)
    ap.add_argument("--force-retype", action="store_true")
    ap.add_argument("--no-type", action="store_true",
                    help="只读已有的 knot_labels.tsv，不起判型子进程")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    batch = args.batch or paths.latest_batch(STAGE)
    bdir = paths.batch_dir(STAGE, batch)
    print(f"批次: {paths.rel(bdir)}   persist={args.persist}")

    rows = scan(bdir, persist=args.persist, type_timeout=args.type_timeout,
                type_budget=args.type_budget, max_intervals=args.max_typed_intervals,
                force=args.force_retype, no_type=args.no_type)
    if not rows:
        print("没有可用的 run。")
        return 1

    cells: dict[tuple[int, float], list[dict]] = {}
    for r in rows:
        cells.setdefault((r["n_bridge"], r["k_off"]), []).append(r)

    # 表头跟着批次的线走（restraint: N_bridge/k_off；brackley: N_prot/eps_P）
    a1n, a2n = rows[0]["a1_name"], rows[0]["a2_name"]
    if len({r["line"] for r in rows}) > 1:
        raise SystemExit("这个批次里混了两条线的 run —— 它们的扫描轴不可比，"
                         "分开成两个批次再分析")
    print(f"\n{a1n:>9}{a2n:>8}{'tau_res':>10}{'副本':>5}{'首达':>5}"
          f"{'删失':>5}{'中位 t_first':>14}{'指数 tau':>12}{'CV':>7}")
    out_rows = []
    for key in sorted(cells):
        g = cells[key]
        t = np.array([x["t_first"] for x in g], float)
        e = np.array([not x["censored"] for x in g], bool)
        obs = t[e]
        cv = float(obs.std(ddof=1) / obs.mean()) if obs.size > 1 and obs.mean() else math.nan
        med = km_median(t, e)
        tau = exp_mle(t, e)
        print(f"{key[0]:>9}{key[1]:>8.3f}{g[0]['tau_res']:>10.0f}{len(g):>5}"
              f"{int(e.sum()):>5}{int((~e).sum()):>5}{med:>14.0f}{tau:>12.0f}{cv:>7.2f}")
        out_rows.append({"n_bridge": key[0], "k_off": key[1], "n": len(g),
                         "n_event": int(e.sum()), "n_censored": int((~e).sum()),
                         "median_t_first": med, "tau_exp": tau, "cv": cv})

    print("\n⚠️ CV 明显偏离 1.00 就说明**不是单指数**（多步串联有 lag），"
          "那正是计划文档六节的预测 1。别只报 tau。")
    print("⚠️ 删失比例高时中位数不可靠，以 Kaplan-Meier 的 P_res(t) 曲线为准。")

    # --- 持久性窗口的敏感性 -------------------------------------------------
    if args.persist_scan:
        print(f"\n=== persist 敏感性（中位 t_first）===")
        print(f"{a1n:>9}{a2n:>8} | " + " | ".join(f"δ={d:<7}" for d in args.persist_scan))
        for key in sorted(cells):
            cs = []
            for d in args.persist_scan:
                rr = scan(bdir, persist=d, type_timeout=args.type_timeout,
                          type_budget=args.type_budget,
                          max_intervals=args.max_typed_intervals,
                          force=False, no_type=True, quiet=True)
                g = [x for x in rr if (x["n_bridge"], x["k_off"]) == key]
                tt = np.array([x["t_first"] for x in g], float)
                ee = np.array([not x["censored"] for x in g], bool)
                med = km_median(tt, ee)
                cs.append(f"{med:9.0f}" if np.isfinite(med) else f"{'—':>9}")
            print(f"{key[0]:>9}{key[1]:>8.3f} | " + " | ".join(cs))

    out = bdir / "first_passage.tsv"
    with out.open("w") as fh:
        fh.write(f"# first_passage.py  batch={batch}  persist={args.persist}\n")
        fh.write("# t_first: 第一次判为有结且 persist 步内未回到无结；censored=1 表示"
                 "整个 n_prod 内没有首达（右删失，不是缺失）\n")
        cols = ["tag", "line", "a1_name", "a2_name", "n_bridge", "k_off", "tau_res", "prep",
                "n_labels", "t_first", "censored", "horizon"]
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
        fig, ax = plt.subplots(figsize=(6.4, 4.4))
        for key in sorted(cells):
            g = cells[key]
            t = np.array([x["t_first"] for x in g], float)
            e = np.array([not x["censored"] for x in g], bool)
            ts, s = kaplan_meier(t, e)
            ax.step(ts, 1.0 - s, where="post",
                    label=f"{a1n}={key[0]}, {a2n}={key[1]:g}")
        ax.set_xlabel("steps")
        ax.set_ylabel(r"$P_{res}(t)$  (fraction with a durable knot)")
        ax.set_title(f"first passage to a durable knot  ({batch}, δ={args.persist})")
        ax.set_ylim(0, 1)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        png = out.with_suffix(".png")
        fig.savefig(png, dpi=150)
        print(f"写出: {paths.rel(png)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
