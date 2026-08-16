#!/usr/bin/env python
"""Main result of step 03: B_topo as a function of filling fraction phi.

    B_topo = P_create - P_remove          denominator = number of passage events

Pipeline per run:

    passage_frames.f32  --pythonknot-->  knot_labels.tsv   (cached on disk)
    passage_log.tsv  +  knot_labels.tsv  --observables-->  B_topo, bootstrap CI

The knot typing is the only expensive part (about 1 ms per configuration) and is
cached in each run directory as `knot_labels.tsv`, so re-plotting is free.

Why B_topo and not P_knot: the soft-core mechanism's *attempt rate* rises with
density all by itself, so "denser means more knots" mixes the effect we want
with a trivial one. Dividing by the number of passage events removes it. See
docs/07 A2.

Usage (analysis env, any cwd):

    "${ANALYSIS_PY}" 03-H1-density/analysis/btopo_vs_density.py --batch A-smoke
    "${ANALYSIS_PY}" .../btopo_vs_density.py --batch B-tier --burn-in 2000000
    "${ANALYSIS_PY}" .../btopo_vs_density.py --batch B-tier --no-plot
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

_PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_PROJECT / "lib"))

from topolock import datafile, observables, paths  # noqa: E402
from topolock import knot_typing as kt  # noqa: E402

STAGE = "h1_density"


# ---------------------------------------------------------------------------


def analyse_run(run_dir: Path, *, burn_in: int, force: bool) -> dict:
    spec = json.loads((run_dir / "spec.json").read_text(encoding="utf-8"))
    # ⚠️ 必须走 read_run_passage_summary：每一段续跑都有自己的
    # passage_summary.part<k>.json，直接读不带后缀的那个只能拿到第一段。
    summ = datafile.read_run_passage_summary(run_dir)

    log = datafile.read_run_passage_log(run_dir)
    labels = kt.knot_labels(run_dir, force=force) if not (run_dir / kt.TIMEOUT_MARK).exists() else {}

    # 截断步之后的事件没有构型可判，必须整段丢掉（那是一段干净的时间窗口，
    # 不是有偏抽样 —— 抽稀保留会系统性压低密集事件区）。
    # `frames_truncated_at_step` 是**第一个没能存下来**的构型的步数，所以能用的是
    # step_curr **严格小于**它的那些事件 —— 正好等于它的那个事件只有前半个构型。
    #
    # 这只是"提前说明"：真正兜底的是 `passage_statistics` —— 它对查不到结型的
    # 区间一律丢弃并计入 n_dropped_no_label，所以即使这里的 cut 判断偏了，
    # 也不会有没有构型的事件混进 B_topo。
    cut = summ.get("frames_truncated_at_step")
    n_after_cut = 0
    if cut is not None and len(log):
        n_after_cut = int((log["step_curr"] >= cut).sum())
        log = log[log["step_curr"] < cut]

    n_before_burn = 0
    if burn_in and len(log):
        n_before_burn = int((log["step_prev"] < burn_in).sum())
        log = log[log["step_prev"] >= burn_in]

    st = observables.passage_statistics(log, labels, n_boot=2000,
                                        seed=int(spec["seed"]) % (2 ** 31))

    # P_knot 走稀疏轨迹（那是按时间均匀取样的；事件相邻构型是按事件取样的，
    # 拿它算 P_knot 会系统性偏向"刚发生过穿越"的构型）。
    traj = datafile.read_run_trajectory(run_dir)
    keep = traj.steps >= burn_in
    traj_labels = None
    if keep.any():
        traj_labels = kt.traj_labels(run_dir, traj, keep, force=force)

    n_beads = int(spec["n_beads"])
    radius = spec.get("sphere_radius")
    rg = np.sqrt(((traj.coords - traj.coords.mean(axis=1, keepdims=True)) ** 2)
                 .sum(axis=2).mean(axis=1))

    # writhe：**在整个 phi 范围上都算得动**的结构量（O(N^2)，实测 0.30 s/帧，
    # 稀疏轨迹约 80 帧/run，所以每个 run 约 25 秒）。
    # 判型在 phi >= 0.10 就跑不动了（见 type_run），但 |Wr| 照常可测，
    # 而它随缠绕程度单调上升 —— 高密度区唯一还有动态范围的量。
    #
    # ⚠️ 它**不是拓扑不变量**：同一个结型的不同构象 Wr 不同，构象涨落也进来了。
    # 只能当"缠绕程度"的代理量报，不能替代结型。符号的意义见 observables.writhe。
    wr = _writhe_cached(run_dir, traj)[keep] if keep.any() else np.empty(0)
    return {
        "tag": run_dir.name,
        "group": "control" if not spec.get("topo_enabled", True) else "production",
        "sphere_radius": radius,
        "phi": 0.0 if radius is None else n_beads / (8.0 * radius ** 3),
        "seed": spec["seed"],
        "n_prod": spec["n_prod"],
        "n_intervals_total": summ.get("n_intervals"),
        # ⚠️ 检出的**全部**穿越数，与 n_pass 不同：n_pass 只数判得出结型的那些。
        # 尝试率必须用这一个 —— 高 phi 判型跳过时 n_pass 是 0，拿它算率会得到
        # "密度越高尝试越少"这种明显错误的曲线。
        "n_events_detected": summ.get("n_events", 0),
        "n_events_dropped_after_cut": n_after_cut,
        "n_events_dropped_burn_in": n_before_burn,
        "Rg_mean": float(rg[keep].mean()) if keep.any() else float("nan"),
        "Rg_std": float(rg[keep].std()) if keep.any() else float("nan"),
        "P_knot": observables.p_knot(traj_labels) if traj_labels else float("nan"),
        "n_traj_typed": len(traj_labels) if traj_labels else 0,
        "writhe_mean": float(wr.mean()) if wr.size else float("nan"),
        "abs_writhe_mean": float(np.abs(wr).mean()) if wr.size else float("nan"),
        "abs_writhe_std": float(np.abs(wr).std()) if wr.size else float("nan"),
        **st,
    }


def _writhe_cached(run_dir: Path, traj) -> np.ndarray:
    """整条稀疏轨迹每帧的 writhe，缓存到 writhe.tsv。

    0.30 s/帧 × 80 帧 = 24 秒/run，本身不贵；但 `--burn-in-scan` 会对每个 burn-in
    重跑一遍 analyse_run，不缓存就是白算 N 遍。
    """
    cache = run_dir / "writhe.tsv"
    if cache.exists():
        arr = np.atleast_1d(np.genfromtxt(cache, names=("step", "wr"),
                                          dtype=[("step", "i8"), ("wr", "f8")],
                                          comments="#"))
        got = dict(zip(arr["step"].tolist(), arr["wr"].tolist()))
        if set(traj.steps.tolist()) <= set(got):
            return np.array([got[int(s)] for s in traj.steps])
    wr = np.array([observables.writhe(c, closed=True) for c in traj.coords])
    cache.write_text("\n".join(["# step\twr"]
                                + [f"{int(s)}\t{w:.6f}" for s, w in zip(traj.steps, wr)])
                     + "\n", encoding="utf-8")
    return wr


# ---------------------------------------------------------------------------


def pool_by_phi(rows: list[dict]) -> list[dict]:
    """把同一个 phi 的副本合并成一个点。

    ⚠️ 合并的是**计数**（分子分母各自相加），不是把各副本的 B_topo 求平均。
    求平均会给事件少的副本同样的权重，而它们的 B_topo 噪声大得多。
    """
    out = []
    for phi in sorted({r["phi"] for r in rows}):
        grp = [r for r in rows if r["phi"] == phi]
        n_pass = sum(r["n_pass"] for r in grp)
        n_create = sum(r["n_create"] for r in grp)
        n_remove = sum(r["n_remove"] for r in grp)
        n_un = sum(r["n_pass_from_unknot"] for r in grp)
        n_kn = sum(r["n_pass_from_knot"] for r in grp)
        pk = [r["P_knot"] for r in grp if np.isfinite(r["P_knot"])]
        # 各副本独立，合并点的误差按副本间的散布估，而不是重跑一次 bootstrap
        b = [r["B_topo"] for r in grp if np.isfinite(r["B_topo"])]
        out.append({
            "phi": phi,
            "sphere_radius": grp[0]["sphere_radius"],
            "n_runs": len(grp),
            "n_pass": n_pass,
            "n_create": n_create,
            "n_remove": n_remove,
            "n_pass_from_unknot": n_un,
            "n_pass_from_knot": n_kn,
            # 分母按起始态分开，理由见 observables.passage_statistics 的
            # 「两个分母」一节。共用分母那版在稳态下恒为 0，没有信息量。
            "P_create": n_create / n_un if n_un else float("nan"),
            "P_remove": n_remove / n_kn if n_kn else float("nan"),
            "B_topo": ((n_create / n_un if n_un else float("nan"))
                       - (n_remove / n_kn if n_kn else float("nan"))),
            "B_topo_common_denom": (n_create - n_remove) / n_pass if n_pass else float("nan"),
            "small_sample": bool(min(n_un, n_kn) < 20),
            "B_topo_se_between_runs": (float(np.std(b, ddof=1) / np.sqrt(len(b)))
                                       if len(b) > 1 else float("nan")),
            "B_topo_se_bootstrap": float(np.sqrt(sum(
                r["B_topo_se"] ** 2 * (r["n_pass"] / n_pass) ** 2
                for r in grp if np.isfinite(r["B_topo_se"])))) if n_pass else float("nan"),
            "P_knot": float(np.mean(pk)) if pk else float("nan"),
            "abs_writhe_mean": float(np.nanmean([r["abs_writhe_mean"] for r in grp])),
            "Rg_mean": float(np.mean([r["Rg_mean"] for r in grp])),
            "events_per_1e6_steps": (1e6 * sum(r["n_events_detected"] for r in grp)
                                     / sum(r["n_prod"] for r in grp)),
            "n_events_detected": sum(r["n_events_detected"] for r in grp),
        })
    return out


# ---------------------------------------------------------------------------


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default=None, help="batch name (default: most recent)")
    ap.add_argument("--burn-in", type=int, default=0,
                    help="discard passages before this step (transient). Whatever you "
                         "pass ends up in the output table -- report it.")
    ap.add_argument("--force-retype", action="store_true",
                    help="recompute the cached knot labels")
    ap.add_argument("--tags", nargs="*", default=None,
                    help="only analyse these run directories (default: all)")
    ap.add_argument("--burn-in-scan", nargs="*", type=int, default=None,
                    help="also recompute B_topo at these burn-in values and print the "
                         "table, to show whether the conclusion depends on where the "
                         "transient is cut (plan.md 4.2 requires this). Cheap: the "
                         "knot labels are already cached")
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--type-timeout", type=float, default=1200.0,
                    help="seconds allowed for knot typing per run before that run is "
                         "given up on (default 1200). Typing cost explodes with phi -- "
                         "see knot_typing.type_run()")
    ap.add_argument("--max-typed-intervals", type=int, default=20000,
                    help="cap on how many event-bearing intervals get typed per run; "
                         "0 = no cap. Subsampling is uniform over intervals, which is "
                         "unbiased for the B_topo ratio")
    ap.add_argument("--type-budget", type=float, default=300.0,
                    help="seconds of knot typing allowed per run. The worker times one "
                         "frame first and subsamples so the total fits; a run whose "
                         "single frame already blows the budget is skipped outright")
    args = ap.parse_args()

    # 判型的 worker 入口已经搬到 `topolock.knot_typing`（2026-08-15，步骤 04 也要用）。
    # 原来这里有一个 `--type-run` 的隐藏分支，`type_run()` 起子进程时调的就是本脚本
    # 自己；现在子进程走 `python -m topolock.knot_typing --type-run <dir>`。
    # 预算也不再靠改模块全局量，而是显式传给 `kt.type_run(budget_s=...)`。

    batch = args.batch or paths.latest_batch(STAGE)
    root = paths.batch_dir(STAGE, batch)
    dirs = sorted(p for p in root.iterdir() if (p / "spec.json").exists())
    if args.tags:
        want = set(args.tags)
        dirs = [p for p in dirs if p.name in want]
    if not dirs:
        print(f"no runs with spec.json under {paths.rel(root)}", file=sys.stderr)
        return 2

    rows = []
    for d in dirs:
        try:
            kt.type_run(d, timeout=args.type_timeout,
                        max_intervals=args.max_typed_intervals,
                        force=args.force_retype, budget_s=args.type_budget)
            rows.append(analyse_run(d, burn_in=args.burn_in, force=args.force_retype))
        except Exception as exc:
            print(f"  !! {d.name}: {type(exc).__name__}: {exc}", file=sys.stderr)
    if not rows:
        return 2

    prod = [r for r in rows if r["group"] == "production"]
    ctrl = [r for r in rows if r["group"] == "control"]

    gave_up = [d.name for d in dirs if (d / kt.TIMEOUT_MARK).exists()]
    if gave_up:
        print(f"!! knot typing gave up on {len(gave_up)} run(s) after "
              f"{args.type_timeout:.0f} s each: {', '.join(gave_up)}")
        print("   Those runs have no B_topo. This is not a bug -- at high filling "
              "fraction the ring becomes so knotted that Alexander-polynomial typing "
              "is not tractable. See knot_typing.type_run() for the measured cost vs phi.")
        print()

    # --- 对照跑先看：它不为 0 的话，下面所有数都不用看了 ---------------------
    print(f"batch {batch}   burn-in {args.burn_in}")
    print()
    if ctrl:
        bad = [r for r in ctrl if r["n_pass"] > 0]
        print("control runs (no topo segment -- B_topo must be undefined, 0 passages):")
        for r in ctrl:
            print(f"  {r['tag']:<24} phi={r['phi']:.3f}  passages={r['n_pass']}")
        print("  => " + ("PASS: the detector has no false positives"
                         if not bad else
                         f"FAIL: {len(bad)} control run(s) reported passages; every "
                         "B_topo below is meaningless"))
    else:
        print("!! no control runs in this batch -- the main acceptance criterion of "
              "step 03 is not covered")
    print()

    # --- 逐 run ------------------------------------------------------------
    print(f"{'tag':<24} {'phi':>6} {'Rg':>6} {'|Wr|':>6} {'nP':>7} {'fromUN':>7} "
          f"{'fromKN':>7} {'crt':>4} {'rmv':>4} {'P_crt':>7} {'P_rmv':>7} "
          f"{'B_topo':>9} {'+-se':>8} {'P_knot':>7}")
    print("-" * 122)
    for r in rows:
        print(f"{r['tag']:<24} {r['phi']:>6.3f} {r['Rg_mean']:>6.2f} "
              f"{r['abs_writhe_mean']:>6.2f} {r['n_pass']:>7} "
              f"{r['n_pass_from_unknot']:>7} {r['n_pass_from_knot']:>7} "
              f"{r['n_create']:>4} {r['n_remove']:>4} {r['P_create']:>7.3f} "
              f"{r['P_remove']:>7.3f} {r['B_topo']:>9.4f} "
              f"{r['B_topo_se']:>8.4f} {r['P_knot']:>7.3f}")
    print()

    pooled = pool_by_phi(prod)
    print("pooled over replicas (counts summed, not B_topo averaged):")
    print("SMALL SAMPLE = fewer than 20 passages starting from one of the two states;"
          "\n  B_topo is then a ratio like 2/2 = 1.000 and the bootstrap error bar is "
          "misleadingly tight\n  (it is dominated by the other, huge denominator).")
    print(f"{'phi':>6} {'R':>7} {'runs':>5} {'n_pass':>9} {'B_topo':>9} {'se(boot)':>9} "
          f"{'se(runs)':>9} {'P_knot':>7} {'Rg':>6} {'|Wr|':>6} {'events/1e6':>11}")
    print("-" * 100)
    for p in pooled:
        r_txt = "-" if p["sphere_radius"] is None else f"{p['sphere_radius']:.2f}"
        flag = "  <-- SMALL SAMPLE, B_topo not meaningful" if p["small_sample"] else ""
        print(f"{p['phi']:>6.3f} {r_txt:>7} "
              f"{p['n_runs']:>5} {p['n_pass']:>9} {p['B_topo']:>9.4f} "
              f"{p['B_topo_se_bootstrap']:>9.4f} {p['B_topo_se_between_runs']:>9.4f} "
              f"{p['P_knot']:>7.3f} {p['Rg_mean']:>6.2f} {p['abs_writhe_mean']:>6.2f} "
              f"{p['events_per_1e6_steps']:>11.1f}{flag}")
    print()
    print("events/1e6 rising with phi is EXPECTED -- that is the trivial effect (b) "
          "that dividing by n_pass removes. Seeing it is a check, not a result.")
    print()
    print("B_topo uses SEPARATE denominators: P_create over passages that started "
          "unknotted, P_remove over passages that started knotted. The common-"
          "denominator form is ~0 by a counting identity in any steady state "
          "(up-crossings and down-crossings of a two-state process differ by at most "
          "one) -- it is reported as B_topo_common_denom for exactly that reason.")
    print(f"{'phi':>6} {'B_common':>10}   (must be ~0; not a physics result)")
    for p in pooled:
        print(f"{p['phi']:>6.3f} {p['B_topo_common_denom']:>10.5f}")

    # 分析产物跟数据放一起，`analysis/` 只放脚本 —— 与 01 的
    # `outfile/<批次>/knot_decay.{png,tsv}` 同一个约定。
    # --- 稳态检验：结论对 burn-in 敏不敏感 -----------------------------------
    if args.burn_in_scan:
        print()
        print("burn-in sensitivity (plan.md 4.2: statistics must come from the "
              "steady state, and the discarded window must be stated)")
        print(f"{'burn-in':>10} " + " ".join(f"{'phi='+format(x,'.3f'):>12}"
                                             for x in sorted({r['phi'] for r in prod})))
        for b in sorted(set(args.burn_in_scan) | {args.burn_in}):
            scan = []
            for d in dirs:
                try:
                    scan.append(analyse_run(d, burn_in=b, force=False))
                except Exception:
                    pass
            pooled_b = pool_by_phi([r for r in scan if r["group"] == "production"])
            cells = []
            for x in sorted({r["phi"] for r in prod}):
                m = [q for q in pooled_b if q["phi"] == x]
                if not m:
                    cells.append(f"{'-':>12}")
                else:
                    tag = "*" if m[0]["small_sample"] else " "
                    cells.append(f"{m[0]['B_topo']:>11.3f}{tag}")
            print(f"{b:>10} " + " ".join(cells))
        print("           * = small sample, not a measurement")

    out_dir = root
    _write_tsv(out_dir / "btopo_per_run.tsv", rows)
    _write_tsv(out_dir / "btopo_vs_phi.tsv", pooled)
    (out_dir / "btopo_vs_phi.json").write_text(
        json.dumps({"batch": batch, "burn_in": args.burn_in,
                    "per_run": rows, "pooled": pooled}, indent=2, default=str),
        encoding="utf-8")
    print(f"\nwrote {paths.rel(out_dir)}/btopo_{{per_run,vs_phi}}.tsv")

    if not args.no_plot and pooled:
        _plot(pooled, prod, out_dir / "btopo_vs_phi.png", batch)
        print(f"wrote {paths.rel(out_dir / 'btopo_vs_phi.png')}")
    return 0


def _write_tsv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    cols = list(rows[0].keys())
    lines = ["\t".join(cols)]
    lines += ["\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols)
              for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _plot(pooled: list[dict], per_run: list[dict], path: Path, batch: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    phi = np.array([p["phi"] for p in pooled])
    b = np.array([p["B_topo"] for p in pooled])
    se = np.array([max(p["B_topo_se_bootstrap"],
                       0.0 if not np.isfinite(p["B_topo_se_between_runs"])
                       else p["B_topo_se_between_runs"]) for p in pooled])

    fig, axes = plt.subplots(1, 4, figsize=(19, 4.4))

    ax = axes[0]
    ax.axhline(0.0, color="0.6", lw=1, ls="--")
    small = np.array([p["small_sample"] for p in pooled])
    ax.errorbar(phi[~small], b[~small], yerr=se[~small], marker="o", capsize=3, lw=1.5,
                label="measured")
    if small.any():
        ax.plot(phi[small], b[small], "o", mfc="none", mec="tab:red", ms=9,
                label="small sample (not meaningful)")
        ax.legend(fontsize=8)
    for r in per_run:
        ax.plot(r["phi"], r["B_topo"], ".", color="0.7", ms=5, zorder=0)
    ax.set_xlabel(r"filling fraction $\phi = N/(8R^3)$")
    ax.set_ylabel(r"$B_{\rm topo} = P_{\rm create} - P_{\rm remove}$")
    ax.set_title("net knotting bias per passage")

    ax = axes[1]
    ax.plot(phi, [p["P_knot"] for p in pooled], marker="s", lw=1.5)
    ax.set_xlabel(r"$\phi$")
    ax.set_ylabel(r"$P_{\rm knot}$")
    ax.set_title("knotted fraction")

    ax = axes[2]
    ax.semilogy(phi, [p["events_per_1e6_steps"] for p in pooled], marker="^", lw=1.5,
                color="tab:red")
    ax.set_xlabel(r"$\phi$")
    ax.set_ylabel(r"passages per $10^6$ steps")
    ax.set_title("attempt rate (the trivial effect,\nremoved by the $n_{\\rm pass}$ denominator)")

    # |Wr| 是高密度区唯一还测得动的量：判型在 phi >= 0.10 就跑不完了
    ax = axes[3]
    ax.plot(phi, [p["abs_writhe_mean"] for p in pooled], marker="D", lw=1.5,
            color="tab:green")
    ax.set_xlabel(r"$\phi$")
    ax.set_ylabel(r"$\langle |Wr| \rangle$")
    ax.set_title("entanglement proxy\n(measurable where knot typing is not)")

    fig.suptitle(f"step 03 -- H1 density, batch {batch}")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    raise SystemExit(main())
