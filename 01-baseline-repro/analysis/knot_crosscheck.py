#!/usr/bin/env python
"""结型判定的双实现对拍：KymoKnot（knots.py）vs pythonknot（knots_pk.py）。

为什么要做这件事
----------------
步骤 01 的全部意义是"证明链路可信"。结型判定是这条链路上唯一一个我们既没写、
也没法完全审计的环节 —— KymoKnot 是 2018 年的 C 程序，pythonknot 的 Rust 后端
源码根本不公开。对这种环节，**唯一有说服力的验证是拿第二个独立实现对拍**。

两者独立到什么程度：不同语言、不同符号计算路径（两点求值 vs 完整多项式）、
不同查表（893 条数对 vs 251 条多项式）、不同开链闭合（最小干扰 vs 凸包）、
不同结区搜索（bottom-up vs top-down 二分）。它们唯一共享的是 KMT 化简这个思路
和 Alexander 不变量本身。所以"两边逐帧一致"是**有信息量的**，不是同一个算法
跑了两遍。

⚠️ 一致 ≠ 正确。两者都基于 Alexander 不变量，因此**共享同一批盲区**：
   - 都区分不了左右手三叶结（镜像结的 Alexander 不变量相同）
   - 都可能被 Alexander 多项式相同的不同结型骗过
   手性结论仍然只能靠结区平均 writhe 的符号，两边一致救不了这一条。

怎么用
------
    source tools/common.sh
    "${ANALYSIS_PY}" 01-baseline-repro/analysis/knot_crosscheck.py C-1e8x8

KymoKnot 那一侧**直接读已有的 knot_series.tsv，不重算** —— 打结帧 5.1 s/帧，
重算 1616 帧要两小时多，而结果就在磁盘上。pythonknot 那侧 2.6 ms/帧，全批次
几秒钟。所以整个对拍几乎不花 CPU，没有"提交批量作业"的问题。

缺 knot_series.tsv 的 run 会被跳过并列出来 —— 先跑 knot_decay.py 补上。
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

import numpy as np

_PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_PROJECT / "lib"))

from topolock import datafile, knots_pk, paths  # noqa: E402

STAGE = "baseline_repro"

# knot_series.tsv 里 KymoKnot 对未打结的写法。knots_pk 已经把 pythonknot 的
# 原始 "1" 归一化成同一个词，所以两边可以直接比字符串。
UNKNOT = "UN"


def read_kymo_series(run_dir: Path) -> dict[int, str] | None:
    """读 knot_decay.py 落盘的 KymoKnot 结果。返回 {frame: label}。

    表头两行：第一行是 `# chunk_size=... seed=...` 参数注释，第二行是列名。
    """
    f = run_dir / "knot_series.tsv"
    if not f.exists():
        return None
    out: dict[int, str] = {}
    for line in f.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if parts[0] == "frame":          # 列名行
            continue
        out[int(parts[0])] = parts[-1]
    return out


def _composite_matches(kymo_label: str, pk_poly: str) -> bool:
    """KymoKnot 报的合成结标签，是不是 pythonknot 那个多项式的一个合法分解。

    KymoKnot 的合成结标签形如 `3_1#5_1`。把它拆成分量，看在 pythonknot 的候选
    分解集合里有没有同一组（顺序无关）。

    ⚠️ 分解不唯一是 Alexander 不变量的固有性质：3_1#5_1 的多项式同时也等于
    Δ(3_1)·Δ(10_132)，因为 10_132 与 5_1 的 Alexander 多项式相同。所以这里
    只要求 KymoKnot 的读法**在候选集里**，不要求它是唯一候选 —— 两个独立实现
    落到同一个 Alexander 类，就是 Alexander 方法能给出的全部信息。
    """
    if "#" not in kymo_label:
        return False
    want = tuple(sorted(kymo_label.split("#")))
    return any(tuple(sorted(c)) == want for c in knots_pk.factor_composite(pk_poly))


def crosscheck_run(run_dir: Path, *, threads: int) -> list[tuple] | None:
    """一个 run 的逐帧对拍。返回 [(frame, step, kymo, pk), ...]。"""
    kymo = read_kymo_series(run_dir)
    if not kymo:
        return None

    traj = datafile.read_run_trajectory(run_dir)
    coords = np.asarray(traj.coords)
    steps = list(getattr(traj, "steps", range(len(coords))))

    # ⚠️ ring 不重复首点 —— pythonknot 内部自己闭合。跟 KymoKnot 的约定相反。
    pk = knots_pk.knot_types(coords, ring=True, threads=threads)

    rows = []
    for i, lab_pk in enumerate(pk):
        if i not in kymo:                 # KymoKnot 侧帧数可能少（分析在续跑前做的）
            continue
        rows.append((i, steps[i] if i < len(steps) else -1, kymo[i], lab_pk))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("batch", nargs="?", default=None,
                    help="批次名（outfile/ 下的子目录）。省略则取最新的一个")
    ap.add_argument("--threads", type=int, default=1,
                    help="pythonknot 的 rayon 线程数。默认 1 —— 别跟副本级并行叠加")
    ap.add_argument("--out", type=Path, default=None,
                    help="逐帧结果 TSV 的落点。默认写进批次目录")
    args = ap.parse_args()

    if not knots_pk.available():
        print("pythonknot 不可用。它只装在分析环境：", file=sys.stderr)
        print("    ~/miniforge3/envs/md_analysis/bin/pip install pythonknot", file=sys.stderr)
        return 2

    out_root = paths.outfile_dir(STAGE)
    if args.batch:
        batch_dir = out_root / args.batch
    else:
        cands = sorted((d for d in out_root.iterdir() if d.is_dir()),
                       key=lambda d: d.stat().st_mtime)
        if not cands:
            print(f"{out_root} 下没有批次目录", file=sys.stderr)
            return 1
        batch_dir = cands[-1]
    if not batch_dir.is_dir():
        print(f"批次目录不存在: {batch_dir}", file=sys.stderr)
        return 1

    run_dirs = sorted(d for d in batch_dir.iterdir()
                      if d.is_dir() and (d / "spec.json").exists())
    print(f"批次: {batch_dir.name}   run 数: {len(run_dirs)}")
    print(f"pythonknot {knots_pk.version()}  |  KymoKnot 结果读自 knot_series.tsv（不重算）")
    print()

    all_rows: list[tuple] = []
    skipped: list[str] = []
    for d in run_dirs:
        rows = crosscheck_run(d, threads=args.threads)
        if rows is None:
            skipped.append(d.name)
            continue
        all_rows.extend((d.name, *r) for r in rows)

    if skipped:
        print(f"跳过 {len(skipped)} 个缺 knot_series.tsv 的 run: {', '.join(skipped)}")
        print("  （先跑 knot_decay.py 补上）\n")
    if not all_rows:
        print("没有可对拍的帧。", file=sys.stderr)
        return 1

    # ---- 落盘逐帧结果 -------------------------------------------------------
    out_tsv = args.out or (batch_dir / "knot_crosscheck.tsv")
    with out_tsv.open("w") as fh:
        fh.write(f"# pythonknot={knots_pk.version()}  kymoknot=knot_series.tsv\n")
        fh.write("run\tframe\tstep\tkymoknot\tpythonknot\tagree\n")
        for run, frame, step, k, p in all_rows:
            fh.write(f"{run}\t{frame}\t{step}\t{k}\t{p}\t{int(k == p)}\n")

    # ---- 打分 ---------------------------------------------------------------
    #
    # 三档，不是两档。中间那档是本次对拍最值得记住的东西：pythonknot 查表未命中
    # 时会把 **Alexander 多项式原样吐出来**，而合成结的多项式就是各分量之积。
    # 所以 "KymoKnot 说 3_1#5_1" 和 "pythonknot 说 1-2t+3t²-3t³+3t⁴-2t⁵+t⁶"
    # 是同一个判断的两种写法，字符串不等但**结论一致**。
    # 把它算成分歧会低估一致率，算成精确一致又抹掉了"这里发生过一次因式分解"。
    n = len(all_rows)
    exact = equiv = 0
    real_dis: list[tuple] = []
    equiv_rows: list[tuple] = []
    for run, f, s, k, p in all_rows:
        if k == p:
            exact += 1
        elif knots_pk.is_unresolved(p) and _composite_matches(k, p):
            equiv += 1
            equiv_rows.append((run, f, s, k, p))
        else:
            real_dis.append((run, f, s, k, p))

    # 二分判据：打没打结。衰减曲线只依赖这个，所以它比精确结型更要紧。
    # 未命中的多项式一律算"打结"—— Δ(t)=1 的 unknot 会被表命中成 "1"。
    def _knotted(lab: str) -> bool:
        return lab != UNKNOT

    binary = sum(1 for _, _, _, k, p in all_rows if _knotted(k) == _knotted(p))

    print("=" * 66)
    print(f"总帧数 {n}")
    print(f"  精确结型一致     {exact:5d} / {n}   {exact / n:7.2%}")
    print(f"  等价一致（合成结）{equiv:5d} / {n}   {equiv / n:7.2%}   <- 多项式因式分解后相符")
    print(f"  合计一致         {exact + equiv:5d} / {n}   {(exact + equiv) / n:7.2%}")
    print(f"  打结/未打结一致   {binary:5d} / {n}   {binary / n:7.2%}   <- 衰减曲线只依赖这个")
    print("=" * 66)

    if equiv_rows:
        print(f"\n等价一致的 {len(equiv_rows)} 帧（pythonknot 未命中，多项式可分解）：\n")
        for run, f, s, k, p in equiv_rows[:10]:
            cands = knots_pk.factor_composite(p)
            joined = "  或  ".join("#".join(c) for c in cands) or "（分解不出来）"
            print(f"  {run} frame={f} step={s}")
            print(f"      KymoKnot   : {k}")
            print(f"      pythonknot : {p}")
            print(f"      可分解为   : {joined}")
        if len(equiv_rows) > 10:
            print(f"  ... 其余 {len(equiv_rows) - 10} 帧见 {out_tsv.name}")

    # ---- 真分歧明细 ---------------------------------------------------------
    if not real_dis:
        print("\n零真分歧。")
    else:
        print(f"\n⚠️ 真分歧 {len(real_dis)} 帧，按 (KymoKnot -> pythonknot) 归类：\n")
        pairs = Counter((k, p) for _, _, _, k, p in real_dis)
        for (k, p), c in pairs.most_common():
            flag = ""
            if knots_pk.is_unresolved(p):
                flag = "   <- pythonknot 未命中且分解不出与 KymoKnot 相符的组合"
            elif _knotted(k) != _knotted(p):
                flag = "   <- ⚠️⚠️ 打结/未打结判据本身不一致"
            print(f"  {c:5d} 帧   {k:14s} -> {p:14s}{flag}")

        print("\n前 20 帧明细：")
        print(f"  {'run':16s} {'frame':>6s} {'step':>12s}  {'KymoKnot':14s} {'pythonknot'}")
        for run, f, s, k, p in real_dis[:20]:
            print(f"  {run:16s} {f:6d} {s:12d}  {k:14s} {p}")
        if len(real_dis) > 20:
            print(f"  ... 其余 {len(real_dis) - 20} 帧见 {out_tsv.name}")

    # ---- 各自的结型分布 -----------------------------------------------------
    print("\n结型分布对比：")
    ck = Counter(k for _, _, _, k, _ in all_rows)
    cp = Counter(p for _, _, _, _, p in all_rows)
    for lab in sorted(set(ck) | set(cp), key=lambda x: -(ck.get(x, 0) + cp.get(x, 0))):
        print(f"  {lab:14s} KymoKnot {ck.get(lab, 0):5d}   pythonknot {cp.get(lab, 0):5d}")

    print(f"\n逐帧结果: {paths.rel(out_tsv)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
