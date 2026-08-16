"""结型判定的带缓存执行层：子进程隔离 + 超时 + 预算 + 缓存过期检测。

**2026-08-15 从 `03-H1-density/analysis/btopo_vs_density.py` 提取到这里**，
因为步骤 04 也要用。函数体逐字未改，只把三处对调用方式的隐式依赖换成显式参数：

    _IN_WORKER（读 sys.argv）    -> allow_in_process 参数
    _TYPE_BUDGET_S（globals() 改写）-> budget_s 参数
    子进程入口 = 03 的脚本自己    -> `-m topolock.knot_typing`

🔴 **这个模块存在的理由是三条「错了不报错」的保护，别绕过它直接调 knots_pk**：

1. **判型必须在子进程里做。** pythonknot 的 Rust 后端走 rayon 的默认线程数
   = 全部核心，实测父进程飙到 **128 线程 / 1631% CPU**，把同机在跑的 16 个
   MD worker 直接挤掉。而且 `signal.alarm` 打断不了 Rust 调用，超时只能靠
   `subprocess.run(timeout=)`。所以 `knot_labels()` 默认 `allow_in_process=False`
   —— 父进程只读缓存，重活一律走 `type_run()`。
2. **缓存会过期。** 边跑边分析时 run 还在长事件；只看"缓存在不在"会拿到一份
   只覆盖前半段的缓存，新事件被当成"查不到结型"**默默丢掉** —— 最终数字只反映
   批次早期且不报错。靠 `# from_frames` 头与当前构型数比对来堵。
3. **Rust 会 panic**，`PanicException` 继承自 `BaseException`，`except Exception`
   拦不住。panic 的帧一律**丢弃而不是猜** —— 猜成 unknot 会系统性抬高 P_remove。

判型本身用 pythonknot（1.0 ms/帧）而不是 KymoKnot（打结帧 5.1 s/帧）；两者在 01 的
C-1e8x8 批次上 **1616 帧 100% 一致**。⚠️ 但只用它的 **unknot / knotted 二分**，
具体素结身份不参与统计（见 `observables.is_unknotted`）。

worker 入口（`type_run` 起的子进程，不要手动调）：

    python -m topolock.knot_typing --type-run <run_dir> [--type-budget S]
                                   [--max-typed-intervals N] [--force-retype]
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

_LIB = Path(__file__).resolve().parents[1]
if __package__ in (None, ""):            # 被当脚本跑时，先把 lib/ 放进 sys.path
    sys.path.insert(0, str(_LIB))

from topolock import datafile  # noqa: E402

__all__ = ["LABEL_FILE", "TIMEOUT_MARK", "PANIC", "DEFAULT_BUDGET_S",
           "type_run", "knot_labels", "traj_labels", "type_one", "frame_cost"]

LABEL_FILE = "knot_labels.tsv"
TIMEOUT_MARK = "knot_labels.timeout"
PANIC = "PANIC"
# 每个 run 的判型预算（秒）。由 --type-budget / budget_s 覆盖。
DEFAULT_BUDGET_S = 300.0

# 兼容旧名：03 的脚本里原来用的是模块级 _PANIC
_PANIC = PANIC


def type_run(run_dir: Path, *, timeout: float, max_intervals: int,
             force: bool, budget_s: float = DEFAULT_BUDGET_S) -> None:
    """把一个 run 的判型放到**子进程**里做，超时就放弃这个 run 并留下标记。

    ⚠️ 为什么必须隔离到子进程：判型代价随填充分数**爆炸式**上升，
    2026-08-12 实测（每帧，N=1000）：

        phi=0     0.01 s   UN
        phi=0.02  0.01 s   4 次多项式
        phi=0.05  0.05 s   9_22
        phi=0.10  3.56 s   >=17 次多项式
        phi=0.20  >90 s    判不出来
        phi=0.30  >90 s    判不出来

    链越挤，结越复杂，Alexander 行列式的规模跟着涨。而且 Rust 后端在最复杂的
    那些构型上会 **panic**（`knots_pk._call_resilient`）。两件事都无法在同一个
    进程里安全地设上限：`signal.alarm` 打断不了 Rust 调用。

    所以：子进程 + `subprocess.run(timeout=...)`。超时的 run 留一个标记文件，
    分析照常完成，并**明说哪些 phi 点没能判型** —— 悄悄给个 nan 比报错更糟。
    """
    cache = run_dir / LABEL_FILE
    mark = run_dir / TIMEOUT_MARK
    # ⚠️ **缓存会过期。** 边跑边分析时 run 还在长事件；若只看"缓存在不在"，
    # 批次跑完之后再分析会拿到一份只覆盖前半段的缓存，而新事件会被当成
    # "查不到结型"默默丢掉 —— 最终数字只反映批次早期，且**不报错**。
    # 所以把"这份缓存是从多少个构型算出来的"写进头里，跟当前的构型数比对。
    stale = False
    if cache.exists():
        head = cache.read_text(encoding="utf-8").split("\n")[:4]
        want = next((int(h.split()[-1]) for h in head if h.startswith("# from_frames")),
                    None)
        # 只数索引行，**别调 read_run_passage_frames** —— 那会把整个 .f32 读进内存，
        # phi=0.30 的那个文件是 GB 级的，只为拿一个计数不值得。
        have = sum(
            1 for f in datafile.run_parts(run_dir, datafile.PASSAGE_FRAMES_INDEX)
            for line in f.read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        )
        stale = want is None or want != have
    if cache.exists() and not force and not stale:
        return
    if mark.exists() and not force and not stale:
        return
    mark.unlink(missing_ok=True)
    # ⚠️ 用 `-m` 而不是脚本路径：本模块 `from topolock import ...`，直接按文件跑
    # 会把 `lib/topolock/` 而不是 `lib/` 放进 sys.path，导入必挂。
    # PYTHONPATH 从 __file__ 推导，不写死路径（可移植性要求）。
    cmd = [sys.executable, "-m", "topolock.knot_typing", "--type-run", str(run_dir),
           "--max-typed-intervals", str(max_intervals),
           "--type-budget", str(budget_s)]
    if force:
        cmd.append("--force-retype")
    # ⚠️ 把 Rust 后端钉死在单线程。pythonknot 的 `threads=None` 走的是 rayon 的默认
    # 值 = 全部核心，而这台机器是 13 人共享、且分析常常与 MD 批次并行跑 ——
    # 一个判型进程抢满 64 个核会把别人的 run 拖垮。判型本来就是按 run 并行的。
    env = {**os.environ, "RAYON_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
           "PYTHONPATH": os.pathsep.join(
               [str(_LIB)] + ([os.environ["PYTHONPATH"]] if os.environ.get("PYTHONPATH") else []))}
    try:
        subprocess.run(cmd, timeout=timeout, check=False, env=env,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        mark.write_text(
            f"knot typing exceeded {timeout} s; this run has no knot labels and is "
            "excluded from B_topo. The chain is too knotted for the Alexander-based "
            "typing to finish -- see type_run() for the measured cost vs phi.\n",
            encoding="utf-8")


def knot_labels(run_dir: Path, *, force: bool = False, max_intervals: int = 0,
                budget_s: float = DEFAULT_BUDGET_S,
                allow_in_process: bool = False) -> dict[int, str]:
    """step -> 结型标签。第一次算完落盘，之后直接读。

    判型用 pythonknot（1.0 ms/帧）。KymoKnot 打结帧要 5.1 s/帧，在这里是不可行的
    —— 事件相邻构型动辄上万个。两者在 01 的 C-1e8x8 批次上 1616 帧 100% 一致
    （`01-baseline-repro/analysis/knot_crosscheck.py`），所以拿它做逐事件判型是
    有依据的。

    ⚠️ 仍然**只用它的 unknot / knotted 二分**。具体是哪个素结不进 B_topo 的计算
    （KymoKnot 会把合成结误标成素结；pythonknot 查表未命中时吐多项式原样）。
    `observables.is_unknotted` 就是按这个边界写的。
    """
    # ⚠️ `PANIC` 的帧一律**不进返回的字典**。pythonknot 的 Rust 后端在极复杂的结上
    # 会 panic（见 `knots_pk._call_resilient`），那些帧判不出型。查不到的区间会被
    # `passage_statistics` 丢弃并计入 `n_dropped_no_label` —— 丢掉是对的，
    # 猜成 unknot 会系统性抬高 P_remove、把 B_topo 往负的方向拉。
    cache = run_dir / LABEL_FILE
    if cache.exists() and not force:
        # 只有表头的缓存是常态（对照跑一个事件都没有），genfromtxt 会为此发警告。
        if not any(l.strip() and not l.lstrip().startswith("#")
                   for l in cache.read_text(encoding="utf-8").splitlines()):
            return {}
        arr = np.genfromtxt(cache, names=("step", "label"),
                            dtype=[("step", "i8"), ("label", "U64")], comments="#")
        arr = np.atleast_1d(arr)
        return {int(s): str(l) for s, l in zip(arr["step"], arr["label"])
                if str(l) != _PANIC}
    if not allow_in_process:
        # ⚠️ **父进程绝不自己判型。** 判型是 Rust 后端，它按 rayon 的默认值开满所有
        # 核心 —— 实测父进程一路飙到 128 线程 / 1631% CPU，直接把同机在跑的 16 个
        # MD worker 挤掉。重活一律走 `type_run()` 的子进程（带超时 + 线程上限）。
        # 走到这里说明子进程没能产出缓存，那就当作"这个 run 没有结型"。
        return {}

    steps, coords = datafile.read_run_passage_frames(run_dir)
    n_source = len(steps)
    if n_source == 0:
        cache.write_text("# step\tlabel\n# from_frames 0\n", encoding="utf-8")
        return {}

    # 构型太多时**均匀抽样含事件区间**（而不是抽事件）。每个区间是自足的：
    # 两端构型都在，(n_events, create, remove) 三元组独立算得出来。所以对区间
    # 均匀抽样是无偏的 —— 对事件抽样才会破坏配对。
    if max_intervals and len(steps) > 2 * max_intervals:
        # ⚠️ **必须按"相邻帧对"抽样，不能按帧均匀抽。** 一个取样区间要两端的构型
        # 都在才算得出前后结型；按帧均匀抽常常只命中一端，那一对就整个作废。
        # 实测代价：phi=0.05 的 6239 次穿越按帧抽之后只剩 132 次可用（2%）。
        #
        # 做法：先找出所有"步数差恰好是 passage_every"的相邻帧对（它们就是区间），
        # 再对**这些对**均匀抽样，最后取并集。这样每一对要么整对留下、要么整对丢掉。
        gap = np.diff(steps)
        pair_lo = np.nonzero(gap == np.min(gap[gap > 0]))[0] if np.any(gap > 0) else np.empty(0, int)
        if pair_lo.size > max_intervals:
            pick = pair_lo[np.linspace(0, pair_lo.size - 1, max_intervals).astype(int)]
        else:
            pick = pair_lo
        keep = np.zeros(len(steps), dtype=bool)
        keep[pick] = True
        keep[pick + 1] = True
        print(f"  {run_dir.name}: typing {keep.sum()}/{len(steps)} stored "
              f"configurations ({pick.size} complete intervals, uniformly sampled)",
              file=sys.stderr)
        steps, coords = steps[keep], coords[keep]

    from topolock import knots_pk  # noqa: PLC0415  只有分析环境有
    cost = frame_cost(coords[len(coords) // 2])
    n_afford = 0 if not np.isfinite(cost) else int(budget_s / max(cost, 1e-6))
    if n_afford < 4:
        cache.write_text(
            f"# step\tlabel\n# from_frames {n_source}\n"
            f"# SKIPPED: one frame costs {cost:.1f} s, budget {budget_s:.0f} s\n",
            encoding="utf-8")
        print(f"  {run_dir.name}: SKIPPED, one frame costs {cost:.1f} s", file=sys.stderr)
        return {}
    max_intervals = min(max_intervals or 10 ** 9, n_afford // 2)
    labels = [(type_one(c) or _PANIC) for c in coords.astype(np.float64)]
    lines = ["# step\tlabel", f"# pythonknot {knots_pk.version()} + KMT reduction",
             f"# from_frames {n_source}"]
    lines += [f"{int(s)}\t{l}" for s, l in zip(steps, labels)]
    cache.write_text("\n".join(lines) + "\n", encoding="utf-8")
    n_panic = sum(1 for l in labels if l == knots_pk.PANIC_LABEL)
    if n_panic:
        print(f"  !! {run_dir.name}: pythonknot panicked on {n_panic}/{len(labels)} "
              "configurations (upstream Rust bug on very complex knots); those "
              "passages are dropped, see n_dropped_no_label", file=sys.stderr)
    return {int(s): l for s, l in zip(steps, labels) if l != knots_pk.PANIC_LABEL}


# ---------------------------------------------------------------------------
# 每个 run 的统计


def frame_cost(frame) -> float:
    """先给**一帧**计时，太慢就整个 run 放弃判型。

    ⚠️ 这条探针是实测逼出来的：判型代价由**几何紧致度**决定，不是由拓扑复杂度
    决定。φ=0.30 的**对照跑**拓扑恒为 5_1（全硬核 WCA，不可能自穿），但链被压成
    致密球，投影交叉数巨大，单帧照样要 >90 s —— 一个 80 帧的稀疏轨迹就是 2 小时，
    而答案早就知道是 5_1。

    没有探针的话，这种 run 会一路吃满 `--type-timeout` 才被杀掉，把整轮分析
    拖成几小时。有了它，代价上限是 budget_s 一帧。

    返回**单帧秒数**（panic 记 inf）。调用方拿它反推"这个预算够判多少帧"——
    固定阈值不够用：同一个 φ 在 1.5e6 步和 8e6 步时的单帧代价能差一个数量级，
    链是一路越缠越紧的。

    实测参考（单帧，1.5e6 步时）：φ=0 是 0.01 s，φ=0.05 是 0.05 s，
    φ=0.10 是 3.56 s，φ≥0.20 是 >90 s。
    """
    import time  # noqa: PLC0415
    t = time.time()
    if type_one(frame) is None:
        return float("inf")
    return time.time() - t


def type_one(frame) -> str | None:
    """先 KMT 化简再判型。返回标签；panic 返回 None。

    ⚠️ **化简这一步不是优化，是让高密度点可测的前提。** 判型代价由投影交叉数决定，
    而交叉数由几何紧致度决定 —— 2026-08-13 实测（末帧，N=1000）：

        phi     化简后 bead 数    判型耗时（化简后）
        0            4              0.001 s
        0.02        33              0.012 s
        0.05        49              0.057 s     <- 化简前在预算内判不完
        0.10        81              1.94  s     <- 化简前 >>90 s
        0.20       130             25.8   s     <- 仍然 panic（见下）
        0.30       163             —

    化简本身 0.2–0.26 s/帧，所以总代价在 phi <= 0.10 时是 0.3 s/帧上下。

    ⚠️ **phi >= 0.20 化简也救不了**，因为那不是性能问题：panic 报文里的多项式系数
    全都贴着 2^63 = 9.22e18，**是 pythonknot 的 Rust 后端用 i64 存系数、溢出了**。
    报出来的 "degree 709" 对一条 130 个 bead 的链根本不可能，是溢出后的垃圾。
    这是那个库的数值上限，换算法才能过（KymoKnot 只求 t=-1,-2 两点的行列式，
    数值小得多，可能能survive —— 没验过）。

    化简保结型这件事已验：合成构型 12/12（`lib/tests/test_kmt.py`），
    真实轨迹 793 帧 100% 一致（B 档 phi=0 与 0.02 的全部帧）。
    """
    from topolock import knots_pk  # noqa: PLC0415
    from topolock import kmt  # noqa: PLC0415
    try:
        red = kmt.reduce_chain(np.asarray(frame, dtype=np.float64), ring=True)
        lab = knots_pk.knot_types([red], ring=True)[0]
    except (KeyboardInterrupt, SystemExit):
        raise
    except BaseException:                     # noqa: BLE001  PanicException 在这里
        return None
    return None if lab == _PANIC else lab


def traj_labels(run_dir: Path, traj, keep, *, force: bool,
                budget_s: float = DEFAULT_BUDGET_S,
                allow_in_process: bool = False) -> list[str]:
    """稀疏轨迹帧的结型，缓存在 traj_labels.tsv。"""
    cache = run_dir / "traj_labels.tsv"
    # 🐛 2026-08-15 修：`got` 原来只在下面那个 if 里赋值，于是
    # `force=True` + 缓存已存在 时，父进程分支会引用未绑定的 `got` ->
    # UnboundLocalError。它被 analyse_run 的异常处理吃掉，表现成"这个 run 没有
    # traj 标签"而不是崩 —— 所以 `--force-retype` 一直是**静默半失效**的。
    # 这个 bug 在提取到本模块之前就存在（见 docs/07 的 D 节）。
    got: dict[int, str] = {}
    if cache.exists() and not force:
        arr = np.atleast_1d(np.genfromtxt(
            cache, names=("step", "label"),
            dtype=[("step", "i8"), ("label", "U64")], comments="#"))
        got = {int(s): str(l) for s, l in zip(arr["step"], arr["label"])}
        if set(traj.steps[keep].tolist()) <= set(got):
            return [got[int(s)] for s in traj.steps[keep] if got[int(s)] != _PANIC]
    if not allow_in_process:
        # 同 knot_labels：父进程只读缓存。缓存不全时（批次还在跑、轨迹又长了）
        # 宁可返回已有的那部分，也不在父进程里重算。
        return [got[int(s)] for s in traj.steps[keep]
                if int(s) in got and got[int(s)] != _PANIC] if cache.exists() else []

    from topolock import knots_pk  # noqa: PLC0415
    if not np.isfinite(_c := frame_cost(traj.coords[len(traj.coords) // 2])) \
            or _c * len(traj.coords) > budget_s:
        cache.write_text(f"# step\tlabel\n# SKIPPED: {_c:.1f} s/frame\n", encoding="utf-8")
        return []
    labels = [(type_one(c) or _PANIC) for c in traj.coords]
    cache.write_text(
        "\n".join(["# step\tlabel", f"# pythonknot {knots_pk.version()} + KMT"]
                  + [f"{int(s)}\t{l}" for s, l in zip(traj.steps, labels)]) + "\n",
        encoding="utf-8")
    # PANIC 是"判不出型"，不是"打了结"。留在里面会被 is_unknotted 当成打结，
    # 把 P_knot 抬高 —— 这是猜，不是测量。
    return [l for l, k in zip(labels, keep) if k and l != knots_pk.PANIC_LABEL]


# ---------------------------------------------------------------------------
# 按 phi 合并


# ---------------------------------------------------------------------------
# worker 入口
# ---------------------------------------------------------------------------


def main() -> int:
    """`type_run()` 起的子进程走这里。**只有这里允许在本进程内真正判型。**"""
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--type-run", type=Path, required=True,
                    help="要判型的 run 目录")
    ap.add_argument("--type-budget", type=float, default=DEFAULT_BUDGET_S)
    ap.add_argument("--max-typed-intervals", type=int, default=0)
    ap.add_argument("--force-retype", action="store_true")
    a = ap.parse_args()

    knot_labels(a.type_run, force=a.force_retype,
                max_intervals=a.max_typed_intervals,
                budget_s=a.type_budget, allow_in_process=True)
    traj = datafile.read_run_trajectory(a.type_run)
    traj_labels(a.type_run, traj, np.ones(len(traj), bool),
                force=a.force_retype, budget_s=a.type_budget,
                allow_in_process=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
