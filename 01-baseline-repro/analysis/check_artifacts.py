#!/usr/bin/env python
"""Artifact self-check for step 01 (see plan.md 5.4).

Every check here is cheap (milliseconds, except the first-frame knot ID) and
guards one failure mode that would otherwise corrupt results silently.
Run it once after every batch.

Usage (any cwd):

    "${ANALYSIS_PY}" 01-baseline-repro/analysis/check_artifacts.py
    "${ANALYSIS_PY}" .../check_artifacts.py --tags static_rep00 random_rep00
    "${ANALYSIS_PY}" .../check_artifacts.py --no-knot

Without --tags, every subdirectory containing spec.json is checked.
Exit code: 0 if all checks pass, 1 otherwise.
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
from topolock import topo_segment as ts  # noqa: E402

STAGE = "baseline_repro"

# 续跑会把新的一段写成 xxx.part<k>.yyy，所以查存在性要用 datafile.run_parts，
# 不能直接看 "traj.lammpstrj" 在不在（热重启抢救的老 run 可能没有 part 0）。
ARTIFACTS = ("spec.json", datafile.TRAJ_FILE, datafile.TOPO_LOG_FILE, "log.lammps")

# 上游 Eq.5_1.N1000.data 是 5₁ 环面结。Alexander 行列式对 (|Δ(-1)|, |Δ(-2)|)。
KNOT_5_1 = (5, 31)


class Report:
    """收集逐条检查结果，最后一并打印。"""

    def __init__(self) -> None:
        self.rows: list[tuple[str, str, bool, str]] = []

    def add(self, tag: str, name: str, ok: bool, detail: str = "") -> None:
        self.rows.append((tag, name, ok, detail))

    @property
    def n_fail(self) -> int:
        return sum(1 for *_, ok, _ in self.rows if not ok)

    def show(self) -> None:
        width = max(len(n) for _, n, _, _ in self.rows)
        cur = None
        for tag, name, ok, detail in self.rows:
            if tag != cur:
                print(f"\n[{tag}]")
                cur = tag
            mark = "ok  " if ok else "FAIL"
            print(f"  {mark} {name:<{width}}  {detail}")


def check_run(d: Path, rep: Report, *, do_knot: bool) -> None:
    tag = d.name

    # --- 1. 四件套齐全 -----------------------------------------------------
    missing = [f for f in ARTIFACTS if not datafile.run_parts(d, f)]
    n_parts = len(datafile.run_parts(d, datafile.TRAJ_FILE))
    rep.add(tag, "artifacts present", not missing,
            "missing " + ", ".join(missing) if missing
            else f"{', '.join(ARTIFACTS)} ({n_parts} trajectory part(s))")
    if missing:
        return

    spec = json.loads((d / "spec.json").read_text(encoding="utf-8"))
    n_beads = spec["n_beads"]
    n_cycles = spec["n_prod"] // spec["chunk"]

    # --- 2. topo_log 行数 + moved 次数 -------------------------------------
    # 事件表覆盖的步数区间必须是 [first, n_prod] 上每 chunk 一条，不许有洞。
    # 续跑的 run 里 first 可以 > 0（老段的事件表丢了），但中间不能断。
    log = datafile.read_run_topo_log(d)
    first = int(log["step"][0])
    want = np.arange(first, spec["n_prod"] + 1, spec["chunk"])
    covered = len(log) == len(want) and bool(np.array_equal(log["step"], want))
    rep.add(tag, "topo_log rows", covered,
            f"{len(log)} rows covering steps {first}..{int(log['step'][-1])} "
            f"every {spec['chunk']}, expected {len(want)} covering "
            f"{first}..{spec['n_prod']}")

    n_cycles_covered = (spec["n_prod"] - first) // spec["chunk"]
    n_moved = int(log["moved"].sum())
    if spec["topo_placement"] == "static":
        # static 只在 t=0 放一次，之后永不移动。续跑的首行 moved=0，所以
        # 整表里 moved=1 的行只有原始的那条 t=0 —— 老段丢了的话一条都没有。
        want_moved = 1 if first == 0 else 0
        rep.add(tag, "move count", n_moved == want_moved,
                f"{n_moved}, expected exactly {want_moved} "
                f"({'the t=0 placement' if first == 0 else 'none, log starts mid-run'})")
    else:
        # 每周期一次伯努利试验，p = topo_rate。用 4σ 区间做宽松检验：
        # 目的是抓「rate 没生效」这类量级错误，不是做严格假设检验。
        p = spec["topo_rate"]
        mu = n_cycles_covered * p
        sd = (n_cycles_covered * p * (1 - p)) ** 0.5
        seen = n_moved - (1 if first == 0 else 0)
        rep.add(tag, "move count", abs(seen - mu) <= 4 * sd,
                f"{seen}, expected {mu:.0f} +/- {sd:.0f} "
                f"(4-sigma band [{mu - 4 * sd:.0f}, {mu + 4 * sd:.0f}]) "
                f"over {n_cycles_covered} cycles")

    # --- 3. 轨迹 -----------------------------------------------------------
    traj = datafile.read_run_trajectory(d)
    n_expect = (spec["n_prod"] - int(traj.steps[0])) // spec["dump_every"] + 1
    rep.add(tag, "trajectory frames", len(traj) == n_expect,
            f"{len(traj)}, expected {n_expect} "
            f"(steps {int(traj.steps[0])}..{spec['n_prod']} every {spec['dump_every']})")
    rep.add(tag, "atom count", traj.n_atoms == n_beads, f"{traj.n_atoms}")

    # --- 4. 原子类型分布 ---------------------------------------------------
    # |type 4| 恒等于 seg_len，这条没有例外。
    #
    # |type 5| **不是**恒等于 seg_len。retype 的三步是
    #     5->1, 4->5, 新段->4
    # 所以新段跟上一段**重叠**的那部分刚被写成 5 又被改回 4：
    #
    #     |type 5| = seg_len - |上一段 ∩ 当前段|
    #
    # 随机落点下两段重叠的概率约 (2L-1)/N ≈ 10%（N=1000, L=50），所以
    # "首次跳跃后恒为 {1:900, 4:50, 5:50}" 是**过强**的说法，约十帧里会破一次。
    # 这里改成逐帧从 topo_log 算出应有的重叠再比对 —— 比固定值更强，
    # 它同时验证了 retype 三步的顺序和落点记录的自洽性。
    L = spec["topo_seg_len"]

    def seg(loc: int) -> set[int]:
        return set(ts.segment_beads(loc, L, n_beads,
                                    window=spec["topo_window"]).tolist())

    def applied_events(step: int) -> np.ndarray:
        """在 dump 出 `step` 这一帧时，已经生效的事件。

        driver 的一个周期是「run chunk -> 掷骰子 -> set」，而 dump 是在 run
        **之内**写的，所以 step 相同的那条事件其时尚未生效 —— 判据是严格小于。
        表首那条（t=0 的放置，或续跑起点的状态）发生在第一次 run 之前，
        任何时刻都算已生效。
        """
        return log[(log["step"] < step) | (log["step"] == first)]

    def expected_counts(step: int) -> dict[int, int] | None:
        """该帧应有的原子类型分布。无法预测时返回 None。

        loc 每行都记（没动就沿用上一次），所以当前段直接取末行。上一段则是
        「最近一次 moved=1 的**前一行**」记的那个 —— 对续跑的表也成立，因为
        续跑首行记的正是接续时刻占据的段。

        续跑之后、第一次重定位之前，type 5 是从 restart 里继承来的，事件表里
        没有它的信息 —— 这种帧返回 None，由调用方改判「type 5 集合是否恒定」。
        """
        ev = applied_events(step)
        mv_idx = np.nonzero(ev["moved"] == 1)[0]
        cur = seg(int(ev[-1]["loc"]))
        if len(mv_idx) and mv_idx[-1] > 0:
            n5 = L - len(seg(int(ev[mv_idx[-1] - 1]["loc"])) & cur)
        elif first == 0:
            n5 = 0          # 只放过 t=0 那一次，链上还没有 type 5
        else:
            return None
        out = {1: n_beads - L - n5, 4: L}
        if n5:
            out[5] = n5
        return out

    def dist(frame: int) -> dict[int, int]:
        v, c = np.unique(traj.types[frame], return_counts=True)
        return {int(a): int(b) for a, b in zip(v, c)}

    bad: list[tuple[int, dict, object]] = []
    # 两种「对不上事件表」的帧，性质完全不同，不能混在一起判：
    #   unlogged  —— 早于 topo_log 起点。C-1e8x8 那种「轨迹还在、topo_log 丢了」
    #                的批次会有一大段，其间 topo 段照常在动，type 5 本来就该变。
    #                这种帧无从核对，只能跳过。
    #   inherited —— 续跑起点之后、首次重定位之前。type 5 是从 restart 继承的，
    #                事件表里没有它的信息，但它必须**恒定**。
    unlogged: list[int] = []
    inherited: list[int] = []
    for i in range(len(traj)):
        step = int(traj.steps[i])
        if step < first:
            unlogged.append(i)
            continue
        want = expected_counts(step)
        if want is None:
            inherited.append(i)
        elif dist(i) != want:
            bad.append((i, dist(i), want))

    if inherited:
        ref = traj.types[inherited[0]] == 5
        if not all(np.array_equal(traj.types[i] == 5, ref) for i in inherited):
            bad.append((inherited[0], {"type 5 set": "changed"},
                        {"type 5 set": "constant (no relocation logged)"}))

    notes = ""
    if inherited:
        notes += f", {len(inherited)} inherited from the restart (type 5 set constant)"
    if unlogged:
        notes += f", {len(unlogged)} predate the topo_log and are not checkable"
    detail = (
        f"{len(traj) - len(unlogged) - len(inherited)}/{len(traj)} frames "
        f"consistent with topo_log" + notes
        + f" (first {dist(0)}, last {dist(len(traj) - 1)})"
        if not bad
        else "; ".join(f"frame {i}: got {g} expected {w}" for i, g, w in bad[:3])
    )
    rep.add(tag, "per-frame type counts", not bad, detail)

    # 单独再拎出来一条：|type 4| 恒等于 seg_len，这条**没有**例外。
    # 破了就说明 set 命令的三步顺序错了，或者段跨接缝时的取模写错了。
    n4 = (traj.types == 4).sum(axis=1)
    rep.add(tag, "type 4 count", bool(np.all(n4 == L)),
            f"min={n4.min()} max={n4.max()}, expected constant {L}")

    n5 = (traj.types == 5).sum(axis=1)
    n_overlap = int((n5[n5 > 0] < L).sum())
    rep.add(tag, "type 5 <= seg_len", bool(np.all(n5 <= L)),
            f"max={n5.max()}, {n_overlap}/{len(traj)} frames below {L} "
            f"due to overlap between successive segments")

    # --- 5. 键长 -----------------------------------------------------------
    # 沿 contour 顺序取相邻珠子。FENE(K=30, R0=1.6) 的合理范围约 0.8–1.2 σ；
    # 越界意味着爆链或坐标没解对（例如误用了 wrapped 的 x y z）。
    df = datafile.read_data(paths.TOPO2_INIT_DIR / Path(spec["data_file"]).name)
    order = df.contour_order() - 1          # atom id (1-based) -> 下标
    xyz = traj.coords[:, order, :]
    blen = np.linalg.norm(xyz - np.roll(xyz, -1, axis=1), axis=2)
    rep.add(tag, "bond length range", bool(blen.min() > 0.6 and blen.max() < 1.5),
            f"{blen.min():.3f} - {blen.max():.3f} sigma (FENE plausible range 0.8-1.2)")

    # --- 6. 首帧结型 -------------------------------------------------------
    if do_knot:
        fr = knots.identify_ring(traj.coords[0], seed=12345)
        p = fr.primary
        got = (p.adet1, p.adet2) if p else None
        rep.add(tag, "first-frame knot type", got == KNOT_5_1,
                f"{fr.label} adet={got}, expected 5_1 {KNOT_5_1}")


def check_independence(dirs: list[Path], rep: Report) -> None:
    """副本独立性：同一 placement 的不同副本，topo 位置序列必须不同。

    上游 1.Static 漏调 srand()，64 个副本的 topo 位置完全相同 —— 那是 bug。
    本项目每副本 seed = seed_base + replica_id，序列必须互不相同。
    """
    groups: dict[str, list[tuple[str, np.ndarray]]] = {}
    for d in dirs:
        spec = json.loads((d / "spec.json").read_text(encoding="utf-8"))
        loc = datafile.read_run_topo_log(d)["loc"]
        groups.setdefault(spec["topo_placement"], []).append((d.name, loc))

    for placement, items in groups.items():
        if len(items) < 2:
            rep.add("batch", f"replica independence [{placement}]", True,
                    f"only {len(items)} replica, skipped (need >= 2)")
            continue
        dup = [
            f"{a} == {b}"
            for i, (a, la) in enumerate(items)
            for b, lb in items[i + 1:]
            if len(la) == len(lb) and np.array_equal(la, lb)
        ]
        rep.add("batch", f"replica independence [{placement}]", not dup,
                "; ".join(dup) if dup
                else f"loc sequences pairwise distinct across {len(items)} replicas")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default=None,
                    help="batch name (default: most recent); batches live under outfile/")
    ap.add_argument("--tags", nargs="*", default=None,
                    help="only check these tags (default: all)")
    ap.add_argument("--no-knot", action="store_true",
                    help="skip the first-frame knot identification (~5 s per run)")
    args = ap.parse_args()

    try:
        batch = paths.check_batch_name(args.batch) if args.batch else paths.latest_batch(STAGE)
    except (FileNotFoundError, ValueError) as exc:
        print(exc)
        return 1
    root = paths.batch_dir(STAGE, batch)
    if not root.exists():
        print(f"batch directory not found: {paths.rel(root)}; "
              f"available batches: {paths.list_batches(STAGE)}")
        return 1
    print(f"batch  {batch}  ->  {paths.rel(root)}")

    dirs = sorted(d for d in root.iterdir() if (d / "spec.json").exists())
    if args.tags:
        want = set(args.tags)
        dirs = [d for d in dirs if d.name in want]
    if not dirs:
        print(f"no run containing spec.json found under {paths.rel(root)}")
        return 1

    print(f"checking {len(dirs)} runs: {', '.join(d.name for d in dirs)}")
    rep = Report()
    for d in dirs:
        check_run(d, rep, do_knot=not args.no_knot)
    check_independence(dirs, rep)
    rep.show()

    print()
    if rep.n_fail:
        print(f"FAILED: {rep.n_fail}/{len(rep.rows)} checks failed")
        return 1
    print(f"PASSED: all {len(rep.rows)} checks")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
