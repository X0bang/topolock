#!/usr/bin/env python
"""Artifact self-check for step 03 (see plan.md 6.2).

Every check guards one failure mode that would otherwise corrupt results
silently. Run it once after every batch, before looking at any B_topo number.

The single most important check is `control_zero`: a run with no topo segment is
all-hard WCA, so no strand passage is physically possible. If the detector
reports any passage there, it has false positives and every B_topo in the batch
is meaningless.

Usage (any cwd):

    "${ANALYSIS_PY}" 03-H1-density/analysis/check_artifacts.py --batch A-smoke
    "${ANALYSIS_PY}" .../check_artifacts.py --batch A-smoke --tags topo_R10.77_rep00
    "${ANALYSIS_PY}" .../check_artifacts.py --batch A-smoke --no-knot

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

from topolock import datafile, paths  # noqa: E402
from topolock import topo_segment as ts  # noqa: E402

STAGE = "h1_density"

# 续跑会把新的一段写成 xxx.part<k>.yyy，所以查存在性要用 datafile.run_parts，
# 不能直接看 "traj.lammpstrj" 在不在。
ARTIFACTS = ("spec.json", datafile.TRAJ_FILE, datafile.TOPO_LOG_FILE, "log.lammps")
PASSAGE_ARTIFACTS = (datafile.PASSAGE_LOG_FILE, datafile.PASSAGE_FRAMES_INDEX,
                     "passage_summary.json")


class Report:
    def __init__(self) -> None:
        self.rows: list[tuple[str, str, bool, str]] = []

    def check(self, tag: str, name: str, ok: bool, detail: str = "") -> None:
        self.rows.append((tag, name, bool(ok), detail))

    @property
    def failed(self) -> list[tuple[str, str, bool, str]]:
        return [r for r in self.rows if not r[2]]

    def dump(self) -> int:
        by_tag: dict[str, list] = {}
        for tag, name, ok, detail in self.rows:
            by_tag.setdefault(tag, []).append((name, ok, detail))
        for tag, rows in by_tag.items():
            bad = [r for r in rows if not r[1]]
            print(f"{tag:<26} {len(rows) - len(bad):>3}/{len(rows)} ok"
                  + ("" if not bad else "   <-- FAILURES"))
            for name, ok, detail in bad:
                print(f"    x {name}: {detail}")
        n = len(self.rows)
        print()
        if self.failed:
            print(f"FAILED {len(self.failed)}/{n}")
            return 1
        print(f"all artifact checks passed: {n}/{n}")
        return 0


def check_run(d: Path, rep: Report, *, do_knot: bool) -> None:
    tag = d.name
    spec = json.loads((d / "spec.json").read_text(encoding="utf-8"))
    n_beads = int(spec["n_beads"])
    radius = spec.get("sphere_radius")
    detecting = bool(spec.get("passage_every"))

    for name in ARTIFACTS:
        if name == "spec.json":
            continue
        rep.check(tag, f"artifact:{name}", bool(datafile.run_parts(d, name)),
                  "no part of this artifact exists")
    if detecting:
        for name in PASSAGE_ARTIFACTS:
            # 全部走 run_parts：续跑之后 part 0 可能根本不存在（被 kill 的 run 没写完
            # summary），只看不带后缀的名字会把正常的续跑判成产物缺失。
            rep.check(tag, f"artifact:{name}", bool(datafile.run_parts(d, name)),
                      "no part of this artifact exists")

    traj = datafile.read_run_trajectory(d)
    steps = traj.steps

    # --- 轨迹自身的完整性 ---------------------------------------------------
    rep.check(tag, "traj_steps_increase", bool(np.all(np.diff(steps) > 0)),
              "trajectory steps are not strictly increasing (part files stitched wrong)")
    rep.check(tag, "traj_reaches_n_prod", int(steps[-1]) >= int(spec["n_prod"]),
              f"last frame is at step {steps[-1]}, n_prod={spec['n_prod']}")
    rep.check(tag, "traj_n_beads", traj.coords.shape[1] == n_beads,
              f"{traj.coords.shape[1]} beads in the dump, spec says {n_beads}")

    # --- confinement --------------------------------------------------------
    # 笼子固定在原点，所以判据是到**原点**的距离，不是到质心的距离。
    # 用质心会掩盖"整条链被壁推得偏心"这种问题。
    r_origin = np.linalg.norm(traj.coords, axis=2)
    rg = np.sqrt(((traj.coords - traj.coords.mean(axis=1, keepdims=True)) ** 2)
                 .sum(axis=2).mean(axis=1))
    if radius is None:
        rep.check(tag, "unconfined_has_no_wall", spec.get("compress_steps", 0) == 0,
                  "sphere_radius is null but compress_steps > 0")
    else:
        worst = float(r_origin.max())
        rep.check(tag, "chain_inside_sphere", worst < radius,
                  f"a bead reaches |r| = {worst:.3f} but the wall is at R = {radius} "
                  "(fix wall/region should have made this impossible -- check that the "
                  "production region really is the fixed-radius one)")
        # 笼子确实碰到链了吗？没碰到的话这个 phi 点其实等于无约束基准。
        rep.check(tag, "wall_actually_touches", float(rg.mean()) < radius,
                  f"mean Rg = {rg.mean():.2f} is not smaller than R = {radius}; "
                  "the cage may be too loose to compress anything")

    # --- topo 段与原子类型 --------------------------------------------------
    topo_log = datafile.read_run_topo_log(d)
    n_cycles = int(spec["n_prod"]) // int(spec["chunk"])
    rep.check(tag, "topo_log_rows", len(topo_log) >= n_cycles,
              f"{len(topo_log)} rows for {n_cycles} cycles")

    types = traj.types
    present = np.unique(types)
    if not spec.get("topo_enabled", True):
        # 对照跑：全链必须留在 type 1。出现 4/5 说明 topo_enabled 没生效，
        # 那么"零穿越"就不是检测器的功劳，而是根本没跑对照。
        rep.check(tag, "control_all_type1", list(present) == [1],
                  f"control run contains atom types {present.tolist()}, expected [1]")
    else:
        seg_len = int(spec["topo_seg_len"])
        n4 = (types == 4).sum(axis=1)
        # |type 4| == seg_len 是**恒成立**的；|type 5| 不是（新段与上一段重叠的
        # bead 刚被写成 5 又被改回 4）。01 在这里写错过，别再写回去。
        rep.check(tag, "type4_count", bool(np.all(n4 == seg_len)),
                  f"|type 4| ranges over {np.unique(n4).tolist()}, expected {seg_len}")
        rep.check(tag, "type5_never_exceeds_seg", bool(np.all((types == 5).sum(axis=1) <= seg_len)),
                  "more beads of type 5 than the segment length")
        # 段的位置要跟 topo_log 对得上。
        #
        # ⚠️ **对的是上一个周期那一行，不是同步数那一行。** 主循环每个周期是
        # 「run 到 step -> 掷骰子 -> 可能重定位 -> 记一行」，而 LAMMPS 的 dump 帧
        # 是在 run 结束时写的，也就是**重定位之前**。所以 step S 的帧反映的是
        # 区间 (S-chunk, S] 里在起作用的那个段 —— 它记在 step S-chunk 那一行。
        # 拿同步数的行去比，凡是那一步恰好发生了重定位就会误报，
        # 概率正好是 topo_rate = 0.1，实测约 10-15% 的 dump 帧中招。
        #
        # （检测本身没有这个问题：主循环里 `active_ids=beads` 用的就是本周期
        #   在起作用的那个段，重定位在子 run 全部跑完之后才发生。）
        chunk = int(spec["chunk"])
        idx = {int(s): k for k, s in enumerate(topo_log["step"])}
        bad = []
        for f, s in enumerate(steps):
            k = idx.get(int(s) - chunk)
            if k is None:
                continue
            want = set(ts.segment_beads(int(topo_log["loc"][k]), seg_len, n_beads,
                                        window=spec["topo_window"] or "behind").tolist())
            got = set(np.nonzero(types[f] == 4)[0].tolist())
            if want != got:
                bad.append(int(s))
        rep.check(tag, "type4_matches_topo_log", not bad,
                  f"segment in the dump disagrees with topo_log at steps {bad[:5]}")

    # --- 穿越检测 -----------------------------------------------------------
    if detecting:
        # ⚠️ 合并读。直接读不带后缀的那个只拿到第一段，续跑后 n_events 必然对不上
        # 下面那条 passage_log_matches_summary，变成必然误报 —— 一条永远红的检查
        # 等于没有检查。
        summ = datafile.read_run_passage_summary(d)
        log = datafile.read_run_passage_log(d)
        # `passage_summary` 是收尾时才写的，所以**正在跑的 run 和被 kill 的 run 都没有**。
        # 那不该让这个 run 余下的检查一起停摆 —— 边跑边查是正常用法，而且正是发现
        # 问题最早的时机。
        if summ:
            # 单段时必须严格相等；多段时 read_run_passage_log 会按 `# start_step` 丢掉
            # 被放弃分支的事件，所以只能要求"不多于"。多出来才是真出错。
            n_parts = summ.get("n_parts", 1)
            rep.check(tag, "passage_log_matches_summary",
                      len(log) == summ["n_events"] if n_parts == 1
                      else len(log) <= summ["n_events"],
                      f"{len(log)} rows in the log, {n_parts} part(s) sum to "
                      f"{summ['n_events']}")

        pe = int(spec["passage_every"])
        if len(log):
            gap = log["step_curr"] - log["step_prev"]
            rep.check(tag, "passage_interval_is_passage_every", bool(np.all(gap == pe)),
                      f"intervals of {np.unique(gap).tolist()} steps, expected {pe}")
            rep.check(tag, "passage_bond_indices_in_range",
                      bool(np.all((log["i"] >= 0) & (log["i"] < n_beads)
                                  & (log["j"] >= 0) & (log["j"] < n_beads))),
                      "a bond index is out of range")
            rep.check(tag, "passage_s_in_unit_interval",
                      bool(np.all((log["s"] >= 0.0) & (log["s"] <= 1.0))),
                      "the interframe fraction s left [0, 1]")
            sep = np.abs(log["i"] - log["j"])
            sep = np.minimum(sep, n_beads - sep)
            rep.check(tag, "passage_min_sep_respected",
                      bool(np.all(sep >= int(spec["passage_min_sep"]))),
                      f"a reported pair is only {sep.min()} bonds apart")

            # 每个事件区间的两端都要有存下来的构型，否则事后判不了型。
            # 只在 run 收尾之后查（summ 存在即已收尾）：跑到一半时事件表和构型索引
            # 各自的写缓冲刷新时机不同，尾部必然对不齐，那是假警报。
            steps_f, _ = datafile.read_run_passage_frames(d) if summ else (np.empty(0), None)
            have = set(steps_f.tolist())
            # cut 是第一个**没能**存下来的构型的步数，所以完整覆盖的是 step_curr < cut
            cut = summ.get("frames_truncated_at_step")
            need = log[log["step_curr"] < cut] if cut is not None else log
            missing = (({int(x) for x in need["step_prev"]}
                        | {int(x) for x in need["step_curr"]}) - have) if summ else set()
            rep.check(tag, "event_frames_stored", not missing,
                      f"{len(missing)} event-adjacent configurations were not stored "
                      f"(first few: {sorted(missing)[:3]})")

        # ★ 最重要的一条：对照跑必须一次穿越都没有。
        # 用 len(log) 而不是 summary 的计数 —— 这样 run 还没收尾时也能查，
        # 而且查的是拼接后**真正会进入 B_topo 的那批事件**。
        if not spec.get("topo_enabled", True):
            rep.check(tag, "control_zero_passages", len(log) == 0,
                      f"the no-topo control detected {len(log)} passages; "
                      "the detector has false positives and every B_topo in this "
                      "batch is meaningless")

        # 取样够不够密：一个区间里挤了多次穿越的比例。
        # 事件太少时这个比例没有意义（8 个事件里撞上 1 次就是 12.5%），要求至少 50 个。
        if len(log) >= 50:
            multi = len(log) - len(set(zip(log["step_prev"].tolist(),
                                           log["step_curr"].tolist())))
            frac = multi / len(log)
            rep.check(tag, "sampling_dense_enough", frac < 0.10,
                      f"{frac:.1%} of events share an interval with another event; "
                      f"passage_every={pe} is too coarse to attribute them")

    # --- 结型（可选，要 pythonknot）-----------------------------------------
    if do_knot:
        try:
            from topolock import knots_pk  # noqa: PLC0415
            labels = knots_pk.knot_types(list(traj.coords), ring=True)
        except Exception as exc:  # pragma: no cover
            rep.check(tag, "knot_typing_available", False, f"{type(exc).__name__}: {exc}")
            return
        rep.check(tag, "knot_typing_available", True)
        if not spec.get("topo_enabled", True):
            # 全硬核链的拓扑是守恒量：整条轨迹的结型必须一个样。
            rep.check(tag, "control_topology_conserved", len(set(labels)) == 1,
                      f"the all-hard control changed knot type: {sorted(set(labels))}")
        elif detecting:
            # ★ 结型变化 ⊆ 穿越事件（plan.md §6.2）。
            #
            # 这是**整套对齐方案的前提**：B_topo 只在有事件的区间两端存构型，
            # 靠的就是"闭环的结型只可能在穿越发生时改变"。稀疏轨迹上出现一次
            # 结型变化、而那段区间里一个穿越都没检出，这条前提就破了 ——
            # 要么检测漏了，要么 topo 段以外的地方也在互穿。
            #
            # 反过来不成立：绝大多数穿越不改变结型，那正是 B_topo 的分母。
            log = datafile.read_run_passage_log(d)
            ev_steps = np.asarray(log["step_curr"]) if len(log) else np.empty(0, np.int64)
            orphan = []
            for k in range(1, len(labels)):
                if labels[k] == labels[k - 1]:
                    continue
                lo, hi = int(steps[k - 1]), int(steps[k])
                if not np.any((ev_steps > lo) & (ev_steps <= hi)):
                    orphan.append((lo, hi, labels[k - 1], labels[k]))
            rep.check(tag, "knot_change_implies_passage", not orphan,
                      f"{len(orphan)} knot-type change(s) with no detected passage in "
                      f"the interval, e.g. {orphan[:2]}")


def check_batch(root: Path, rep: Report) -> None:
    """跨 run 的检查：种子是否真的互不相同。"""
    dirs = sorted(p for p in root.iterdir() if (p / "spec.json").exists())
    seeds: dict[int, list[str]] = {}
    for d in dirs:
        s = int(json.loads((d / "spec.json").read_text(encoding="utf-8"))["seed"])
        seeds.setdefault(s, []).append(d.name)
    dup = {s: t for s, t in seeds.items() if len(t) > 1}
    # 上游漏调 srand，64 个副本 topo 位置完全相同 —— 那是 bug，别照抄。
    rep.check("<batch>", "seeds_distinct", not dup, f"seeds shared by several runs: {dup}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default=None,
                    help="batch name (default: the most recent one)")
    ap.add_argument("--tags", nargs="*", default=None, help="only these run directories")
    ap.add_argument("--no-knot", action="store_true",
                    help="skip knot typing (which needs pythonknot in the analysis env)")
    args = ap.parse_args()

    batch = args.batch or paths.latest_batch(STAGE)
    root = paths.batch_dir(STAGE, batch)
    if not root.is_dir():
        print(f"batch directory not found: {paths.rel(root)}", file=sys.stderr)
        return 2

    dirs = sorted(p for p in root.iterdir() if (p / "spec.json").exists())
    if args.tags:
        want = set(args.tags)
        dirs = [p for p in dirs if p.name in want]
    if not dirs:
        print(f"no runs with spec.json under {paths.rel(root)}", file=sys.stderr)
        return 2

    print(f"batch  {batch}   ({len(dirs)} runs)   {paths.rel(root)}")
    print()
    rep = Report()
    for d in dirs:
        try:
            check_run(d, rep, do_knot=not args.no_knot)
        except Exception as exc:
            rep.check(d.name, "check_run", False, f"{type(exc).__name__}: {exc}")
    check_batch(root, rep)
    return rep.dump()


if __name__ == "__main__":
    raise SystemExit(main())
