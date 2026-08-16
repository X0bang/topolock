#!/usr/bin/env python
"""跑动画三段所需的 MD。这是**唯一**会消耗 CPU 的入口。

用法（lammps 环境，任意 cwd）：

    "${LAMMPS_PY}" 03-H1-density/video/script/run_video_md.py --dry-run
    "${LAMMPS_PY}" 03-H1-density/video/script/run_video_md.py --clip A
    "${LAMMPS_PY}" 03-H1-density/video/script/run_video_md.py --clip BC --jobs 4

三段的分工见 ../video_plan.md §3。这里只负责派发，不做任何分析。

与 03 的生产脚本 `script/run_h1_density.py` 的关系：**故意不复用**。
那个脚本从 `infile/h1_density.yaml` 展开一个 (半径 x 副本) 的笛卡尔积，
并且把初始构型硬绑在 `paths.TOPO2_INIT_DIR` 下的上游文件；本脚本要的是三段
彼此不同、且起始构型来自 `video/outfile/seeds/` 的一次性 run。把动画的特例塞进
生产脚本的校验逻辑里，只会让那份已验收的代码变脆。RunSpec 是公开的 dataclass，
直接构造更干净。

**力场与物理参数逐字沿用步骤 03**（ff_nar2022.lam 不变、topo 段 50 bead、
softA=2.0、softMem=20.0、window=behind、rate=0.1、nve+langevin 1.0 1.0 1.0、
timestep 0.01、chunk 1000）。只有起点、时长、取样间隔三项不同 ——
动画不产生任何新的科学结论，它只是已有结果的可视化。
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

# parents[0] = video/script, [1] = video, [2] = <stage>, [3] = <project>
_PROJECT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(_PROJECT / "lib"))

from topolock import driver, paths  # noqa: E402
from topolock.driver import RunSpec  # noqa: E402

STAGE = "h1_density"
VIDEO_DIR = Path(__file__).resolve().parents[1]
SEED_DIR = VIDEO_DIR / "outfile" / "seeds"

# 所有段共用的物理参数。**改这里等于改物理，不要为了画面好看动它。**
_PHYS = dict(
    stage=STAGE,
    n_beads=1000,
    topo_seg_len=50,
    topo_placement="random",
    topo_window="behind",
    topo_soft_A=2.0,
    topo_soft_mem=20.0,
    topo_rate=0.1,
    temperature=1.0,
    t_damp=1.0,
    timestep=0.01,
    chunk=1000,
)

# checkpoint 默认跟 dump_every 走（ck_every = dump_every），而判据是
# step % ck_every == 0、step 恒为 chunk 的倍数 —— B 段 dump_every=10 会每个周期
# 都命中，100 次 write_restart + 100 次 glob 删文件。这几个 run 几分钟就完，
# 本来也不需要断点。13 人共享的盘，别做无谓 I/O。
_NO_CHECKPOINT = 10 ** 6


def _clip_specs() -> dict[str, list[tuple[RunSpec, str]]]:
    """三段各自的 RunSpec。返回 {clip: [(spec, 输出子目录名), ...]}。"""
    seeds = {p.stem: p for p in SEED_DIR.glob("*.data")}

    A = RunSpec(
        tag="A-compress",
        # A 是唯一从头来的一段：压缩过程本来就发生在生产之前。
        data_file=paths.TOPO2_INIT_DIR / "Eq.5_1.N1000.data",
        seed=20260814,
        sphere_radius=16.09,            # phi=0.03，与 C 最密那格一致，两段能接起来
        compress_steps=100_000,
        compress_dump_every=250,        # -> 401 帧（步 0 也写）
        n_equil=0,
        # n_prod=0 时 LAMMPS 一次 run 都不发，dump 文件根本不会创建，
        # 下游 read_run_trajectory / check_artifacts 会当成"什么都没跑"。
        # 跑一个周期代价 0.15 秒。画面素材全在 traj_compress.lammpstrj 里。
        n_prod=1000,
        dump_every=1000,
        passage_every=None,             # 压缩期不统计
        **_PHYS,
    )

    # ⚠️ 种子写死。用 `hash(tag)` 是错的 —— Python 对 str 的 hash 按进程随机化
    # （PYTHONHASHSEED），同一条命令两次跑出来的种子不同，`--force` 重跑不可复现。
    _SEED = {"B-passage": 20260814, "C-phi000": 20260821,
             "C-phi015": 20260822, "C-phi030": 20260823}

    def from_seed(name: str, radius: float | None, *, n_prod: int, dump_every: int,
                  tag: str) -> RunSpec:
        return RunSpec(
            tag=tag,
            data_file=seeds[name],
            seed=_SEED[tag],
            sphere_radius=radius,
            compress_steps=0,           # seed 已经在笼子里了
            # 热重启构型没有速度（data_from_frame 显式置 None，而 driver 只在
            # resume 的 frame 分支才发 velocity all create）。5000 步 = 50 tau，
            # t_damp=1.0，足够抹掉冷启动瞬态。它跑在 reset_timestep 0 之前，
            # 不进轨迹。
            n_equil=5000,
            n_prod=n_prod,
            dump_every=dump_every,
            passage_every=10,
            passage_min_sep=3,
            **_PHYS,
        )

    B = from_seed("phi030", 16.09, n_prod=100_000, dump_every=10, tag="B-passage")
    C = [
        from_seed("phi000", None, n_prod=300_000, dump_every=500, tag="C-phi000"),
        from_seed("phi015", 20.27, n_prod=300_000, dump_every=500, tag="C-phi015"),
        from_seed("phi030", 16.09, n_prod=300_000, dump_every=500, tag="C-phi030"),
    ]
    return {"A": [(A, A.tag)], "B": [(B, B.tag)], "C": [(c, c.tag) for c in C]}


def _worker(spec_json: str, out_dir: str) -> int:
    """子进程入口：一个 run 一个进程。跟 03 一样不用 multiprocessing ——
    fork 一个已经初始化过 MPI 的 LAMMPS 进程是不安全的。"""
    from dataclasses import fields as dataclass_fields

    d = json.loads(spec_json)
    d.pop("_env", None)
    names = {f.name for f in dataclass_fields(RunSpec)}
    kw = {}
    for k, v in d.items():
        if k not in names:
            continue
        kw[k] = Path(_PROJECT / v) if k in ("data_file", "setup_include",
                                            "ff_include") else v
    driver.run_simulation(RunSpec(**kw), Path(out_dir), verbose=True,
                          checkpoint_every=_NO_CHECKPOINT)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clip", default="ABC",
                    help="要跑哪几段：A / B / C 的任意组合，如 BC（默认 ABC）")
    ap.add_argument("--jobs", type=int, default=4,
                    help="并发进程数（默认 4）。这是 13 人共享的机器，别开满")
    ap.add_argument("--dry-run", action="store_true", help="只打印计划")
    ap.add_argument("--force", action="store_true", help="已有输出目录时照样重跑")
    ap.add_argument("--_worker", nargs=2, metavar=("SPEC_JSON", "OUT_DIR"),
                    help=argparse.SUPPRESS)
    args = ap.parse_args()

    if args._worker:
        return _worker(*args._worker)

    if args.jobs > 16:
        ap.error("--jobs > 16 on a machine shared by 13 users; confirm with a human first")

    todo: list[tuple[RunSpec, Path]] = []
    all_specs = _clip_specs()
    for letter in args.clip.upper():
        if letter not in all_specs:
            ap.error(f"unknown clip {letter!r}; valid: A B C")
        for spec, name in all_specs[letter]:
            todo.append((spec, VIDEO_DIR / "outfile" / name))

    missing = [s.data_file for s, _ in todo if not s.data_file.exists()]
    if missing:
        print("initial configurations missing:", file=sys.stderr)
        for m in missing:
            print(f"    {paths.rel(m)}", file=sys.stderr)
        print("run video/script/prepare_seeds.py first", file=sys.stderr)
        return 1

    total_steps = sum(s.n_prod + s.n_equil + s.compress_steps for s, _ in todo)
    print(f"{'tag':14s} {'R':>7s} {'n_prod':>9s} {'dump':>6s} {'frames':>7s}  init")
    print("-" * 78)
    for spec, out in todo:
        r = "inf" if spec.sphere_radius is None else f"{spec.sphere_radius:g}"
        nf = (spec.compress_steps // spec.compress_dump_every + 1
              if spec.compress_dump_every else spec.n_prod // spec.dump_every + 1)
        exists = " (exists)" if out.exists() else ""
        print(f"{spec.tag:14s} {r:>7s} {spec.n_prod:>9d} "
              f"{spec.compress_dump_every or spec.dump_every:>6d} {nf:>7d}  "
              f"{paths.rel(spec.data_file)}{exists}")
    print("-" * 78)
    print(f"{len(todo)} runs, {total_steps} steps total, {args.jobs} concurrent")

    if args.dry_run:
        print("\n--dry-run: nothing executed")
        return 0

    if not args.force:
        todo = [(s, o) for s, o in todo if not (o / "spec.json").exists()]
        if not todo:
            print("\nall outputs already exist; use --force to rerun")
            return 0

    t0 = time.time()
    running: list[tuple[subprocess.Popen, str]] = []
    queue = list(todo)
    failed: list[str] = []
    while queue or running:
        while queue and len(running) < args.jobs:
            spec, out = queue.pop(0)
            out.mkdir(parents=True, exist_ok=True)
            p = subprocess.Popen(
                [sys.executable, str(Path(__file__).resolve()),
                 "--_worker", spec.to_json(), str(out)],
                stdout=open(out / "worker.log", "w"), stderr=subprocess.STDOUT,
                env={**os.environ, "OMP_NUM_THREADS": "1"},
            )
            running.append((p, spec.tag))
            print(f"  started {spec.tag}")
        time.sleep(2.0)
        for p, tag in list(running):
            if p.poll() is not None:
                running.remove((p, tag))
                status = "done" if p.returncode == 0 else f"FAILED ({p.returncode})"
                if p.returncode != 0:
                    failed.append(tag)
                print(f"  {tag}: {status}   [{time.time() - t0:.0f} s]")

    print(f"\n{len(todo) - len(failed)}/{len(todo)} runs ok in {time.time() - t0:.0f} s")
    if failed:
        print("failed: " + ", ".join(failed), file=sys.stderr)
        print("see <out>/worker.log", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
