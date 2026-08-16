#!/usr/bin/env python
"""Step 01 entry point: reproduce NAR 2022, validating engine and analysis chain.

Usage (conda lammps environment, any cwd):

    "${LAMMPS_PY}" 01-baseline-repro/script/run_baseline_repro.py \\
        01-baseline-repro/infile/baseline_repro.yaml --dry-run

Without a config argument, infile/baseline_repro.yaml of the same step is used.
${LAMMPS_PY} is exported by tools/common.sh.

This script does three things only: read the YAML, expand it into N RunSpecs,
dispatch them concurrently, and write the manifest. Analysis lives in analysis/.

Anything at or above the B tier (1e7 steps x 4 replicas) is a heavy CPU job on a
machine shared by 13 users: confirm replica count, concurrency and wall time with
the user before submitting. The A-tier smoke test (1e6 steps x 2) takes about
4 minutes on 2 cores and can be run directly.

Concurrency uses subprocess, not multiprocessing: one interpreter per replica,
started by subprocess.Popen([sys.executable, __file__, "--worker", tag, ...]).
Forking is avoided because initialising MPI inside a forked LAMMPS process is
unsafe. Each replica therefore gets its own clean stdout/stderr in
<tag>/worker.log.

A worker does not receive a serialised spec; given the same config and the same
overrides it re-runs build_specs() and picks its own tag. Parent and child
specs are then identical by construction, with no intermediate file format.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from dataclasses import fields as dataclass_fields, replace
from pathlib import Path

# 让脚本在任意 cwd 下都能 import topolock，路径从脚本自身位置推导。
#   parents[0] = <stage>/script
#   parents[1] = <stage>
#   parents[2] = <project>
_PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_PROJECT / "lib"))

import yaml  # noqa: E402

from topolock import datafile, driver, paths  # noqa: E402
from topolock.driver import RunSpec  # noqa: E402

STAGE = "baseline_repro"


# ---------------------------------------------------------------------------
# YAML -> RunSpec
#
# **不是一一对应，所以不能 RunSpec(**yaml)。** YAML 是嵌套的、描述**一组** run；
# RunSpec 是扁平 dataclass、描述**一次** run。下面两张表把对应关系显式写死 ——
# 显式的好处是：YAML 里多写一个 key 会被下面的校验抓出来报错，而不是静默忽略。
# 静默忽略意味着"改了参数却没生效，且不报错"，是这类脚本最容易踩的坑。
# ---------------------------------------------------------------------------

# YAML 里的路径（嵌套 key 的元组）-> RunSpec 的字段名
_SCALAR_MAP: dict[tuple[str, ...], str] = {
    ("chain", "n_beads"): "n_beads",
    ("topo", "seg_len"): "topo_seg_len",
    ("topo", "soft_A"): "topo_soft_A",
    ("topo", "soft_mem"): "topo_soft_mem",
    ("topo", "window"): "topo_window",
    ("topo", "rate"): "topo_rate",
    ("integrator", "temperature"): "temperature",
    ("integrator", "t_damp"): "t_damp",
    ("integrator", "timestep"): "timestep",
    ("schedule", "n_equil"): "n_equil",
    ("schedule", "n_prod"): "n_prod",
    ("schedule", "chunk"): "chunk",
    ("schedule", "dump_every"): "dump_every",
    ("confinement", "sphere_radius"): "sphere_radius",
}

# 驱动层专用：RunSpec 里没有对应字段，由本脚本消费
_DRIVER_KEYS: set[tuple[str, ...]] = {
    ("stage",),
    ("replicas",),
    ("seed_base",),
    ("chain", "model"),        # 校验用，01 必须是 plain
    ("chain", "init_config"),  # 只是文件名，要拼 paths.TOPO2_INIT_DIR
    ("topo", "placements"),    # 列表，是要展开的维度
}


def _leaf_paths(node, prefix: tuple[str, ...] = ()) -> list[tuple[tuple[str, ...], object]]:
    """把嵌套 dict 摊平成 [(key 路径, 值)]。列表当作叶子，不再往下走。"""
    out: list[tuple[tuple[str, ...], object]] = []
    if isinstance(node, dict):
        for k, v in node.items():
            out.extend(_leaf_paths(v, prefix + (str(k),)))
    else:
        out.append((prefix, node))
    return out


def load_config(path: Path) -> dict:
    """读 YAML 并做严格校验。未知 key 一律报错，不静默忽略。"""
    if not path.exists():
        raise FileNotFoundError(f"config not found: {path}")
    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(cfg, dict):
        raise ValueError(f"{paths.rel(path)}: top level is not a mapping")

    known = set(_SCALAR_MAP) | _DRIVER_KEYS
    seen = {p for p, _ in _leaf_paths(cfg)}

    unknown = sorted(seen - known)
    if unknown:
        raise ValueError(
            "unrecognised config fields (a misspelt parameter would silently "
            "have no effect, so this is a hard error):\n"
            + "\n".join("    " + ".".join(p) for p in unknown)
            + "\nvalid fields: see _SCALAR_MAP / _DRIVER_KEYS in this script"
        )
    missing = sorted(known - seen)
    if missing:
        raise ValueError(
            "missing config fields:\n" + "\n".join("    " + ".".join(p) for p in missing)
        )

    if cfg["stage"] != STAGE:
        raise ValueError(f"config stage is {cfg['stage']!r}, this script only runs {STAGE!r}")
    # 01 用上游的无扭转平衡构型，不自己建链。model 在这里只是记录用意，
    # 但必须校验 —— 写成 twistable 却喂 plain 构型不会报错，只会静默跑错模型。
    if cfg["chain"]["model"] != "plain":
        raise ValueError(
            f"chain.model = {cfg['chain']['model']!r}; step 01 is a torsion-free reproduction "
            "and accepts only 'plain'"
        )
    if cfg["confinement"]["sphere_radius"] is not None:
        raise ValueError("step 01 uses no confinement: sphere_radius must be null")
    return cfg


def _data_file(cfg: dict) -> Path:
    """chain.init_config 只是文件名，路径由 paths.TOPO2_INIT_DIR 拼。"""
    f = paths.TOPO2_INIT_DIR / cfg["chain"]["init_config"]
    if not f.exists():
        raise FileNotFoundError(
            f"initial configuration not found: {paths.rel(f)}\n"
            "run tools/setup_external.sh first to fetch external/"
        )
    return f


def _declared_atoms(data_file: Path) -> int:
    """只读 data 文件头部拿原子数，用于在派发**之前**发现 N 不匹配。

    上游 0.InitialConfigurations/ 下只有 Eq.5_1.N1000.data 是 N=1000，其余
    Equilibrated.* 全是 N=2000（上游 README 自己写错了）。driver 里也有一道
    同样的检查，但那是在 LAMMPS 起来之后 —— 派发 16 个副本再一起报错太浪费。
    """
    with open(data_file, encoding="utf-8") as fh:
        for _ in range(20):
            line = fh.readline()
            if not line:
                break
            body = line.split("#")[0].split()
            if len(body) == 2 and body[1] == "atoms":
                return int(body[0])
    raise ValueError(f"{paths.rel(data_file)}: no 'N atoms' line in header")


def build_specs(cfg: dict, *, n_prod: int | None = None, replicas: int | None = None,
                dump_every: int | None = None) -> list[RunSpec]:
    """展开成一组 RunSpec：placements x replicas 的笛卡尔积。

    覆盖参数（n_prod / replicas / dump_every）用于试跑。实际取值仍会写进
    每个 run 的 spec.json，所以可复现性不受影响。
    """
    data_file = _data_file(cfg)
    n_beads = cfg["chain"]["n_beads"]
    declared = _declared_atoms(data_file)
    if declared != n_beads:
        raise ValueError(
            f"{paths.rel(data_file)} declares {declared} atoms but chain.n_beads={n_beads}"
        )

    n_rep = replicas if replicas is not None else cfg["replicas"]
    seed_base = cfg["seed_base"]

    # 扁平化：YAML 的嵌套 key -> RunSpec 的字段名
    flat = {}
    for keypath, field in _SCALAR_MAP.items():
        node = cfg
        for k in keypath:
            node = node[k]
        flat[field] = node
    if n_prod is not None:
        flat["n_prod"] = n_prod
    if dump_every is not None:
        flat["dump_every"] = dump_every

    specs: list[RunSpec] = []
    for placement in cfg["topo"]["placements"]:
        for i in range(n_rep):
            specs.append(
                RunSpec(
                    stage=STAGE,
                    tag=f"{placement}_rep{i:02d}",
                    data_file=data_file,
                    seed=seed_base + i,
                    topo_placement=placement,
                    **flat,
                )
            )
    return specs


# ---------------------------------------------------------------------------
# 派发
# ---------------------------------------------------------------------------

# 单核实测吞吐（N=1000，无 confinement）。并发起来之后会明显掉，不是核不够，
# 是 16 个 LAMMPS 实例争内存带宽和 L3：
#     1 并发   4586 步/秒（2026-08-09 实测）
#    16 并发   1717 步/秒（2026-08-11 实测，C-1e8x8 批次 16 进程 / 32 物理核，
#                          9h23min 跑出 5.8e7 步）
# 中间按并发数线性插值。这个数只影响 --dry-run 的墙钟估计，不影响结果。
_THROUGHPUT = ((1, 4586.0), (16, 1717.0))


def steps_per_sec(jobs: int) -> float:
    (j0, v0), (j1, v1) = _THROUGHPUT
    j = max(j0, min(j1, jobs))
    return v0 + (v1 - v0) * (j - j0) / (j1 - j0)


def _fmt_wall(seconds: float) -> str:
    if seconds < 90:
        return f"{seconds:.0f} s"
    if seconds < 5400:
        return f"{seconds / 60:.1f} min"
    return f"{seconds / 3600:.1f} h"


def _progress(out_dir: Path) -> int | None:
    """这个 run 已经跑到第几步。None = 目录里没有任何可续的产物。

    以 checkpoint.json 为准（那才是能精确接续的点）；没有 checkpoint 就看
    轨迹末帧，热重启从那里接。只看文件存在是不够的 —— 中途被 kill 的 run
    一样有 spec.json 和轨迹。
    """
    ck = out_dir / driver.CHECKPOINT_FILE
    if ck.exists():
        try:
            return int(json.loads(ck.read_text(encoding="utf-8"))["step"])
        except (ValueError, KeyError):
            pass
    parts = datafile.run_parts(out_dir, datafile.TRAJ_FILE)
    if not parts:
        return None
    last = None
    with open(parts[-1], encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ITEM: TIMESTEP"):
                last = int(next(fh))
    return last


# 续跑时不从 spec.json 里取的字段：三个路径按当前目录结构重新推导（项目整体
# 搬过家的话，存档里那份就是死的），stage/tag 是身份不是参数。
_LAYOUT_FIELDS = frozenset(
    {"stage", "tag", "data_file", "setup_include", "ff_include"}
)


def adopt_saved_specs(specs: list[RunSpec], root: Path,
                      cli: dict[str, int]) -> list[RunSpec]:
    """续跑时以每个 run 自己的 spec.json 为准，而不是 YAML 的当前内容。

    否则 YAML 改过一个字段，续跑就会把后半段用新参数跑出来，前后半条轨迹参数
    不一致且不报错。命令行显式给的 --n-prod / --dump-every 仍然优先 —— 那正是
    "把跑短了的 run 接长"的用法。
    """
    fields = {f.name for f in dataclass_fields(RunSpec)}
    out = []
    for spec in specs:
        path = root / spec.tag / "spec.json"
        if not path.exists():
            out.append(spec)
            continue
        saved = json.loads(path.read_text(encoding="utf-8"))
        kw = {k: v for k, v in saved.items()
              if k in fields and k not in _LAYOUT_FIELDS}
        kw.update(cli)
        out.append(replace(spec, **kw))
    return out


def run_worker(spec: RunSpec, batch: str, *, resume: bool) -> int:
    """worker 进程：跑一个副本。只有这里 import lammps。"""
    from topolock.driver import run_simulation  # noqa: PLC0415  延迟到 worker 里

    out_dir = paths.run_dir(STAGE, spec.tag, batch)
    t0 = time.time()
    run_simulation(spec, out_dir, verbose=True, resume=resume)
    print(f"[{spec.tag}] done in {_fmt_wall(time.time() - t0)}", flush=True)
    return 0


def dispatch(specs: list[RunSpec], *, batch: str, jobs: int, resume: bool,
             config_path: Path, extra_args: list[str]) -> dict:
    """并发派发所有副本，返回 manifest 字典。

    产出全部落在 `outfile/<batch>/` 下。批次目录是与旧产物隔离的唯一手段，
    见 `paths` 里"批次"一节。
    """
    out_root = paths.ensure(paths.batch_dir(STAGE, batch))

    pending: list[RunSpec] = []
    records: dict[str, dict] = {}
    for spec in specs:
        d = out_root / spec.tag
        rec = {
            "tag": spec.tag,
            "placement": spec.topo_placement,
            "seed": spec.seed,
            "n_prod": spec.n_prod,
            "out_dir": paths.rel(d),
        }
        done = _progress(d) if resume else None
        rec["resumed_from"] = done
        if done is not None and done >= spec.n_prod:
            rec["status"] = "skipped"
            rec["wall_s"] = None
            print(f"skip (already complete)  {spec.tag}  step {done}")
        else:
            if done is not None:
                print(f"resume                   {spec.tag}  "
                      f"step {done} -> {spec.n_prod}")
            pending.append(spec)
            rec["status"] = "pending"
        records[spec.tag] = rec

    running: dict[str, tuple[subprocess.Popen, Path, float]] = {}
    queue = list(pending)
    t_batch = time.time()

    def launch(spec: RunSpec) -> None:
        d = paths.ensure(out_root / spec.tag)
        logf = open(d / "worker.log", "w", encoding="utf-8")
        cmd = [sys.executable, str(Path(__file__).resolve()), str(config_path),
               "--worker", spec.tag, "--batch", batch, *extra_args]
        proc = subprocess.Popen(cmd, stdout=logf, stderr=subprocess.STDOUT)
        running[spec.tag] = (proc, d, time.time())
        records[spec.tag]["status"] = "running"
        print(f"start                    {spec.tag}  pid {proc.pid}", flush=True)

    while queue or running:
        while queue and len(running) < jobs:
            launch(queue.pop(0))
        time.sleep(2.0)
        for tag in list(running):
            proc, d, t0 = running[tag]
            if proc.poll() is None:
                continue
            wall = time.time() - t0
            records[tag]["wall_s"] = round(wall, 1)
            records[tag]["returncode"] = proc.returncode
            records[tag]["status"] = "done" if proc.returncode == 0 else "failed"
            print(
                f"{'done  ' if proc.returncode == 0 else 'FAILED'}                   "
                f"{tag}  {_fmt_wall(wall)}  rc={proc.returncode}",
                flush=True,
            )
            del running[tag]

    manifest = {
        "stage": STAGE,
        "batch": batch,
        "config": paths.rel(config_path),
        "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "overrides": extra_args,
        "jobs": jobs,
        "batch_wall_s": round(time.time() - t_batch, 1),
        "runs": list(records.values()),
    }
    (out_root / "manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    return manifest


# ---------------------------------------------------------------------------


def main() -> int:
    default_cfg = paths.infile_dir(STAGE) / "baseline_repro.yaml"

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument(
        "config", type=Path, nargs="?", default=default_cfg,
        help=f"parameter YAML (default {paths.rel(default_cfg)})",
    )
    ap.add_argument("--dry-run", action="store_true", help="print the job list and exit without running")
    ap.add_argument("--batch", default=None,
                    help="batch name; output goes to outfile/<batch>/ (default: timestamp, e.g. 20260810-1900)")
    ap.add_argument("--jobs", type=int, default=None, help="max concurrent runs")
    ap.add_argument("--n-prod", type=int, default=None, help="override schedule.n_prod")
    ap.add_argument("--replicas", type=int, default=None, help="override replicas")
    ap.add_argument("--dump-every", type=int, default=None,
                    help="override schedule.dump_every")
    ap.add_argument("--resume", action="store_true",
                    help="skip runs that already reached n_prod and continue the rest "
                         "from their last checkpoint (or, failing that, from the last "
                         "trajectory frame); only meaningful within one batch, so "
                         "--batch is required")
    ap.add_argument("--worker", metavar="TAG", default=None,
                    help=argparse.SUPPRESS)  # 内部用：跑单个副本
    args = ap.parse_args()

    cfg = load_config(args.config)
    specs = build_specs(cfg, n_prod=args.n_prod, replicas=args.replicas,
                        dump_every=args.dump_every)

    # 批次名只在父进程生成一次，再经 --batch 传给 worker。**worker 不能自己生成**：
    # 时间戳到分钟，跨分钟启动的 worker 会写进不同目录。
    batch = paths.check_batch_name(args.batch) if args.batch else paths.new_batch_name()
    if args.resume and not args.batch:
        print("--resume requires --batch: without it the batch name is the current "
              "timestamp, which points at an empty directory", file=sys.stderr)
        return 2

    if args.resume:
        cli = {k: v for k, v in (("n_prod", args.n_prod),
                                 ("dump_every", args.dump_every)) if v is not None}
        specs = adopt_saved_specs(specs, paths.batch_dir(STAGE, batch), cli)

    # --- worker 分支：自己重建同一组 spec，按 tag 取 -------------------------
    if args.worker:
        match = [s for s in specs if s.tag == args.worker]
        if not match:
            print(f"unknown tag: {args.worker}", file=sys.stderr)
            return 2
        if not args.batch:
            print("worker requires an explicit --batch", file=sys.stderr)
            return 2
        return run_worker(match[0], batch, resume=args.resume)

    # --- 父进程 -------------------------------------------------------------
    jobs = args.jobs or int(os.environ.get("TOPOLOCK_MAX_JOBS", "16"))
    jobs = max(1, min(jobs, len(specs)))

    print(f"project     = {paths.PROJECT_ROOT}")
    print(f"stage       = {STAGE}  ->  {paths.rel(paths.stage_root(STAGE))}")
    print(f"config      = {paths.rel(args.config)}")
    print(f"batch       = {batch}")
    print(f"outfile     = {paths.rel(paths.batch_dir(STAGE, batch))}")
    print(f"runs        = {len(specs)}  concurrency = {jobs}")
    print()

    rate = steps_per_sec(jobs)
    root = paths.batch_dir(STAGE, batch)
    done = {s.tag: (_progress(root / s.tag) if args.resume else None) for s in specs}
    todo = {s.tag: max(0, s.n_prod - (done[s.tag] or 0)) for s in specs}

    print(f"{'tag':<16} {'placement':<10} {'seed':>10} {'n_prod':>12} "
          f"{'done':>12} {'dump_every':>11} {'est. wall':>10}")
    print("-" * 89)
    for s in specs:
        print(f"{s.tag:<16} {s.topo_placement:<10} {s.seed:>10} {s.n_prod:>12} "
              f"{done[s.tag] if done[s.tag] is not None else '-':>12} "
              f"{s.dump_every:>11} {_fmt_wall(todo[s.tag] / rate):>10}")
    print("-" * 89)

    # 每一"轮"是 jobs 个副本同时跑，一轮的墙钟由该轮最慢的那个决定。
    remaining = sorted(todo.values(), reverse=True)
    total = sum(max(remaining[i:i + jobs]) for i in range(0, len(remaining), jobs)) / rate
    print(f"steps to run {sum(remaining)}    batch total ~{_fmt_wall(total)}"
          f"  ({len(specs)} runs / {jobs} concurrent, at {rate:.0f} steps/s)")
    print(f"memory  ~{min(len(specs), jobs)} x <100 MB")

    if args.dry_run:
        print("\n--dry-run: nothing executed")
        return 0

    extra: list[str] = []
    for flag, val in (("--n-prod", args.n_prod), ("--replicas", args.replicas),
                      ("--dump-every", args.dump_every)):
        if val is not None:
            extra += [flag, str(val)]
    if args.resume:
        extra.append("--resume")

    print()
    manifest = dispatch(specs, batch=batch, jobs=jobs, resume=args.resume,
                        config_path=args.config, extra_args=extra)

    n_fail = sum(1 for r in manifest["runs"] if r["status"] == "failed")
    print(f"\nbatch {batch} finished in {_fmt_wall(manifest['batch_wall_s'])}, "
          f"{n_fail}/{len(manifest['runs'])} failed")
    print(f"manifest    {paths.rel(paths.batch_dir(STAGE, batch) / 'manifest.json')}")
    return 1 if n_fail else 0


if __name__ == "__main__":
    raise SystemExit(main())
