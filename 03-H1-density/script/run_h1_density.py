#!/usr/bin/env python
"""Step 03 entry point: experiment 1, density group (hypothesis H1).

Usage (conda lammps environment, any cwd):

    "${LAMMPS_PY}" 03-H1-density/script/run_h1_density.py \\
        03-H1-density/infile/h1_density.yaml --dry-run

Without a config argument, infile/h1_density.yaml of the same step is used.
${LAMMPS_PY} is exported by tools/common.sh.

The scan dimension is confinement.sphere_radii; each radius is one filling
fraction phi = N / (8 R^3). Every radius also gets `replicas` independent runs,
and the radii listed under `control` additionally get runs with no topo segment
at all -- those must report zero passages, which is the single most important
self-check of this step.

Same shape as 01's run_baseline_repro.py: read the YAML, expand it into N
RunSpecs, dispatch them concurrently with subprocess (not multiprocessing --
forking a LAMMPS process that initialises MPI is unsafe), write the manifest.
Analysis lives in analysis/.

Anything at or above the B tier is a heavy CPU job on a machine shared by 13
users: confirm replica count, concurrency and wall time with the user before
submitting.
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

from topolock import build_ring, datafile, driver, paths  # noqa: E402
from topolock.driver import RunSpec  # noqa: E402

STAGE = "h1_density"


# ---------------------------------------------------------------------------
# YAML -> RunSpec
#
# **不是一一对应，所以不能 RunSpec(**yaml)。** 两张表把对应关系显式写死 ——
# 显式的好处是：YAML 里多写一个 key 会被下面的校验抓出来报错，而不是静默忽略。
# 静默忽略意味着"改了参数却没生效，且不报错"。
# ---------------------------------------------------------------------------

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
    ("confinement", "compress_steps"): "compress_steps",
    ("passage", "every"): "passage_every",
    ("passage", "min_sep"): "passage_min_sep",
    ("passage", "frames_max"): "passage_frames_max",
}

# 驱动层专用：RunSpec 里没有对应字段，由本脚本消费
_DRIVER_KEYS: set[tuple[str, ...]] = {
    ("stage",),
    ("replicas",),
    ("seed_base",),
    ("chain", "model"),           # 校验用，03 必须是 plain
    ("chain", "init_config"),     # null = 现生成无结环；否则是上游文件名
    ("chain", "bond_length"),
    ("topo", "placements"),       # 列表，要展开
    ("confinement", "sphere_radii"),  # 列表，**主扫描维度**
    ("control", "radii"),
    ("control", "replicas"),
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
    if cfg["chain"]["model"] != "plain":
        raise ValueError(
            f"chain.model = {cfg['chain']['model']!r}; step 03 is torsion-free "
            "(steps 02/04 are on hold since 2026-08-12, see docs/07 C4) and accepts "
            "only 'plain'"
        )

    # ⚠️ 对称规则是实验 1 的前提（计划文档三节）。max_density 自己就带密度偏好，
    # 拿它测"密度是否促进打结"是循环论证。topo_segment.py 里它是实现了的,
    # 所以这道门必须在这里守住。
    bad = [p for p in cfg["topo"]["placements"] if p != "random"]
    if bad:
        raise ValueError(
            f"topo.placements contains {bad}; experiment 1 requires the symmetric rule "
            "('random') only. A density-biased placement rule such as 'max_density' "
            "makes B_topo > 0 circular -- the rule itself prefers dense regions."
        )
    if not cfg["passage"]["every"]:
        raise ValueError(
            "passage.every is null/0, so no passages would be detected and B_topo "
            "cannot be measured; step 03 exists to measure it"
        )

    unknown_ctrl = [r for r in cfg["control"]["radii"]
                    if r not in cfg["confinement"]["sphere_radii"]]
    if unknown_ctrl:
        raise ValueError(
            f"control.radii contains {unknown_ctrl}, which are not in "
            "confinement.sphere_radii; a control run only means something next to a "
            "production run at the same density"
        )
    return cfg


def _r_label(radius: float | None) -> str:
    """半径 -> tag 里的一段。None（无 confinement）写成 Rinf。"""
    return "Rinf" if radius is None else f"R{radius:g}"


def phi_of(radius: float | None, n_beads: int) -> float:
    """填充分数 phi = N / (8 R^3)，bead 直径 1 sigma。无 confinement 记 0。"""
    return 0.0 if radius is None else n_beads / (8.0 * radius ** 3)


def _init_config(cfg: dict) -> Path | None:
    """chain.init_config: null -> 现生成；否则是上游 0.InitialConfigurations 里的文件名。"""
    name = cfg["chain"]["init_config"]
    if name is None:
        return None
    f = paths.TOPO2_INIT_DIR / name
    if not f.exists():
        raise FileNotFoundError(
            f"initial configuration not found: {paths.rel(f)}\n"
            "run tools/setup_external.sh first to fetch external/"
        )
    return f


def _declared_atoms(data_file: Path) -> int:
    """只读 data 文件头部拿原子数，用于在派发**之前**发现 N 不匹配。"""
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
                dump_every: int | None = None, compress_steps: int | None = None,
                radii: list | None = None, no_control: bool = False) -> list[RunSpec]:
    """展开成一组 RunSpec：(生产组 x 半径 x 副本) + (对照组 x 对照半径 x 对照副本)。

    覆盖参数用于试跑。实际取值仍会写进每个 run 的 spec.json，可复现性不受影响。

    ⚠️ `data_file` 对"现生成"的情形先留成 None，等派发时按 tag 生成到
    `outfile/<批次>/<tag>/init.data` —— 生成物不进 infile/（目录与命名约定 §3）。
    """
    n_beads = cfg["chain"]["n_beads"]
    src = _init_config(cfg)
    if src is not None:
        declared = _declared_atoms(src)
        if declared != n_beads:
            raise ValueError(
                f"{paths.rel(src)} declares {declared} atoms but chain.n_beads={n_beads}"
            )

    n_rep = replicas if replicas is not None else cfg["replicas"]
    seed_base = cfg["seed_base"]
    all_radii = radii if radii is not None else cfg["confinement"]["sphere_radii"]

    flat = {}
    for keypath, field in _SCALAR_MAP.items():
        node = cfg
        for k in keypath:
            node = node[k]
        flat[field] = node
    for key, val in (("n_prod", n_prod), ("dump_every", dump_every),
                     ("compress_steps", compress_steps)):
        if val is not None:
            flat[key] = val

    specs: list[RunSpec] = []

    def add(radius, i: int, *, topo_enabled: bool, r_idx: int) -> None:
        group = "topo" if topo_enabled else "ctrl"
        kw = dict(flat)
        # 无 confinement 时压缩没有意义，也没有笼子可压 —— driver 会直接报错。
        if radius is None:
            kw["compress_steps"] = 0
        specs.append(RunSpec(
            stage=STAGE,
            tag=f"{group}_{_r_label(radius)}_rep{i:02d}",
            data_file=src if src is not None else Path("<generated>"),
            # 种子按 (半径序号, 副本序号) 定，**不跨半径复用**：不同 phi 的点要
            # 互相独立，误差棒才能按点自己 bootstrap。半径序号取自 YAML 里的位置，
            # 所以在列表末尾追加一个半径不会改动已有 run 的种子。
            seed=seed_base + (500_000 if not topo_enabled else 0) + r_idx * 1000 + i,
            topo_placement=cfg["topo"]["placements"][0],
            topo_enabled=topo_enabled,
            sphere_radius=radius,
            **kw,
        ))

    # ⚠️ 半径序号一律取 **YAML 列表里的位置**，不是当前子集里的位置。用子集位置的话，
    # `--radii null,10.77` 会让 10.77 拿到 r_idx=1 而不是它在 YAML 里的 3，于是同一个
    # tag 在冒烟批次和生产批次里种子不同 —— 初始构型和 topo 段序列都不一样，
    # 两个批次的同名 run 不再可比。
    yaml_radii = list(cfg["confinement"]["sphere_radii"])
    for radius in all_radii:
        for i in range(n_rep):
            add(radius, i, topo_enabled=True, r_idx=yaml_radii.index(radius))

    if not no_control:
        ctrl_rep = cfg["control"]["replicas"]
        for radius in cfg["control"]["radii"]:
            if radius not in all_radii:
                continue          # --radii 缩小了扫描范围时，对照跟着缩
            for i in range(ctrl_rep):
                add(radius, i, topo_enabled=False, r_idx=yaml_radii.index(radius))
    return specs


def ensure_init_config(spec: RunSpec, cfg: dict, out_dir: Path) -> RunSpec:
    """需要现生成初始构型的 run，在自己的输出目录里生成一份。

    生成物**不进 `infile/`**（目录与命名约定 §3：infile 只放进版本库的参数存档）。
    放在 run 目录里还顺带跟 spec.json 同级，天然带着"哪次跑用的哪个构型"。

    每个副本用自己的种子生成，所以初始构型本身也是独立的 —— 否则所有副本从
    同一条链出发，早期高度相关。（上游漏调 srand 导致 64 个副本 topo 位置完全
    相同，是同一类错误。）
    """
    if spec.data_file != Path("<generated>"):
        return spec
    target = out_dir / "init.data"
    if not target.exists():
        build_ring.build_plain_ring(
            spec.n_beads, target, seed=spec.seed,
            bond_length=cfg["chain"]["bond_length"],
        )
    return replace(spec, data_file=target)


# ---------------------------------------------------------------------------
# 派发
# ---------------------------------------------------------------------------

# 实测吞吐（N=1000，含进程内穿越检测，2026-08-12）：
#   纯 MD，无检测，1 并发            7594 步/秒
#   加 confinement + 10 步检测，1 并发 约 2200 步/秒
# 16 并发的降幅按 01 实测的同一比例（4586 -> 1717，即 0.374）外推。
# ⚠️ **16 并发那个数是外推不是实测**，A 档跑完要用实测值替换。
_THROUGHPUT = ((1, 2200.0), (16, 820.0))

# 压缩阶段是一次性开销，按纯 MD 的速度算（那时还没挂检测）。
_COMPRESS_RATE = 1000.0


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
    """这个 run 已经跑到第几步。None = 目录里没有任何可续的产物。"""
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


# 续跑时不从 spec.json 里取的字段：路径按当前目录结构重新推导（项目整体搬过家的
# 话，存档里那份就是死的），stage/tag 是身份不是参数。
_LAYOUT_FIELDS = frozenset({"stage", "tag", "data_file", "setup_include", "ff_include"})


def adopt_saved_specs(specs: list[RunSpec], root: Path,
                      cli: dict[str, int]) -> list[RunSpec]:
    """续跑时以每个 run 自己的 spec.json 为准，而不是 YAML 的当前内容。

    否则 YAML 改过一个字段，续跑就会把后半段用新参数跑出来，前后半条轨迹参数
    不一致且不报错。命令行显式给的覆盖仍然优先。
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


def run_worker(spec: RunSpec, cfg: dict, batch: str, *, resume: bool) -> int:
    """worker 进程：跑一个副本。只有这里 import lammps。"""
    from topolock.driver import run_simulation  # noqa: PLC0415  延迟到 worker 里

    out_dir = paths.ensure(paths.run_dir(STAGE, spec.tag, batch))
    spec = ensure_init_config(spec, cfg, out_dir)
    t0 = time.time()
    run_simulation(spec, out_dir, verbose=True, resume=resume)
    print(f"[{spec.tag}] done in {_fmt_wall(time.time() - t0)}", flush=True)
    return 0


def dispatch(specs: list[RunSpec], cfg: dict, *, batch: str, jobs: int, resume: bool,
             config_path: Path, extra_args: list[str]) -> dict:
    """并发派发所有副本，返回 manifest 字典。产出全部落在 outfile/<batch>/ 下。"""
    out_root = paths.ensure(paths.batch_dir(STAGE, batch))
    # 每个批次存一份自己的 config，**不改 infile/ 里那份**（那是参数存档）。
    (out_root / "config.yaml").write_text(
        config_path.read_text(encoding="utf-8"), encoding="utf-8"
    )

    pending: list[RunSpec] = []
    records: dict[str, dict] = {}
    for spec in specs:
        d = out_root / spec.tag
        rec = {
            "tag": spec.tag,
            "group": "control" if not spec.topo_enabled else "production",
            "sphere_radius": spec.sphere_radius,
            "phi": phi_of(spec.sphere_radius, spec.n_beads),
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
                print(f"resume                   {spec.tag}  step {done} -> {spec.n_prod}")
            pending.append(spec)
            rec["status"] = "pending"
        records[spec.tag] = rec

    running: dict[str, tuple[subprocess.Popen, Path, float, object]] = {}
    queue = list(pending)
    t_batch = time.time()

    def launch(spec: RunSpec) -> None:
        d = paths.ensure(out_root / spec.tag)
        # 句柄要留在 running 里，随进程一起关。不留的话每起一个 worker 泄漏一个 fd，
        # 28 个 run 无所谓，扫描一大就撞上 ulimit。
        logf = open(d / "worker.log", "w", encoding="utf-8")
        cmd = [sys.executable, str(Path(__file__).resolve()), str(config_path),
               "--worker", spec.tag, "--batch", batch, *extra_args]
        proc = subprocess.Popen(cmd, stdout=logf, stderr=subprocess.STDOUT)
        running[spec.tag] = (proc, d, time.time(), logf)
        records[spec.tag]["status"] = "running"
        print(f"start                    {spec.tag}  pid {proc.pid}", flush=True)

    while queue or running:
        while queue and len(running) < jobs:
            launch(queue.pop(0))
        time.sleep(2.0)
        for tag in list(running):
            proc, d, t0, logf = running[tag]
            if proc.poll() is None:
                continue
            logf.close()
            wall = time.time() - t0
            records[tag]["wall_s"] = round(wall, 1)
            records[tag]["returncode"] = proc.returncode
            records[tag]["status"] = "done" if proc.returncode == 0 else "failed"
            try:
                summ = datafile.read_run_passage_summary(d)
                if summ:
                    records[tag]["passages"] = summ["n_events"]
            except (ValueError, KeyError, OSError):
                pass
            print(
                f"{'done  ' if proc.returncode == 0 else 'FAILED'}                   "
                f"{tag}  {_fmt_wall(wall)}  rc={proc.returncode}"
                + (f"  passages={records[tag]['passages']}"
                   if "passages" in records[tag] else ""),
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
    default_cfg = paths.infile_dir(STAGE) / "h1_density.yaml"

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config", type=Path, nargs="?", default=default_cfg,
                    help=f"parameter YAML (default {paths.rel(default_cfg)})")
    ap.add_argument("--dry-run", action="store_true",
                    help="print the job list and exit without running")
    ap.add_argument("--batch", default=None,
                    help="batch name; output goes to outfile/<batch>/ "
                         "(default: timestamp, e.g. 20260812-2230)")
    ap.add_argument("--jobs", type=int, default=None, help="max concurrent runs")
    ap.add_argument("--n-prod", type=int, default=None, help="override schedule.n_prod")
    ap.add_argument("--replicas", type=int, default=None, help="override replicas")
    ap.add_argument("--dump-every", type=int, default=None,
                    help="override schedule.dump_every")
    ap.add_argument("--compress-steps", type=int, default=None,
                    help="override confinement.compress_steps")
    ap.add_argument("--radii", default=None,
                    help="comma-separated subset of confinement.sphere_radii to run "
                         "(use 'null' for the unconfined baseline), e.g. 'null,10.77'")
    ap.add_argument("--no-control", action="store_true",
                    help="skip the no-topo control runs. Only for smoke tests -- the "
                         "control is the main acceptance criterion of this step")
    ap.add_argument("--resume", action="store_true",
                    help="skip runs that already reached n_prod and continue the rest "
                         "from their last checkpoint (or, failing that, from the last "
                         "trajectory frame); only meaningful within one batch, so "
                         "--batch is required")
    ap.add_argument("--worker", metavar="TAG", default=None,
                    help=argparse.SUPPRESS)  # 内部用：跑单个副本
    args = ap.parse_args()

    cfg = load_config(args.config)

    radii = None
    if args.radii:
        radii = [None if r.strip().lower() in ("null", "none") else float(r)
                 for r in args.radii.split(",")]
        unknown = [r for r in radii if r not in cfg["confinement"]["sphere_radii"]]
        if unknown:
            print(f"--radii contains values not in confinement.sphere_radii: {unknown}",
                  file=sys.stderr)
            return 2

    specs = build_specs(cfg, n_prod=args.n_prod, replicas=args.replicas,
                        dump_every=args.dump_every, compress_steps=args.compress_steps,
                        radii=radii, no_control=args.no_control)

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
        return run_worker(match[0], cfg, batch, resume=args.resume)

    # --- 父进程 -------------------------------------------------------------
    jobs = args.jobs or int(os.environ.get("TOPOLOCK_MAX_JOBS", "24"))  # 没 source common.sh 时的兜底，2026-08-15 随上限一起从 16 改成 24
    jobs = max(1, min(jobs, len(specs)))

    print(f"project     = {paths.PROJECT_ROOT}")
    print(f"stage       = {STAGE}  ->  {paths.rel(paths.stage_root(STAGE))}")
    print(f"config      = {paths.rel(args.config)}")
    print(f"batch       = {batch}")
    print(f"outfile     = {paths.rel(paths.batch_dir(STAGE, batch))}")
    print(f"runs        = {len(specs)}  concurrency = {jobs}")
    print(f"init config = {'generated per replica (unknotted ring)' if cfg['chain']['init_config'] is None else cfg['chain']['init_config']}")
    print()

    rate = steps_per_sec(jobs)
    root = paths.batch_dir(STAGE, batch)
    done = {s.tag: (_progress(root / s.tag) if args.resume else None) for s in specs}
    todo = {s.tag: max(0, s.n_prod - (done[s.tag] or 0)) for s in specs}
    # 压缩 + 平衡只在从头跑时付一次
    prep = {s.tag: (0 if done[s.tag] else s.compress_steps + s.n_equil) for s in specs}

    print(f"{'tag':<24} {'phi':>6} {'R':>7} {'seed':>10} {'n_prod':>12} "
          f"{'done':>12} {'est. wall':>10}")
    print("-" * 88)
    for s in specs:
        secs = todo[s.tag] / rate + prep[s.tag] / _COMPRESS_RATE
        print(f"{s.tag:<24} {phi_of(s.sphere_radius, s.n_beads):>6.3f} "
              f"{'-' if s.sphere_radius is None else f'{s.sphere_radius:.2f}':>7} "
              f"{s.seed:>10} {s.n_prod:>12} "
              f"{done[s.tag] if done[s.tag] is not None else '-':>12} "
              f"{_fmt_wall(secs):>10}")
    print("-" * 88)

    # 每一"轮"是 jobs 个副本同时跑，一轮的墙钟由该轮最慢的那个决定。
    per_run = sorted((todo[s.tag] / rate + prep[s.tag] / _COMPRESS_RATE for s in specs),
                     reverse=True)
    total = sum(max(per_run[i:i + jobs]) for i in range(0, len(per_run), jobs))
    n_ctrl = sum(1 for s in specs if not s.topo_enabled)
    print(f"steps to run {sum(todo.values())} (+{sum(prep.values())} compress/equil)"
          f"    batch total ~{_fmt_wall(total)}"
          f"  ({len(specs)} runs / {jobs} concurrent, at {rate:.0f} steps/s)")
    print(f"memory  ~{min(len(specs), jobs)} x <100 MB")
    print(f"control runs (no topo segment, must report 0 passages): {n_ctrl}")
    if n_ctrl == 0:
        print("  !! no control runs in this batch -- the main acceptance criterion "
              "of step 03 is not covered")

    if args.dry_run:
        print("\n--dry-run: nothing executed")
        return 0

    extra: list[str] = []
    for flag, val in (("--n-prod", args.n_prod), ("--replicas", args.replicas),
                      ("--dump-every", args.dump_every),
                      ("--compress-steps", args.compress_steps),
                      ("--radii", args.radii)):
        if val is not None:
            extra += [flag, str(val)]
    if args.no_control:
        extra.append("--no-control")
    if args.resume:
        extra.append("--resume")

    print()
    manifest = dispatch(specs, cfg, batch=batch, jobs=jobs, resume=args.resume,
                        config_path=args.config, extra_args=extra)

    n_fail = sum(1 for r in manifest["runs"] if r["status"] == "failed")
    print(f"\nbatch {batch} finished in {_fmt_wall(manifest['batch_wall_s'])}, "
          f"{n_fail}/{len(manifest['runs'])} failed")
    print(f"manifest    {paths.rel(paths.batch_dir(STAGE, batch) / 'manifest.json')}")
    return 1 if n_fail else 0


if __name__ == "__main__":
    raise SystemExit(main())
