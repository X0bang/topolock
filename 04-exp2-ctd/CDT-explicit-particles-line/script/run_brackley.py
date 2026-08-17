#!/usr/bin/env python
"""Step 04, Brackley line: explicit bridging proteins (PNAS 110:E3605, 2013).

Usage (conda lammps environment, any cwd):

    "${LAMMPS_PY}" 04-exp2-ctd/CDT-explicit-particles-line/script/run_brackley.py \\
        04-exp2-ctd/CDT-explicit-particles-line/infile/brackley.yaml --dry-run

这是 `run_exp2_ctd.py` 的**平行线，不是替代**。两条线跑的是同一套骨架
（建无结环 -> 自由弛豫 -> 制备 -> 生产带 topo 穿越与进程内检测 -> 判型 -> B_topo /
首达时间），**只把"吸引从哪来"换掉**：

    run_exp2_ctd.py   driver 记账的 `fix restrain` 谐振子桥。没有蛋白粒子。
                      扫描轴 = ctd.n_bridges x ctd.k_offs
    run_brackley.py   盒子里真的放 prot.n 个会扩散的蛋白珠，靠 pair 势吸引 DNA。
                      扫描轴 = prot.n_prots x prot.eps

为什么值得同时养两条：restraint 线有四条不严谨（无热力学自洽性、违反 Bell 定律、
配对是我们挑的、没有浓度轴），根都在"桥由外部时钟驱动"。显式线四条全没有，
代价是**价数管不住**（各向同性球能同时抓好几段，实测按连续链段约 4）。
完整对照表与出处见 `../../plan.md` §11。

主轨迹用 `group dna` 只写 DNA，格式与 01/03/restraint 线逐字相同；蛋白另写
`traj_prot.lammpstrj`。压实分析复用共享实现但从本线 wrapper 进入，拓扑终点使用本线的
`analysis/periodic_topology.py`，因此不会误读 implicit-spring 的批次。

⚠️ 这是 13 人共享的机器上的重 CPU 任务：副本数、并发数、预计墙钟先跟用户确认再提交。
**默认先跑 `--dry-run` 给用户看。**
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

_LINE_ROOT = Path(__file__).resolve().parents[1]
_PROJECT = Path(__file__).resolve().parents[3]
if "TOPOLOCK_STAGE_OUT" not in os.environ:
    _external_out = os.environ.get("TOPOLOCK_OUT") or os.environ.get("TOPOLOCK_RUNS")
    _line_out = (Path(_external_out).expanduser() / "04-exp2-ctd" / _LINE_ROOT.name
                 if _external_out else _LINE_ROOT / "outfile")
    os.environ["TOPOLOCK_STAGE_OUT"] = str(_line_out.resolve())
sys.path.insert(0, str(_PROJECT / "lib"))

import yaml  # noqa: E402

from topolock import build_ring, datafile, driver, paths  # noqa: E402
from topolock.dispatch_utils import (  # noqa: E402
    fmt_wall as _fmt_wall,
    leaf_paths as _leaf_paths,
    parse_list as _parse_list,
    progress as _progress,
)
from topolock.driver import RunSpec  # noqa: E402

STAGE = "exp2_ctd"
FF_BRACKLEY = paths.FORCEFIELD_DIR / "ff_brackley2013.lam"
FF_PLAIN = paths.FORCEFIELD_DIR / "ff_nar2022.lam"


def _ff_for(n_prot: int) -> Path:
    """🔴 无蛋白对照（`n_prot = 0`）必须用**原**力场，不能用 Brackley 那份。

    两个理由，任何一个单独就够：

      ① `add_proteins(n_prot=0)` 写出的 data 文件仍然只声明 **5** 种原子类型
         （没有蛋白就不需要第 6 种），而 `ff_brackley2013.lam` 里有
         `pair_coeff * 6` —— 直接 `Invalid pair type`。
      ② `ff_brackley2013.lam` 的 `pair_style` 引用 `${cutP}`，而 driver 只在
         `prot_n > 0` 时才定义那两个变量（默认取值不多发命令是硬约定）。
         实测报 `ERROR: Substitution for illegal variable cutP`。

    物理上两份力场对**没有蛋白的体系完全等价** —— type 6 上一个原子都没有。
    所以这不是"对照用了不同的模型"，反而让无蛋白对照与 01/03/restraint 线的
    对照跑走**逐字相同**的力场，更可比。
    """
    return FF_BRACKLEY if n_prot else FF_PLAIN


# ---------------------------------------------------------------------------
# YAML -> RunSpec
# ---------------------------------------------------------------------------

_SCALAR_MAP: dict[tuple[str, ...], str] = {
    ("chain", "n_beads"): "n_beads",
    ("topo", "seg_len"): "topo_seg_len",
    ("topo", "soft_A"): "topo_soft_A",
    ("topo", "soft_mem"): "topo_soft_mem",
    ("topo", "window"): "topo_window",
    ("topo", "rate"): "topo_rate",
    # 制备协议是标量，不参与笛卡尔积（同 restraint 线：它是全批次统一的实验条件）
    ("prot", "eps_prep"): "prot_eps_prep",
    ("prot", "prep_steps"): "prot_prep_steps",
    ("prot", "cut"): "prot_cut",
    ("prot", "type"): "prot_type",
    ("integrator", "temperature"): "temperature",
    ("integrator", "t_damp"): "t_damp",
    ("integrator", "timestep"): "timestep",
    ("schedule", "n_equil"): "n_equil",
    ("schedule", "n_prod"): "n_prod",
    ("schedule", "chunk"): "chunk",
    ("schedule", "dump_every"): "dump_every",
    ("passage", "every"): "passage_every",
    ("passage", "min_sep"): "passage_min_sep",
    ("passage", "frames_max"): "passage_frames_max",
}

_DRIVER_KEYS: set[tuple[str, ...]] = {
    ("stage",),
    ("replicas",),
    ("seed_base",),
    ("chain", "model"),
    ("chain", "init_config"),
    ("topo", "placements"),
    ("prot", "n_prots"),              # 列表，**浓度轴**
    ("prot", "epsilons"),             # 列表，**亲和力轴**
    ("control", "jobs"),
    ("control", "resume"),
    ("control", "topo_off_replicas"),
    ("control", "topo_off_n_prot"),
    ("control", "topo_off_eps"),
}


def load_config(path: Path) -> dict:
    """读 YAML 并做严格校验。未知 key 一律报错，不静默忽略。"""
    if not path.exists():
        raise FileNotFoundError(f"config not found: {path}")
    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(cfg, dict):
        raise ValueError(f"{paths.rel(path)}: top level must be a mapping")

    seen = {kp for kp, _ in _leaf_paths(cfg)}
    known = set(_SCALAR_MAP) | _DRIVER_KEYS
    if unknown := sorted(seen - known):
        raise ValueError(
            f"{paths.rel(path)}: unknown key(s) "
            + ", ".join(".".join(k) for k in unknown)
            + " -- a typo here would silently do nothing, so it is an error"
        )
    if missing := sorted(known - seen):
        raise ValueError(
            f"{paths.rel(path)}: missing key(s) "
            + ", ".join(".".join(k) for k in missing)
        )

    if cfg["stage"] != STAGE:
        raise ValueError(f"stage must be {STAGE!r}, got {cfg['stage']!r}")
    if cfg["chain"]["model"] != "plain":
        raise ValueError("04 的链模型必须是 plain（不做扭转，见 docs/07 C4）")
    if cfg["topo"]["placements"] != ["random"]:
        raise ValueError(
            "topo.placements 只能是 ['random']：max_density 自带密度偏好，"
            "用它测协同是循环论证"
        )
    if cfg["prot"]["type"] <= 5:
        raise ValueError(
            f"prot.type={cfg['prot']['type']} 撞上 DNA / topo 段的类型 "
            "(1=DNA, 4=topo soft, 5=topo memory)"
        )
    if 0 in cfg["prot"]["epsilons"]:
        raise ValueError(
            "prot.epsilons 里不能有 0：eps=0 的对照该用 n_prot=0 表达"
            "（盒子里没有蛋白），而不是放一堆吸引强度为零的珠子 —— "
            "后者仍然占体积、仍然排斥 DNA，是个**弱 confinement**，不是干净的对照"
        )
    return cfg


def _k(x: float) -> str:
    """tag 里的 eps 标签：4.0 -> '4'、3.5 -> '3.5'。"""
    return f"{x:g}"


def _init_config(cfg: dict) -> Path | None:
    src = cfg["chain"]["init_config"]
    if src is None:
        return None
    raise ValueError(
        "Brackley 线不支持外部 init_config：初始构型必须是"
        "「无结环 + 现撒的蛋白」，由 build_ring.build_plain_ring + add_proteins 现生成。"
        "上游那些 .data 文件既没有蛋白、也不是无结态。"
    )


def build_specs(cfg: dict, *, n_prod: int | None = None, replicas: int | None = None,
                dump_every: int | None = None, prep_steps: int | None = None,
                n_prots: list[int] | None = None,
                epsilons: list[float] | None = None, no_control: bool = False,
                no_topo_off: bool = False) -> list[RunSpec]:
    """展开成一组 RunSpec：prot.n_prots x prot.epsilons x 副本 + topo-off 档。

    三档 run，含义与 restraint 线**一一对应**（这是"骨架不变"的一部分）：

    | tag 前缀    | topo 段 | 蛋白 | 是什么 |
    |-------------|---------|------|--------|
    | （无）      | on      | >0   | 生产跑 |
    | `ctrl_`     | on      | 0    | **无蛋白对照**：自由链基准 |
    | `topooff_`  | **off** | >0   | **验收第一条**：必须检出 0 次穿越 |

    🔴 `n_prot = 0` 只在**一个** eps 上展开：没有蛋白时 eps 什么都不影响。

    ⚠️ 轴序号一律取 **YAML 列表里的位置**，不是当前子集里的位置 —— 否则
    `--n-prots 0,600` 会让 600 拿到 idx=1 而不是它在 YAML 里的序号，
    同一个 tag 在冒烟批次和生产批次里种子不同，两个批次不再可比。
    """
    _init_config(cfg)                       # 只为把"给了 init_config"挡掉
    n_rep = replicas if replicas is not None else cfg["replicas"]
    seed_base = cfg["seed_base"]

    yaml_np = list(cfg["prot"]["n_prots"])
    yaml_ep = list(cfg["prot"]["epsilons"])
    all_np = yaml_np if n_prots is None else list(n_prots)
    all_ep = yaml_ep if epsilons is None else list(epsilons)
    if no_control:
        all_np = [n for n in all_np if n != 0]

    flat = {}
    for keypath, field in _SCALAR_MAP.items():
        node = cfg
        for k in keypath:
            node = node[k]
        flat[field] = node
    for key, val in (("n_prod", n_prod), ("dump_every", dump_every),
                     ("prot_prep_steps", prep_steps)):
        if val is not None:                 # 0 是合法覆盖值（--prep-steps 0 = up 支）
            flat[key] = val

    common = dict(
        stage=STAGE,
        topo_placement=cfg["topo"]["placements"][0],
        sphere_radius=None,                 # v0.3：无外加 confinement
        compress_steps=0,
        data_file=Path("<generated>"),
        **flat,
    )

    specs: list[RunSpec] = []
    for np_ in all_np:
        np_idx = yaml_np.index(np_)
        ep_here = all_ep[:1] if np_ == 0 else all_ep
        for eps in ep_here:
            ep_idx = yaml_ep.index(eps)
            for i in range(n_rep):
                prefix = "ctrl_" if np_ == 0 else ""
                # 🔴 无蛋白档要把制备参数清零：driver._validate 明确拒绝
                # 「prot_n=0 却设了 prot_prep_*」—— 那是"参数写了却没有东西可制备"，
                # 与其静默忽略不如报错。（restraint 线没有这条守卫，别照搬那边的写法。）
                kw = dict(common, ff_include=_ff_for(np_))
                if np_ == 0:
                    kw["prot_eps_prep"] = 0.0
                    kw["prot_prep_steps"] = 0
                specs.append(RunSpec(
                    tag=f"{prefix}M{np_}_eps{_k(eps)}_rep{i:02d}",
                    seed=seed_base + np_idx * 10_000 + ep_idx * 1000 + i,
                    topo_enabled=True,
                    prot_n=np_,
                    prot_eps=eps,
                    **kw,
                ))

    # --- 验收第一条：无 topo 段的对照 -------------------------------------
    # 🔴 显式蛋白是**新的几何机制**，它有没有制造假阳性穿越只有这一档能查出来。
    # 先验判断是不会（蛋白对 DNA 在 r < 1 sigma 是硬核排斥，不构成穿越通道），
    # 但先验判断不是证据。**不受 --no-control 影响**。
    n_off = 0 if no_topo_off else cfg["control"]["topo_off_replicas"]
    np_off = cfg["control"]["topo_off_n_prot"]
    ep_off = cfg["control"]["topo_off_eps"]
    for i in range(n_off):
        specs.append(RunSpec(
            ff_include=_ff_for(np_off),
            tag=f"topooff_M{np_off}_eps{_k(ep_off)}_rep{i:02d}",
            # 独立号段，不复用 np_idx*1e4 + ep_idx*1e3
            seed=seed_base + 900_000 + i,
            topo_enabled=False,
            prot_n=np_off,
            prot_eps=ep_off,
            **common,
        ))
    return specs


def ensure_init_config(spec: RunSpec, cfg: dict, out_dir: Path) -> RunSpec:
    """在这个 run 自己的输出目录里生成「无结环 + 蛋白」的初始构型。

    🔴 **两步，顺序不能反**：先 `build_plain_ring` 并让它跑完自检
    （`contour_order()` 要求 n_bonds == n_atoms 且度数恒为 2），**再**追加蛋白 ——
    加完蛋白那些自检就永远过不了了（蛋白无键、度数 0）。

    每个副本用自己的种子，链和蛋白撒点都独立。
    """
    if spec.data_file != Path("<generated>"):
        return spec
    target = out_dir / "init.data"
    if not target.exists():
        ring = out_dir / "ring.data"
        build_ring.build_plain_ring(spec.n_beads, ring, seed=spec.seed)
        if spec.prot_n:
            build_ring.add_proteins(ring, target, n_prot=spec.prot_n, seed=spec.seed,
                                    prot_type=spec.prot_type)
        else:
            # 无蛋白对照：仍然走 add_proteins(n_prot=0)，这样它和生产跑读的是
            # **同一个代码路径写出来的文件**（只是没有蛋白），格式差异为零。
            build_ring.add_proteins(ring, target, n_prot=0, seed=spec.seed,
                                    prot_type=spec.prot_type)
    return replace(spec, data_file=target)


# ---------------------------------------------------------------------------
# 派发
# ---------------------------------------------------------------------------

# 生产阶段（含每 10 步的进程内穿越检测）的吞吐，步/秒/worker。
# 🔴 **这两个数是 restraint 线的**，Brackley 线还没实测 —— `r_c = 1.8` 让
# cutoff+skin 从 2.32 涨到 3.0（邻居对约 2.2 倍），蛋白本身是稀薄气体但不是零。
# `probe_brackley_compact.py` 会写出每个 run 的 wall.json，实测出来后**换掉这里**。
_THROUGHPUT = ((1, 2200.0), (16, 1084.0))
_PROT_OVERHEAD_GUESS = 0.35     # 先按 +35% 估，宁可高估墙钟


def steps_per_sec(jobs: int) -> float:
    (j0, v0), (j1, v1) = _THROUGHPUT
    j = max(j0, min(j1, jobs))
    return (v0 + (v1 - v0) * (j - j0) / (j1 - j0)) / (1.0 + _PROT_OVERHEAD_GUESS)


_EQUIL_SPEEDUP = 7594.0 / 2200.0     # 平衡段没有检测也没有 topo，按同比例提速


def prep_steps_of(spec: RunSpec) -> int:
    """这个 run 实际会跑多少步制备。**必须与 driver 的守卫逐条一致。**

    driver 里的条件是 `prot_n and prot_prep_steps and prot_eps_prep`，
    所以无蛋白对照档不跑制备。
    """
    if not (spec.prot_n and spec.prot_prep_steps and spec.prot_eps_prep):
        return 0
    return spec.prot_prep_steps


def _group_of(spec: RunSpec) -> str:
    if not spec.topo_enabled:
        return "topo_off"
    return "control" if spec.prot_n == 0 else "production"


def _resume_needs_checkpoint(spec: RunSpec, out_dir: Path) -> bool:
    """带蛋白的 run 只能从 checkpoint 续，不能从轨迹末帧热重启。

    主 dump 按设计**只有 DNA**，末帧里没有蛋白 —— driver 因此直接抛异常。
    在派发前先说出来，免得一批 worker 一起起来又一起死。
    """
    return bool(spec.prot_n) and not (out_dir / driver.CHECKPOINT_FILE).exists()


_LAYOUT_FIELDS = frozenset({"stage", "tag", "data_file", "setup_include", "ff_include"})


def adopt_saved_specs(specs: list[RunSpec], root: Path,
                      cli: dict[str, int]) -> list[RunSpec]:
    """续跑时以每个 run 自己的 spec.json 为准，而不是 YAML 的当前内容。"""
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
    from topolock.driver import run_simulation  # noqa: PLC0415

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
    (out_root / "config.yaml").write_text(
        config_path.read_text(encoding="utf-8"), encoding="utf-8"
    )

    pending: list[RunSpec] = []
    records: dict[str, dict] = {}
    for spec in specs:
        d = out_root / spec.tag
        rec = {
            "tag": spec.tag,
            "group": _group_of(spec),
            "topo_enabled": spec.topo_enabled,
            "n_prot": spec.prot_n,
            "eps": spec.prot_eps,
            "cut": spec.prot_cut,
            "eps_prep": spec.prot_eps_prep,
            "prep_steps": prep_steps_of(spec),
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
                if _resume_needs_checkpoint(spec, d):
                    print(f"  !! {spec.tag}: no {driver.CHECKPOINT_FILE} and "
                          f"prot_n={spec.prot_n}; the driver refuses to hot-restart "
                          "from a trajectory frame (the main dump holds DNA only). "
                          "This run will fail -- rerun it from scratch.")
            pending.append(spec)
            rec["status"] = "pending"
        records[spec.tag] = rec

    running: dict[str, tuple[subprocess.Popen, Path, float, object]] = {}
    queue = list(pending)
    t_batch = time.time()

    def launch(spec: RunSpec) -> None:
        d = paths.ensure(out_root / spec.tag)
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
        "line": "brackley",          # 🔴 与 restraint 线的 manifest 区分开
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
    default_cfg = _LINE_ROOT / "infile" / "brackley.yaml"
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("config", type=Path, nargs="?", default=default_cfg)
    ap.add_argument("--dry-run", action="store_true",
                    help="只打印会跑什么、要多久，不启动任何 LAMMPS")
    ap.add_argument("--batch", default=None, help="批次名（输出目录 outfile/<batch>/）")
    ap.add_argument("--jobs", type=int, default=None, help="并发 worker 数")
    ap.add_argument("--n-prod", type=int, default=None)
    ap.add_argument("--replicas", type=int, default=None)
    ap.add_argument("--dump-every", type=int, default=None)
    ap.add_argument("--prep-steps", type=int, default=None,
                    help="覆盖 prot.prep_steps。0 = 不制备（up 支，自发成核）")
    ap.add_argument("--n-prots", default=None, help="逗号分隔，子集，如 0,600,1500")
    ap.add_argument("--epsilons", default=None, help="逗号分隔，子集，如 4,6")
    ap.add_argument("--no-control", action="store_true", help="跳过 n_prot=0 那档")
    ap.add_argument("--no-topo-off", action="store_true",
                    help="🔴 跳过验收第一条那档。只在冒烟时用")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--no-resume", action="store_true")
    ap.add_argument("--worker", metavar="TAG", default=None, help="内部用")
    a = ap.parse_args()

    cfg = load_config(a.config)
    n_prots = (_parse_list(a.n_prots, int, "n_prots", cfg["prot"]["n_prots"])
               if a.n_prots else None)
    epsilons = (_parse_list(a.epsilons, float, "epsilons", cfg["prot"]["epsilons"])
                if a.epsilons else None)

    specs = build_specs(cfg, n_prod=a.n_prod, replicas=a.replicas,
                        dump_every=a.dump_every, prep_steps=a.prep_steps,
                        n_prots=n_prots, epsilons=epsilons,
                        no_control=a.no_control, no_topo_off=a.no_topo_off)

    batch = a.batch or time.strftime("brackley-%Y%m%d-%H%M")
    resume = cfg["control"]["resume"] if not (a.resume or a.no_resume) else a.resume

    if resume:
        cli = {k: v for k, v in (("n_prod", a.n_prod), ("dump_every", a.dump_every),
                                 ("prot_prep_steps", a.prep_steps)) if v is not None}
        specs = adopt_saved_specs(specs, paths.batch_dir(STAGE, batch), cli)

    if a.worker:
        spec = next((s for s in specs if s.tag == a.worker), None)
        if spec is None:
            print(f"unknown tag: {a.worker}", file=sys.stderr)
            return 2
        return run_worker(spec, cfg, batch, resume=resume)

    jobs = a.jobs if a.jobs is not None else cfg["control"]["jobs"]

    def wall_of(s: RunSpec) -> float:
        v = steps_per_sec(jobs)
        return (s.n_equil / (v * _EQUIL_SPEEDUP)
                + prep_steps_of(s) / (v * _EQUIL_SPEEDUP)
                + s.n_prod / v)

    if a.dry_run:
        print(f"批次 {batch}   配置 {paths.rel(a.config)}   并发 {jobs}")
        print(f"输出 {paths.rel(paths.batch_dir(STAGE, batch))}\n")
        print(f"{'tag':<28}{'组':<11}{'M':>6}{'eps':>6}{'制备':>12}"
              f"{'n_prod':>11}{'墙钟':>10}")
        print("-" * 86)
        for s in specs:
            prep = (f"{s.prot_eps_prep:g}x{prep_steps_of(s):.0e}"
                    if prep_steps_of(s) else "-")
            print(f"{s.tag:<28}{_group_of(s):<11}{s.prot_n:>6}{s.prot_eps:>6.1f}"
                  f"{prep:>12}{s.n_prod:>11,}{_fmt_wall(wall_of(s)):>10}")
        total = sum(wall_of(s) for s in specs)
        waves = -(-len(specs) // jobs)
        print(f"\n{len(specs)} run，{jobs} 并发 -> 约 {waves} 波，"
              f"墙钟约 {_fmt_wall(total / jobs)}"
              f"（单 run 串行总计 {_fmt_wall(total)}）")
        print(f"⚠️ 吞吐用的是 restraint 线的实测值 x (1 + {_PROT_OVERHEAD_GUESS:.0%}) 猜测，"
              "Brackley 线尚未实测 —— 第一批跑完要回来换掉 _THROUGHPUT")
        for group in ("production", "control", "topo_off"):
            n = sum(_group_of(s) == group for s in specs)
            print(f"  {group:<12}{n:>4} run")
        return 0

    print(f"批次 {batch}   {len(specs)} run   并发 {jobs}   resume={resume}", flush=True)
    extra = []
    for flag, val in (("--n-prod", a.n_prod), ("--dump-every", a.dump_every),
                      ("--prep-steps", a.prep_steps), ("--replicas", a.replicas)):
        if val is not None:
            extra += [flag, str(val)]
    for flag, on in (("--no-control", a.no_control), ("--no-topo-off", a.no_topo_off),
                     ("--resume", a.resume), ("--no-resume", a.no_resume)):
        if on:
            extra.append(flag)
    if a.n_prots:
        extra += ["--n-prots", a.n_prots]
    if a.epsilons:
        extra += ["--epsilons", a.epsilons]

    man = dispatch(specs, cfg, batch=batch, jobs=jobs, resume=resume,
                   config_path=a.config, extra_args=extra)
    bad = [r for r in man["runs"] if r["status"] == "failed"]
    print(f"\n{len(man['runs']) - len(bad)}/{len(man['runs'])} ok，"
          f"批次墙钟 {_fmt_wall(man['batch_wall_s'])}")
    if bad:
        print("失败：" + ", ".join(r["tag"] for r in bad))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
