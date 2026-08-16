#!/usr/bin/env python
"""Step 04 entry point: experiment 2, CTD bridging (v0.3 system shape).

Usage (conda lammps environment, any cwd):

    "${LAMMPS_PY}" 04-exp2-ctd/script/run_exp2_ctd.py \\
        04-exp2-ctd/infile/exp2_ctd.yaml --dry-run

Without a config argument, infile/exp2_ctd.yaml of the same step is used.
${LAMMPS_PY} is exported by tools/common.sh.

v0.3 的体系形态（plan.md §1「待定 1 已拍板」）：

    N_bridge 条「只桥联、不催化」的 CTD 桥  +  1 个催化 topo 软核段
    +  **无外加 confinement** —— 压实必须来自桥联自己（BIA）

所以扫描维度是 **ctd.n_bridges x ctd.k_offs 的笛卡尔积**（压实轴 x tau_res 轴），
不是 03 的半径轴；phi 在这一步是**测量量**（R_g -> phi_eff，analysis/ 负责），
不再是输入。`confinement.sphere_radii` 只允许 [null]、`compress_steps` 只允许 0，
这两条在 load_config() 里是硬校验 —— 本脚本没有任何 confinement 逻辑，
悄悄给个半径会得到"参数写了却没生效"。

一个批次里有**三档** run，含义各不相同（详见 build_specs 的表）：

    生产跑      topo 段 on，  n_bridge > 0    tag 无前缀
    无桥对照    topo 段 on，  n_bridge = 0    tag 前缀 `ctrl_`      物理基准
    topo-off    topo 段 **off**              tag 前缀 `topooff_`   **验收第一条**

`ctrl_` 与 `topooff_` **不是一回事**，混起来一定会读错：前者是"桥效应的分母"，
后者是检测器自检 —— 全链硬核 WCA，物理上不可能穿越，所以**必须检出 0 次穿越**
（判据是 0 次穿越，不是 `B_topo = 0`；`n_pass = 0` 时 `B_topo` 是 nan）。
`--no-control` 只跳过无桥档，**不碰** topo-off；要单独关后者用 `--no-topo-off`。

形状与 03 的 run_h1_density.py 一致：读 YAML、展开成 N 个 RunSpec、用 subprocess
并发派发（不是 multiprocessing 的 fork —— fork 一个会初始化 MPI 的 LAMMPS 进程不安全）、
写 manifest。分析在 analysis/。

⚠️ 这是 13 人共享的机器上的重 CPU 任务：副本数、并发数、预计墙钟先跟用户确认再提交。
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

STAGE = "exp2_ctd"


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
    # 制备协议是**标量**，不参与笛卡尔积：它是全批次统一的实验条件，不是扫描轴。
    ("ctd", "n_bridge_prep"): "ctd_n_bridge_prep",
    ("ctd", "prep_steps"): "ctd_prep_steps",
    ("ctd", "r_bind"): "ctd_r_bind",
    ("ctd", "k"): "ctd_k",
    ("ctd", "r0"): "ctd_r0",
    ("ctd", "min_sep"): "ctd_min_sep",
    ("ctd", "max_force"): "ctd_max_force",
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
    ("chain", "model"),               # 校验用，04 必须是 plain
    ("chain", "init_config"),         # null = 现生成无结环；否则是上游文件名
    ("topo", "placements"),           # 列表，但 04 只允许 ["random"]
    ("ctd", "n_bridges"),             # 列表，**压实轴**
    ("ctd", "k_offs"),                # 列表，**tau_res 轴**
    ("confinement", "sphere_radii"),  # v0.3 只允许 [null]
    ("control", "jobs"),              # 默认并发数（--jobs 覆盖）
    ("control", "resume"),            # 默认是否续跑（见 main() 里的优先级说明）
    ("control", "topo_off_replicas"),  # 无 topo 段的对照跑，验收第一条
    ("control", "topo_off_n_bridge"),
    ("control", "topo_off_k_off"),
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
            f"chain.model = {cfg['chain']['model']!r}; step 04 is torsion-free "
            "(02 is on hold since 2026-08-12, see docs/07 C4) and accepts only 'plain'"
        )

    # ⚠️ 对称规则是实验 1/2 的共同前提（计划文档三节）。max_density 自己就带密度偏好，
    # 拿它测"桥联是否促进打结"同样是循环论证。topo_segment.py 里它是实现了的，
    # 所以这道门必须在这里守住。
    bad = [p for p in cfg["topo"]["placements"] if p != "random"]
    if bad:
        raise ValueError(
            f"topo.placements contains {bad}; experiment 2 requires the symmetric rule "
            "('random') only. A density-biased placement rule such as 'max_density' "
            "makes the measured effect circular -- the rule itself prefers dense regions."
        )
    if len(cfg["topo"]["placements"]) != 1:
        raise ValueError(
            f"topo.placements = {cfg['topo']['placements']}; step 04 scans "
            "ctd.n_bridges x ctd.k_offs and expects exactly one placement rule"
        )

    # 🔴 v0.3 的核心改动：压实必须来自桥联本身，**不加外壁**。本脚本因此完全没有
    # 半径/phi/压缩的逻辑；给了半径就是"写了参数却没生效"，只能硬报错。
    if list(cfg["confinement"]["sphere_radii"]) != [None]:
        raise ValueError(
            f"confinement.sphere_radii = {cfg['confinement']['sphere_radii']}; step 04 "
            "(v0.3) has no external confinement -- compaction must come from the CTD "
            "bridges themselves (plan.md §1). Only [null] is accepted; the radius scan "
            "lives in step 03."
        )
    if cfg["confinement"]["compress_steps"]:
        raise ValueError(
            f"confinement.compress_steps = {cfg['confinement']['compress_steps']}; with "
            "no sphere there is nothing to compress into (driver would raise). Use 0."
        )

    if not cfg["passage"]["every"]:
        raise ValueError(
            "passage.every is null/0, so no passages would be detected and neither "
            "B_topo nor the first-passage times could be measured; step 04 exists to "
            "measure them"
        )

    n_bridges = list(cfg["ctd"]["n_bridges"])
    if not n_bridges:
        raise ValueError("ctd.n_bridges is empty; nothing to run")
    bad_nb = [n for n in n_bridges if not isinstance(n, int) or n < 0]
    if bad_nb:
        raise ValueError(f"ctd.n_bridges contains non-integer or negative values: {bad_nb}")
    if len(set(n_bridges)) != len(n_bridges):
        raise ValueError(f"ctd.n_bridges has duplicates: {n_bridges}")

    k_offs = list(cfg["ctd"]["k_offs"])
    if not k_offs:
        raise ValueError("ctd.k_offs is empty; nothing to run")
    # k_off 是"每 cycle 每条桥的断开概率"，tau_res = chunk / k_off，所以 0 和 >1
    # 都没有意义（0 = 桥永不断，直接写成 (0,1] 的硬约束）。
    bad_k = [k for k in k_offs if not (0.0 < float(k) <= 1.0)]
    if bad_k:
        raise ValueError(
            f"ctd.k_offs contains values outside (0, 1]: {bad_k}; k_off is a "
            "per-cycle per-bridge unbinding probability"
        )
    if len(set(k_offs)) != len(k_offs):
        raise ValueError(f"ctd.k_offs has duplicates: {k_offs}")
    if len({_k_label(k) for k in k_offs}) != len(k_offs):
        raise ValueError(
            f"ctd.k_offs values collide once formatted into a tag: {k_offs} -> "
            f"{[_k_label(k) for k in k_offs]}; use values that stay distinct under '%g'"
        )

    check_prep(cfg["ctd"]["n_bridge_prep"], cfg["ctd"]["prep_steps"], n_bridges)

    # --- 无 topo 段的对照（验收第一条）-------------------------------------
    n_off = cfg["control"]["topo_off_replicas"]
    if not isinstance(n_off, int) or n_off < 0:
        raise ValueError(f"control.topo_off_replicas must be a non-negative int, got {n_off!r}")
    nb_off = cfg["control"]["topo_off_n_bridge"]
    if not isinstance(nb_off, int) or nb_off < 0:
        raise ValueError(f"control.topo_off_n_bridge must be a non-negative int, got {nb_off!r}")
    ko_off = cfg["control"]["topo_off_k_off"]
    if not (0.0 < float(ko_off) <= 1.0):
        raise ValueError(
            f"control.topo_off_k_off = {ko_off}; it is a per-cycle per-bridge "
            "unbinding probability and must lie in (0, 1]"
        )
    # ⚠️ 不要求 topo_off_n_bridge / topo_off_k_off 出现在 ctd.n_bridges / ctd.k_offs 里 ——
    # 这一档不是扫描的一个格点，是检测器的自检，取值只需要"压得最紧"这一条理由
    # （假阳性最容易在那里暴露）。但没有桥就查不出桥造成的假阳性，所以 0 要拦下。
    if n_off and nb_off == 0:
        raise ValueError(
            "control.topo_off_n_bridge = 0: a bridge-free topo-off run cannot expose "
            "false passages created by the bridges, which is the whole point of this "
            "check (04-exp2-ctd/CLAUDE.md 验收 #1). Use the densest tier."
        )
    return cfg


def check_prep(n_bridge_prep, prep_steps, n_bridges: list[int]) -> None:
    """制备协议的一致性检查。**yaml 和 --prep-steps 覆盖之后都要过这一关。**

    制备协议（先用 n_bridge_prep 条桥压 prep_steps 步，再降到目标条数）不是调优项：
    实测体系在 N_bridge in [25, 75] 上双稳，up 支 R_g≈29、down 支 R_g≈15，
    落在哪一相完全取决于制备历史。所以写错了不是"效果差一点"，是**测的根本不是
    同一个相**，而且不报错。
    """
    if not isinstance(prep_steps, int) or prep_steps < 0:
        raise ValueError(f"ctd.prep_steps must be a non-negative int, got {prep_steps!r}")
    if not isinstance(n_bridge_prep, int) or n_bridge_prep < 0:
        raise ValueError(
            f"ctd.n_bridge_prep must be a non-negative int, got {n_bridge_prep!r}"
        )
    if prep_steps and not n_bridge_prep:
        raise ValueError(
            f"ctd.prep_steps = {prep_steps} but ctd.n_bridge_prep = 0: the preparation "
            "stage would build no bridges and just burn CPU. Set prep_steps to 0 (the "
            "up branch -- spontaneous nucleation) or give it a bridge count."
        )
    if prep_steps and n_bridge_prep:
        too_few = [n for n in n_bridges if n > n_bridge_prep]
        if too_few:
            raise ValueError(
                f"ctd.n_bridge_prep = {n_bridge_prep} is below ctd.n_bridges entries "
                f"{too_few}: the preparation stage is supposed to over-compact the "
                "chain and then release down to the target, so it must use at least as "
                "many bridges as the target tier."
            )


def _k_label(k_off: float) -> str:
    """k_off -> tag 里的一段。'%g' 让 0.2 / 0.02 / 0.002 保持可读，且不含 '/'。"""
    return f"{k_off:g}"


def tau_res(chunk: int, k_off: float) -> float:
    """桥的驻留时间（MD 步）。桥只能在 cycle 边界增删，所以下限 = chunk。"""
    return chunk / k_off


def _init_config(cfg: dict) -> Path | None:
    """chain.init_config: null -> 现生成；否则是上游 0.InitialConfigurations 里的文件名。

    🔴 04 的默认是 null，而且**应当**是 null：首达统计必须从**无结**初态起跑，
    用上游的 Eq.5_1.N1000.data 会把解结瞬态混进来（infile 注释里那条红字）。
    这里仍保留读文件的分支，是为了将来做"起点系综是否影响结论"的交叉检验。
    """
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
                dump_every: int | None = None, prep_steps: int | None = None,
                n_bridges: list[int] | None = None,
                k_offs: list[float] | None = None, no_control: bool = False,
                no_topo_off: bool = False) -> list[RunSpec]:
    """展开成一组 RunSpec：ctd.n_bridges x ctd.k_offs x 副本（笛卡尔积）+ topo-off 档。

    三档 run，**含义各不相同，别混**：

    | tag 前缀    | topo 段 | 桥 | 是什么 |
    |-------------|---------|----|--------|
    | （无）      | on      | >0 | 生产跑 |
    | `ctrl_`     | on      | 0  | **无桥对照**：自由链基准，桥效应的分母 |
    | `topooff_`  | **off** | >0 | **验收第一条**：全链硬核 WCA，必须检出 0 次穿越 |

    🔴 `n_bridge = 0` 只在**一个** k_off 上展开：没有桥的时候 k_off 什么都不影响
    （它是"每条桥每 cycle 的断开概率"），在三个 k_off 上各跑一遍只是同一个条件的
    三组副本，白烧机时。tag 里仍带 k_off，一是不与历史批次撞名，二是这一档的
    seed 本来就跟 k_off 的 YAML 位置绑定（见下面 ko_idx 的注释）。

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

    # 轴序号一律取 **YAML 列表里的位置**，不是当前子集里的位置。用子集位置的话，
    # `--n-bridges 0,50` 会让 50 拿到 idx=1 而不是它在 YAML 里的 3，于是同一个 tag
    # 在冒烟批次和生产批次里种子不同 —— 初始构型、topo 段序列、桥的抽样序列全都
    # 不一样，两个批次的同名 run 不再可比。（同 03 的 r_idx 那条注释。）
    yaml_nb = list(cfg["ctd"]["n_bridges"])
    yaml_ko = list(cfg["ctd"]["k_offs"])
    all_nb = yaml_nb if n_bridges is None else list(n_bridges)
    all_ko = yaml_ko if k_offs is None else list(k_offs)
    if no_control:
        all_nb = [n for n in all_nb if n != 0]

    flat = {}
    for keypath, field in _SCALAR_MAP.items():
        node = cfg
        for k in keypath:
            node = node[k]
        flat[field] = node
    for key, val in (("n_prod", n_prod), ("dump_every", dump_every),
                     ("ctd_prep_steps", prep_steps)):
        if val is not None:      # 0 是合法的覆盖值（--prep-steps 0 = up 支）
            flat[key] = val
    # 覆盖之后重新校验：--prep-steps 可以把 yaml 里自洽的一组值改成不自洽的。
    check_prep(flat["ctd_n_bridge_prep"], flat["ctd_prep_steps"], list(all_nb))

    specs: list[RunSpec] = []
    for nb in all_nb:
        nb_idx = yaml_nb.index(nb)
        # 无桥档只在**当前选中的第一个** k_off 上展开（YAML 顺序）。取"选中的第一个"
        # 而不是"YAML 的第一个"，是为了让 `--k-offs 0.02` 这类子集批次仍然带得上
        # 自己的无桥对照；seed 仍由 k_off 的 YAML 位置决定，所以同名 tag 在子集
        # 批次和全量批次里仍是同一个种子。
        ko_here = all_ko[:1] if nb == 0 else all_ko
        for k_off in ko_here:
            ko_idx = yaml_ko.index(k_off)
            for i in range(n_rep):
                # n_bridge=0 = 无桥对照（自由链）。tag 前缀让它在 ls / manifest 里
                # 一眼可分，与 03 的 ctrl_ 前缀同一个约定。
                prefix = "ctrl_" if nb == 0 else ""
                specs.append(RunSpec(
                    stage=STAGE,
                    tag=f"{prefix}nb{nb}_koff{_k_label(k_off)}_rep{i:02d}",
                    data_file=src if src is not None else Path("<generated>"),
                    # 种子按 (n_bridge 序号, k_off 序号, 副本序号) 定，**不跨格点复用**：
                    # 每个格点要互相独立，误差棒才能按格点自己 bootstrap。
                    seed=seed_base + nb_idx * 10_000 + ko_idx * 1000 + i,
                    topo_placement=cfg["topo"]["placements"][0],
                    topo_enabled=True,
                    sphere_radius=None,      # v0.3：无外加 confinement
                    ctd_n_bridge=nb,
                    ctd_k_off=k_off,
                    **flat,
                ))

    # --- 无 topo 段的对照：验收第一条 --------------------------------------
    # 🔴 它**不受 --no-control 影响**（那个只管无桥档），也不受 --n-bridges /
    # --k-offs / --replicas 影响 —— 它不是扫描的一个格点，是检测器的自检，
    # 参数由 control.topo_off_* 单独钉死。要单独关掉用 --no-topo-off。
    #
    # topo_enabled=False：段的位置照常算、照常记录（走与生产跑**同一条**检测代码
    # 路径与键对集合），但不改原子类型 —— 全链留在 type 1 的硬核 WCA 上，物理上
    # 不可能穿越。所以它检出的任何一次穿越都是假阳性，而桥是 04 新引入的几何机制。
    n_off = 0 if no_topo_off else cfg["control"]["topo_off_replicas"]
    nb_off = cfg["control"]["topo_off_n_bridge"]
    ko_off = cfg["control"]["topo_off_k_off"]
    for i in range(n_off):
        specs.append(RunSpec(
            stage=STAGE,
            tag=f"topooff_nb{nb_off}_koff{_k_label(ko_off)}_rep{i:02d}",
            data_file=src if src is not None else Path("<generated>"),
            # **独立的偏移段**，不复用 nb_idx*10000 + ko_idx*1000：那套编号跟着
            # YAML 的两个列表走，往列表里加一个取值就可能撞进这一档的号段。
            # 生产档的最大偏移是 len(n_bridges)*10^4，900000 留了两个数量级的余量。
            seed=seed_base + 900_000 + i,
            topo_placement=cfg["topo"]["placements"][0],
            topo_enabled=False,
            sphere_radius=None,
            ctd_n_bridge=nb_off,
            ctd_k_off=ko_off,
            **flat,
        ))
    return specs


def ensure_init_config(spec: RunSpec, cfg: dict, out_dir: Path) -> RunSpec:
    """需要现生成初始构型的 run，在自己的输出目录里生成一份。

    生成物**不进 `infile/`**（目录与命名约定 §3：infile 只放进版本库的参数存档）。
    放在 run 目录里还顺带跟 spec.json 同级，天然带着"哪次跑用的哪个构型"。

    每个副本用自己的种子生成，所以初始构型本身也是独立的 —— 否则所有副本从
    同一条链出发，早期高度相关。（上游漏调 srand 导致 64 个副本 topo 位置完全
    相同，是同一类错误。）

    ⚠️ 04 的 YAML 没有 `chain.bond_length`（03 有，那是为了对齐上游构型的实测键长），
    这里就走 `build_ring.DEFAULT_BOND_LENGTH`。
    """
    if spec.data_file != Path("<generated>"):
        return spec
    target = out_dir / "init.data"
    if not target.exists():
        build_ring.build_plain_ring(spec.n_beads, target, seed=spec.seed)
    return replace(spec, data_file=target)


# ---------------------------------------------------------------------------
# 派发
# ---------------------------------------------------------------------------

# 生产阶段（含每 10 步的进程内穿越检测）的吞吐，步/秒/worker：
#   1 并发   2200   03 实测（2026-08-12，N=1000 + confinement + 10 步检测）
#   16 并发  1084   03 生产批次实测（2026-08-13）—— 03 脚本里那个 820 是外推值，
#                   这里换成实测值
_THROUGHPUT = ((1, 2200.0), (16, 1084.0))

# 平衡阶段（driver 在挂 dump / 建桥 / 开检测**之前**发的那一条 `run n_equil`）
# 是纯 MD：既没有穿越检测也没有桥。1 并发实测纯 MD 7594 vs 带检测 2200，
# 所以按同一比例提速。⚠️ 这个比例只在 1 并发上实测过，16 并发是外推。
_EQUIL_SPEEDUP = 7594.0 / 2200.0

# CTD 桥的额外开销（相对纯 03 形态的百分比），2026-08-14 用 scratchpad/probe_compact.py
# 实测（plan.md §10 的 b0）：N=25 +2.7%、N=50 +5.8%、N=100 +11%。
# 分段线性插值；超过 100 用最后一段的斜率外推（约 0.104%/条桥）。
_CTD_OVERHEAD = ((0, 0.0), (25, 0.027), (50, 0.058), (100, 0.110))


def ctd_overhead(n_bridge: int) -> float:
    """桥联带来的相对减速，0 = 无开销。见 _CTD_OVERHEAD 的实测来源。"""
    pts = _CTD_OVERHEAD
    if n_bridge <= pts[0][0]:
        return pts[0][1]
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if n_bridge <= x1:
            return y0 + (y1 - y0) * (n_bridge - x0) / (x1 - x0)
    (x0, y0), (x1, y1) = pts[-2], pts[-1]
    return y1 + (y1 - y0) * (n_bridge - x1) / (x1 - x0)


def steps_per_sec(jobs: int, n_bridge: int = 0) -> float:
    (j0, v0), (j1, v1) = _THROUGHPUT
    j = max(j0, min(j1, jobs))
    base = v0 + (v1 - v0) * (j - j0) / (j1 - j0)
    return base / (1.0 + ctd_overhead(n_bridge))


def prep_steps_of(spec: RunSpec) -> int:
    """这个 run 实际会跑多少步制备。**必须与 driver 的守卫逐条一致。**

    driver 里的条件是 `ctd_n_bridge and ctd_prep_steps and ctd_n_bridge_prep`，
    所以 🔴 **n_bridge=0 的无桥对照档不跑制备** —— 三个条件的第一个就不满足。
    spec.json 里它照样带着制备参数（协议是全批次统一的条件，要能被读出来），
    但估时不能把那 1.5e6 步算进去，否则每个对照跑高估约 8 min。

    附带说明：这一档**不跑制备是对的**。若跑，它会被 200 条桥压实、然后把桥全拆掉，
    留下一个"压实但无桥"的瞬态初态，之后再自发膨胀 —— 那既不是自由链基准，
    也不是任何一个稳定相，反而把这一档的物理含义弄脏了。
    """
    if not (spec.ctd_n_bridge and spec.ctd_prep_steps and spec.ctd_n_bridge_prep):
        return 0
    return spec.ctd_prep_steps


def _prep_label(spec: RunSpec) -> str:
    """dry-run 表格里的制备协议列：'200x1.5e+06' 或 '-'。"""
    if prep_steps_of(spec) == 0:
        return "-"
    return f"{spec.ctd_n_bridge_prep}x{spec.ctd_prep_steps:.1e}"


def _group_of(spec: RunSpec) -> str:
    """三档 run 的名字。manifest 和 analysis/ 都按这个字段分组，别改字面量。"""
    if not spec.topo_enabled:
        return "topo_off"            # 验收第一条：必须检出 0 次穿越
    return "control" if spec.ctd_n_bridge == 0 else "production"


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


def _resume_needs_checkpoint(spec: RunSpec, out_dir: Path) -> bool:
    """带桥的 run 只能从 checkpoint 续，不能从轨迹末帧热重启。

    桥在 dump 里**没有足迹**（dump 只有 id/type/xu/yu/zu），热重启会从零条桥
    重新开始 —— driver 因此直接抛异常（ctd.py 约束 B）。在派发前先说出来，
    免得 16 个 worker 一起起来又一起死。
    """
    return bool(spec.ctd_n_bridge) and not (out_dir / driver.CHECKPOINT_FILE).exists()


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
            "group": _group_of(spec),
            "topo_enabled": spec.topo_enabled,
            "n_bridge": spec.ctd_n_bridge,
            "k_off": spec.ctd_k_off,
            "tau_res_steps": tau_res(spec.chunk, spec.ctd_k_off),
            "n_bridge_prep": spec.ctd_n_bridge_prep,
            # 实际会跑的制备步数（无桥档是 0，见 prep_steps_of），不是 spec 里的名义值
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
                          f"ctd_n_bridge={spec.ctd_n_bridge}; the driver refuses to "
                          "hot-restart from a trajectory frame (bridges leave no trace "
                          "in the dump). This run will fail -- rerun it from scratch.")
            pending.append(spec)
            rec["status"] = "pending"
        records[spec.tag] = rec

    running: dict[str, tuple[subprocess.Popen, Path, float, object]] = {}
    queue = list(pending)
    t_batch = time.time()

    def launch(spec: RunSpec) -> None:
        d = paths.ensure(out_root / spec.tag)
        # 句柄要留在 running 里，随进程一起关。不留的话每起一个 worker 泄漏一个 fd，
        # 十几个 run 无所谓，扫描一大就撞上 ulimit（04 的满格是几百个 run）。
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


def _parse_list(text: str, cast, what: str, allowed: list):
    """把 '0,50' 这类逗号分隔的覆盖参数解析成列表，并检查都在 YAML 的取值里。"""
    try:
        vals = [cast(t.strip()) for t in text.split(",") if t.strip()]
    except ValueError as exc:
        raise ValueError(f"--{what}: cannot parse {text!r} ({exc})") from exc
    if not vals:
        raise ValueError(f"--{what}: empty list")
    unknown = [v for v in vals if v not in allowed]
    if unknown:
        raise ValueError(
            f"--{what} contains values not in the YAML list: {unknown} "
            f"(available: {allowed})"
        )
    return vals


def main() -> int:
    default_cfg = paths.infile_dir(STAGE) / "exp2_ctd.yaml"

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config", type=Path, nargs="?", default=default_cfg,
                    help=f"parameter YAML (default {paths.rel(default_cfg)})")
    ap.add_argument("--dry-run", action="store_true",
                    help="print the job list and exit without running")
    ap.add_argument("--batch", default=None,
                    help="batch name; output goes to outfile/<batch>/ "
                         "(default: timestamp, e.g. 20260814-2230)")
    ap.add_argument("--jobs", type=int, default=None,
                    help="max concurrent runs (default: $TOPOLOCK_MAX_JOBS, "
                         "else control.jobs from the YAML)")
    ap.add_argument("--n-prod", type=int, default=None, help="override schedule.n_prod")
    ap.add_argument("--replicas", type=int, default=None, help="override replicas")
    ap.add_argument("--dump-every", type=int, default=None,
                    help="override schedule.dump_every")
    ap.add_argument("--prep-steps", type=int, default=None,
                    help="override ctd.prep_steps. '--prep-steps 0' switches the whole "
                         "batch to the up branch (no preparation: the chain starts free "
                         "and has to nucleate the compact phase by itself) -- a "
                         "different scientific question, not a cheaper version of the "
                         "same one")
    ap.add_argument("--n-bridges", default=None,
                    help="comma-separated subset of ctd.n_bridges to run, e.g. '0,50'")
    ap.add_argument("--k-offs", default=None,
                    help="comma-separated subset of ctd.k_offs to run, e.g. '0.02'")
    ap.add_argument("--no-control", action="store_true",
                    help="skip the n_bridge=0 tier (the bridge-free control). Only for "
                         "smoke tests -- without it there is no baseline to compare the "
                         "bridged runs against. Does NOT touch the topo-off runs")
    ap.add_argument("--no-topo-off", action="store_true",
                    help="skip the topo-off runs (control.topo_off_*). They are the "
                         "acceptance criterion of this step (must detect 0 passages), "
                         "not an optional control -- only skip them when a previous "
                         "batch already covered this exact configuration")
    ap.add_argument("--resume", action="store_true",
                    help="skip runs that already reached n_prod and continue the rest "
                         "from their last checkpoint; only meaningful within one batch, "
                         "so --batch is required")
    ap.add_argument("--no-resume", action="store_true",
                    help="ignore control.resume from the YAML and start fresh")
    ap.add_argument("--worker", metavar="TAG", default=None,
                    help=argparse.SUPPRESS)  # 内部用：跑单个副本
    args = ap.parse_args()

    cfg = load_config(args.config)

    try:
        n_bridges = (_parse_list(args.n_bridges, int, "n-bridges", cfg["ctd"]["n_bridges"])
                     if args.n_bridges else None)
        k_offs = (_parse_list(args.k_offs, float, "k-offs", cfg["ctd"]["k_offs"])
                  if args.k_offs else None)
    except ValueError as exc:
        print(exc, file=sys.stderr)
        return 2

    try:
        specs = build_specs(cfg, n_prod=args.n_prod, replicas=args.replicas,
                            dump_every=args.dump_every, prep_steps=args.prep_steps,
                            n_bridges=n_bridges, k_offs=k_offs,
                            no_control=args.no_control, no_topo_off=args.no_topo_off)
    except ValueError as exc:
        print(exc, file=sys.stderr)
        return 2
    if not specs:
        print("no runs selected (did --no-control remove the only tier?)",
              file=sys.stderr)
        return 2

    # 批次名只在父进程生成一次，再经 --batch 传给 worker。**worker 不能自己生成**：
    # 时间戳到分钟，跨分钟启动的 worker 会写进不同目录。
    batch = paths.check_batch_name(args.batch) if args.batch else paths.new_batch_name()

    # 续跑的优先级：--no-resume > --resume > YAML 的 control.resume。
    # YAML 那个默认**只在给了 --batch 时才生效** —— 没有 --batch 时批次名是当前
    # 时间戳，指向一个空目录，"续跑"无从谈起（还会让 --dry-run 无故报错）。
    if args.no_resume:
        resume = False
    elif args.resume:
        if not args.batch:
            print("--resume requires --batch: without it the batch name is the current "
                  "timestamp, which points at an empty directory", file=sys.stderr)
            return 2
        resume = True
    else:
        resume = bool(args.batch) and bool(cfg["control"]["resume"])

    if resume:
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
        return run_worker(match[0], cfg, batch, resume=resume)

    # --- 父进程 -------------------------------------------------------------
    jobs = args.jobs or int(os.environ.get("TOPOLOCK_MAX_JOBS", "0")) or cfg["control"]["jobs"]
    jobs = max(1, min(jobs, len(specs)))

    print(f"project     = {paths.PROJECT_ROOT}")
    print(f"stage       = {STAGE}  ->  {paths.rel(paths.stage_root(STAGE))}")
    print(f"config      = {paths.rel(args.config)}")
    print(f"batch       = {batch}")
    print(f"outfile     = {paths.rel(paths.batch_dir(STAGE, batch))}")
    print(f"runs        = {len(specs)}  concurrency = {jobs}  resume = {resume}")
    print(f"init config = {'generated per replica (unknotted ring)' if cfg['chain']['init_config'] is None else cfg['chain']['init_config']}")
    prod = [s for s in specs if s.topo_enabled]
    print(f"axes        = n_bridge {sorted({s.ctd_n_bridge for s in prod})}  x  "
          f"k_off {sorted({s.ctd_k_off for s in prod})}  x  "
          f"{args.replicas if args.replicas is not None else cfg['replicas']} replicas")
    # 制备协议是**实验条件**，不是运行细节 —— 双稳体系里它决定测到哪一个相，
    # 所以在摘要顶部单独报一行，而不是只藏在表格的一列里。
    s0 = specs[0]
    if s0.ctd_prep_steps and s0.ctd_n_bridge_prep:
        print(f"prep        = {s0.ctd_n_bridge_prep} bridges x {s0.ctd_prep_steps} steps "
              f"then released  ->  **down branch** (driven compaction)")
    else:
        print("prep        = none  ->  **up branch** (the chain must nucleate the "
              "compact phase on its own; metastable extended phase expected on "
              "n_bridge <= 75)")
    print()

    root = paths.batch_dir(STAGE, batch)
    done = {s.tag: (_progress(root / s.tag) if resume else None) for s in specs}
    todo = {s.tag: max(0, s.n_prod - (done[s.tag] or 0)) for s in specs}
    # 平衡与制备都只在从头跑时付一次（两段都在 reset_timestep 之前，续跑不重来）。
    # 平衡：纯 MD，无桥无检测。制备：纯 MD + 建桥，仍然**没有穿越检测**，
    # 所以同样按 _EQUIL_SPEEDUP 提速，再按制备用的桥数（n_bridge_prep，不是目标
    # 条数）打上 CTD 的开销。
    equil = {s.tag: (0 if done[s.tag] else s.n_equil) for s in specs}
    prep = {s.tag: (0 if done[s.tag] else prep_steps_of(s)) for s in specs}

    def wall_of(s: RunSpec) -> float:
        base = steps_per_sec(jobs)
        return (todo[s.tag] / steps_per_sec(jobs, s.ctd_n_bridge)
                + equil[s.tag] / (base * _EQUIL_SPEEDUP)
                + prep[s.tag] / (base * _EQUIL_SPEEDUP
                                 / (1.0 + ctd_overhead(s.ctd_n_bridge_prep))))

    print(f"{'tag':<30} {'topo':>5} {'n_bridge':>8} {'k_off':>7} {'tau_res':>10} "
          f"{'prep':>12} {'seed':>10} {'n_prod':>10} {'done':>10} {'est. wall':>10}")
    print("-" * 121)
    for s in specs:
        print(f"{s.tag:<30} {'on' if s.topo_enabled else 'OFF':>5} "
              f"{s.ctd_n_bridge:>8} {s.ctd_k_off:>7g} "
              f"{tau_res(s.chunk, s.ctd_k_off):>10.3g} {_prep_label(s):>12} "
              f"{s.seed:>10} {s.n_prod:>10} "
              f"{done[s.tag] if done[s.tag] is not None else '-':>10} "
              f"{_fmt_wall(wall_of(s)):>10}")
    print("-" * 121)

    # 每一"轮"是 jobs 个副本同时跑，一轮的墙钟由该轮最慢的那个决定。
    per_run = sorted((wall_of(s) for s in specs), reverse=True)
    total = sum(max(per_run[i:i + jobs]) for i in range(0, len(per_run), jobs))
    n_ctrl = sum(1 for s in specs if s.topo_enabled and s.ctd_n_bridge == 0)
    n_off = sum(1 for s in specs if not s.topo_enabled)
    rate_lo = steps_per_sec(jobs, max(s.ctd_n_bridge for s in specs))
    rate_hi = steps_per_sec(jobs, min(s.ctd_n_bridge for s in specs))
    print(f"steps to run {sum(todo.values())} (+{sum(equil.values())} equil "
          f"+{sum(prep.values())} prep)"
          f"    batch total ~{_fmt_wall(total)}"
          f"  ({len(specs)} runs / {jobs} concurrent, at "
          f"{rate_lo:.0f}-{rate_hi:.0f} steps/s)")
    print(f"memory  ~{min(len(specs), jobs)} x <100 MB")

    # 无桥档去重省下来的 run 数：k_off 对没有桥的体系不起作用，多跑的每一格
    # 都只是同一个条件的又一组副本。
    n_rep = args.replicas if args.replicas is not None else cfg["replicas"]
    n_ko_sel = len(k_offs if k_offs is not None else cfg["ctd"]["k_offs"])
    saved = n_rep * (n_ko_sel - 1) if n_ctrl else 0
    print(f"bridge-free control runs (n_bridge=0, topo on): {n_ctrl}"
          + (f"   [deduplicated: {saved} runs dropped -- k_off does not act on a "
             f"system with no bridges, so the n_bridge=0 tier is expanded on one "
             f"k_off only]" if saved else ""))
    if n_ctrl == 0:
        print("  !! no bridge-free control in this batch -- there is no baseline to "
              "compare the bridged runs against")

    # 🔴 验收第 1 条：无 topo 段的对照（topo_enabled=False）必须检出 0 次穿越。
    # 跟上面的"无桥对照"是两件事 —— 一个是物理基准，一个是检测器自检。
    print(f"topo-off runs (topo_enabled=False, must detect 0 passages): {n_off}"
          + (f"   n_bridge={cfg['control']['topo_off_n_bridge']} "
             f"k_off={cfg['control']['topo_off_k_off']:g}" if n_off else ""))
    if n_off == 0:
        print("  !! no topo-off run in this batch; the zero-passage self-check of "
              "04-exp2-ctd/CLAUDE.md 验收 #1 is NOT covered. The bridges are a new "
              "geometric mechanism -- nothing else can tell you whether they create "
              "false passages.")

    if args.dry_run:
        print("\n--dry-run: nothing executed")
        return 0

    extra: list[str] = []
    for flag, val in (("--n-prod", args.n_prod), ("--replicas", args.replicas),
                      ("--dump-every", args.dump_every),
                      ("--prep-steps", args.prep_steps),
                      ("--n-bridges", args.n_bridges), ("--k-offs", args.k_offs)):
        if val is not None:
            extra += [flag, str(val)]
    if args.no_control:
        extra.append("--no-control")
    if args.no_topo_off:
        extra.append("--no-topo-off")
    # worker 也要拿到同一个 resume 判断。父进程已经把 YAML 默认解析完了，
    # 这里传的是**结果**而不是开关，免得 worker 再解释一遍 control.resume。
    extra.append("--resume" if resume else "--no-resume")

    print()
    manifest = dispatch(specs, cfg, batch=batch, jobs=jobs, resume=resume,
                        config_path=args.config, extra_args=extra)

    n_fail = sum(1 for r in manifest["runs"] if r["status"] == "failed")
    print(f"\nbatch {batch} finished in {_fmt_wall(manifest['batch_wall_s'])}, "
          f"{n_fail}/{len(manifest['runs'])} failed")
    print(f"manifest    {paths.rel(paths.batch_dir(STAGE, batch) / 'manifest.json')}")
    return 1 if n_fail else 0


if __name__ == "__main__":
    raise SystemExit(main())
