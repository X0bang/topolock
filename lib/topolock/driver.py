"""LAMMPS 驱动：分段 run + topo 段重定位 + 轨迹/事件记录。

用 LAMMPS 的 Python 模块（`from lammps import lammps`）在进程内驱动，
而不是写一个大 .lam 脚本跑到底。理由：

1. topo 段重定位需要在运行中读坐标、算落点、发 `set` 命令，进程内做最省事；
2. 不需要重新编译 LAMMPS（详见下面「为什么不用上游的 fix topoII」）；
3. 穿越事件检测需要高频取坐标，进程内 gather 比 dump 到磁盘再读省 IO。

力场本身仍放在 inputs/*.lam 里用 `include` 引入，保证力场定义只有一份、
且能被人直接 review。所有路径通过 `-var` 传入，脚本内不出现绝对路径。

运行环境：conda `lammps` 环境（~/miniforge3/envs/lammps，LAMMPS 20250722）。
Level 1 全程 CPU 单核 × 多副本，不用 GPU、不用 MPI。

## 与上游 NAR 2022 的关键差别：不 clear、不 read_data

上游每个周期是

    run 1000 -> write_data -> 外部 C++ 改文件 -> clear -> read_data -> ...

这有三个代价：(a) 时间步计数器每周期归零，真实时刻只能靠文件名追踪；
(b) 每次 read_data 都重新初始化，日志爆炸 —— 上游 README 自述 32 副本
3e8 步产生 **288 GB** 日志；(c) 速度损失。

本驱动改成一个持续的 LAMMPS 实例，周期之间只发 `set` 命令，因此：
时间步单调递增、日志不膨胀、可以只挂一个 dump 从头写到尾。
物理上完全等价 —— `set` 改的是原子类型，下一次 `run` 会重建 neighbor list。

## 为什么不用上游的 fix topoII

实测：`4.FixTopoII/running/fix_topo2.cpp` 在 LAMMPS 20250722 下**能编译干净**
（该炸的 neighbor request API 全被作者注释掉了）。所以「编译不过」不是理由。
真正的理由有三条：

1. **它 init() 里硬拒绝任何 dihedral / improper style。** 步骤 02 之后的可扭转
   链模型（Brackley Model 1）必须用 dihedral 做扭转项，这个 fix 会直接报错退出。
   这一条是决定性的。
2. **它在 MPI_COMM_WORLD 上做 Gather/Scatter 而不是 LAMMPS 的 `world`**，
   在 -partition / uloop 下会跨分区通信甚至死锁。
3. **它用 libc 的 rand()/srand(time(NULL)*seed)**，种子给了也不可复现。
   我们要做 WT vs EQ 的定量对照，不可复现是硬伤。

它实现的逻辑不过 ~40 行，用 Python 重写比移植 + 调试 + 重新验证便宜。

## 断点续跑

生产跑动辄十几小时，机器重启、被 kill、磁盘满都会让一条轨迹半途而废
（2026-08-11 就因为机器重启丢了 16 个副本各 ~9 小时的计算）。所以：

- **每 `checkpoint_every` 步存一次断点**：LAMMPS `write_restart`（含速度、原子
  类型、时间步）+ `checkpoint.json`（topo 段位置 + numpy RNG 状态）。
  两者先写 restart 再原子地换 checkpoint.json，任何时刻崩溃留下的都是配对的。
- **`topo_log.tsv` 边跑边写**，不再攒到收尾一次性落盘。
- **续跑写新的 part 文件**（`traj.part1.lammpstrj` …），不往老文件里追加 ——
  被 kill 的文件可能停在半帧上，追加就是静默损坏。拼接由
  `datafile.read_run_trajectory` 负责，下游看到的仍是一条连续轨迹。

没有 checkpoint 时还有一条**热重启**退路：从轨迹末帧重建构型接着跑。丢的只有
速度（dump 里没有），Langevin 热浴下按 Maxwell 重抽即可，系综不变。这条路专门
用来抢救断点机制上线之前跑的那些 run。
"""

from __future__ import annotations

import json
import os
import platform
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from . import datafile as df
from . import passage
from . import ctd as ctdmod
from . import topo_segment as ts
from .paths import FORCEFIELD_DIR, rel

__all__ = ["RunSpec", "TopoEvent", "run_simulation", "CHECKPOINT_FILE"]

CHECKPOINT_FILE = "checkpoint.json"


@dataclass
class RunSpec:
    """一次模拟运行的完整规格。序列化后随输出一起存档，保证可重跑。

    默认值取自上游 NAR 2022 的生产配置（见 inputs/ff_nar2022.lam 的说明），
    只有 n_prod 缩小了 —— 上游是 5e8 步 x 64 副本，本机跑不起，需要按实测裁剪。
    """

    stage: str
    tag: str
    data_file: Path                  # 初始构型
    n_beads: int
    seed: int

    # 力场被 read_data 天然切成两半，见 inputs/setup_nar2022.lam 的说明
    setup_include: Path = field(default_factory=lambda: FORCEFIELD_DIR / "setup_nar2022.lam")
    ff_include: Path = field(default_factory=lambda: FORCEFIELD_DIR / "ff_nar2022.lam")

    # --- topo 段 -----------------------------------------------------------
    topo_enabled: bool = True        # False = 全链硬核 WCA，不放 topo 段
    topo_seg_len: int = 50           # 上游 50 bead = 360 bp
    topo_placement: str = "random"   # static / random / max_density
    topo_window: str | None = None   # None = 按 placement 取上游默认，见 topo_segment
    topo_soft_A: float = 2.0         # 可穿段势垒 / k_BT
    topo_soft_mem: float = 20.0      # "刚离开"段势垒 / k_BT
    topo_rate: float = 0.1           # 每个周期成功跳跃的概率（上游 rate=0.1）

    # --- 积分与热浴 ---------------------------------------------------------
    temperature: float = 1.0
    t_damp: float = 1.0
    timestep: float = 0.01

    # --- 时长 ---------------------------------------------------------------
    n_equil: int = 0                 # 从已平衡构型起步时为 0
    n_prod: int = 1_000_000
    chunk: int = 1000                # 每段 run 的步数 = 上游的 Dt
    dump_every: int = 100_000        # 轨迹取样间隔（步）

    # --- confinement（步骤 03 用，None = 不加约束）--------------------------
    sphere_radius: float | None = None
    compress_steps: int = 0          # 把链压进球里的半径 ramp 步数（0 = 不压缩）

    # --- 进程内穿越检测（步骤 03 用，None = 不检测；01 取 None，行为完全不变）
    passage_every: int | None = None   # 取样间隔（步）。01 标定的生产值是 10
    passage_min_sep: int = 3           # 沿链最小键间隔，见 passage.bond_pairs
    passage_frames_max: int = 40_000   # 最多存多少个"事件相邻构型"，见 _PassageRecorder

    # --- CTD 桥联（步骤 04 用；ctd_n_bridge=0 即完全关闭）--------------------
    # 🔴 取默认值时**一条 LAMMPS 命令都不多发**，01/03 的行为逐字不变。
    # 机制与三条硬约束见 `ctd.py` 的模块 docstring。
    ctd_n_bridge: int = 0            # 同时最多几条桥。0 = 关闭
    ctd_r_bind: float = 1.5          # 成桥判据的距离（sigma）
    ctd_k: float = 10.0              # 桥的谐振子刚度（k_BT/sigma^2），用 1.5 pN 标定
    ctd_r0: float = 1.0              # 桥的平衡长度（sigma）
    ctd_k_off: float = 0.02          # 每 cycle 每条桥的断开概率 -> tau_res = chunk/k_off
    ctd_min_sep: int = 10            # 成桥的沿链最小间隔
    ctd_max_force: float = 300.0     # 断链保护：2K|d-r0| 超过它就拒绝建桥

    # 🔴 制备协议：先用 ctd_n_bridge_prep 条桥压 ctd_prep_steps 步，再降到 ctd_n_bridge。
    # **不是可选的调优项** —— 2026-08-14 实测该体系在 N∈[25,75] 上**双稳**
    # （up 支 R_g≈29、down 支 R_g≈15，差 13.7），落在哪一相完全取决于制备历史。
    # 不做制备直接从自由态起跑，测到的是**亚稳的伸展相**，不是要的 lump。
    # 两个都取 0 = 不做制备（01/03 与 up 支扫描走这条）。详见 plan.md 的 b0''。
    ctd_n_bridge_prep: int = 0
    ctd_prep_steps: int = 0

    # --- 显式桥联蛋白（Brackley 线；prot_n=0 即完全关闭）--------------------
    # 🔴 同样地，取默认值时**一条 LAMMPS 命令都不多发**，01/03 与 restraint 线
    # 的行为逐字不变。
    #
    # 这是 ctd_* 那条路线的**平行对照**，不是替代：那边是 driver 记账的
    # `fix restrain` 谐振子（无蛋白粒子、非平衡、参数抄不了文献），
    # 这边是真的往盒子里放 prot_n 个会扩散的蛋白珠，靠 pair 势吸引 DNA
    # （热力学自洽、eps_P 直接用文献值、prot_n/V 就是浓度轴）。
    # 模型出处与两条路线的对照表见 forcefield/ff_brackley2013.lam 的抬头。
    #
    # ⚠️ 打开它必须同时把 `ff_include` 指到 forcefield/ff_brackley2013.lam ——
    # 蛋白的 pair_coeff 在那份里。`_validate` 会挡住忘了改的情形。
    prot_n: int = 0                  # 盒子里放几个蛋白珠。0 = 关闭
    prot_type: int = 6               # 蛋白的原子类型（1/4/5 已被 DNA 与 topo 段占用）
    prot_eps: float = 4.0            # 蛋白-DNA 吸引深度 / k_BT
    prot_cut: float = 1.8            # 蛋白-DNA 吸引截断 / sigma（Brackley 2013 用 1.8）

    # 制备协议（与 ctd_prep_* 同一个用意：本体系双稳，落在哪一相取决于历史）。
    # 这边的"强压"手柄是**加深 eps**，不是加桥：跑 prot_prep_steps 步的
    # prot_eps_prep，然后一条 `pair_coeff` 换回 prot_eps。
    # 两个都取 0 = 不制备（= up 支，自发成核）。
    prot_eps_prep: float = 0.0
    prot_prep_steps: int = 0

    # --- checkpoint 上的显式蛋白 release 干预（matched-release 专用）------
    # 默认值不发任何新命令。非默认值只允许从精确 checkpoint 恢复时使用；
    # source spec 仍保留 prot_n=30，`remove` 表示“起点有 30 个、分叉时删除”，
    # 不能伪装成普通 prot_n=0 control。
    resume_harden_topo: bool = False
    prot_release_mode: str = "retain"   # retain / binding_off / remove

    # --- 压缩阶段的轨迹（只为做动画，物理上没有任何作用）--------------------
    # 0 = 不写，一条 LAMMPS 命令都不多发；01/03 的既有批次全部取默认值。
    # >0 时压缩阶段单独写一份 `traj_compress.lammpstrj`，**不进 traj 的 part 序列**，
    # 所以 read_run_trajectory() 的拼接逻辑碰都不碰它。见 _compress。
    compress_dump_every: int = 0

    def n_cycles(self) -> int:
        """生产阶段的周期数。每周期 = 一次 run chunk + 一次重定位尝试。"""
        return self.n_prod // self.chunk

    def to_json(self) -> str:
        d = asdict(self)
        for k, v in d.items():
            if isinstance(v, Path):
                d[k] = rel(v)
        d["_env"] = {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": np.__version__,
        }
        return json.dumps(d, indent=2, ensure_ascii=False)


def run_axes(spec: dict, line: str | None = None) -> dict:
    """从一个 run 的 `spec.json`（dict）读出它属于哪条线、扫描轴是哪两个量。

    04 有**两条平行线**，跑同一套骨架、只换吸引的来源，所以下游分析脚本
    （`compaction` / `knot_rate` / `first_passage`）必须能分辨自己在读哪一条 ——
    否则 Brackley 批次的所有 run 会因为 `ctd_n_bridge == 0` 全部塌进同一格，
    **不报错、图照画、结论全错**。

    返回统一的字段名，调用方只认 `a1` / `a2` 与它们的显示名：

        line     "restraint" | "brackley"
        a1, a2   两条扫描轴的取值
        a1_name  "N_bridge" | "N_prot"      <- 压实轴 / 浓度轴
        a2_name  "k_off"    | "eps_P"
        tau_res  restraint 线是 chunk / k_off（步）；Brackley 线**没有这个量**
                 （蛋白的结合寿命是涌现的，不是设进去的），返回 nan

    🔴 `line` 参数不是可选的装饰 —— **批次里的无蛋白/无桥对照档两条线都是
    `prot_n = 0`**，光看 spec 分不出它属于哪条线。把 Brackley 批次的对照档
    judged 成 restraint 线，整个批次就"混了两条线"，分析脚本直接拒绝跑
    （2026-08-15 在 B-pilot 上真栽过）。权威来源是**批次的 `manifest.json`
    里的 `line` 字段**，调用方应当读它再传进来；不传时退回按 spec 猜，
    那只对"这一档确实有蛋白"的 run 可靠。

    ⚠️ 按 spec 猜时判据是 `prot_n > 0`，不是"有没有 prot_n 这个 key" ——
    新字段加上之后 restraint 线的 spec.json 里也有 `prot_n: 0`。
    """
    if line == "brackley" or (line is None and int(spec.get("prot_n", 0) or 0)):
        return {
            "line": "brackley",
            "a1": int(spec.get("prot_n", 0) or 0),
            "a2": float(spec.get("prot_eps", 0.0)),
            "a1_name": "N_prot",
            "a2_name": "eps_P",
            "tau_res": float("nan"),
        }
    k_off = spec.get("ctd_k_off") or 0.0
    return {
        "line": "restraint",
        "a1": int(spec.get("ctd_n_bridge", 0) or 0),
        "a2": float(k_off),
        "a1_name": "N_bridge",
        "a2_name": "k_off",
        "tau_res": (spec["chunk"] / k_off) if k_off else float("nan"),
    }


@dataclass
class TopoEvent:
    """一次 topo 重定位的记录。moved=False 表示这个周期掷骰子没通过。"""

    step: int
    moved: bool
    loc: int          # 锚点 bead 序号，未移动时为上一次的值
    seg_start: int    # 段的第一个 bead 序号
    seg_end: int      # 段的最后一个 bead 序号（可能 < seg_start，跨接缝）


def _lammps_module():
    """延迟导入 lammps，让不跑模拟的分析脚本（在 md_analysis 环境里）也能 import 本模块。"""
    try:
        from lammps import lammps  # noqa: PLC0415
    except ImportError as exc:  # pragma: no cover
        raise ImportError(
            "the LAMMPS Python module was not found; run with the interpreter of "
            "the conda lammps environment (see TOPOLOCK_LAMMPS_ENV)"
        ) from exc
    return lammps


@dataclass
class _Resume:
    """从哪里接着跑。kind 决定 LAMMPS 用 read_restart 还是 read_data。"""

    kind: str                  # "checkpoint"（精确）/ "frame"（热重启）
    step: int                  # 接续起点的时间步
    cycle: int                 # 对应的周期序号 = step // chunk
    loc: int                   # 当前 topo 段的锚点
    beads: np.ndarray          # 当前 topo 段覆盖的 bead 序号
    part: int                  # 本次续跑要写的段号
    source: Path               # restart 文件或热重启构型
    rng_state: dict | None     # numpy Generator 状态，热重启时没有
    bridges: list = field(default_factory=list)   # CTD 桥的账本，见 ctd.py 约束 B


def _setup_commands(spec: RunSpec, out_dir: Path, *,
                    state: _Resume | None, part: int) -> list[str]:
    """生成初始化命令序列：变量 -> 建盒子前设置 -> 读构型 -> 势函数 -> 约束 -> dump。

    顺序是 LAMMPS 强制的：`units` / `atom_style` / `boundary` 必须在模拟盒子存在
    之前，`pair_coeff` 必须在之后（要先知道有几种原子类型）。所以力场被
    read_data 切成 setup_include 和 ff_include 两半。原子类型数由 data 文件
    头部声明的 `5 atom types` 提供 —— 即使此刻链上只有 type 1，类型 4/5 的
    pair_coeff 也必须先存在，后面才能用 `set` 把珠子改成那些类型。

    续跑时只换中间那一句：`read_restart`（精确断点，连速度和时间步都带回来）
    或 `read_data <热重启构型>`（只有坐标和原子类型，速度另抽、时间步另设）。

    **不含 dump**：轨迹要等压缩阶段跑完、`reset_timestep 0` 之后才能挂，
    否则压缩段的帧会先写进去，reset 之后步数倒退，`read_run_trajectory` 拼接时
    会把它们当成"被放弃的分支"丢掉一半 —— 静默丢帧。dump 见 `_dump_commands`。
    """
    cmds = [
        # 力场模板里引用的变量，必须先定义
        f"variable Temp       equal {spec.temperature}",
        f"variable tdamp      equal {spec.t_damp}",
        # 每段换一次热浴种子。LAMMPS 的 restart 不保存 fix langevin 的 RNG 状态，
        # 续跑时那条随机数流必然从头开始 —— 换种子免得两段用同一串噪声。
        # part 0（从头跑）仍然是 spec.seed，行为不变。偏移取 1e6 是为了不撞上
        # 别的副本的种子（那些是 seed_base + replica_id，相邻整数）。
        f"variable seedthermo equal {spec.seed + 1_000_000 * part}",
        f"variable softA      equal {spec.topo_soft_A}",
        f"variable softMem    equal {spec.topo_soft_mem}",
    ]

    if spec.prot_n:
        # ff_brackley2013.lam 多要这两个变量。制备段先用 eps_prep 建场，
        # 生产段开始前再发一条 pair_coeff 换回 prot_eps（见 run_simulation）。
        # 续跑时直接用生产值 —— 制备属于初态，不重跑。
        eps0 = (spec.prot_eps_prep if (state is None and spec.prot_prep_steps
                                       and spec.prot_eps_prep) else spec.prot_eps)
        cmds += [
            f"variable epsP       equal {eps0}",
            f"variable cutP       equal {spec.prot_cut}",
        ]

    cmds.append(f"include {spec.setup_include}")

    if spec.passage_every:
        # 进程内检测的坐标走 gather_atoms，它**按 atom id 返回**，本来就不受
        # 空间重排影响。关掉排序是第二道保险：万一将来有人改成 extract_atom，
        # 默认的 `atom_modify sort`（LJ 单位下每 1000 步按空间分箱重排）会让
        # frame_prev 与 frame_curr 的第 k 行不是同一个 bead，**几何全错且不报错**。
        # 实测 N=1000 单核开销可忽略；原子序稳定性 200 次取样 0 次变动（默认是 2 次）。
        # 只在开检测时发这条 —— 排序影响浮点求和次序，01 已验收的批次不该被动。
        cmds.append("atom_modify sort 0 0.0")

    if spec.ctd_n_bridge:
        # `fix restrain` 要 atom map（不加直接报 `Fix restrain requires an atom map`）。
        # 实测**逐位无影响**：完整 03 形态 2000 帧 x 1000 珠全部 bitwise 相同，
        # thermo 0/180 失配 —— molecular 体系本来就必须建 map，这只是把已有选择
        # 显式写出来。仍然只在开桥联时发，理由同上面那条。
        cmds.append("atom_modify map array")

    if state is not None and state.kind == "checkpoint":
        cmds.append(f"read_restart {state.source}")
    else:
        cmds.append(f"read_data {state.source if state else spec.data_file}")

    cmds += [
        f"include {spec.ff_include}",
        f"timestep {spec.timestep}",
    ]

    if spec.prot_n:
        # 🔴 DNA 与蛋白必须**按 id 分区**（约定见 build_ring.add_proteins）：
        # id 1..n_beads 是 DNA，之后是蛋白。用 `id <= N` 而不是 `type 1 4 5` 来定组，
        # 是因为 topo 段会在跑的过程中把珠子在 1/4/5 之间来回改类型 ——
        # 而 LAMMPS 的 `group ... type` 是**一次性求值**的静态成员表，
        # 用类型定组的话，组的成员会停留在建组那一刻的类型分布上，
        # 之后 `set` 改了类型也不会更新。id 分区则永远不变。
        cmds.append(f"group dna id <= {spec.n_beads}")
        cmds.append(f"group prot id > {spec.n_beads}")

    if state is not None and state.kind == "frame":
        # 轨迹里没有速度。Langevin 热浴下按 Maxwell 重抽即可 —— 系综不变，
        # 只相当于换了一段热噪声。留成 0 会有 ~t_damp 的冷启动瞬态。
        # reset_timestep 要在 dump 之前，否则第一帧的步数是 0。
        cmds += [
            f"velocity all create {spec.temperature} {spec.seed + state.step} "
            "mom yes rot yes dist gaussian",
            f"reset_timestep {state.step}",
        ]

    # 球形 confinement。压缩阶段（`compress_steps`）的 region 是变半径的，由
    # `_compress` 单独发；这里只在**不需要压缩**时挂上定半径的那一份。
    if spec.sphere_radius is not None and not _needs_compression(spec, state):
        cmds += _confine_commands(spec.sphere_radius)

    cmds.append("thermo 100000")
    return cmds


def _confine_commands(radius: float) -> list[str]:
    """定半径球形笼子。纯排斥壁（lj126 截断在极小值处），不是固定端点约束。

    ⚠️ `fix wall/region` 对 `side in` 是**硬要求**：只要有一个原子在球外就
    直接 `ERROR: Particle outside surface of region`（实测确认）。所以它只能
    "维持"一个已经装得下的构型，**不能用来压缩**。压缩见 `_compress`。
    """
    return [
        f"region cell sphere 0.0 0.0 0.0 {radius} side in",
        "fix confine all wall/region cell lj126 1.0 1.0 1.12246",
    ]


def _needs_compression(spec: RunSpec, state: "_Resume | None") -> bool:
    """要不要跑压缩阶段。续跑时永远不跑 —— 断点里的构型已经在笼子里了。"""
    return state is None and spec.sphere_radius is not None and spec.compress_steps > 0


def _dump_commands(spec: RunSpec, out_dir: Path, part: int) -> list[str]:
    """轨迹 dump。**必须在压缩阶段与 reset_timestep 之后才发**，理由见 _setup_commands。

    🔴 有显式蛋白时主轨迹**只写 DNA**（group `dna`）。这不是省磁盘，是为了让
    `traj.lammpstrj` 的格式与 01/03/restraint 线**逐字相同** —— 判型
    （`knot_typing` 要沿链有序的 N 个点）、`datafile.read_run_trajectory`、
    `check_artifacts` 全都假设一帧就是一条链，混进蛋白会让它们静默错位。
    蛋白另写一份 `traj_prot.lammpstrj`，谁要算团簇谁去读，主链路碰都不碰。
    """
    cmds = [
        f"dump traj {'dna' if spec.prot_n else 'all'} custom {spec.dump_every} "
        f"{out_dir / df.part_file(df.TRAJ_FILE, part)} id type xu yu zu",
        "dump_modify traj sort id",
    ]
    if spec.prot_n and spec.prot_release_mode != "remove":
        cmds += [
            f"dump protraj prot custom {spec.dump_every} "
            f"{out_dir / df.part_file('traj_prot.lammpstrj', part)} id type xu yu zu",
            "dump_modify protraj sort id",
        ]
    return cmds


def _unwrapped_coords(lmp, n_beads: int) -> np.ndarray:
    """按 atom id 升序取**前 n_beads 个原子**的 unwrapped 坐标 (n_beads, 3)。

    用 gather_atoms("x") 取的是 wrapped 坐标，必须自己加 image*box。
    KymoKnot 和 max_density 判据都要求 unwrapped —— 折叠过的坐标会造出
    跨盒子的假 bond，拓扑结果全错。

    🔴 **截断到前 n_beads 行**，而不是断言总数等于 n_beads：Brackley 线往盒子里
    加了显式蛋白，此时 `get_natoms() = n_beads + prot_n`。因为 DNA 恒占
    atom id 1..n_beads（`build_ring.add_proteins` 的约定），而 gather_atoms
    **按定义按 id 升序返回**，所以前 n_beads 行就是整条链、且顺序不变。
    穿越检测、topo 段、判型因此一行都不用改 —— 这条截断是整个显式模型
    "骨架流程不变"的支点，动它之前先想清楚。
    """
    x = np.array(lmp.gather_atoms("x", 1, 3)).reshape(-1, 3)[:n_beads]
    img = np.array(lmp.gather_atoms("image", 0, 1), dtype=np.int64)[:n_beads]
    # LAMMPS 把三个方向的 image flag 打包进一个整数，各 10 位，偏移 IMGMAX=512
    imgmask, imgmax, imgbits, img2bits = 1023, 512, 10, 20
    ix = (img & imgmask) - imgmax
    iy = ((img >> imgbits) & imgmask) - imgmax
    iz = (img >> img2bits) - imgmax
    box = np.array(
        [
            lmp.extract_global("boxxhi") - lmp.extract_global("boxxlo"),
            lmp.extract_global("boxyhi") - lmp.extract_global("boxylo"),
            lmp.extract_global("boxzhi") - lmp.extract_global("boxzlo"),
        ]
    )
    return x + np.stack([ix, iy, iz], axis=1) * box


def _window_of(spec: RunSpec) -> str:
    """本次运行用的窗口约定。上游对两种策略用了不同默认值，见 topo_segment。"""
    return spec.topo_window or (
        "centred" if spec.topo_placement == "max_density" else "behind"
    )


def _plan_resume(spec: RunSpec, out_dir: Path) -> _Resume | None:
    """决定从哪里接着跑。没有任何可续的产物时返回 None（即从头跑）。

    优先用 checkpoint（精确：速度、原子类型、时间步、RNG 状态全在）；
    没有 checkpoint 但有轨迹时退回热重启（从末帧重建构型）。
    """
    ck_path = out_dir / CHECKPOINT_FILE
    if ck_path.exists():
        ck = json.loads(ck_path.read_text(encoding="utf-8"))
        src = out_dir / ck["restart_file"]
        if src.exists():
            return _Resume(
                bridges=ck.get("bridges", []),
                kind="checkpoint",
                step=int(ck["step"]),
                cycle=int(ck["cycle"]),
                loc=int(ck["loc"]),
                beads=np.array(ck["beads"], dtype=np.int64),
                part=int(ck["part"]) + 1,
                source=src,
                rng_state=ck["rng_state"],
            )
        print(
            f"  [{spec.tag}] {CHECKPOINT_FILE} points at a missing restart file "
            f"({ck['restart_file']}), falling back to a warm restart",
            flush=True,
        )

    if not df.run_parts(out_dir, df.TRAJ_FILE):
        return None

    traj = df.read_run_trajectory(out_dir)
    step = int(traj.steps[-1])
    if step % spec.chunk:
        raise ValueError(
            f"{rel(out_dir)}: the last trajectory frame is at step {step}, which is "
            f"not a multiple of chunk={spec.chunk}; cannot line the resumed run up "
            "with the cycle boundary"
        )

    # 段的位置从"哪些珠子是 type 4"读回来，再折算成 topo_log 里记的 loc。
    window = _window_of(spec)
    active = np.nonzero(traj.types[-1] == 4)[0]
    loc = ts.infer_loc(active, spec.n_beads, window=window)
    beads = ts.segment_beads(loc, spec.topo_seg_len, spec.n_beads, window=window)
    if set(beads.tolist()) != set(active.tolist()):
        raise ValueError(
            f"{rel(out_dir)}: could not recover the topo segment from the last frame "
            f"({len(active)} beads of type 4, expected {spec.topo_seg_len})"
        )

    # 🔴 桥在轨迹 dump 里**没有任何足迹**（dump 只有 id/type/xu/yu/zu）。topo 段
    # 还能从 type 4 反推（上面那段），桥反推不出来 —— 热重启会从零条桥重新开始，
    # 而且不报错。宁可拒绝，也不要静默产出错的 tau_res。
    if spec.ctd_n_bridge:
        raise ValueError(
            f"{rel(out_dir)}: cannot hot-restart from a trajectory frame when "
            f"ctd_n_bridge={spec.ctd_n_bridge}: the bridges are not recorded in the "
            "dump and would silently restart from none. Use a checkpoint, or rerun "
            "this replica from the beginning."
        )

    # 蛋白同理，但理由不同：主轨迹按设计**只 dump DNA**（见 _dump_commands），
    # 末帧里根本没有蛋白的坐标，`data_from_frame` 拼出来的构型会少 prot_n 个原子。
    # （蛋白自己那份 traj_prot 是有的，但把两份重新对齐拼回一个 data 文件属于
    # 给一条已经有 checkpoint 的路径加复杂度 —— restart 文件本来就带着蛋白。）
    if spec.prot_n:
        raise ValueError(
            f"{rel(out_dir)}: cannot hot-restart from a trajectory frame when "
            f"prot_n={spec.prot_n}: the main dump holds DNA only, so the {spec.prot_n} "
            "proteins would be lost. Use a checkpoint (write_restart carries them), "
            "or rerun this replica from the beginning."
        )

    # 热重启构型：模板出键/角/盒子，末帧出坐标与原子类型（含 type 5 的记忆态）。
    template = df.read_data(spec.data_file)
    source = out_dir / f"restart_frame_{step}.data"
    df.write_data(
        df.data_from_frame(template, traj, len(traj) - 1), source, timestep=step
    )
    return _Resume(
        kind="frame",
        step=step,
        cycle=step // spec.chunk,
        loc=loc,
        beads=beads,
        part=df.next_part(out_dir, df.TRAJ_FILE),
        source=source,
        rng_state=None,
    )


def _write_checkpoint(lmp, out_dir: Path, *, step: int, cycle: int, loc: int,
                      beads: np.ndarray, rng: np.random.Generator, part: int,
                      bridges: list[dict] | None = None) -> None:
    """存一次断点。顺序保证任何时刻崩溃留下的 restart 与 json 都是配对的。

    先写新的 restart.<step>.lmp，再原子地换上 checkpoint.json，最后才删旧的
    restart。中途崩在哪一步，留下的都是「json 指向一个存在的 restart」。
    """
    new = out_dir / f"restart.{step}.lmp"
    lmp.command(f"write_restart {new}")

    payload = {
        "step": step,
        "cycle": cycle,
        "loc": int(loc),
        "beads": [int(b) for b in beads],
        "part": part,
        "restart_file": new.name,
        "rng_state": rng.bit_generator.state,
        # 🔴 LAMMPS 的 restart **不保存 fix restrain**，续跑时桥会静默消失
        # （实测被桥两珠 20000 步内从 1.34 飘到 12.38 sigma，无 ERROR 无 WARNING）。
        # 所以桥的账本必须自己存。`born_step` 一起存 —— 否则 k_off 的时钟
        # 在续跑点被重置，tau_res 会被系统性低估。
        "bridges": bridges or [],
    }
    tmp = out_dir / (CHECKPOINT_FILE + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    os.replace(tmp, out_dir / CHECKPOINT_FILE)

    for old in out_dir.glob("restart.*.lmp"):
        if old != new:
            old.unlink(missing_ok=True)


def _validate(spec: RunSpec) -> None:
    """入口处一次性挡住配置矛盾。这些错误跑起来之后要么静默、要么在几小时后才炸。"""
    if spec.prot_release_mode not in {"retain", "binding_off", "remove"}:
        raise ValueError(
            "prot_release_mode must be retain, binding_off, or remove; got "
            f"{spec.prot_release_mode!r}"
        )
    if spec.prot_release_mode != "retain":
        if not spec.prot_n:
            raise ValueError(
                f"prot_release_mode={spec.prot_release_mode!r} needs prot_n>0: "
                "the source checkpoint must actually contain proteins"
            )
        if spec.topo_enabled:
            raise ValueError(
                f"prot_release_mode={spec.prot_release_mode!r} requires "
                "topo_enabled=False so release cannot be confounded by new strand passage"
            )
        if not spec.resume_harden_topo:
            raise ValueError(
                f"prot_release_mode={spec.prot_release_mode!r} requires "
                "resume_harden_topo=True; otherwise type-4/5 soft beads from the source "
                "restart would remain permeable"
            )
    if spec.resume_harden_topo and spec.topo_enabled:
        raise ValueError(
            "resume_harden_topo=True requires topo_enabled=False: hardening and then "
            "placing another soft topo segment would be contradictory"
        )

    pe = spec.passage_every
    if pe is not None:
        if pe <= 0:
            raise ValueError(f"passage_every must be positive or None, got {pe}")
        if spec.chunk % pe:
            raise ValueError(
                f"chunk={spec.chunk} is not a multiple of passage_every={pe}; the "
                "sampling grid would drift relative to the topo relocation grid, so "
                "some intervals would straddle a segment jump"
            )
        if spec.passage_min_sep < 2:
            raise ValueError(
                f"passage_min_sep must be at least 2, got {spec.passage_min_sep} "
                "(adjacent bonds share a bead and always look like an intersection)"
            )
    if spec.compress_steps and spec.sphere_radius is None:
        raise ValueError(
            f"compress_steps={spec.compress_steps} but sphere_radius is None; "
            "there is nothing to compress into"
        )
    if spec.n_prod % spec.chunk:
        raise ValueError(
            f"n_prod={spec.n_prod} is not a multiple of chunk={spec.chunk}; the last "
            f"{spec.n_prod % spec.chunk} steps would be silently dropped by n_cycles()"
        )
    if spec.prot_n:
        # 忘了换 ff_include 是**最容易犯且后果最静默**的一个错：ff_nar2022.lam 里
        # 没有 type 6 的 pair_coeff，`* *` 那一行会把蛋白设成纯 WCA ——
        # 蛋白照样跑、照样扩散，但**一点吸引都没有**，整批跑完才发现全是自由链。
        # 检查文件名而不是内容：ff_include 是路径，内容比对既慢又脆。
        if "brackley" not in Path(spec.ff_include).name.lower():
            raise ValueError(
                f"prot_n={spec.prot_n} needs a force field that defines type "
                f"{spec.prot_type}, but ff_include is {Path(spec.ff_include).name}; "
                "use forcefield/ff_brackley2013.lam (see its header for why a new "
                "file rather than an overlay)"
            )
        if spec.prot_type <= 5:
            raise ValueError(
                f"prot_type={spec.prot_type} collides with the DNA / topo types "
                "(1 = DNA, 4 = topo soft, 5 = topo memory)"
            )
        if spec.ctd_n_bridge:
            # 两条路线各自是完整的压实机制，同时开等于既有显式蛋白又有幽灵谐振子，
            # 测出来的东西不属于任何一个模型。要对照就跑两个批次。
            raise ValueError(
                "prot_n and ctd_n_bridge are two parallel routes to the same physics "
                "(explicit particles vs driver-managed restraints); running both at "
                "once measures neither. Pick one per run."
            )
        if spec.prot_prep_steps and spec.prot_prep_steps % spec.chunk:
            raise ValueError(
                f"prot_prep_steps={spec.prot_prep_steps} is not a multiple of "
                f"chunk={spec.chunk}"
            )
    else:
        # 反方向也要挡：勾上 Brackley 力场却一个蛋白都不放，会在 LAMMPS 里
        # 炸成两种莫名其妙的错 —— data 文件只声明 5 种类型时 `pair_coeff * 6`
        # 报 `Invalid pair type`；类型够时又因为本函数不发 epsP/cutP 而报
        # `Substitution for illegal variable cutP`（2026-08-15 实测后者）。
        # 无蛋白对照该用 ff_nar2022.lam —— 没有 type 6 的原子时两份力场等价。
        if "brackley" in Path(spec.ff_include).name.lower():
            raise ValueError(
                f"ff_include is {Path(spec.ff_include).name} but prot_n=0; that force "
                "field declares type 6 and needs the epsP/cutP variables, neither of "
                "which exists without proteins. Use forcefield/ff_nar2022.lam for the "
                "no-protein control -- with no type-6 atoms the two are equivalent."
            )
        if spec.prot_eps_prep or spec.prot_prep_steps:
            raise ValueError(
                "prot_eps_prep / prot_prep_steps are set but prot_n=0: nothing to prepare"
            )
    if not spec.topo_enabled and spec.topo_placement == "max_density":
        raise ValueError(
            "topo_enabled=False with topo_placement='max_density' is meaningless: "
            "max_density picks the segment from the local density of a segment that "
            "is never actually placed"
        )


def _validate_resume_transform(spec: RunSpec, state: _Resume | None) -> None:
    """Release 干预只能作用于精确 checkpoint，绝不允许从头跑或热重启。"""
    requested = spec.resume_harden_topo or spec.prot_release_mode != "retain"
    if not requested:
        return
    if state is None or state.kind != "checkpoint":
        got = "fresh start" if state is None else f"{state.kind} restart"
        raise ValueError(
            "matched-release transform requires an exact checkpoint restart; got " + got
        )
    if not spec.prot_n:
        raise ValueError("matched-release transform requires prot_n>0")


def _resume_transform_commands(spec: RunSpec) -> list[str]:
    """返回 matched-release 在 `read_restart + include ff` 后执行的命令。"""
    commands: list[str] = []
    if spec.resume_harden_topo:
        commands += ["set type 4 type 1", "set type 5 type 1"]

    if spec.prot_release_mode == "binding_off":
        # 不能只把 (*,6) 从第二个 lj/cut 子样式改到 WCA：那会让吸引
        # lj/cut 子样式变成 0 个 pair 使用，LAMMPS 在 init 时以
        # `Pair hybrid sub-style lj/cut is not used` 拒绝运行。这里把整个
        # pair table 切回与 ff_nar2022.lam 同形的 WCA+soft 两子样式；
        # type 6 因此和普通 DNA 一样只有 WCA 排斥。
        commands += [
            "pair_style hybrid lj/cut 1.12246 soft 1.12246",
            "pair_modify shift yes",
            "pair_coeff * * lj/cut 1.0 1.0 1.12246",
            f"pair_coeff * 4 soft {spec.topo_soft_A} 1.12246",
            f"pair_coeff * 5 soft {spec.topo_soft_mem} 1.12246",
        ]
    elif spec.prot_release_mode == "remove":
        # `compress no` 是硬约束：DNA IDs 1..N 是判型/穿越检测的链顺序，删除
        # 尾部 protein 后不能让 LAMMPS 重新编号。
        commands.append("delete_atoms group prot compress no")

    if commands:
        # set / pair_coeff / delete_atoms 都会使已有 neighbor/setup 失效。
        commands.append("run 0 pre yes post no")
    return commands


def _check_gather_order(lmp, spec: RunSpec) -> None:
    """确认 gather_atoms 返回的坐标确实按 atom id 排 —— 拿初始构型逐点比对。

    为什么值得单独查：`atom_modify sort` 默认开启，LAMMPS 内部的原子顺序在跑起来
    之后会被空间分箱打乱。`gather_atoms` **按定义**是按 id 收集的，所以本来就没
    问题；但这条约定一旦被改掉（比如有人改用 `extract_atom` 图快），
    `frame_prev` 与 `frame_curr` 的第 k 行就不是同一个 bead，**穿越几何全是噪声
    而且不报错**。这里做一次端到端比对，把那个失败模式钉死在启动时。

    只在从头跑时查（续跑的构型来自 restart，与 data 文件对不上是正常的）。
    """
    if not spec.passage_every:
        return
    # 有蛋白时 data 文件是 n_beads + prot_n 行，只比对 DNA 那一段（见 _unwrapped_coords）
    ref = df.read_data(spec.data_file).unwrapped()[:spec.n_beads]
    got = _unwrapped_coords(lmp, spec.n_beads)
    if ref.shape != got.shape or not np.allclose(ref, got, atol=1e-6):
        bad = int(np.argmax(np.abs(ref - got).max(axis=1)))
        raise RuntimeError(
            "gather_atoms did not return coordinates in atom-id order: bead "
            f"{bad} reads {got[bad]} but the data file has {ref[bad]}. In-process "
            "passage detection compares frames row by row and would be silently wrong."
        )


def _compress(lmp, spec: RunSpec, out_dir: Path, *, verbose: bool) -> dict:
    """把链压进目标半径的球里，返回压缩阶段的诊断量。

    为什么必须有这一步：上游那份 `Eq.5_1.N1000.data` 的链**装不进任何一个笼子**
    （实测 max|r - com| = 36.73 sigma，而最松的 phi=0.02 才 R=18.42），而
    `fix wall/region ... side in` 一见到球外的原子就直接报错。所以不能"定义好笼子
    再开跑"，必须先把笼子从包住整条链的半径慢慢收到目标值。

    做法：region 的半径用 equal-style 变量随 `step` 线性收缩。

    ⚠️ **LAMMPS 的 variable 里没有 `min()`**（实测报 "Invalid special function
    min()"），所以钳位写成布尔算术 `(step<Nc)*(step/Nc)+(step>=Nc)*1.0` ——
    LAMMPS 的比较运算返回 0/1，这个写法实测正确。

    ⚠️ 试过 `fix indent ... side out` 做压缩（不需要原子在球内），**K=50 直接把
    FENE 键拉爆**（`Bad FENE bond`）。变半径 wall/region 没有这个问题：它是纯排斥
    的软壁，收缩过程中链是被"推"进去的。

    实测（N=1000，5_1 构型 -> R=13.57）：5x10^4 步够用，Rg 22.53 -> 9.79，8 秒。
    """
    n = spec.n_beads
    r1 = float(spec.sphere_radius)

    # 笼子固定在原点，所以先把链的质心搬到原点，否则 R0 要开得很大才包得住。
    com = _unwrapped_coords(lmp, n).mean(axis=0)
    lmp.command(f"displace_atoms all move {-com[0]:.17g} {-com[1]:.17g} {-com[2]:.17g} units box")

    r_start = float(np.linalg.norm(_unwrapped_coords(lmp, n), axis=1).max())
    r0 = r_start + 1.0                      # 留一点余量，别让初始壁正好贴着原子
    if verbose:
        print(f"  [{spec.tag}] compressing: max|r| {r_start:.2f} -> R {r1} "
              f"over {spec.compress_steps} steps", flush=True)

    # 余量不能省：紧贴着壁的原子在下一步热涨落里就会越界，`fix wall/region` 直接
    # ERROR 退出。所以判据是"装得下**并且留有余量**"，不是"装得下"。
    margin = 0.25
    if r_start < r1 - margin:
        # 已经装得下，不需要 ramp。仍然记录，让下游看得出压缩是空操作。
        for c in _confine_commands(r1):
            lmp.command(c)
        # 这个分支里一次 run 都不发，所以**不能**在这之前挂 compress dump ——
        # 挂了就永远不会 undump，也一帧都写不出来。
        return {"r_start": r_start, "r_target": r1, "ramp_steps": 0, "extra_steps": 0,
                "r_final": r_start, "r0": r0, "margin": margin, "dump_every": 0}

    # 做动画用的压缩轨迹。挂在 ramp 的 run 之前、extra 循环之后 undump ——
    # 半径到位之后那几轮松弛也要进画面，否则动画在最紧的一刻硬切。
    if spec.compress_dump_every:
        for c in [
            f"dump cdump all custom {spec.compress_dump_every} "
            f"{out_dir / df.COMPRESS_TRAJ_FILE} id type xu yu zu",
            "dump_modify cdump sort id",
        ]:
            lmp.command(c)

    for c in [
        f"variable cR0 equal {r0:.17g}",
        f"variable cR1 equal {r1:.17g}",
        f"variable cNc equal {spec.compress_steps}",
        'variable cfrac equal "(step<v_cNc)*(step/v_cNc)+(step>=v_cNc)*1.0"',
        'variable crad equal "v_cR0+(v_cR1-v_cR0)*v_cfrac"',
        "region cell sphere 0.0 0.0 0.0 v_crad side in",
        "fix confine all wall/region cell lj126 1.0 1.0 1.12246",
        f"run {spec.compress_steps}",
    ]:
        lmp.command(c)

    # ramp 跑完半径已钉在 r1，但链未必已经完全松弛进去。多跑几轮直到留出余量。
    extra, chunk = 0, max(1000, spec.compress_steps // 10)
    r_final = float(np.linalg.norm(_unwrapped_coords(lmp, n), axis=1).max())
    for _ in range(10):
        if r_final < r1 - margin:
            break
        lmp.command(f"run {chunk}")
        extra += chunk
        r_final = float(np.linalg.norm(_unwrapped_coords(lmp, n), axis=1).max())
    # 判据放在循环之后：写成 for/else 会在"最后一轮刚好收敛"时照样抛异常 ——
    # r_final 已经更新过了，但 else 分支不看它。
    if r_final >= r1 - margin:
        raise RuntimeError(
            f"{spec.tag}: after {spec.compress_steps + extra} compression steps the "
            f"chain still reaches |r| = {r_final:.2f}, which leaves no margin inside "
            f"R = {r1}; raise compress_steps or loosen sphere_radius"
        )

    # ⚠️ undump 必须在 `_compress` 返回之前发。cdump 若活到调用方的
    # `reset_timestep 0`，步数一倒退，traj_compress.lammpstrj 里就会出现两段步号
    # 重叠的帧 —— 读的时候静默错帧。
    if spec.compress_dump_every:
        lmp.command("undump cdump")

    # 换成定半径的笼子：ramp 变量依赖 `step`，而下面马上要 reset_timestep 0，
    # 那会让 v_cfrac 退回 0、半径瞬间弹回 r0。**这一步不能省。**
    for c in ["unfix confine", "region cell delete",
              "variable crad delete", "variable cfrac delete",
              "variable cNc delete", "variable cR1 delete", "variable cR0 delete"]:
        lmp.command(c)
    for c in _confine_commands(r1):
        lmp.command(c)

    if verbose:
        print(f"  [{spec.tag}] compressed: max|r| = {r_final:.2f} < R = {r1} "
              f"({spec.compress_steps + extra} steps)", flush=True)
    # r0 与 margin 必须记进来：ramp 是 r(t) = r0 + (r1-r0)*clamp(t/Nc)，而
    # r0 = r_start + 1.0 那个 +1.0 只写在代码里。下游画 R(t) 曲线时若自己重写一遍，
    # 这个常数一旦改动，曲线与真实壁面就静默错开（球壳差 1 sigma，肉眼无感）。
    return {"r_start": r_start, "r_target": r1, "ramp_steps": spec.compress_steps,
            "extra_steps": extra, "r_final": r_final,
            "r0": r0, "margin": margin, "dump_every": spec.compress_dump_every}


class _PassageRecorder:
    """把进程内检测到的穿越事件边跑边落盘。

    两份产物：

        passage_log.tsv     一行一个事件（step_prev step_curr i j s sign）
        passage_frames.f32  "事件相邻构型"的 float32 坐标流 + passage_frames.tsv 索引

    为什么要存构型：B_topo 要的是**每一次穿越前后的结型**，而结型只能由全局拓扑
    判定（计划文档四节：不能由局部构象量参数化）。轨迹 dump 是 10^5 步一帧、
    穿越取样是 10 步一次，差 4 个数量级，靠轨迹对不齐。

    好在**结型只可能在穿越发生时改变**，所以只需要在有事件的取样区间两端各存一个
    构型，就能把整条轨迹的结型序列复原出来。判型放到分析环境事后做（pythonknot
    1.0 ms/帧），driver 这边不引入 LAMMPS 环境里没有的依赖。

    ⚠️ **上限是有意的，且不静默**：存满 `passage_frames_max` 之后停止存构型、
    但继续记事件，并记下截断发生的步数。下游只能用截断步之前的事件算 B_topo ——
    那是一段干净的时间窗口，不是有偏抽样。抽稀保留反而会让"密集事件区"被系统性
    压低，正是要避免的。
    """

    def __init__(self, out_dir: Path, part: int, spec: RunSpec, *, start_step: int):
        self._max = int(spec.passage_frames_max)
        # `# start_step <S>` 是**续跑拼接的锚点，不能省**。轨迹和 topo_log 每段都
        # 必然在接续步上有一条记录，所以拼接时可以拿"新段的第一条"当分界；
        # 穿越事件是稀疏的，新段的第一个事件往往在接续点之后几百个区间，
        # 拿它当分界会把**被放弃分支**在接续点之后记下的事件一起留下来 ——
        # 而那些正是 B_topo 的分子，污染是单向的。
        self._log = open(out_dir / df.part_file(df.PASSAGE_LOG_FILE, part), "w",
                         encoding="utf-8")
        self._log.write(f"# start_step {start_step}\n")
        self._log.write("# " + "\t".join(df.PASSAGE_LOG_COLUMNS) + "\n")
        self._idx = open(out_dir / df.part_file(df.PASSAGE_FRAMES_INDEX, part), "w",
                         encoding="utf-8")
        self._idx.write(f"# start_step {start_step}\n")
        self._idx.write("# " + "\t".join(df.PASSAGE_FRAMES_COLUMNS) + "\n")
        self._raw = open(out_dir / df.part_file(df.PASSAGE_FRAMES_FILE, part), "wb")
        self.n_events = 0
        self.n_frames = 0
        self.n_intervals = 0
        self.truncated_at: int | None = None
        self._last_stored: int | None = None

    def _store(self, step: int, coords: np.ndarray) -> None:
        if self._last_stored == step:
            return                              # 上个区间的末帧就是这个区间的首帧
        if self.n_frames >= self._max:
            if self.truncated_at is None:
                self.truncated_at = step
            return
        self._raw.write(np.ascontiguousarray(coords, dtype=np.float32).tobytes())
        self._idx.write(f"{step}\t{self.n_frames}\n")
        self.n_frames += 1
        self._last_stored = step

    def record(self, step_prev: int, step_curr: int, events,
               frame_prev: np.ndarray, frame_curr: np.ndarray) -> None:
        self.n_intervals += 1
        if not events:
            return
        for e in events:
            self._log.write(
                f"{step_prev}\t{step_curr}\t{e.i}\t{e.j}\t{e.s:.6f}\t{e.sign}\n"
            )
        self.n_events += len(events)
        self._store(step_prev, frame_prev)
        self._store(step_curr, frame_curr)

    def flush(self) -> None:
        self._log.flush()
        self._idx.flush()
        self._raw.flush()

    def close(self) -> None:
        for fh in (self._log, self._idx, self._raw):
            fh.close()


def run_simulation(spec: RunSpec, out_dir: Path, *, verbose: bool = True,
                   resume: bool = False,
                   checkpoint_every: int | None = None) -> list[TopoEvent]:
    """执行一次运行，产物写入 out_dir，返回本次跑出的 topo 重定位事件表。

    产物约定（续跑时新的一段写成 `xxx.part<k>.yyy`，读的时候用
    `datafile.read_run_trajectory` / `read_run_topo_log` 拼接）：

        spec.json          本次运行的完整规格 + 环境信息
        traj.lammpstrj     轨迹（unwrapped 坐标，供 KymoKnot 与穿越检测）
        topo_log.tsv       每个周期的 topo 段位置与是否移动（边跑边写）
        log.lammps         LAMMPS 原始日志
        checkpoint.json    最近一次断点（配套 restart.<step>.lmp）

    `passage_every` 打开时（步骤 03）另有三份，01 取 None 时一份都不产生：

        passage_log.tsv       一行一个穿越事件
        passage_frames.f32    事件相邻构型的 float32 坐标流（+ .tsv 索引）
        passage_summary.json  事件数 / 取样区间数 / 构型是否被截断

    `sphere_radius` + `compress_steps` 打开时还有 `compress.json`（压缩前后的尺度）。

    主循环的结构（每个周期）：

        run chunk 步（开检测时切成 chunk/passage_every 个子 run，每个之后取一次
                      坐标跑 detect_passages，只记事件不写轨迹 —— 按 10 步落盘
                      是 1.6 TB/副本，磁盘装不下）
          -> 掷骰子：rng.random() < topo_rate ?
          -> 通过则选新落点（random 用 RNG，max_density 需要读坐标）
          -> 发 set 命令：type5->1, type4->5, 新段->4
          -> 记一条 TopoEvent
          -> 到断点间隔就存一次断点

    static 策略只在 t=0 放一次，之后整个循环都不动，但仍逐周期记录（moved=False），
    这样 topo_log.tsv 的行数与周期数一一对应，下游对齐方便。

    resume=True 时先看 out_dir 里有没有可续的产物：有 checkpoint 就精确接续，
    只有轨迹就热重启，什么都没有就当成从头跑。已经跑到 n_prod 的直接返回空表。
    checkpoint_every 默认跟 dump_every 对齐，这样断点恰好落在一帧上。
    """
    lammps = _lammps_module()
    _validate(spec)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "spec.json").write_text(spec.to_json(), encoding="utf-8")

    n_cycles = spec.n_cycles()
    ck_every = spec.dump_every if checkpoint_every is None else checkpoint_every
    state = _plan_resume(spec, out_dir) if resume else None
    _validate_resume_transform(spec, state)
    part = state.part if state else 0

    if state is not None:
        if state.cycle >= n_cycles:
            if verbose:
                print(f"  [{spec.tag}] already at step {state.step} of {spec.n_prod}, "
                      "nothing to do", flush=True)
            return []
        if verbose:
            print(f"  [{spec.tag}] resuming from step {state.step} of {spec.n_prod} "
                  f"({state.kind}) -> part {part}", flush=True)

    rng = np.random.default_rng(spec.seed)
    if state is not None:
        if state.rng_state is not None:
            rng.bit_generator.state = state.rng_state
        else:
            # 热重启没有 RNG 状态。用 (seed, step) 重新播种：确定、可复现，
            # 又不会把断点之前那段随机数重放一遍。
            rng = np.random.default_rng([spec.seed, state.step])

    window = _window_of(spec)
    log_path = out_dir / df.part_file(df.TOPO_LOG_FILE, part)
    rec: _PassageRecorder | None = None      # finally 里要用，异常可能发生在赋值之前
    lmp = lammps(
        cmdargs=["-log", str(out_dir / df.part_file("log.lammps", part)),
                 "-screen", "none"]
    )

    try:
        for c in _setup_commands(spec, out_dir, state=state, part=part):
            lmp.command(c)

        transform_commands = _resume_transform_commands(spec)
        for c in transform_commands:
            lmp.command(c)

        if transform_commands:
            atom_types = np.array(lmp.gather_atoms("type", 0, 1), dtype=np.int64)
            values, counts = np.unique(atom_types, return_counts=True)
            (out_dir / df.part_file("resume_transform.json", part)).write_text(
                json.dumps({
                    "source_kind": state.kind,
                    "source_step": state.step,
                    "resume_harden_topo": spec.resume_harden_topo,
                    "prot_release_mode": spec.prot_release_mode,
                    "commands": transform_commands,
                    "n_atoms_after_transform": int(lmp.get_natoms()),
                    "type_counts_after_transform": {
                        str(int(v)): int(n) for v, n in zip(values, counts)
                    },
                    "dna_type4_after_transform": int(np.count_nonzero(
                        atom_types[:spec.n_beads] == 4
                    )),
                    "dna_type5_after_transform": int(np.count_nonzero(
                        atom_types[:spec.n_beads] == 5
                    )),
                }, indent=2) + "\n",
                encoding="utf-8",
            )

        live_proteins = 0 if spec.prot_release_mode == "remove" else spec.prot_n
        want = spec.n_beads + live_proteins
        if lmp.get_natoms() != want:
            raise ValueError(
                f"configuration has {lmp.get_natoms()} atoms but spec.n_beads="
                f"{spec.n_beads} + live proteins={live_proteins} = {want} "
                f"(source prot_n={spec.prot_n}, release={spec.prot_release_mode})"
            )

        carry: list[dict] = []          # 制备段交棒给生产段的桥，见 ctd.BridgeSet.adopt
        if state is None:
            _check_gather_order(lmp, spec)

            if _needs_compression(spec, state):
                (out_dir / "compress.json").write_text(
                    json.dumps(_compress(lmp, spec, out_dir, verbose=verbose), indent=2),
                    encoding="utf-8",
                )
            if spec.n_equil:
                lmp.command(f"run {spec.n_equil}")

            # --- 显式蛋白的制备（down 支）--------------------------------
            # 与 CTD 那条路线同一个用意（体系双稳，落在哪一相取决于制备历史），
            # 手柄不同：这边靠**先用更深的 eps 建场、再换回生产值**，
            # 而不是先多加桥再拆。一条 pair_coeff 就够 —— 蛋白的位置、
            # 已经形成的团、速度全部原样保留，**没有 CTD 线那个"零桥窗口"**
            # （P-pilot 就栽在那儿：拆桥到重建之间团胀回去，生产段整段是瞬态）。
            #
            # 🔴 换 eps 之后紧接着的那个 run 必须 pre yes 重建 neighbor list ——
            # 下面 reset_timestep 之后主循环的第一个 cycle 本来就是 pre yes，
            # 这里再补一条零步 run 反而多一次 setup。所以什么都不做是对的，
            # 但**别把这段挪到主循环里**。
            if spec.prot_n and spec.prot_prep_steps and spec.prot_eps_prep:
                lmp.command(f"run {spec.prot_prep_steps}")
                lmp.command(
                    f"pair_coeff * {spec.prot_type} lj/cut 2 {spec.prot_eps} "
                    f"1.0 {spec.prot_cut}"
                )
                lmp.command(
                    f"pair_coeff {spec.prot_type} {spec.prot_type} lj/cut 1 1.0 1.0 "
                    "1.12246"
                )
                if verbose:
                    print(f"  [{spec.tag}] protein prep: eps {spec.prot_eps_prep} "
                          f"x {spec.prot_prep_steps} steps -> production eps "
                          f"{spec.prot_eps}", flush=True)

            # --- CTD 制备（down 支）-------------------------------------
            # 必须在 reset_timestep 之前：制备不属于生产轨迹，它是初态的一部分。
            if spec.ctd_n_bridge and spec.ctd_prep_steps and spec.ctd_n_bridge_prep:
                prep = ctdmod.BridgeSet(
                    n_bridge=spec.ctd_n_bridge_prep, r_bind=spec.ctd_r_bind,
                    k=spec.ctd_k, r0=spec.ctd_r0, k_off=spec.ctd_k_off,
                    min_sep=spec.ctd_min_sep, max_force=spec.ctd_max_force,
                )
                for cyc in range(spec.ctd_prep_steps // spec.chunk):
                    lmp.command(f"run {spec.chunk} pre yes post no")
                    for c in prep.update(
                        _unwrapped_coords(lmp, spec.n_beads), rng, cyc * spec.chunk
                    )[0]:
                        lmp.command(c)
                # 降到目标条数：**只拆多余的**，留下的继续有效、交给生产段的账本。
                # 🔴 先前是"全拆掉让生产段重建"，2026-08-15 的 P-pilot 证明那是错的：
                # 零桥窗口让团胀回去（R_g 约 10.5 -> 15~21），生产段整段都在重新压实
                # （实测漂移 −24%），主测量段全是瞬态。详见 ctd.BridgeSet.adopt。
                keep = list(prep.live)[:spec.ctd_n_bridge]
                for fid in list(prep.live):
                    if fid not in keep:
                        lmp.command(f"unfix {fid}")
                # born_step 换算到生产时间轴（下面马上 reset_timestep 0），**允许为负**
                carry = [{**asdict(prep.live[f]),
                          "born_step": prep.live[f].born_step - spec.ctd_prep_steps}
                         for f in keep]
                if verbose:
                    print(f"  [{spec.tag}] CTD prep: {spec.ctd_n_bridge_prep} bridges "
                          f"x {spec.ctd_prep_steps} steps, carried {len(carry)} into "
                          "production", flush=True)

            # 压缩与平衡都不进轨迹，时间步在这里归零。dump 也是从这之后才挂。
            lmp.command("reset_timestep 0")

            # t=0 首次放置：概率 1，且不需要回收（链上还没有 4/5）
            coords = (
                _unwrapped_coords(lmp, spec.n_beads)
                if spec.topo_placement == "max_density" else None
            )
            loc = ts.choose_loc(
                spec.n_beads, spec.topo_placement, rng=rng,
                seg_len=spec.topo_seg_len, coords=coords,
            )
            beads = ts.segment_beads(loc, spec.topo_seg_len, spec.n_beads, window=window)
            # topo_enabled=False：段的位置照常算、照常记录（穿越检测要用同一套
            # 名义段，才能与生产跑走**同一条代码路径、同一种键对集合**；段的具体
            # 落点序列不同 —— 对照跑的种子有偏移，所以是同分布而非同一条），
            # 但**不改原子类型** ——
            # 全链留在 type 1 的硬核 WCA 上，物理上不可能发生穿越。
            # 这就是验收第一条那个对照跑：它测出的 B_topo 必须是 0。
            if spec.topo_enabled:
                for c in ts.set_commands(beads, recycle=False):
                    lmp.command(c)
            start_cycle = 0
            first = TopoEvent(0, True, loc, int(beads[0]), int(beads[-1]))
        else:
            # 原子类型已经由 restart / 热重启构型带回来了，不再发 set。
            # 首行记 moved=False：接续这一刻确实没有发生重定位。
            loc, beads = state.loc, state.beads
            start_cycle = state.cycle
            first = TopoEvent(state.step, False, loc, int(beads[0]), int(beads[-1]))

        # dump 必须挂在压缩 + reset_timestep 之后，理由见 _setup_commands
        for c in _dump_commands(spec, out_dir, part):
            lmp.command(c)

        # --- CTD 桥联 ------------------------------------------------------
        # 🔴 桥只在 cycle 边界增删。下一个 cycle 的起手 run 必然是 `pre yes`，
        # 这是硬约束：加桥后接 `pre no` 桥会**静默失效**，拆桥后接 `pre no`
        # 直接 **SIGSEGV 且无 LAMMPS 报错**。别把桥的增删挪进子 run 循环。
        bridges = None
        ctd_fh = None
        if spec.ctd_n_bridge:
            bridges = ctdmod.BridgeSet(
                n_bridge=spec.ctd_n_bridge, r_bind=spec.ctd_r_bind, k=spec.ctd_k,
                r0=spec.ctd_r0, k_off=spec.ctd_k_off, min_sep=spec.ctd_min_sep,
                max_force=spec.ctd_max_force,
            )
            if carry:
                bridges.adopt(carry)
            if state is not None and state.bridges:
                for c in bridges.restore_commands(
                    state.bridges, _unwrapped_coords(lmp, spec.n_beads)
                ):
                    lmp.command(c)
                if verbose:
                    print(f"  [{spec.tag}] restored {len(bridges.live)}/"
                          f"{len(state.bridges)} CTD bridges", flush=True)
            ctd_fh = open(out_dir / df.part_file("ctd_log.tsv", part), "w",
                          encoding="utf-8")
            ctd_fh.write(f"# start_step {start_cycle * spec.chunk}\n")
            ctd_fh.write("# step\taction\tfid\ti\tj\tage\n")

        pe = spec.passage_every
        if pe:
            rec = _PassageRecorder(out_dir, part, spec,
                                   start_step=start_cycle * spec.chunk)
        prev_frame = _unwrapped_coords(lmp, spec.n_beads) if pe else None

        events = [first]
        with open(log_path, "w", encoding="utf-8") as log_fh:
            log_fh.write("# " + "\t".join(df.TOPO_LOG_COLUMNS) + "\n")
            _log_event(log_fh, first)

            # --- 主循环 -----------------------------------------------------
            for cycle in range(start_cycle + 1, n_cycles + 1):
                step = cycle * spec.chunk
                if pe is None:
                    lmp.command(f"run {spec.chunk} pre yes post no")
                else:
                    # 一个周期切成 chunk/pe 个子 run，每个子 run 后取一次坐标做检测。
                    # `pre no` 只对第一段之外的子 run 用：周期开头刚发过 set 命令，
                    # 那时必须 pre yes 重建 neighbor list。子 run 之间没有 set，
                    # 跳过 setup 是安全的，且实测开销只有 11%（7594 -> 6776 步/秒）。
                    base = step - spec.chunk
                    for k in range(spec.chunk // pe):
                        lmp.command(f"run {pe} pre {'yes' if k == 0 else 'no'} post no")
                        cur = _unwrapped_coords(lmp, spec.n_beads)
                        rec.record(
                            base + k * pe, base + (k + 1) * pe,
                            passage.detect_passages(
                                prev_frame, cur, active_ids=beads,
                                n_beads=spec.n_beads, ring=True,
                                min_sep=spec.passage_min_sep, mode="any",
                            ),
                            prev_frame, cur,
                        )
                        prev_frame = cur

                # static 放完就不动了；其余每周期掷一次骰子
                moved = spec.topo_placement != "static" and rng.random() < spec.topo_rate
                if moved:
                    coords = (
                        _unwrapped_coords(lmp, spec.n_beads)
                        if spec.topo_placement == "max_density"
                        else None
                    )
                    loc = ts.choose_loc(
                        spec.n_beads, spec.topo_placement, rng=rng,
                        seg_len=spec.topo_seg_len, coords=coords,
                    )
                    beads = ts.segment_beads(
                        loc, spec.topo_seg_len, spec.n_beads, window=window
                    )
                    if spec.topo_enabled:
                        for c in ts.set_commands(beads, recycle=True):
                            lmp.command(c)

                if bridges is not None:
                    cmds, bevs = bridges.update(
                        _unwrapped_coords(lmp, spec.n_beads), rng, step
                    )
                    for c in cmds:
                        lmp.command(c)
                    for e in bevs:
                        ctd_fh.write(f"{e['step']}\t{e['action']}\t{e['fid']}\t"
                                     f"{e['i']}\t{e['j']}\t{e['age']}\n")

                ev = TopoEvent(step, moved, loc, int(beads[0]), int(beads[-1]))
                events.append(ev)
                _log_event(log_fh, ev)

                if ck_every and step % ck_every == 0:
                    log_fh.flush()
                    if rec is not None:
                        rec.flush()
                    if ctd_fh is not None:
                        ctd_fh.flush()
                    _write_checkpoint(lmp, out_dir, step=step, cycle=cycle, loc=loc,
                                      beads=beads, rng=rng, part=part,
                                      bridges=bridges.state() if bridges else None)

                if verbose and cycle % max(1, n_cycles // 20) == 0:
                    n_moved = sum(e.moved for e in events)
                    extra = (f"  passages {rec.n_events}" if rec is not None else "")
                    print(
                        f"  [{spec.tag}] cycle {cycle}/{n_cycles}  step {step}  "
                        f"moves {n_moved}{extra}",
                        flush=True,
                    )

        if ctd_fh is not None:
            ctd_fh.close()
            (out_dir / df.part_file("ctd_summary.json", part)).write_text(
                json.dumps({
                    "n_bridge": spec.ctd_n_bridge,
                    "r_bind": spec.ctd_r_bind,
                    "k": spec.ctd_k,
                    "r0": spec.ctd_r0,
                    "k_off": spec.ctd_k_off,
                    "tau_res_steps": spec.chunk / spec.ctd_k_off if spec.ctd_k_off else None,
                    "n_formed": bridges.n_formed,
                    "n_broken": bridges.n_broken,
                    "n_rejected_force": bridges.n_rejected_force,
                    "n_live_at_end": len(bridges.live),
                }, indent=2), encoding="utf-8",
            )

        if rec is not None:
            (out_dir / df.part_file("passage_summary.json", part)).write_text(
                json.dumps({
                    "passage_every": pe,
                    "n_intervals": rec.n_intervals,
                    "n_events": rec.n_events,
                    "n_frames_stored": rec.n_frames,
                    "frames_truncated_at_step": rec.truncated_at,
                    "mode": "any",
                    "min_sep": spec.passage_min_sep,
                    "topo_enabled": spec.topo_enabled,
                }, indent=2),
                encoding="utf-8",
            )
            if rec.truncated_at is not None and verbose:
                print(f"  [{spec.tag}] WARNING: passage frame store hit its cap "
                      f"({spec.passage_frames_max}) at step {rec.truncated_at}; "
                      "events after that step have no configurations and must be "
                      "excluded from B_topo", flush=True)
        return events
    finally:
        if rec is not None:
            rec.close()
        lmp.close()


def _log_event(fh, e: TopoEvent) -> None:
    fh.write(f"{e.step}\t{int(e.moved)}\t{e.loc}\t{e.seg_start}\t{e.seg_end}\n")
