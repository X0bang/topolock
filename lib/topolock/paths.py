"""全项目唯一的路径定义处。

其他任何模块、脚本都必须 `from topolock.paths import ...` 取路径，
**不允许**在别处再写一次目录推导，更不允许出现绝对路径字面量。

路径全部从本文件自身位置推导，因此整个 project 目录改名、搬移之后，
只要内部结构不变，代码原样可用。

## 目录约定

    <project>/
    ├── docs/                  讲解文档
    ├── lib/topolock/          本 Python 包
    ├── lib/tests/             不需要 LAMMPS 的自检
    ├── forcefield/            LAMMPS 力场模板 (.lam)
    ├── external/              第三方代码，只读，由 tools/setup_external.sh 拉取
    ├── tools/                 setup_external.sh / check_portability.sh / common.sh
    │
    ├── 01-baseline-repro/     ┐
    ├── 02-twist-calibration/  │
    ├── 03-H1-density/         │  模拟步骤，内部结构统一：
    ├── 04-exp2-ctd/           │    infile/   参数 YAML、初始构型
    ├── 05-exp3-conformation/  │    script/   跑这一步的入口
    ├── 06-exp4-mutants/       │    outfile/  模拟产出（gitignore）
    ├── 07-H2-rule/            ┘    analysis/ 本步骤自己的分析脚本与图表
    │
    ├── 08-analysis/           跨步骤的合并分析（script/ + outfile/）
    └── 09-result/             最终图表与报告

**01–07 是模拟步骤，进 `STAGE_DIRS`；08/09 不是**（没有 LAMMPS 运行、没有副本、
没有 infile/），它们各自有一个独立常量。别为了"看起来整齐"把它们塞进阶段表 ——
`stage_root()` / `outfile_dir()` 这些函数对它们没有意义。

本文件位置：<project>/lib/topolock/paths.py

    parents[0] = .../lib/topolock
    parents[1] = .../lib                <- LIB_DIR
    parents[2] = .../<project>          <- PROJECT_ROOT

## 阶段名与目录名

代码里一律用**阶段名**（`"baseline_repro"`）指代一个步骤，
目录名（`"01-baseline-repro"`）只在 `STAGE_DIRS` 这一处出现。
将来插入或重排步骤时只改这张表，不动任何调用方。
"""

from __future__ import annotations

import os
from pathlib import Path

_THIS = Path(__file__).resolve()

LIB_DIR: Path = _THIS.parents[1]
PROJECT_ROOT: Path = _THIS.parents[2]

# --- 共享物件（不属于任何执行步骤）-------------------------------------------
DOCS_DIR: Path = PROJECT_ROOT / "docs"
FORCEFIELD_DIR: Path = PROJECT_ROOT / "forcefield"
TOOLS_DIR: Path = PROJECT_ROOT / "tools"
TESTS_DIR: Path = LIB_DIR / "tests"

# 第三方代码。只读不改，由 tools/setup_external.sh 拉取
EXTERNAL_DIR: Path = PROJECT_ROOT / "external"
TOPO2_REPO: Path = EXTERNAL_DIR / "topo2-lammps-implementation"
KYMOKNOT_REPO: Path = EXTERNAL_DIR / "KymoKnot"

# KymoKnot 编译产物
KYMOKNOT_RING_BIN: Path = KYMOKNOT_REPO / "KymoKnot_ring.x"
KYMOKNOT_LINEAR_BIN: Path = KYMOKNOT_REPO / "KymoKnot_linear.x"

# 上游自带的平衡态初始构型（01-baseline-repro 直接用）
TOPO2_INIT_DIR: Path = TOPO2_REPO / "0.InitialConfigurations"

# --- 模拟步骤 ----------------------------------------------------------------
# 阶段名 -> 目录名。**全项目唯一一处把两者对应起来的地方。**
STAGE_DIRS: dict[str, str] = {
    "baseline_repro": "01-baseline-repro",
    "twist_calibration": "02-twist-calibration",
    "h1_density": "03-H1-density",
    "exp2_ctd": "04-exp2-ctd",
    "exp3_conformation": "05-exp3-conformation",
    "exp4_mutants": "06-exp4-mutants",
    "h2_rule": "07-H2-rule",
}

# --- 跨步骤的收尾目录（不是模拟步骤，不进 STAGE_DIRS）------------------------
# 名字带 CROSS_ 前缀，避免跟 `analysis_dir(stage)`（某个步骤**自己**的分析目录）
# 混淆 —— 两者一个是全局合并，一个是步骤内部，写错会把两组结果混进同一张表。
CROSS_ANALYSIS_DIR: Path = PROJECT_ROOT / "08-analysis"
RESULT_DIR: Path = PROJECT_ROOT / "09-result"

# 每个步骤目录下的固定子目录
STAGE_SUBDIRS = ("infile", "script", "outfile", "analysis")


def stage_dirname(stage: str) -> str:
    """阶段名 -> 目录名，例如 "baseline_repro" -> "01-baseline-repro"。

    也接受直接传目录名（"01-baseline-repro"），方便命令行传参。
    **所有把阶段名翻成路径的函数都必须先过这一关**，不许绕过 —— 否则拼错的
    阶段名会静默生成一个新目录，产出散落在外。

    非法输入抛 `KeyError`，异常信息里列出合法取值。
    """
    if stage in STAGE_DIRS:
        return STAGE_DIRS[stage]
    if stage in STAGE_DIRS.values():
        return stage
    known = ", ".join(sorted(STAGE_DIRS))
    dirs = ", ".join(sorted(STAGE_DIRS.values()))
    raise KeyError(f"unknown stage {stage!r}; valid stage names: {known}; directory names are also accepted: {dirs}")


def stage_root(stage: str) -> Path:
    """阶段名 -> 该步骤的目录，例如 "baseline_repro" -> .../01-baseline-repro。"""
    return PROJECT_ROOT / stage_dirname(stage)


def infile_dir(stage: str) -> Path:
    """该步骤的输入目录（参数 YAML、初始构型）。"""
    return stage_root(stage) / "infile"


def script_dir(stage: str) -> Path:
    """该步骤的入口脚本目录。"""
    return stage_root(stage) / "script"


def analysis_dir(stage: str) -> Path:
    """该步骤的分析脚本与图表目录。"""
    return stage_root(stage) / "analysis"


def outfile_dir(stage: str) -> Path:
    """该步骤的输出根目录。

    若当前入口设置了 ``TOPOLOCK_STAGE_OUT``，它就是这个步骤的**精确输出目录**。
    这个窄作用域开关用于一个步骤内部有多条独立模型线的情况，例如步骤 04 的
    explicit-particles / implicit-spring 两条线。入口脚本从自身位置设置它，因而
    不依赖项目绝对路径，也不会影响其他步骤。

    默认落在 `<stage>/outfile`。若设了环境变量 `TOPOLOCK_OUT`，则改为
    `$TOPOLOCK_OUT/<目录名>` —— 轨迹动辄几十 GB，这个后门用来把产出
    搬到别的盘，不必改任何代码。（旧名 `TOPOLOCK_RUNS` 仍然认；空串按未设处理。）

    **两条路径共用同一套校验**：不管环境变量设没设，非法阶段名一律先在
    `stage_dirname()` 抛 `KeyError`。曾经的写法是 `STAGE_DIRS.get(stage, stage)`，
    设了环境变量时会把任意字符串（含 `""` 和绝对路径）直接当目录名用掉。
    """
    name = stage_dirname(stage)  # 先校验，非法阶段名在这里就炸
    exact = os.environ.get("TOPOLOCK_STAGE_OUT")
    if exact:
        return Path(exact).expanduser().resolve()
    override = os.environ.get("TOPOLOCK_OUT") or os.environ.get("TOPOLOCK_RUNS")
    if override:
        return Path(override).expanduser().resolve() / name
    return PROJECT_ROOT / name / "outfile"


# --- 批次 --------------------------------------------------------------------
# 一次提交 = 一个批次，产出全部落在 `outfile/<批次>/` 下：
#
#     outfile/
#     ├── A-smoke/                 批次名可以自己起
#     │   ├── manifest.json
#     │   ├── knot_decay.png       图跟着自己那批数据走
#     │   ├── static_rep00/
#     │   └── random_rep00/
#     └── 20260810-1900/           不指定时用时间戳
#
# **为什么不是给每个 run 的名字加时间戳**（这是想当然的做法，有两个坑）：
#   1. `--resume` 会失效 —— 它靠"目录名相同"认出已完成的 run，名字每次都变就永远
#      匹配不上，20 小时的 C 档中途断了没法接。
#   2. 更糟：分析脚本扫的是 outfile/ 下所有含 spec.json 的目录，加时间戳只是让旧
#      批次留下来**而不是分开**，于是 10⁶ 步和 10⁷ 步的轨迹会被平均到一张图里，
#      长度不齐还会被静默截断 —— 不报错，结果是错的。
#      套一层批次目录就同时解决了这两条。

_BATCH_STAMP_FMT = "%Y%m%d-%H%M"


def new_batch_name(now=None) -> str:
    """按时间戳生成批次名，如 "20260810-1900"。

    now 可传 `datetime` 覆盖（测试用）。分辨率到分钟：同一分钟内提交两批会撞名，
    但那种情况下你本来就该自己起名（`--batch`）。
    """
    from datetime import datetime

    return (now or datetime.now()).strftime(_BATCH_STAMP_FMT)


def check_batch_name(batch: str) -> str:
    """校验批次名是单个合法的路径段，返回原值。

    挡掉 `..`、`a/b`、绝对路径这类会把产出写到目录外的输入 —— 批次名多半来自
    命令行，不校验就等于把 `--batch ../../etc` 当成合法路径用掉。
    """
    if not batch or batch in (".", "..") or "/" in batch or "\\" in batch:
        raise ValueError(f"invalid batch name {batch!r}: must be a single directory name, not . or .. and containing no separator")
    return batch


def batch_dir(stage: str, batch: str) -> Path:
    """某个批次的输出目录（不创建）。"""
    return outfile_dir(stage) / check_batch_name(batch)


def list_batches(stage: str) -> list[str]:
    """列出该步骤下已有的批次名，按修改时间**从旧到新**排序。

    判定标准：`outfile/` 的直接子目录中，含 `manifest.json` **或**含任一带
    `spec.json` 的子目录者。两个条件是或的关系 —— manifest 在批次跑完时才写，
    只认它的话，中途断掉的批次就会凭空消失，`--resume` 也就找不着了。
    """
    root = outfile_dir(stage)
    if not root.exists():
        return []
    found = [
        d for d in root.iterdir()
        if d.is_dir() and (
            (d / "manifest.json").exists()
            or any((c / "spec.json").exists() for c in d.iterdir() if c.is_dir())
        )
    ]
    return [d.name for d in sorted(found, key=lambda p: p.stat().st_mtime)]


def latest_batch(stage: str) -> str:
    """最新的批次名。没有任何批次时抛 `FileNotFoundError`。"""
    names = list_batches(stage)
    if not names:
        raise FileNotFoundError(
            f"no batch found under {rel(outfile_dir(stage))}; run the entry script in {stage_dirname(stage)}/script/ first"
        )
    return names[-1]


def run_dir(stage: str, tag: str = "", batch: str = "") -> Path:
    """返回某次运行的输出目录（不创建）。

    stage: 阶段名，如 "baseline_repro"
    tag:   同一批次内区分参数组/副本的标签，如 "random_rep03"
    batch: 批次名。省略时退回 `outfile/<tag>`（**只为兼容加批次之前的旧产物**，
           新代码一律显式传 batch）。
    """
    d = batch_dir(stage, batch) if batch else outfile_dir(stage)
    return d / tag if tag else d


def ensure(path: Path) -> Path:
    """创建目录（含父目录）并返回，已存在则不动。"""
    path.mkdir(parents=True, exist_ok=True)
    return path


def rel(path: Path | str) -> str:
    """相对 PROJECT_ROOT 的路径字符串，用于日志和记录，避免把绝对路径写进产物。"""
    p = Path(path).resolve()
    try:
        return str(p.relative_to(PROJECT_ROOT))
    except ValueError:
        return str(p)
