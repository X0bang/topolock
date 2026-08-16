"""KymoKnot 封装：帧坐标 -> 结型 + 结区定位。

KymoKnot（Tubiana 等，Eur. Phys. J. E 41:72, 2018）是现成的开源工具，
github.com/luca-tubiana/KymoKnot，由 tools/setup_external.sh 拉取并编译。
不要自己实现 Alexander 行列式和结区定位。

## 调用形态

    KymoKnot_ring.x -b -m 200 -r <seed> [-s <stride>] <basename>

**文件名必须是最后一个参数**，而且程序在解析选项之前就去 fopen `argv[argc-1]`
（所以 `KymoKnot_ring.x -h` 会报 "Could not open file -h"）。

输出**不走 stdout**，而是写到「输入文件所在目录」下的 `BU__<输入文件名>`，
文件名不可配置，且以 "w" 模式打开、每次运行覆盖。所以本模块给每次调用建一个
独立工作目录，默认放在 /dev/shm（tmpfs，输入输出都不落盘）。

## 输入格式（实测确认）

每帧是「1 行点数 + 该行数的 x y z」，多帧直接首尾拼接，各帧点数可以不同。

- **分隔符必须是空格**，tab 会让程序 abort（`strtok_r(..., " ", ...)`）。
- **必须恰好 3 列**，多一列 abort。
- **ring 的首尾点必须重合**，否则 abort；程序内部 `len = 行数 - 1`。
  本模块的 `_write_frames` 负责补这个重复点，调用方传 N 个不重复的 bead 即可。
- **坐标必须 unwrapped**。KymoKnot 里没有任何 PBC 处理，周期性折叠过的坐标
  会造出跨盒子的假 bond，拓扑结果全错。
- 所有格式错误走 `failed() -> abort()`，退出码 134，不是 exit(1)。

## 输出格式（实测确认）

    # index Adet_1 Adet_2	 start end length
    0 	5 11	4_1	 106 24 168
    2 	1 1	UN	 -1 -1 -1

- 第一个 token 是帧序号（0-based）。
- 之后每条「结区记录」是 `A1 A2 \t NAME \t start end length`，
  **一行可能有多条**（bottom-up 遇到等长的多个最短打结弧时会全部输出）。
- **索引是 0-based，且指向原始输入的 bead 序号**。
- **ring 允许 start > end**（结区跨越首尾接缝），此时
  `length = (end - start) mod n_beads`。假设 start < end 是最常见的解析错误。
- unknot 输出 `1 1 UN -1 -1 -1`。

## 三条必须记住的局限

**1. 区分不了左右手三叶结。** Alexander 多项式对镜像不变，t=-1 和 t=-2 两个值
对 3_1 和其镜像完全相同（已实测：把构型做 z -> -z 镜像后逐帧输出一致）。
计划文档实验 5 期待的「正/负三叶结比例偏离 50:50」不能从 KymoKnot 读出，
只能用结区平均 writhe 的符号做代理量（observables.knot_writhe_sign）。
那是代理量，不是严格拓扑不变量，结果里必须标注。

**2. 合成结会被误标成素结。** 判型是在 **893 条**的表里做线性扫描、首次命中即停
（`KNT_identify.c` 的 `for (i = 0; i < KTABLE_LEN; i++) ... break`），而表序是
「素结按交叉数升序 -> 合成结」，所以合成结永远被素结抢先：

    3_1#3_1 (granny/square)  -> 报成 8_20
    3_1#4_1                  -> 报成 8_21
    3_1#6_1                  -> 报成 8_11

见 `COMPOSITE_ALIASES`。**下游统计一律以 (adet1, adet2) 数值对为准，不要只用
字符串标签。** 看到 8_x / 10_x / 11n_x 要意识到它可能是低阶合成结。
8 交叉以下（含 7_x）的素结判型是唯一的，本阶段关心的 unknot / 3_1 / 4_1 / 5_1
都在安全范围内。

**3. 只有一种闭合方案可达。** CLI 无法选闭合方式，`-c` 选项解析了但完全没用，
两个可执行文件都把 minimally-interfering（qhull hybrid）硬编码写死。库里
确实还有 direct bridging 和 stochastic closure at infinity 的实现，但没有任何
命令行路径能调到。所以项目 CLAUDE.md 要求的「跨三种闭合方案交叉验证」
**光靠这两个可执行文件做不到** —— 需要另写一个 driver 链它的 .o，或换工具。
本阶段做闭环 ring，闭合方案本来就没有歧义，这条留到开链体系再解决。

## 内存与性能（实测，单核）

- **`-m` 必须显式设小。** 默认 `-m 1000` 会分配约 **1.75 GB** 的 Alexander 工作区，
  **与链长无关的固定开销**。31 GB 的共享机上开 16 路并行就是 28 GB，会把机器打死。
  `-m 200` 只要 75 MB，且在 N=1000 上输出与默认逐字节相同。
- 打结帧 ~5.1 s/帧（N=1000），unknot 帧 ~0.015 s/帧（走短路不进搜索）。
  标度约 N^1.6。
- `-s`（rectification 最大 stride）是第二个杠杆：`-s 50` 比默认快 5 倍、
  结区边界差约 1%；`-s -1`（无限制）快 42 倍但**结区定位明显失真**，
  只在「仅需结型、不需定位」时用。
- 进程启动开销约 0.03 s，所以批量调用（一次喂一个 chunk）明显优于逐帧起进程。
  但**不要一次喂上万帧** —— 中途任何一帧格式出错就 abort，拿不到明确的失败帧号。
  建议 chunk 取 100~1000 帧。

## 可复现性

给定 `-r seed` 后同一条命令逐字节可复现。但 PRNG 流是**跨帧连续**的，所以
改变 chunk 划分会让结区边界有几个 bead 的抖动（结型不变）。需要「结果与切分
方式无关」时只能逐帧单独调用并固定 seed。
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

from .paths import KYMOKNOT_LINEAR_BIN, KYMOKNOT_RING_BIN

__all__ = [
    "KnotResult",
    "FrameResult",
    "identify_ring",
    "identify_frames",
    "identify_trajectory",
    "COMPOSITE_ALIASES",
    "UNKNOT",
    "DEFAULT_MEMLEN",
]

# 未打结的 (adet1, adet2)。以数值对而非字符串标签为准。
UNKNOT = (1, 1)

# 默认 Alexander 工作区规模。别用 KymoKnot 自己的默认值 1000，那是 1.75 GB。
DEFAULT_MEMLEN = 200

# 会被素结名字顶掉的合成结。key 是 (adet1, adet2)，value 是 (报出的标签, 真实可能的结)。
#
# 表不全 —— 上游 external/KymoKnot/KNT_table.h 的 KTABLE_LEN = **893** 条，其中
# 只有 613 个互不相同的 (A1,A2)，即 **183 个 (A1,A2) 组合被两个以上的结共享**
# （涉及 463 条表项）。这里只列本项目可能撞上的低阶合成结。
# 893 = 1（unknot）+ 801（3..11 交叉的素结：1+1+2+3+7+21+49+165+367+185）
#       + 91（合成结，表尾 index 802..892，从 3_1#3_1 起）
# 以上四个数（893 / 613 / 183 / 91）都是直接解析 KNT_table.h 数出来的。
# 注：本模块早先版本在这里写过 "891 条"，与上游对不上；查遍 KNT_table.h 和
# KNT_identify.c 未找到 891 这个数的出处（**未能核实**），一律以 893 为准。
COMPOSITE_ALIASES: dict[tuple[int, int], tuple[str, str]] = {
    (9, 49): ("8_20", "3_1#3_1 (granny/square)"),
    (15, 77): ("8_21", "3_1#4_1"),
    (27, 35): ("8_11", "3_1#6_1"),
}

_SEARCH_FLAG = {"bottom_up": "-b", "top_down": "-t", "unsafe": "-u"}
_SEARCH_PREFIX = {"bottom_up": "BU", "top_down": "TD", "unsafe": "UNS"}

# 一条结区记录：  "<A1> <A2>\t<NAME>\t <start> <end> <length> "
_RECORD = re.compile(r"(-?\d+) (-?\d+)\t([^\t]+)\t\s*(-?\d+) (-?\d+) (-?\d+)")


@dataclass(frozen=True)
class KnotResult:
    """一个结区的判定结果。

    label: Rolfsen 名字字符串，如 "3_1" / "4_1" / "UN"（未打结）/ "??"（表里没有）。
           **合成结会被误标**，见模块 docstring。
    adet1, adet2: |Delta(t=-1)|, |Delta(t=-2)|，两个 Alexander 行列式。
           统计一律以这两个数为准。
    start, end: 结区起止 bead 序号，0-based，指向原始输入。
           **ring 上可能 start > end**（跨接缝）。未打结时为 -1。
    length: KymoKnot 给出的结区长度。未打结时为 -1。
    """

    label: str
    adet1: int
    adet2: int
    start: int
    end: int
    length: int

    @property
    def is_knotted(self) -> bool:
        return (self.adet1, self.adet2) != UNKNOT

    @property
    def composite_warning(self) -> str | None:
        """若这组 Alexander 值对应一个会被误标的合成结，返回提示，否则 None。"""
        hit = COMPOSITE_ALIASES.get((self.adet1, self.adet2))
        return None if hit is None else f"{hit[0]} 也可能是 {hit[1]}"

    def bead_indices(self, n_beads: int) -> np.ndarray:
        """把结区展开成 bead 序号数组，正确处理跨接缝的情况。未打结返回空数组。"""
        if not self.is_knotted or self.start < 0:
            return np.empty(0, dtype=np.int64)
        span = (self.end - self.start) % n_beads
        return (self.start + np.arange(span + 1)) % n_beads


@dataclass(frozen=True)
class FrameResult:
    """单帧的全部结区记录。

    KymoKnot 在遇到等长的多个最短打结弧时会输出多条记录，所以这里是 list。
    knots 为空表示「在限定的搜索区间内没找到结」（只有用 -F/-T 时才可能出现），
    与「未打结」不同 —— 后者是一条 label="UN" 的记录。
    """

    index: int
    knots: list[KnotResult]

    @property
    def primary(self) -> KnotResult | None:
        """第一条记录。多数分析只关心这个。"""
        return self.knots[0] if self.knots else None

    @property
    def is_knotted(self) -> bool:
        p = self.primary
        return p is not None and p.is_knotted

    @property
    def label(self) -> str:
        p = self.primary
        return p.label if p is not None else "NONE"


def _write_frames(fh, frames: Iterable[np.ndarray], ring: bool) -> int:
    """写 KymoKnot 输入。ring 时自动补重复的首点。返回写出的帧数。

    坐标用 %.17g，保留 double 全精度 —— 结区定位对坐标精度不敏感，但没理由丢。
    """
    n = 0
    for coords in frames:
        c = np.ascontiguousarray(coords, dtype=float)
        if c.ndim != 2 or c.shape[1] != 3:
            raise ValueError(f"frame {n}: expected shape (n,3), got {c.shape}")
        if not np.all(np.isfinite(c)):
            raise ValueError(f"frame {n} contains NaN/Inf; KymoKnot would abort")
        if ring:
            if np.allclose(c[0], c[-1]):
                raise ValueError(
                    f"frame {n}: first and last coordinates coincide; pass N "
                    "distinct beads, this module closes the ring itself"
                )
            fh.write(f"{len(c) + 1}\n")
        else:
            fh.write(f"{len(c)}\n")
        for p in c:
            fh.write(f"{p[0]:.17g} {p[1]:.17g} {p[2]:.17g}\n")
        if ring:
            fh.write(f"{c[0][0]:.17g} {c[0][1]:.17g} {c[0][2]:.17g}\n")
        n += 1
    return n


def _parse_output(path: Path) -> list[FrameResult]:
    out: list[FrameResult] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            idx = int(line.split(None, 1)[0])
            knots = [
                KnotResult(
                    label=m.group(3),
                    adet1=int(m.group(1)),
                    adet2=int(m.group(2)),
                    start=int(m.group(4)),
                    end=int(m.group(5)),
                    length=int(m.group(6)),
                )
                for m in _RECORD.finditer(line)
            ]
            out.append(FrameResult(index=idx, knots=knots))
    return out


def _scratch_root() -> Path:
    """临时工作目录的根。优先 /dev/shm（tmpfs，免落盘），否则退回系统临时目录。

    可用 TOPOLOCK_SCRATCH 覆盖。不写死任何绝对路径。
    """
    env = os.environ.get("TOPOLOCK_SCRATCH")
    if env:
        return Path(env)
    shm = Path("/dev/shm")
    return shm if shm.is_dir() and os.access(shm, os.W_OK) else Path(tempfile.gettempdir())


def identify_frames(
    frames: Sequence[np.ndarray],
    *,
    ring: bool = True,
    search: str = "bottom_up",
    seed: int = 12345,
    memlen: int = DEFAULT_MEMLEN,
    max_stride: int | None = None,
    keep_dir: Path | None = None,
) -> list[FrameResult]:
    """批量判型：一次调用处理整个 chunk。

    frames: 每项 (n_beads, 3) 的 **unwrapped** 坐标。ring=True 时传 N 个
        **不重复**的 bead，闭合点由本函数补。各帧点数可以不同。
    search: "bottom_up" / "top_down" / "unsafe"。计划文档八节指明本体系
        （局部致密、外围松散）优先看 bottom_up。注意 KymoKnot 的默认**只有**
        bottom-up，它 README 里说"两者都是默认"是错的。
    memlen: 传给 -m。别用 KymoKnot 自己的默认值 1000（1.75 GB/进程）。
    max_stride: 传给 -s。None 用程序默认（N/50）。设 50 可以快 5 倍、
        结区边界差约 1%；设 -1 快 42 倍但定位失真，只在仅需结型时用。
    keep_dir: 给出时把工作目录留在该路径下便于排查，否则用完即删。

    一次不要喂太多帧：中途任一帧格式出错会让程序 abort，无法定位是哪一帧。
    """
    if search not in _SEARCH_FLAG:
        raise ValueError(f"unknown search: {search!r}, valid values are {sorted(_SEARCH_FLAG)}")

    exe = KYMOKNOT_RING_BIN if ring else KYMOKNOT_LINEAR_BIN
    if not exe.exists():
        raise FileNotFoundError(
            f"KymoKnot executable not found: {exe}\n"
            "run tools/setup_external.sh to fetch and build it"
        )

    frames = list(frames)
    if not frames:
        return []

    base = "traj.dat"
    if keep_dir is not None:
        keep_dir.mkdir(parents=True, exist_ok=True)
        workdir = keep_dir
    else:
        workdir = Path(tempfile.mkdtemp(prefix="kymo_", dir=_scratch_root()))

    try:
        with open(workdir / base, "w") as fh:
            _write_frames(fh, frames, ring)

        cmd = [str(exe), _SEARCH_FLAG[search], "-m", str(memlen), "-r", str(seed)]
        if max_stride is not None:
            cmd += ["-s", str(max_stride)]
        cmd.append(base)  # 文件名必须是最后一个参数

        proc = subprocess.run(
            cmd, cwd=workdir, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE
        )
        if proc.returncode != 0:
            # 格式错误走 abort()，退出码 134 + core dump，不是 exit(1)
            raise RuntimeError(
                f"KymoKnot failed (rc={proc.returncode}), command: {' '.join(cmd)}\n"
                f"working directory: {workdir}\n"
                f"stderr tail:\n{proc.stderr.decode(errors='replace')[-2000:]}"
            )

        out_path = workdir / f"{_SEARCH_PREFIX[search]}__{base}"
        results = _parse_output(out_path)
        if len(results) != len(frames):
            raise RuntimeError(
                f"KymoKnot returned {len(results)} frames but {len(frames)} were "
                f"given; working directory: {workdir}"
            )
        return results
    finally:
        if keep_dir is None:
            shutil.rmtree(workdir, ignore_errors=True)


def identify_ring(coords: np.ndarray, **kwargs) -> FrameResult:
    """对单个闭环构型判型并定位结区。

    coords: (n_beads, 3)，须 unwrapped，且传**不重复**的 bead（闭合点自动补）。
    单帧调用有约 0.03 s 的固定进程开销，批量分析请直接用 identify_frames。
    """
    kwargs.setdefault("ring", True)
    return identify_frames([coords], **kwargs)[0]


def identify_trajectory(
    frames: Sequence[np.ndarray],
    *,
    chunk_size: int = 500,
    **kwargs,
) -> list[FrameResult]:
    """对整条轨迹判型，按 chunk 切分调用。

    切分的意义是容错：某一帧的格式问题只会毁掉它所在的 chunk，报错信息能定位
    到区间。注意 KymoKnot 的 PRNG 流跨帧连续，**改变 chunk_size 会让结区边界
    有几个 bead 的抖动**（结型不变），所以 chunk_size 要跟着结果一起记录。

    返回的 FrameResult.index 已重编号为全局帧序号。
    """
    frames = list(frames)
    out: list[FrameResult] = []
    for lo in range(0, len(frames), chunk_size):
        part = identify_frames(frames[lo : lo + chunk_size], **kwargs)
        out.extend(
            FrameResult(index=lo + fr.index, knots=fr.knots) for fr in part
        )
    return out
