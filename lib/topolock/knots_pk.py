"""pythonknot 封装：结型判定的**第二个独立实现**，用于与 knots.py 交叉验证。

来源：https://github.com/yjianzhu/pythonknot （组内，`pip install pythonknot`）

为什么单独一个模块，而不是并进 knots.py
--------------------------------------
两者是**独立实现**，这正是它们放在一起的全部价值 —— 不同语言、不同符号计算库、
不同闭合方案、不同结区搜索方向、不同查表。共用代码路径会让"两边一致"这件事
失去信息量。所以这里一行也不复用 knots.py，只在最后把**标签**归一化到同一套
词汇表上，好让上层能逐帧比对。

与 KymoKnot（knots.py）的实质差别
--------------------------------
                    KymoKnot                     pythonknot
    不变量          Alexander 在 t=-1, -2 两点    完整 Alexander 多项式 Δ(t)
                    求值 -> (adet1, adet2)
    查表            893 条，键是数对              251 条多项式（= Rolfsen 表到
                                                  10 交叉的全部素结）
    开链闭合        最小干扰闭合                  凸包端点闭合，退化时直线连首尾
    结区搜索        bottom-up                     二分收缩（**top-down**）
    调用            CLI 子进程 + 临时文件         进程内，numpy 直接进出
    未命中          落到最近的素结，**静默错标**  返回空串（本模块转成 NOTFOUND）

两条**必须记住**的后果：

1. **`knot_size` 是 top-down**，与计划文档八节要求的 bottom-up 相反。源码里还留着
   一段专门补救 top-down 已知失效的补丁（截出的开链子段自己成结，把非结核的部分
   也算进结核）。所以本模块**默认不提供结区定位**；真要用必须显式调
   `knot_sizes()` 并在结果里标注方法。`knot_type` 不受此影响。
2. **拿不到多项式或行列式数值**，Python API 只返回字符串标签。所以本项目"一律以
   (adet1, adet2) 数值对为准"那条规矩在这一侧用不上 —— 这边的对应判据是
   "标签是不是 NOTFOUND"。好在它未命中时是**显式的空**，不像 KymoKnot 会给出
   一个自信的错标签。

两者都用 Alexander 不变量，所以**同样区分不了左右手三叶结**。手性仍然只能用结区
平均 writhe 的符号做代理量。两边一致 ≠ 手性正确。

可选依赖
--------
pythonknot 只装在 md_analysis 环境（分析侧）。lammps 环境没有它，所以 import 是
**软失败** —— 本模块可以被任何环境 import，用之前调 `available()` 判断。

线程数
------
`threads` 默认 **1**。本项目的并行形态是"单核一个副本 × N 并发"，副本级已经吃满
CPU，再叠 rayon 线程只会互相抢核。只有单独跑一次性分析时才值得调大。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np

__all__ = [
    "available",
    "version",
    "UNKNOT_LABEL",
    "knot_types",
    "knot_sizes",
    "SizeResult",
    "is_unresolved",
    "factor_composite",
    "prime_table",
]

# pythonknot 对未打结返回的原始标签是 "1"（多项式 Δ(t) = 1 的表项名）。
# knots.py / KymoKnot 那边用的是 "UN"。统一到 KymoKnot 的词汇表，因为项目里
# 已有的 knot_series.tsv 和 knot_decay.py 都按 "UN" 写死了。
_RAW_UNKNOT = "1"
UNKNOT_LABEL = "UN"


def _import():
    try:
        import pythonknot.alexander_poly as _ap  # noqa: PLC0415
    except ImportError as exc:  # pragma: no cover - 取决于环境
        raise ImportError(
            "pythonknot 未安装。它只装在分析环境：\n"
            "    ~/miniforge3/envs/md_analysis/bin/pip install pythonknot\n"
            "lammps 环境里没有它是正常的 —— 判型属于分析侧。"
        ) from exc
    return _ap


def available() -> bool:
    """当前解释器里能不能用 pythonknot。用它决定要不要跑第二判据。"""
    try:
        _import()
    except ImportError:
        return False
    return True


def version() -> str:
    """已安装的 pythonknot 版本。**必须跟结果一起记录** —— 判型结果依赖于
    wheel 里打包的那份 Alexander 表，而 Rust 后端源码不公开（.gitmodules 指向
    上游作者机器上的本地路径），我们无法从源码复原某个版本的行为。
    """
    try:
        from importlib.metadata import version as _v  # noqa: PLC0415

        return _v("pythonknot")
    except Exception:  # pragma: no cover
        return "unknown"


def _as_batch(frames, *, n_beads: int | None = None) -> np.ndarray:
    """把各种形状的输入统一成 C 连续的 float64 `(F, N, 3)`。

    pythonknot 的 Rust 后端按 float64 读缓冲区，非连续或 float32 的数组要么
    报错要么读到垃圾，所以这里统一 `ascontiguousarray`，不做"如果已经对了就
    跳过"的优化 —— numpy 本来就会在无需复制时直接返回原数组。
    """
    if isinstance(frames, np.ndarray) and frames.ndim == 3:
        arr = frames
    elif isinstance(frames, np.ndarray) and frames.ndim == 2:
        arr = frames[None, ...]
    else:
        arr = np.asarray(list(frames))
        if arr.ndim == 2:
            arr = arr[None, ...]

    if arr.ndim != 3 or arr.shape[-1] != 3:
        raise ValueError(f"需要 (F, N, 3) 或 (N, 3)，收到 {arr.shape}")
    if n_beads is not None and arr.shape[1] != n_beads:
        raise ValueError(f"每帧应有 {n_beads} 个 bead，收到 {arr.shape[1]}")
    return np.ascontiguousarray(arr, dtype=np.float64)


PANIC_LABEL = "PANIC"


def _call_resilient(fn, arr: np.ndarray, *, chunk_floor: int = 1):
    """调用 Rust 后端；某些帧会让它 **panic**，用二分把这些帧隔离出来。

    ⚠️ **这是上游的 bug，不是我们的**。稠密 confinement 下会出现极复杂的结，
    实测 `pythonknot` 的 Rust 后端在这些构型上抛
    `PanicException: non-exact polynomial division at degree 633`
    （`src/polynomial.rs:117`）。2026-08-12 在 03 的 φ=0.30 批次上首次遇到。

    要命的是 `pyo3_runtime.PanicException` **继承自 BaseException 而不是
    Exception**，普通的 `except Exception` 拦不住，一帧炸掉就把整个分析进程带走。

    做法：整批先试；panic 就对半拆开分别再试，一直拆到单帧，把真正有问题的那几帧
    标成 `PANIC_LABEL`。这样代价只跟坏帧数成正比，不是整批退化成逐帧。
    **坏帧一律丢弃，绝不猜**——猜成 unknot 会系统性抬高 P_remove。
    """
    try:
        return list(fn(arr))
    except (KeyboardInterrupt, SystemExit):
        raise
    except BaseException as exc:                     # noqa: BLE001  PanicException 在这里
        if type(exc).__name__ != "PanicException":
            raise
        if len(arr) <= chunk_floor:
            return [PANIC_LABEL] * len(arr)
    mid = len(arr) // 2
    return (_call_resilient(fn, arr[:mid], chunk_floor=chunk_floor)
            + _call_resilient(fn, arr[mid:], chunk_floor=chunk_floor))


def is_unresolved(label: str) -> bool:
    """这个标签是不是"查表没命中，原样吐出来的 Alexander 多项式"。

    素结名形如 `3_1` / `10_132`，绝不含 `t`；多项式必然含 `t`。判据就这么简单。

    **未命中不是失败，是本项目最想要的信号**：合成结的 Δ 是各分量之积，不在
    素结表里，所以一定落到这条分支。KymoKnot 遇到同一帧会给出一个自信的错标签
    （3_1#3_1 报成 8_20），而这里给的是原始多项式 —— 可以直接拿去做因式分解，
    见 `factor_composite()`。
    """
    return "t" in label


def _normalize(labels: Iterable[str]) -> list[str]:
    """原始标签 -> 项目词汇表。

    ⚠️ 这里刻意**不**把未命中的多项式替换成某个占位符。仓库里那份 C++ 源码在
    未命中时是 `cout` 打印一行然后返回空串，但 wheel 里跑的 Rust 后端**行为不同**
    —— 它把多项式当标签返回。实测：合成结 3_1#5_1 的帧返回
    `1-2*t+3*t^2-3*t^3+3*t^4-2*t^5+t^6`，正是 Δ(3_1)·Δ(5_1)。
    多项式比任何占位符都有用，原样留着。
    """
    out = []
    for s in labels:
        s = (s or "").strip()
        out.append(UNKNOT_LABEL if s == _RAW_UNKNOT else s)
    return out


# --- Alexander 多项式的解析与因式分解 --------------------------------------
#
# 只在未命中时用得上，所以表是懒加载的。

_TABLE_CACHE: dict[str, tuple[int, ...]] | None = None


def _parse_poly(s: str) -> tuple[int, ...]:
    """`"1-2*t+3*t^2"` -> `(1, -2, 3)`，低次在前。"""
    import re  # noqa: PLC0415

    co: dict[int, int] = {}
    for term in s.replace("-", "+-").strip("+").split("+"):
        term = term.strip()
        if not term:
            continue
        m = re.fullmatch(r"(-?\d*)\*?t\^?(\d*)", term)
        if m:
            c = m.group(1)
            coef = -1 if c == "-" else (1 if c == "" else int(c))
            power = int(m.group(2)) if m.group(2) else 1
        else:
            coef, power = int(term), 0
        co[power] = co.get(power, 0) + coef
    n = max(co) if co else 0
    return tuple(co.get(i, 0) for i in range(n + 1))


def _canon(p: Sequence[int]) -> tuple[int, ...]:
    """Alexander 多项式只定义到 ±t^k 的相差，所以要归一化才能比较。

    去掉首尾的零，再把符号定到首项为正。
    """
    q = list(p)
    while q and q[0] == 0:
        q.pop(0)
    while q and q[-1] == 0:
        q.pop()
    if q and q[0] < 0:
        q = [-c for c in q]
    return tuple(q)


def _mul(a: Sequence[int], b: Sequence[int]) -> tuple[int, ...]:
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return tuple(r)


def prime_table() -> dict[str, tuple[int, ...]]:
    """pythonknot 实际使用的那份素结表，解析成 {结名: 归一化系数}。

    表的位置由环境变量 `PYTHONKNOT_ALEXANDER_TABLE` 决定（包在 import 时会把它
    指向 wheel 里打包的那份）。所以这里读到的**就是判型时用的同一张表**，
    不是我们另外找来的一份 —— 这一点对因式分解的可信度是必要的。
    """
    global _TABLE_CACHE
    if _TABLE_CACHE is not None:
        return _TABLE_CACHE
    import os  # noqa: PLC0415

    _import()  # 触发包的 __init__，它负责设好环境变量
    path = os.environ.get("PYTHONKNOT_ALEXANDER_TABLE")
    if not path:
        raise RuntimeError("PYTHONKNOT_ALEXANDER_TABLE 未设置，无法定位素结表")
    table: dict[str, tuple[int, ...]] = {}
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 2:
                continue
            table[parts[0]] = _canon(_parse_poly(parts[1]))
    _TABLE_CACHE = table
    return table


def factor_composite(label: str, *, max_factors: int = 2) -> list[tuple[str, ...]]:
    """把未命中的多项式分解成素结 Alexander 多项式的乘积。

    返回所有能凑出该多项式的素结组合（每个组合是结名的元组，已排序去重）。
    空列表 = 表里的素结两两（或至多 max_factors 个）相乘都凑不出来。

    ⚠️ **分解不唯一，这是 Alexander 不变量本身的性质，不是实现缺陷。**
    实测例子：3_1#5_1 的多项式同时也等于 Δ(3_1)·Δ(10_132) —— 因为 10_132 与 5_1
    的 Alexander 多项式恰好相同（一个著名的巧合）。所以本函数返回的是**候选集**，
    最终判读要结合体系背景（比如初始构型是 5_1、正在退化，那 3_1#5_1 远比
    3_1#10_132 合理）。

    max_factors=2 覆盖本项目会遇到的情形（单条链上同时出现三个以上素结分量
    的概率极低）。要更深就调大，但组合数按 C(250, k) 涨。
    """
    if not is_unresolved(label):
        return []
    target = _canon(_parse_poly(label))
    table = {k: v for k, v in prime_table().items() if k != _RAW_UNKNOT}

    from itertools import combinations_with_replacement  # noqa: PLC0415

    hits: list[tuple[str, ...]] = []
    for k in range(2, max_factors + 1):
        for combo in combinations_with_replacement(sorted(table), k):
            prod: tuple[int, ...] = (1,)
            for name in combo:
                prod = _mul(prod, table[name])
            if _canon(prod) == target:
                hits.append(combo)
    return hits


def knot_types(
    frames,
    *,
    ring: bool = True,
    threads: int = 1,
    n_beads: int | None = None,
) -> list[str]:
    """逐帧结型标签，已归一化（unknot -> "UN"，查表未命中 -> "NOTFOUND"）。

    frames: `(F, N, 3)` / `(N, 3)` 数组，或每帧 `(N, 3)` 的序列。

    ⚠️ 坐标必须是 **unwrapped** 且**沿链顺序**，跟喂 KymoKnot 的要求完全一样：
    折叠坐标会造出跨盒子的假 bond，拓扑全错，而且不报错。

    ⚠️ ring **不要**重复首点。pythonknot 内部自己 append `points[0]` 闭合
    （见上游 `get_knottype_ring_faster`）。KymoKnot 那边需要手动重复 ——
    两边约定不同，这是最容易搬错的一处。
    """
    ap = _import()
    arr = _as_batch(frames, n_beads=n_beads)
    raw = _call_resilient(
        lambda a: ap.knot_type(
            a, chain_type="ring" if ring else "open",
            threads=(threads if threads > 1 else None),
        ),
        arr,
    )
    return _normalize(raw)


@dataclass(frozen=True)
class SizeResult:
    """一帧的结型 + 结区。

    method 恒为 "top_down_bisect" —— 显式带上，是为了让结果落盘后仍然看得出
    它不是 bottom-up 得来的，别跟 knots.py 的结区混在一张表里比。
    """

    label: str
    span: tuple[int, ...]
    method: str = "top_down_bisect"


def knot_sizes(
    frames,
    *,
    ring: bool = True,
    threads: int = 1,
    n_beads: int | None = None,
) -> list[SizeResult]:
    """结型 + 结区定位。

    ⚠️ **搜索方向是二分收缩（top-down），与计划文档八节要求的 bottom-up 相反。**
    上游源码里留着一段专门补救 top-down 已知失效的补丁，注释写的是
    "开链会产生 knot，将原本不是 knotcore 的部分也能看成是 knotcore"，
    正是文档点名 bottom-up 的那个失效模式。

    所以：**结区定位的生产结论以 knots.py（KymoKnot bottom-up）为准**，这个函数
    只用来做方法学比对。要拿它的结区写进结果，必须先跟 KymoKnot 逐帧比过并说明。
    """
    ap = _import()
    arr = _as_batch(frames, n_beads=n_beads)
    labels, spans = ap.knot_size(
        arr, chain_type="ring" if ring else "open", threads=(threads if threads > 1 else None)
    )
    return [
        SizeResult(label=lab, span=tuple(int(x) for x in sp))
        for lab, sp in zip(_normalize(labels), spans)
    ]
