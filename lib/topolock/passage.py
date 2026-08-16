"""strand passage 事件的几何检测。

**这是全案唯一没有现成代码、且非平凡的部分。**

为什么需要它：计划文档三节把 P_create / P_remove 定义为「一次穿越之后」的条件
概率，所以必须能数出穿越事件本身。只看结型时间序列不够 —— 绝大多数穿越并不
改变整条链的结型，光看结型会把分母搞丢。

## 检测哪些键对（与 inputs/ff_nar2022.lam 的 pair_coeff 直接挂钩）

`pair_coeff * 4 soft` 因为 `*` 只展开成上三角，实际写的是 (1,4) (2,4) (3,4) (4,4)。
也就是说 **type 4 对 type 1 也是软的**，而链上 type 1 有 900 个、type 4 只有 50 个 ——
**穿越的主通道是 (1,4)：自由 DNA 穿过 topo 抓住的那一段**。

所以判据是「两条键里**至少有一条**落在 topo 段」，不是「两条都在」。只查段内
键对会把主通道整个漏掉。默认 `mode="any"` 就是这个语义。

## 算法：连续碰撞检测（CCD），不是单向扫掠面

把两帧之间的运动当作顶点线性插值，s ∈ [0,1] 是帧间时间。两条键在 s 时刻的端点

    A(s), B(s)   （键 i）        C(s), D(s)   （键 j）

发生穿越 <=> 存在 s 使两条线段真正相交。必要条件是四点共面：

    V(s) = ((B-A) x (D-C)) · (C-A) = 0

三个因子各自对 s 线性，所以 **V(s) 是 s 的三次多项式**。求出它在 [0,1] 内的根，
再逐根检验两线段此刻是否真的相交（重心参数 u, v 都落在 [0,1]）。

> ⚠️ 为什么不用计划文档里写的「键 j 穿过键 i 扫过的四边形」：那个做法**默认键 j
> 在帧间不动**，可 MD 里两条键都在动。它既会漏检（两条键相向运动、各自都没穿过
> 对方的扫掠面，但相对运动上确实交叉了），又会重复计数（i->j 和 j->i 两个方向
> 各报一次）。CCD 对 i / j 天然对称，没有这两个毛病。
>
> 扫掠四边形法作为**独立交叉校验**保留在 `segment_crosses_swept_quad`，可以用
> `method="quad"` 调用。两种方法在短轨迹上的计数应当接近；差得多说明取样太粗。

穿越的**符号**由 sign(V'(s*)) 给出 —— 键 j 是从键 i 的哪一侧穿到哪一侧。这是
Gauss 交叉符号，决定 ΔWr = ±2 的方向，步骤 04 判读手性时要用。

## 采样间隔必须标定

算法的前提是「一个取样间隔内至多发生一次穿越」。间隔太粗，两次穿越会被当成一次
（甚至互相抵消看不见）。用 步骤 01 标定 —— 检测到的穿越事件应与结型变化自洽
（每次结型变化必对应一次检测到的穿越；反之不必，因为多数穿越不改变结型）。
不自洽就加密取样。

对照检验：不放 topo 段（全链硬核 WCA）跑一遍，`mode="all"` 必须报 0 次穿越。
非零即为假阳性，说明间隔太粗或判定有 bug。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Sequence

import numpy as np

__all__ = [
    "Passage",
    "bond_pairs",
    "beads_to_bonds",
    "detect_passages",
    "detect_trajectory",
    "segment_crosses_swept_quad",
]

Mode = Literal["any", "both", "all"]


@dataclass(frozen=True)
class Passage:
    """一次穿越事件。

    i, j : 两条键的序号。**键 k 连接 bead k 与 bead (k+1) % n_beads**（闭环）。
           保证 i < j 之外没有别的顺序约定 —— 穿越本身对两条键是对称的。
    s    : 帧间时间分数 [0,1]，0 = 前一帧，1 = 后一帧。用来判断一个取样间隔里
           是不是挤了多次穿越（若干个 s 挨得很近就是取样太粗的信号）。
    sign : Gauss 交叉符号 ±1，等于 sign(V'(s))。决定 ΔWr 的方向。
    """

    i: int
    j: int
    s: float
    sign: int


# =============================================================================
# 键的选取
# =============================================================================


def beads_to_bonds(bead_ids, n_beads: int, *, ring: bool = True) -> np.ndarray:
    """bead 序号 -> 至少含一个该 bead 的键序号（升序去重）。

    键 k 连接 bead k 与 bead (k+1) % n_beads，所以 bead b 属于键 b 和键 b-1。
    闭环上按模绕回；开链上 bead 0 没有前一条键、bead n-1 没有后一条键。
    """
    b = np.unique(np.asarray(bead_ids, dtype=np.int64))
    if b.size and (b.min() < 0 or b.max() >= n_beads):
        raise ValueError(f"bead index out of range: expected [0, {n_beads}), got {b.min()}..{b.max()}")
    if ring:
        return np.unique(np.concatenate([b, (b - 1) % n_beads]))
    out = np.unique(np.concatenate([b, b - 1]))
    return out[(out >= 0) & (out < n_beads - 1)]


def bond_pairs(
    active_bonds,
    n_bonds: int,
    *,
    min_sep: int = 3,
    mode: Mode = "any",
    ring: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """生成待检测的键对 (i, j)，已按 min_sep 过滤，无重复、无自配对。

    mode:
        "any"   至少一条键在 active_bonds 里。**默认，对应 (1,4) 主通道。**
        "both"  两条键都在 active_bonds 里（只有段内互穿，会漏掉主通道）。
        "all"   全部键对，忽略 active_bonds。**对照检验用** —— 全硬核的跑必须报 0。

    min_sep 排除沿链靠得太近的键对，对应计划文档 2.4 节的「序列距离条件」n_local。
    相邻两条键共用一个 bead，几何上永远「相交」，所以 min_sep 至少要 2；默认 3。
    """
    if min_sep < 2:
        raise ValueError(f"min_sep must be at least 2 (adjacent bonds share a bead and always trigger a false positive), got {min_sep}")

    if mode == "all":
        i, j = np.triu_indices(n_bonds, k=1)
    elif mode == "both":
        ab = np.unique(np.asarray(active_bonds, dtype=np.int64))
        ii, jj = np.triu_indices(ab.size, k=1)
        i, j = ab[ii], ab[jj]
    elif mode == "any":
        ab = np.unique(np.asarray(active_bonds, dtype=np.int64))
        allb = np.arange(n_bonds, dtype=np.int64)
        i = np.repeat(ab, n_bonds)
        j = np.tile(allb, ab.size)
        # 两条都在 ab 里的对会出现两次（(x,y) 和 (y,x)），只留 x<y 那份；
        # j 不在 ab 里时 i>j 也要保留，否则这半边全丢。
        dup = np.isin(j, ab) & (j <= i)
        i, j = i[~dup], j[~dup]
    else:
        raise ValueError(f"unknown mode: {mode!r}, valid values are any / both / all")

    d = np.abs(i - j)
    if ring:
        d = np.minimum(d, n_bonds - d)
    keep = d >= min_sep
    return i[keep], j[keep]


# =============================================================================
# 底层几何
# =============================================================================


def _dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.einsum("ij,ij->i", a, b)


def _coplanar_cubic(
    ia0: np.ndarray, ib0: np.ndarray, ja0: np.ndarray, jb0: np.ndarray,
    ia1: np.ndarray, ib1: np.ndarray, ja1: np.ndarray, jb1: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """共面判据 V(s) = ((B-A) x (D-C))·(C-A) 的三次系数 (k0, k1, k2, k3)。

    V 是三次多项式，所以在 s = 0, 1/3, 2/3, 1 采四个值就能唯一定出系数
    （下面的组合就是均匀网格 h=1/3 上的 f, f', f''/2, f'''/6 差分公式）。
    比手工展开三个线性向量的叉积-点积可靠得多。
    """

    def V(s: float) -> np.ndarray:
        A = ia0 + s * (ia1 - ia0)
        B = ib0 + s * (ib1 - ib0)
        C = ja0 + s * (ja1 - ja0)
        D = jb0 + s * (jb1 - jb0)
        return _dot(np.cross(B - A, D - C), C - A)

    v0, v1, v2, v3 = V(0.0), V(1.0 / 3.0), V(2.0 / 3.0), V(1.0)
    k0 = v0
    k1 = (-11.0 * v0 + 18.0 * v1 - 9.0 * v2 + 2.0 * v3) / 2.0
    k2 = (2.0 * v0 - 5.0 * v1 + 4.0 * v2 - v3) * 4.5
    k3 = (-v0 + 3.0 * v1 - 3.0 * v2 + v3) * 4.5
    return k0, k1, k2, k3


def _poly(k0, k1, k2, k3, s):
    """Horner 求值，s 可以是标量或与 k 同形状的数组。"""
    return k0 + s * (k1 + s * (k2 + s * k3))


def _roots_in_unit(k0, k1, k2, k3, *, n_scan: int, n_bisect: int = 50):
    """求 V 在 [0,1] 内的变号根。返回 (pair_idx, s)，都是一维。

    做法：把 [0,1] 切成 n_scan 段扫变号，再对每个变号区间二分。全程向量化，
    不分支，所以不怕 k3 退化成 0（那时它自动按二次/一次处理）。

    只找**变号**根，重根（相切）会被漏掉 —— 那是掠过而非穿过，物理上本来
    就不该算一次穿越。三次最多三个根，n_scan 远大于 3 就够；真出现一个取样
    间隔里挤进多个根，说明取样太粗，标定环节会先报出来。
    """
    grid = np.linspace(0.0, 1.0, n_scan + 1)
    vals = _poly(k0[:, None], k1[:, None], k2[:, None], k3[:, None], grid)
    has = (vals[:, :-1] * vals[:, 1:]) < 0.0
    pi, bi = np.nonzero(has)
    if pi.size == 0:
        return pi, np.empty(0)

    a = grid[bi].copy()
    b = grid[bi + 1].copy()
    K0, K1, K2, K3 = k0[pi], k1[pi], k2[pi], k3[pi]
    fa = _poly(K0, K1, K2, K3, a)
    for _ in range(n_bisect):
        m = 0.5 * (a + b)
        fm = _poly(K0, K1, K2, K3, m)
        left = (fa * fm) <= 0.0
        b = np.where(left, m, b)
        a = np.where(left, a, m)
        fa = np.where(left, fa, fm)
    return pi, 0.5 * (a + b)


def _segments_meet(
    A: np.ndarray, B: np.ndarray, C: np.ndarray, D: np.ndarray, *, eps: float, tol: float
) -> np.ndarray:
    """四点已共面时，判两线段 AB 与 CD 是否相交。

    解 A + u(B-A) = C + v(D-C)：叉乘消元得
        u = ((p x w)·(r x w)) / |r x w|^2,  v = ((p x r)·(r x w)) / |r x w|^2
    其中 r = B-A, w = D-C, p = C-A。|r x w|^2 ~ 0 是两键平行，退化情形直接判否
    （平行的两条键相交是零测度事件，不是穿越）。
    """
    r, w, p = B - A, D - C, C - A
    rw = np.cross(r, w)
    den = _dot(rw, rw)
    ok = den > tol
    safe = np.where(ok, den, 1.0)
    u = _dot(np.cross(p, w), rw) / safe
    v = _dot(np.cross(p, r), rw) / safe
    return ok & (u >= -eps) & (u <= 1.0 + eps) & (v >= -eps) & (v <= 1.0 + eps)


def segment_crosses_swept_quad(
    p0: np.ndarray,
    p1: np.ndarray,
    q0_a: np.ndarray,
    q0_b: np.ndarray,
    q1_a: np.ndarray,
    q1_b: np.ndarray,
) -> bool:
    """判定线段 (p0, p1) 是否穿过另一键在两帧间扫过的曲面。

    p0, p1     : 被测线段的两端（**假定帧间不动**，这正是本法的近似所在）
    q0_a, q0_b : 参考键在前一帧的两端
    q1_a, q1_b : 参考键在后一帧的两端

    四边形 (q0_a, q0_b, q1_b, q1_a) 拆成两个三角形分别做线段-三角形相交
    （Möller–Trumbore）。

    **这是计划文档 2.4 节写的那个近似法，本模块只拿它做独立交叉校验**，
    默认检测走 CCD。写成标量、逐对调用，是为了可读性优先于速度 —— 它只在
    短轨迹的对拍里用。两法在同一段轨迹上的计数差得多，说明取样太粗。
    """
    tris = ((q0_a, q0_b, q1_b), (q0_a, q1_b, q1_a))
    d = np.asarray(p1, float) - np.asarray(p0, float)
    o = np.asarray(p0, float)
    for v0, v1, v2 in tris:
        v0, v1, v2 = np.asarray(v0, float), np.asarray(v1, float), np.asarray(v2, float)
        e1, e2 = v1 - v0, v2 - v0
        h = np.cross(d, e2)
        det = float(np.dot(e1, h))
        if abs(det) < 1e-14:  # 线段与三角面平行
            continue
        f = 1.0 / det
        sv = o - v0
        u = f * float(np.dot(sv, h))
        if u < 0.0 or u > 1.0:
            continue
        q = np.cross(sv, e1)
        vv = f * float(np.dot(d, q))
        if vv < 0.0 or u + vv > 1.0:
            continue
        t = f * float(np.dot(e2, q))
        if 0.0 <= t <= 1.0:
            return True
    return False


# =============================================================================
# 粗筛
# =============================================================================


def _sphere_candidates(
    lo: np.ndarray,
    hi: np.ndarray,
    active_bonds: np.ndarray,
    n_bonds: int,
    *,
    mode: Mode,
    min_sep: int,
    ring: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """用扫掠包围球做粗筛，返回候选键对 (i, j)，语义与 `bond_pairs` 完全一致。

    **只影响速度，不影响结果。** 包围球是包围盒的外接球，所以「包围盒相交」
    蕴含「包围球相交」—— 本函数产生的候选集必然是 `bond_pairs` 结果的超集
    与包围盒判据的交集，下游那道包围盒粗筛照跑，最终存活的对完全相同。

    为什么要它：`bond_pairs` 走的是**已展平的键对索引数组**，mode="any" 下有
    49569 对，`lo[i]` / `hi[j]` 这类花式索引每次要物化四个 (5e4, 3) 的临时数组
    （约 15 MB 内存流量），cProfile 显示它占掉 `detect_passages` 的绝大部分时间，
    而**存活对数通常是 0**。改成 (n_query, n_bonds) 的广播矩阵后只有约 1.2 MB
    流量，且 n_query 在 mode="any" 下只有 51（50 个 bead 的 topo 段对应的键数）。

    2026-08-12 实测（N=1000，seg_len=50，10 步间隔的真实帧对）：

        mode="any"   full 4.143 ms  ->  sphere 0.997 ms   （4.2x）
        mode="all"   full 53.99 ms  ->  sphere 18.95 ms   （2.8x）

    这件事不是微优化：进程内检测每 10 步跑一次，而 MD 本身 10 步只要 1.32 ms ——
    老路径下检测比 MD 贵 3 倍，换过来之后才是 0.76 倍。

    ⚠️ mode="all" 即使加速到 19 ms/次，10^7 步仍要 5.3 小时**只做检测**，
    所以对照跑不用它：见 driver 的 `topo_enabled=False`，那里用同样的 mode="any"
    与同一套名义段，检测器与生产跑逐字节同路径，只是力场全硬核。
    mode="all" 留给分析侧在抽样帧上做交叉校验。
    """
    ctr = 0.5 * (lo + hi)
    rad = 0.5 * np.linalg.norm(hi - lo, axis=1)          # 包围盒的外接球半径

    allb = np.arange(n_bonds, dtype=np.int64)
    if mode == "all":
        q = allb
    else:
        q = np.unique(np.asarray(active_bonds, dtype=np.int64))
    if q.size == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    part = q if mode == "both" else allb

    # (n_query, n_partner) 的球心距 vs 半径和。这是全函数唯一的大数组。
    # 半径和上留一点相对余量：两个包围盒**恰好角对角相切**时（键退化成一个点就会
    # 出现），d == r_a + r_b 在解析上成立，但一个 ULP 的舍入就会把它判到界外，
    # 于是这一对被粗筛丢掉而老路径留着 —— "只影响速度不影响结果"就不成立了。
    # 相切的那种交点是 V(s) 的重根，`_roots_in_unit` 只取变号根，本来也检不出穿越，
    # 所以这条余量不会引入假阳性，只是把等价性做成严格的。
    d = ctr[q][:, None, :] - ctr[part][None, :, :]
    lim = (rad[q][:, None] + rad[part][None, :]) ** 2
    close = np.einsum("qpk,qpk->qp", d, d) <= lim * (1.0 + 1e-12) + 1e-300
    qi, pj = np.nonzero(close)
    if qi.size == 0:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    i, j = q[qi], part[pj]

    # 去重与定序：逐条对齐 bond_pairs 的三个分支，不能只写一种
    if mode == "any":
        # 两条都在 active 里的对会出现两次，只留 i<j 那份；j 不在 active 里时
        # i>j 也要保留，否则这半边全丢。
        keep = ~(np.isin(j, q) & (j <= i))
    else:
        keep = i < j
    i, j = i[keep], j[keep]

    sep = np.abs(i - j)
    if ring:
        sep = np.minimum(sep, n_bonds - sep)
    keep = sep >= min_sep
    return i[keep], j[keep]


# =============================================================================
# 主入口
# =============================================================================


def detect_passages(
    frame_prev: np.ndarray,
    frame_curr: np.ndarray,
    *,
    active_ids=None,
    min_sep: int = 3,
    n_beads: int | None = None,
    ring: bool = True,
    mode: Mode = "any",
    method: Literal["ccd", "quad"] = "ccd",
    prefilter: Literal["sphere", "full"] = "sphere",
    n_scan: int = 16,
    eps: float = 1e-9,
    tol: float = 1e-18,
) -> list[Passage]:
    """返回两帧之间检测到的穿越事件。

    frame_*    : (n_beads, 3) 坐标，**必须已解周期性映射（unwrapped）**。
                 折叠过的坐标会造出跨盒子的假键，检测结果全错。
    active_ids : topo 软核段的 **bead** 序号（0-based，可跨接缝）。
                 mode="all" 时忽略；其余情况必须给。
    min_sep    : 沿链最小键间隔，排除链自身局部弯曲造成的假交叉。
    mode       : 见 bond_pairs。默认 "any" —— 只要一条键在 topo 段就查，
                 因为主通道是自由 DNA (type 1) 穿过 topo 段 (type 4)。
    method     : "ccd" 精确连续碰撞检测（默认）；"quad" 单向扫掠四边形近似，
                 只用于对拍，慢得多。
    prefilter  : 候选键对怎么生成。**只影响速度，不影响结果**（见
                 `_sphere_candidates`）。"sphere" 默认；"full" 是枚举全部键对的
                 老路径，留作对拍。进程内检测每 10 步跑一次，这一项决定成败：
                 实测 mode="any" 4.14 -> 1.00 ms，mode="all" 54.0 -> 19.0 ms。
    n_scan     : CCD 扫根的区间数。调大只在怀疑一个间隔里挤了多次穿越时有意义。

    返回按 (i, j) 升序排列的 Passage 列表。
    """
    p = np.asarray(frame_prev, dtype=float)
    c = np.asarray(frame_curr, dtype=float)
    if p.shape != c.shape or p.ndim != 2 or p.shape[1] != 3:
        raise ValueError(f"both frames must have shape (n_beads, 3), got {p.shape} and {c.shape}")
    n = int(n_beads) if n_beads is not None else p.shape[0]
    if p.shape[0] != n:
        raise ValueError(f"coordinates contain {p.shape[0]} beads but n_beads={n}")

    n_bonds = n if ring else n - 1
    if mode == "all":
        active_bonds = np.empty(0, dtype=np.int64)
    else:
        if active_ids is None:
            raise ValueError(f'mode={mode!r} requires active_ids (only mode="all" may omit it)')
        active_bonds = beads_to_bonds(active_ids, n, ring=ring)

    nxt = (np.arange(n_bonds) + 1) % n if ring else np.arange(n_bonds) + 1

    # --- 粗筛：两条键各自的扫掠包围盒不重叠就不可能相交 -----------------------
    # 包围盒**按键**算（n_bonds 个）再按 pair 索引。先给每个 pair 取 8 组坐标
    # 再 reduce 也能得到同样结果，但那要分配 8 个 (n_pairs, 3) 的大数组 ——
    # mode="any" 下 n_pairs ~ 5 万，实测那种写法慢 3 倍以上。
    lo = np.minimum.reduce([p[:n_bonds], p[nxt], c[:n_bonds], c[nxt]])
    hi = np.maximum.reduce([p[:n_bonds], p[nxt], c[:n_bonds], c[nxt]])

    # 候选键对。两条路径**结果完全相同**，差别只在生成候选集的开销：
    # "sphere" 先用包围球把 5 万对砍到个位数（见 _sphere_candidates），
    # "full" 是老路径（枚举全部键对），留作对拍基准。
    if prefilter == "sphere":
        i, j = _sphere_candidates(lo, hi, active_bonds, n_bonds,
                                  mode=mode, min_sep=min_sep, ring=ring)
    elif prefilter == "full":
        i, j = bond_pairs(active_bonds, n_bonds, min_sep=min_sep, mode=mode, ring=ring)
    else:
        raise ValueError(f"unknown prefilter: {prefilter!r}, valid values are sphere / full")
    if i.size == 0:
        return []

    near = np.all((lo[i] <= hi[j]) & (lo[j] <= hi[i]), axis=1)
    if not near.any():
        return []
    i, j = i[near], j[near]

    # 只给过了粗筛的键对取坐标：前一帧 a/b，后一帧 a/b
    ia0, ib0, ia1, ib1 = p[i], p[nxt[i]], c[i], c[nxt[i]]
    ja0, jb0, ja1, jb1 = p[j], p[nxt[j]], c[j], c[nxt[j]]

    if method == "quad":
        return _detect_quad(i, j, ia0, ib0, ia1, ib1, ja0, jb0, ja1, jb1)
    if method != "ccd":
        raise ValueError(f"unknown method: {method!r}, valid values are ccd / quad")

    # --- 精确 CCD ------------------------------------------------------------
    k0, k1, k2, k3 = _coplanar_cubic(ia0, ib0, ja0, jb0, ia1, ib1, ja1, jb1)
    pi, s = _roots_in_unit(k0, k1, k2, k3, n_scan=n_scan)
    if pi.size == 0:
        return []

    ss = s[:, None]
    A = ia0[pi] + ss * (ia1[pi] - ia0[pi])
    B = ib0[pi] + ss * (ib1[pi] - ib0[pi])
    C = ja0[pi] + ss * (ja1[pi] - ja0[pi])
    D = jb0[pi] + ss * (jb1[pi] - jb0[pi])
    hit = _segments_meet(A, B, C, D, eps=eps, tol=tol)
    if not hit.any():
        return []

    pi, s = pi[hit], s[hit]
    dv = k1[pi] + s * (2.0 * k2[pi] + 3.0 * s * k3[pi])
    sign = np.where(dv >= 0.0, 1, -1)

    out = [
        Passage(int(min(i[q], j[q])), int(max(i[q], j[q])), float(s[m]), int(sign[m]))
        for m, q in enumerate(pi)
    ]
    out.sort(key=lambda e: (e.i, e.j, e.s))
    return out


def _detect_quad(i, j, ia0, ib0, ia1, ib1, ja0, jb0, ja1, jb1) -> list[Passage]:
    """扫掠四边形法的逐对循环。双向都查再取并，尽量补偿它的不对称性。

    符号给不出来（这个近似里没有连续的 V(s)），一律记 0；s 也只能记 0.5 表示
    「区间内某处」。**因此它只能用来对计数，不能拿去算手性。**
    """
    out: list[Passage] = []
    for q in range(i.size):
        # 用后一帧的键 j 去撞键 i 的扫掠面；反过来再撞一次
        hit = segment_crosses_swept_quad(
            ja1[q], jb1[q], ia0[q], ib0[q], ia1[q], ib1[q]
        ) or segment_crosses_swept_quad(
            ia1[q], ib1[q], ja0[q], jb0[q], ja1[q], jb1[q]
        )
        if hit:
            out.append(Passage(int(min(i[q], j[q])), int(max(i[q], j[q])), 0.5, 0))
    out.sort(key=lambda e: (e.i, e.j))
    return out


def detect_trajectory(
    frames: Sequence[np.ndarray],
    *,
    active_ids=None,
    **kwargs,
) -> list[list[Passage]]:
    """对整条轨迹逐相邻帧检测，返回长度 len(frames)-1 的列表。

    active_ids 可以是：
        None            配 mode="all" 用
        一维数组         整条轨迹 topo 段不动（static 策略）
        长度 = len(frames) 的序列   每帧各自的 topo 段

    最后一种情况下，区间 (t-1, t) 用**两帧 active 段的并集** —— 段可能正好在
    这个区间里跳走了，穿越是在跳之前发生的，只用其中一帧会漏。
    """
    frames = list(frames)
    if len(frames) < 2:
        return []

    per_frame = (
        active_ids is not None
        and not isinstance(active_ids, np.ndarray)
        and len(active_ids) == len(frames)
        and np.ndim(active_ids[0]) == 1
    )

    out: list[list[Passage]] = []
    for t in range(1, len(frames)):
        if per_frame:
            act = np.unique(np.concatenate([
                np.asarray(active_ids[t - 1]), np.asarray(active_ids[t])
            ]))
        else:
            act = active_ids
        out.append(detect_passages(frames[t - 1], frames[t], active_ids=act, **kwargs))
    return out
