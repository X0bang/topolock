"""KMT（Koniaris–Muthukumar–Taylor）化简：在**不改变结型**的前提下砍掉链上的冗余 bead。

解决的问题
----------
判型的代价由**投影上的交叉数**决定，而交叉数由链的几何紧致度决定，不是由拓扑
复杂度决定。步骤 03 的实测（N=1000，`docs/07` A12）：

    phi=0     0.01 s/帧      phi=0.10   3.56 s/帧
    phi=0.05  0.05 s/帧      phi>=0.20  >90 s/帧，判不出来

最刺眼的一个例子：φ=0.30 的**对照跑**拓扑恒为 5_1（全硬核 WCA，不可能自穿），
但链被压成致密球之后单帧照样要 >90 s —— 算的全是与结型无关的局部缠绕。

算法
----
反复扫描：对每个 bead i，看它与左右邻居张成的三角形 (i-1, i, i+1) 是否被链上
**其他任何一段**穿过。没有被穿过，就说明可以把 bead i 沿着这个三角形"拉直"
到边 (i-1, i+1) 上而不与自身相交 —— 这是一次 ambient isotopy，**结型按定义不变**。
于是删掉 bead i。扫到一整轮都删不动为止。

平凡结会一路塌到三角形（3 个点）；真结塌到它的"本质交叉"骨架就停住。

⚠️ 排除哪些段
--------------
三角形的两条边 (i-1,i) 与 (i,i+1) 显然要排除。紧邻的两段 (i-2,i-1) 与 (i+1,i+2)
也排除：它们与三角形**共顶点**，Möller–Trumbore 会在那个顶点上报出一个交点，
那是假阳性，留着的话几乎每次删除都会被否掉。

代价是理论上放过了"紧邻段拐回来真的刺穿三角形"这种情形。在本项目的模型里它做不到
——键长约 1σ、排斥核也是 1σ，一个键拐不回来。但这条**不是证明，是模型相关的论证**，
所以本模块必须靠"化简前后结型逐帧一致"来实测验证，见 `lib/tests/test_kmt.py`。
"""

from __future__ import annotations

import numpy as np

__all__ = ["reduce_chain", "reduction_report"]


def _segments_hit_triangle(p0: np.ndarray, p1: np.ndarray,
                           v0: np.ndarray, v1: np.ndarray, v2: np.ndarray,
                           *, eps: float = 1e-12) -> np.ndarray:
    """一批线段 (p0->p1) 里，哪些与三角形 (v0,v1,v2) 相交。Möller–Trumbore。

    p0, p1 : (M, 3)      v0, v1, v2 : (3,)
    返回 (M,) 的 bool。
    """
    e1, e2 = v1 - v0, v2 - v0
    d = p1 - p0                                   # (M,3)
    h = np.cross(d, e2)                           # (M,3)
    a = h @ e1                                    # (M,)
    ok = np.abs(a) > eps                          # 线段与三角面平行 -> 不算相交
    f = np.where(ok, 1.0 / np.where(ok, a, 1.0), 0.0)
    s = p0 - v0
    u = f * (s * h).sum(-1)
    q = np.cross(s, e1)
    v = f * (d * q).sum(-1)
    t = f * (q @ e2)
    return ok & (u >= 0.0) & (v >= 0.0) & (u + v <= 1.0) & (t >= 0.0) & (t <= 1.0)


def reduce_chain(coords: np.ndarray, *, ring: bool = True, keep_min: int = 4,
                 max_passes: int = 200) -> np.ndarray:
    """把链化简到删不动为止，返回化简后的坐标 (M, 3)，M <= N。

    coords : (N, 3)，**必须已解周期性映射（unwrapped）且沿链顺序**——与喂
             KymoKnot / pythonknot 的要求完全一样。顺序错了化简出来的是另一条曲线。
    ring   : 闭环。开链目前不支持（步骤 03 全是环），传 False 会报错。
    keep_min : 保底点数。平凡结会一路塌到 3 个点，而判型程序对退化输入的行为
             没有保证，所以留一个下限。

    **结型不变是这个函数的全部价值**，性能是附带的。任何改动都要重跑
    `lib/tests/test_kmt.py` 的逐帧一致性检验。
    """
    if not ring:
        raise NotImplementedError(
            "only closed rings are supported; step 03 has no open chains and the "
            "end beads need a different rule (they have only one neighbour)"
        )
    pts = np.array(coords, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != 3:
        raise ValueError(f"coords must have shape (N, 3), got {pts.shape}")

    for _ in range(max_passes):
        removed = 0
        i = 0
        while i < len(pts):
            n = len(pts)
            if n <= keep_min:
                break
            a, b, c = pts[(i - 1) % n], pts[i], pts[(i + 1) % n]
            # 待测段：除掉三角形的两条边，以及与它共顶点的紧邻两段（见模块 docstring）
            excl = {(i - 2) % n, (i - 1) % n, i % n, (i + 1) % n}
            keep = np.setdiff1d(np.arange(n), np.fromiter(excl, dtype=np.int64),
                                assume_unique=False)
            if keep.size and _segments_hit_triangle(
                    pts[keep], pts[(keep + 1) % n], a, b, c).any():
                i += 1
                continue
            pts = np.delete(pts, i, axis=0)       # 这个 bead 可以被拉直掉
            removed += 1
            # 不推进 i：删除之后原来的 i+1 落到了 i 上，它也该被检查
        if removed == 0:
            break
    return pts


def reduction_report(coords: np.ndarray, **kwargs) -> dict:
    """化简一次并返回诊断信息，用于记录"这一帧被砍掉了多少"。"""
    out = reduce_chain(coords, **kwargs)
    n0 = len(coords)
    return {"n_before": n0, "n_after": len(out), "ratio": len(out) / n0,
            "coords": out}
