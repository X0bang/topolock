#!/usr/bin/env python3
"""kmt.py 的自检 —— 化简必须**不改变结型**，这是它全部的价值。

分两层：

1. **几何不变量**（纯 numpy，两个环境都能跑）：输出是输入点的子序列、平凡结塌到
   最小、真结塌不下去、化简后自身不相交。
2. **结型一致性**（需要分析环境的 pythonknot）：合成构型化简前后判型必须相同。
   没装 pythonknot 时这一层自动跳过并说明。

真实轨迹上的检验不在这里（`lib/tests/` 不依赖 gitignore 的 `outfile/`）：
2026-08-13 在 `03-H1-density/outfile/B-tier/` 的 793 帧上做过，**100% 一致**。

用法：

    ~/miniforge3/envs/md_analysis/bin/python lib/tests/test_kmt.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

_LIB = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_LIB))

from topolock.kmt import _segments_hit_triangle, reduce_chain  # noqa: E402

_FAILED: list[str] = []
_PASSED = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global _PASSED
    if cond:
        _PASSED += 1
    else:
        _FAILED.append(f"{name}" + (f" -- {detail}" if detail else ""))


# =============================================================================
# 构型
# =============================================================================


def circle(n=200, r=5.0):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.stack([r * np.cos(t), r * np.sin(t), np.zeros(n)], axis=1)


def trefoil(n=400):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.stack([np.sin(t) + 2 * np.sin(2 * t),
                     np.cos(t) - 2 * np.cos(2 * t),
                     -np.sin(3 * t)], axis=1)


def knot_5_1(n=500):
    """(2,5) 环面结 = 5_1。

    ⚠️ 写成 `r = 2 + cos(2.5 t)`, `z = sin(2.5 t)`, t in [0, 2pi) 是**错的**——
    半整数频率让曲线走一圈回不到起点，闭合处硬接一刀，结果是个平凡结。
    这版用 (p,q) 环面结的标准闭合形式，两个频率都是整数，周期都是 2pi。
    """
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    r = 2.0 + np.cos(5.0 * t)
    return np.stack([r * np.cos(2.0 * t), r * np.sin(2.0 * t),
                     -np.sin(5.0 * t)], axis=1)


# =============================================================================
# 底层几何：线段-三角形相交
# =============================================================================

_TRI = (np.array([0.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]))

# 竖直穿过三角形内部
check("01 a segment through the interior hits",
      bool(_segments_hit_triangle(np.array([[0.25, 0.25, -1.0]]),
                                  np.array([[0.25, 0.25, 1.0]]), *_TRI)[0]))
# 从三角形外侧穿过同一平面
check("02 a segment through the same plane but outside misses",
      not bool(_segments_hit_triangle(np.array([[2.0, 2.0, -1.0]]),
                                      np.array([[2.0, 2.0, 1.0]]), *_TRI)[0]))
# 够不着（线段在三角形上方，没跨过平面）
check("03 a segment that stops short misses",
      not bool(_segments_hit_triangle(np.array([[0.25, 0.25, 1.0]]),
                                      np.array([[0.25, 0.25, 2.0]]), *_TRI)[0]))
# 与三角面共面 -> 判否（零测度，不算穿过）
check("04 a coplanar segment is not counted",
      not bool(_segments_hit_triangle(np.array([[-1.0, 0.25, 0.0]]),
                                      np.array([[2.0, 0.25, 0.0]]), *_TRI)[0]))


# =============================================================================
# 化简的几何性质
# =============================================================================

_c = circle()
_r = reduce_chain(_c)
check("05 the unknot collapses to the floor", len(_r) <= 5, f"{len(_r)} beads")

_t = trefoil()
_rt = reduce_chain(_t)
check("06 the trefoil does not collapse to the floor", len(_rt) >= 6, f"{len(_rt)}")
check("07 the trefoil still shrinks a lot", len(_rt) < 0.1 * len(_t), f"{len(_rt)}")

# 合成构型必须是**闭合**的：首尾点的间距要和别的键长同量级，
# 否则闭合处那一刀会悄悄改变结型（上一版的 5_1 就栽在这里）。
for _nm, _cv in (("circle", circle()), ("trefoil", trefoil()), ("5_1", knot_5_1())):
    _b = np.linalg.norm(np.diff(np.vstack([_cv, _cv[:1]]), axis=0), axis=1)
    check(f"08a.{_nm} the synthetic curve actually closes",
          _b[-1] < 3 * np.median(_b[:-1]), f"closing gap {_b[-1]:.3f} vs median {np.median(_b[:-1]):.3f}")

_k5 = knot_5_1()
_r5 = reduce_chain(_k5)
check("08 a 5_1 keeps more beads than a trefoil", len(_r5) >= len(_rt),
      f"5_1 -> {len(_r5)}, 3_1 -> {len(_rt)}")

# 输出必须是输入点的**子序列**（化简只删点，不动点）
def is_subsequence(small, big) -> bool:
    j = 0
    for p in big:
        if j < len(small) and np.allclose(small[j], p):
            j += 1
    return j == len(small)

check("09 the output is a subsequence of the input (points are removed, never moved)",
      is_subsequence(_rt, _t))

# 幂等：再化简一次不该再删掉点
check("10 reduction is idempotent", len(reduce_chain(_rt)) == len(_rt),
      f"{len(_rt)} -> {len(reduce_chain(_rt))}")

# 刚体变换不改变化简结果的点数
_rot = np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)))[0]
check("11 reduction is invariant under rigid motion",
      len(reduce_chain(_t @ _rot.T + np.array([7.0, -2.0, 3.0]))) == len(_rt))

# 开链目前不支持，必须显式报错而不是默默按环处理
try:
    reduce_chain(_c, ring=False)
    check("12 open chains raise instead of being silently treated as rings", False)
except NotImplementedError:
    check("12 open chains raise instead of being silently treated as rings", True)

check("13 keep_min is respected", len(reduce_chain(_c, keep_min=20)) >= 20,
      str(len(reduce_chain(_c, keep_min=20))))


# =============================================================================
# 结型一致性（需要 pythonknot）
# =============================================================================

try:
    from topolock import knots_pk  # noqa: E402

    _have_pk = knots_pk.available()
except Exception:                                     # noqa: BLE001
    _have_pk = False

if _have_pk:
    rng = np.random.default_rng(7)
    n_same = n_tot = 0
    for name, base in (("circle", circle(300)), ("trefoil", trefoil(300)),
                       ("5_1", knot_5_1(300))):
        for k in range(4):
            # 加噪声制造"缠得更乱但拓扑不变"的构型，正是 KMT 该处理的情形
            c = base + rng.normal(scale=0.02 * (k + 1), size=base.shape)
            a = knots_pk.knot_types([c], ring=True)[0]
            b = knots_pk.knot_types([reduce_chain(c)], ring=True)[0]
            n_tot += 1
            n_same += int(a == b)
            check(f"14.{name}.{k} knot type survives reduction", a == b, f"{a} vs {b}")
    check("15 the consistency check actually ran", n_tot > 0 and n_same == n_tot,
          f"{n_same}/{n_tot}")
else:
    print("note: pythonknot not available in this interpreter -- the knot-type "
          "consistency layer was skipped (it needs the analysis env)", file=sys.stderr)


# =============================================================================
if __name__ == "__main__":
    total = _PASSED + len(_FAILED)
    if _FAILED:
        print(f"FAILED: {len(_FAILED)}/{total}")
        for f in _FAILED:
            print(f"  x {f}")
        sys.exit(1)
    print(f"kmt.py self-check passed: {_PASSED}/{total}")
