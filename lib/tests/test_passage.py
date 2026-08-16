#!/usr/bin/env python3
"""passage.py 的几何自检 —— 一批答案已知的最小构型。

这些用例的存在理由：计划文档给的「扫掠曲面」判据读起来完全合理，实际在 MD 轨迹上
会系统性多报（见 docs/07 的 A10）。**几何判据必须先在已知答案的构型上验一遍**，
不能靠"看着对"。

真实轨迹上的两项检验（零假阳性、与结型变化自洽）需要跑 MD，不在这里，见
docs/05 的 §2.5–2.7。

用法（任意目录下都能跑，路径从脚本自身位置推导）：

    ~/miniforge3/envs/lammps/bin/python lib/tests/test_passage.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

# 路径从脚本自身位置推导：lib/tests/ -> lib/
_LIB = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_LIB))

from topolock.passage import (  # noqa: E402
    beads_to_bonds,
    bond_pairs,
    detect_passages,
)

_FAILED: list[str] = []
_PASSED = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global _PASSED
    if cond:
        _PASSED += 1
    else:
        _FAILED.append(f"{name}" + (f" -- {detail}" if detail else ""))


# =============================================================================
# 构型工具
# =============================================================================
#
# 用 4 个 bead 的**开链**：bead 0-1 是键 0，bead 2-3 是键 2（键 1 连接 bead 1 与
# bead 2，是构造上的副产物）。min_sep=2 时唯一的候选键对就是 (0, 2)，
# 于是"检出几次"直接反映被测的那一对，没有别的干扰。


def frame(a0, a1, b0, b1) -> np.ndarray:
    """键 0 = a0—a1，键 2 = b0—b1。"""
    return np.array([a0, a1, b0, b1], dtype=float)


def detect(f_prev, f_curr, **kw):
    kw.setdefault("min_sep", 2)
    kw.setdefault("ring", False)
    kw.setdefault("mode", "all")
    return detect_passages(f_prev, f_curr, **kw)


# 键 0：沿 x 轴、跨过原点、始终不动
A0, A1 = (-1.0, 0.0, 0.0), (1.0, 0.0, 0.0)


def bar_at(z, *, x=0.0, along_y=True):
    """键 2：沿 y 轴的一根横杆，位于高度 z、横向偏移 x。"""
    if along_y:
        return (x, -1.0, z), (x, 1.0, z)
    return (-1.0, x, z), (1.0, x, z)


# =============================================================================
# 一组：干净的穿越 / 不穿越
# =============================================================================

# 1. 自上而下穿过 —— 必须恰好 1 次
ev = detect(frame(A0, A1, *bar_at(+1.0)), frame(A0, A1, *bar_at(-1.0)))
check("1 forward crossing = 1", len(ev) == 1, f"得到 {len(ev)}")
check("1 bond pair is (0,2)", len(ev) == 1 and (ev[0].i, ev[0].j) == (0, 2))
check("1 s near the midpoint", len(ev) == 1 and abs(ev[0].s - 0.5) < 1e-6, f"s={ev[0].s if ev else None}")

# 2. 自下而上穿过 —— 次数相同，符号相反
ev2 = detect(frame(A0, A1, *bar_at(-1.0)), frame(A0, A1, *bar_at(+1.0)))
check("2 reverse crossing = 1", len(ev2) == 1, f"得到 {len(ev2)}")
check("2 sign opposite to forward", len(ev) == 1 and len(ev2) == 1 and ev[0].sign == -ev2[0].sign,
      f"{ev[0].sign if ev else None} vs {ev2[0].sign if ev2 else None}")

# 3. 没穿到底（停在同侧）—— 0 次
check("3 no crossing = 0",
      len(detect(frame(A0, A1, *bar_at(+1.0)), frame(A0, A1, *bar_at(+0.2)))) == 0)

# 4. 穿过去又穿回来（同一间隔内两次）—— 净效果 0，正是采样间隔必须标定的原因
check("4 out and back = 0 (missed by design, not a bug)",
      len(detect(frame(A0, A1, *bar_at(+1.0)), frame(A0, A1, *bar_at(+1.0)))) == 0)

# 5. 逼近到差一点点但没穿透（z = +1e-6）—— 0 次；反过来穿透 1e-6 —— 1 次。
#    这一对确认判据卡在"有没有真的换边"，而不是"离得近不近"。
check("5a approach without crossing = 0",
      len(detect(frame(A0, A1, *bar_at(+1.0)), frame(A0, A1, *bar_at(+1e-6)))) == 0)
check("5b just crossing = 1",
      len(detect(frame(A0, A1, *bar_at(+1.0)), frame(A0, A1, *bar_at(-1e-6)))) == 1)

# 5c. 边界约定：根落在 s=1（末帧恰好共面且相交）算在**本**区间。
#     这是零测度构型，真实 MD 浮点坐标下不会命中；写在这里是为了把约定固定下来，
#     免得将来有人改根扫描的边界处理时无声地改掉计数语义。
_edge = detect(frame(A0, A1, *bar_at(+1.0)), frame(A0, A1, *bar_at(0.0)))
check("5c coplanar on the last frame counts in this interval", len(_edge) == 1 and _edge[0].s > 0.999,
      f"得到 {[(e.s) for e in _edge]}")

# =============================================================================
# 二组：共面但线段不相交 —— 只解三次方程会假阳性，必须再验重心坐标
# =============================================================================

# 6. 横杆整体平移到 x=5，仍然穿过 z=0 平面，但离键 0 很远
check("6 coplanar but segments disjoint = 0",
      len(detect(frame(A0, A1, *bar_at(+1.0, x=5.0)),
                 frame(A0, A1, *bar_at(-1.0, x=5.0)))) == 0)

# 7. 恰好擦过键 0 的端点外侧（x=1.05，键 0 只到 x=1）
check("7 grazing outside the endpoint = 0",
      len(detect(frame(A0, A1, *bar_at(+1.0, x=1.05)),
                 frame(A0, A1, *bar_at(-1.0, x=1.05)))) == 0)

# 8. 端点内侧（x=0.95）必须照常检出 —— 证明上一条不是"整体失灵"
check("8 grazing inside the endpoint = 1",
      len(detect(frame(A0, A1, *bar_at(+1.0, x=0.95)),
                 frame(A0, A1, *bar_at(-1.0, x=0.95)))) == 1)

# 9. 两根杆平行（都沿 x）—— 叉积退化，三次方程恒为 0，不能报穿越
check("9 degenerate parallel rods = 0",
      len(detect(frame(A0, A1, *bar_at(+1.0, along_y=False)),
                 frame(A0, A1, *bar_at(-1.0, along_y=False)))) == 0)

# =============================================================================
# 三组：两条键**同时**运动 —— 扫掠曲面法在这里会错
# =============================================================================

# 10. 相向运动，在中途相遇：键 0 抬到 z=+0.5，横杆降到 z=-0.5，两者交换上下关系
up_a0, up_a1 = (-1.0, 0.0, 1.0), (1.0, 0.0, 1.0)
ev10 = detect(frame(A0, A1, *bar_at(+2.0)), frame(up_a0, up_a1, *bar_at(-2.0)))
check("10 both bonds moving toward each other = 1", len(ev10) == 1, f"得到 {len(ev10)}")
check("10 s within (0,1)", len(ev10) == 1 and 0.0 < ev10[0].s < 1.0)

# 11. 同向等速运动（相对位置不变）—— 0 次
sh_a0, sh_a1 = (-1.0, 0.0, 3.0), (1.0, 0.0, 3.0)
check("11 both bonds translating together = 0",
      len(detect(frame(A0, A1, *bar_at(+2.0)), frame(sh_a0, sh_a1, *bar_at(+5.0)))) == 0)

# 12. quad 法在"只有一条键动"的情形下必须与 ccd 一致
f0 = frame(A0, A1, *bar_at(+1.0))
f1 = frame(A0, A1, *bar_at(-1.0))
n_ccd = len(detect(f0, f1, method="ccd"))
n_quad = len(detect(f0, f1, method="quad"))
check("12 quad matches ccd when one bond moves", n_ccd == n_quad == 1, f"ccd={n_ccd} quad={n_quad}")

# =============================================================================
# 四组：键的选取（beads_to_bonds / bond_pairs）
# =============================================================================

# 13-14. bead -> 键：bead b 属于键 b 和键 b-1，闭环上绕回
check("13 ring bead 0 -> bonds {0, n-1}",
      set(beads_to_bonds([0], 10, ring=True).tolist()) == {0, 9})
check("14 open chain bead 0 -> bond 0 only",
      set(beads_to_bonds([0], 10, ring=False).tolist()) == {0})

# 15. min_sep < 2 必须报错，而不是静默产出一堆相邻键的假阳性
try:
    bond_pairs([0], 10, min_sep=1)
    check("15 min_sep=1 raises", False, "没有报错")
except ValueError:
    check("15 min_sep=1 raises", True)

# 16. 闭环上的 min_sep 走环距离：键 0 与键 9 相邻，min_sep=3 时必须被排掉
i16, j16 = bond_pairs([0], 10, min_sep=3, mode="any", ring=True)
check("16 ring min_sep wraps around the seam", not any((a, b) in {(0, 9), (9, 0)} for a, b in zip(i16, j16)),
      f"pairs={list(zip(i16.tolist(), j16.tolist()))}")

# 17. 开链上不绕回：键 0 与键 9 序列距离 9，应当保留
i17, j17 = bond_pairs([0], 10, min_sep=3, mode="any", ring=False)
check("17 open chain does not wrap", any({a, b} == {0, 9} for a, b in zip(i17, j17)))

# 18. mode="any" 覆盖 mode="both"，且严格更多（主通道 (1,4) 只有 any 能看见）
# 注意 active 键之间也要拉开 min_sep，否则 "both" 会被过滤成空集
n_any = bond_pairs([0, 5, 10], 20, mode="any")[0].size
n_both = bond_pairs([0, 5, 10], 20, mode="both")[0].size
check("18 any is a strict superset of both", n_any > n_both > 0, f"any={n_any} both={n_both}")

# 19. mode="all" 与 active_bonds 无关
n_all_a = bond_pairs([0], 20, mode="all")[0].size
n_all_b = bond_pairs([5, 6], 20, mode="all")[0].size
check("19 all ignores active", n_all_a == n_all_b > 0, f"{n_all_a} vs {n_all_b}")



# =============================================================================
# 粗筛等价性：prefilter="sphere" 必须与老路径 "full" 逐事件相同
# =============================================================================
#
# `_sphere_candidates` 是为了让进程内检测跑得动才加的（mode="any" 3.24 -> 0.30 ms，
# mode="all" 56.5 -> 2.6 ms）。它**只该影响速度**，所以这里做差分测试：同一批帧、
# 两条路径，事件列表必须逐条相等。
#
# 用随机闭环而不是上面那些最小构型 —— 最小构型只有一对候选键，粗筛怎么写都对，
# 测不出区别。这里的链要足够挤，才会真的产生候选与事件。

_rng = np.random.default_rng(20260812)


def random_ring(n: int, *, radius: float, jitter: float) -> np.ndarray:
    """半径 radius 的圆环加各向同性扰动。jitter 调大就会自相交，正是我们要的。"""
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    ring = np.stack([radius * np.cos(t), radius * np.sin(t), np.zeros(n)], axis=1)
    return ring + _rng.normal(scale=jitter, size=(n, 3))


_n_diff = 0
_diff_events = 0
for _trial in range(12):
    _n = 40
    _f0 = random_ring(_n, radius=4.0, jitter=0.9)
    _f1 = _f0 + _rng.normal(scale=0.45, size=(_n, 3))
    _act = np.arange(7, 7 + 10) % _n            # 10 个 bead 的"topo 段"
    for _mode in ("any", "both", "all"):
        _kw = dict(n_beads=_n, ring=True, min_sep=3, mode=_mode)
        if _mode != "all":
            _kw["active_ids"] = _act
        _a = detect_passages(_f0, _f1, prefilter="sphere", **_kw)
        _b = detect_passages(_f0, _f1, prefilter="full", **_kw)
        _n_diff += 1
        _diff_events += len(_b)
        check(f"20.{_n_diff} sphere prefilter == full prefilter ({_mode})",
              _a == _b, f"sphere={len(_a)} full={len(_b)}")

# 差分测试只有在真的检出过事件时才有说服力 —— 两边都返回空列表也"相等"。
check("21 differential test actually exercised real events", _diff_events > 0,
      f"total events across trials = {_diff_events}")

# 22. 候选集不受 active 顺序影响（_sphere_candidates 内部有 unique，别退化掉）
_f0 = random_ring(30, radius=3.0, jitter=0.8)
_f1 = _f0 + _rng.normal(scale=0.4, size=(30, 3))
_e_sorted = detect_passages(_f0, _f1, active_ids=[3, 4, 5, 6], n_beads=30, min_sep=3)
_e_shuf = detect_passages(_f0, _f1, active_ids=[6, 3, 5, 4, 4], n_beads=30, min_sep=3)
check("22 active_ids order and duplicates do not matter", _e_sorted == _e_shuf)

# 23. 未知 prefilter 要报错，不能静默退回默认
try:
    detect_passages(_f0, _f1, active_ids=[3], n_beads=30, prefilter="bbox")
    check("23 unknown prefilter raises", False, "no exception")
except ValueError:
    check("23 unknown prefilter raises", True)


# =============================================================================
if __name__ == "__main__":
    total = _PASSED + len(_FAILED)
    if _FAILED:
        print(f"FAILED: {len(_FAILED)}/{total}")
        for f in _FAILED:
            print(f"  x {f}")
        sys.exit(1)
    print(f"passage.py geometry self-check passed: {_PASSED}/{total}")
