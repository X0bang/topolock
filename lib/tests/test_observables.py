#!/usr/bin/env python3
"""observables.py 的自检 —— 一批答案手算得出的合成序列。

为什么必须有：`passage_statistics` 的分子分母各自取什么单位，是 03 全部结论的
支点（`docs/07` 的 A2）。分母写成帧数或结型变化次数，B_topo 会静默地变成另一个
量，数值看着仍然"合理"。所以这里的用例全部是**手算得出答案**的，不是回归快照。

用法（任意目录下都能跑，路径从脚本自身位置推导）：

    ~/miniforge3/envs/lammps/bin/python lib/tests/test_observables.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

_LIB = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_LIB))

from topolock.observables import (  # noqa: E402
    is_unknotted,
    knot_writhe_sign,
    p_knot,
    passage_statistics,
    writhe,
)

_FAILED: list[str] = []
_PASSED = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global _PASSED
    if cond:
        _PASSED += 1
    else:
        _FAILED.append(f"{name}" + (f" -- {detail}" if detail else ""))


UN = (1, 1)          # KymoKnot 的 unknot：Alexander 行列式对 (1, 1)
K31 = (3, 3)         # 三叶结
K51 = (5, 5)         # 五叶结


# =============================================================================
# is_unknotted / p_knot
# =============================================================================

check("01 determinant pair (1,1) is the unknot", is_unknotted(UN))
check("02 determinant pair (3,3) is knotted", not is_unknotted(K31))
check("03 pythonknot label UN is the unknot", is_unknotted("UN"))
check("04 label 0_1 is the unknot", is_unknotted("0_1"))
check("05 label 3_1 is knotted", not is_unknotted("3_1"))
check("06 an unresolved Alexander polynomial counts as knotted",
      not is_unknotted("1-1t+1t^2"))

for bad, why in ((None, "None"), ("", "empty string"), ((np.nan, 1), "NaN")):
    try:
        is_unknotted(bad)
        check(f"07 {why} must raise, not be treated as unknotted", False, "no exception")
    except ValueError:
        check(f"07 {why} must raise, not be treated as unknotted", True)

check("08 p_knot counts knotted frames", p_knot([UN, UN, K31, K51]) == 0.5)
check("09 p_knot of an empty series is nan (not 0)", np.isnan(p_knot([])))
check("10 p_knot accepts string labels", p_knot(["UN", "3_1", "3_1", "UN"]) == 0.5)


# =============================================================================
# passage_statistics —— 分母是**事件数**，不是区间数也不是结型变化次数
# =============================================================================

# 手算基准：4 个取样区间，共 6 次穿越事件。
#   (10,20)  1 事件  UN -> 3_1    create
#   (20,30)  3 事件  3_1 -> 3_1   既不 create 也不 remove（但 3 个事件都进分母）
#   (30,40)  1 事件  3_1 -> UN    remove
#   (40,50)  1 事件  UN  -> UN    不变
# => n_pass = 6, n_create = 1, n_remove = 1, B_topo = 0
EVENTS = [(10, 20), (20, 30), (20, 30), (20, 30), (30, 40), (40, 50)]
LABELS = {10: UN, 20: K31, 30: K31, 40: UN, 50: UN}

st = passage_statistics(EVENTS, LABELS, n_boot=200, seed=1)
check("11 denominator is the number of events", st["n_pass"] == 6, str(st["n_pass"]))
check("12 numerator is the number of intervals that changed",
      (st["n_create"], st["n_remove"]) == (1, 1), f"{st['n_create']}/{st['n_remove']}")

# 分母按**起始态**分开（见 passage_statistics 的「两个分母」一节）。
# 手算：起始于无结的区间是 (10,20) 和 (40,50)，各 1 个事件 -> 2；
#       起始于有结的是 (20,30) 的 3 个事件 + (30,40) 的 1 个 -> 4。
check("13a passages are split by the starting state",
      (st["n_pass_from_unknot"], st["n_pass_from_knot"]) == (2, 4),
      f"{st['n_pass_from_unknot']}/{st['n_pass_from_knot']}")
check("13b P_create = n_create / passages starting unknotted",
      abs(st["P_create"] - 1 / 2) < 1e-12, str(st["P_create"]))
check("13c P_remove = n_remove / passages starting knotted",
      abs(st["P_remove"] - 1 / 4) < 1e-12, str(st["P_remove"]))
check("14 B_topo = P_create - P_remove", abs(st["B_topo"] - 0.25) < 1e-12,
      str(st["B_topo"]))

# ★ 共用分母那版**在稳态下恒为 0**，因为上穿次数与下穿次数最多差 1。
# 这条用例存在的理由：别再把那个 0 读成"密度与打结无关"。
check("14b the common-denominator version is the near-zero counting identity",
      abs(st["B_topo_common_denom"]) < 1e-12, str(st["B_topo_common_denom"]))
check("15 multi-event intervals are reported",
      abs(st["frac_multi_event"] - 0.25) < 1e-12, str(st["frac_multi_event"]))

# 同一批区间，但把 3_1 -> 3_1 换成 5_1 -> 3_1：仍然不算 create/remove，只是被单独计数
st2 = passage_statistics(EVENTS, {**LABELS, 20: K51}, n_boot=0)
check("16 knot -> different knot is neither create nor remove",
      (st2["n_create"], st2["n_remove"]) == (1, 1))
check("17 knot -> different knot is counted separately",
      st2["n_knot_to_knot"] == 1, str(st2["n_knot_to_knot"]))

# 一边倒的情形：3 个区间各 1 个事件，全是 UN -> 3_1。区间必须**不相邻**，
# 否则前一个区间的末态就是后一个区间的初态，物理上不可能连续三次 create。
st3 = passage_statistics([(0, 10), (100, 110), (200, 210)],
                         {0: UN, 10: K31, 100: UN, 110: K31, 200: UN, 210: K31},
                         n_boot=500, seed=2)
# 三个区间全部起始于无结，所以起始于有结的穿越数是 0 -> P_remove 是 nan，
# B_topo 也是 nan。**这是对的**：没有从有结出发的穿越，就没测到 P_remove。
check("18 all-create gives P_create = 1 and an undefined P_remove",
      st3["P_create"] == 1.0 and np.isnan(st3["P_remove"]) and np.isnan(st3["B_topo"]),
      f"Pc={st3['P_create']} Pr={st3['P_remove']} B={st3['B_topo']}")
# 三个单元完全相同，任何重抽样都给同一个 B_topo，所以标准误**必须**是 0。
# 这不是退化失败，是对 bootstrap 单元选得对不对的检验：若误把"事件"当独立单元，
# 这里也会是 0，但下面那条混合数据的用例就会把两者区分开。
check("19 no knotted-start passages -> bootstrap yields nothing",
      st3["n_boot"] == 0 or np.isnan(st3["B_topo_se"]), str(st3["B_topo_se"]))
check("20b mixed units give a finite non-zero standard error",
      np.isfinite(st["B_topo_se"]) and st["B_topo_se"] > 0, str(st["B_topo_se"]))

# 对照跑：一个事件都没有 -> B_topo 必须是 nan，**不是 0**
st4 = passage_statistics([], {})
check("21 no passages at all gives n_pass = 0", st4["n_pass"] == 0)
check("22 no passages gives B_topo = nan, not 0", np.isnan(st4["B_topo"]),
      str(st4["B_topo"]))

# 缺结型的区间要被丢掉并计数，不能当成 unknot
st5 = passage_statistics([(0, 10), (10, 20)], {0: UN, 10: K31}, n_boot=0)
check("23 intervals without a label are dropped, not guessed",
      st5["n_pass"] == 1 and st5["n_dropped_no_label"] == 1,
      f"pass={st5['n_pass']} dropped={st5['n_dropped_no_label']}")

# 结构化数组入口（driver 的 passage_log.tsv 读出来就是这个形状）
rec = np.array([(10, 20, 3, 500, 0.5, 1), (20, 30, 4, 600, 0.5, -1)],
               dtype=[("step_prev", "i8"), ("step_curr", "i8"), ("i", "i8"),
                      ("j", "i8"), ("s", "f8"), ("sign", "i8")])
st6 = passage_statistics(rec, {10: UN, 20: K31, 30: UN}, n_boot=0)
check("24 accepts the structured array from read_run_passage_log",
      st6["n_pass"] == 2 and st6["n_create"] == 1 and st6["n_remove"] == 1)

# 25. 稳态计数恒等式：任意长的交替序列，create 与 remove 最多差 1，
#     所以共用分母的 B_topo 必然趋于 0 —— 而按起始态分母的版本不会。
_ev, _lab = [], {}
for _k in range(40):
    _ev += [(20 * _k, 20 * _k + 10)]
    _lab[20 * _k] = UN if _k % 2 == 0 else K31
    _lab[20 * _k + 10] = K31 if _k % 2 == 0 else UN
_st7 = passage_statistics(_ev, _lab, n_boot=0)
check("25 up-crossings and down-crossings differ by at most one",
      abs(_st7["n_create"] - _st7["n_remove"]) <= 1,
      f"{_st7['n_create']} vs {_st7['n_remove']}")
check("25b so the common-denominator B_topo is forced to ~0",
      abs(_st7["B_topo_common_denom"]) <= 1.0 / _st7["n_pass"] + 1e-12,
      str(_st7["B_topo_common_denom"]))


# =============================================================================
# writhe
# =============================================================================


def circle(n=200, r=1.0):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.stack([r * np.cos(t), r * np.sin(t), np.zeros(n)], axis=1)


def trefoil(n=400):
    """标准 (2,3) 环面结参数化。理想三叶结的 |Wr| ~ 3.4。"""
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.stack([np.sin(t) + 2 * np.sin(2 * t),
                     np.cos(t) - 2 * np.cos(2 * t),
                     -np.sin(3 * t)], axis=1)


w_circle = writhe(circle())
check("25 a planar circle has zero writhe", abs(w_circle) < 1e-6, f"{w_circle}")

w_tref = writhe(trefoil())
check("26 the trefoil writhe has the right magnitude", 3.0 < abs(w_tref) < 3.8,
      f"{w_tref}")

# 镜像必须翻号（这是 Wr 能当手性代理量的全部理由）
w_mirror = writhe(trefoil() * np.array([1.0, 1.0, -1.0]))
check("27 mirroring flips the sign of the writhe",
      abs(w_tref + w_mirror) < 1e-6, f"{w_tref} vs {w_mirror}")

# 反向遍历**不**翻号 —— 曾经把这条写反过，见 writhe 的 docstring
w_rev = writhe(trefoil()[::-1])
check("28 reversing the traversal does not change the writhe",
      abs(w_tref - w_rev) < 1e-6, f"{w_tref} vs {w_rev}")

# 平移与旋转不变
rot = np.linalg.qr(np.random.default_rng(0).normal(size=(3, 3)))[0]
w_moved = writhe(trefoil() @ rot.T + np.array([5.0, -3.0, 2.0]))
check("29 writhe is invariant under rigid motion", abs(w_tref - w_moved) < 1e-6,
      f"{w_tref} vs {w_moved}")

# 结区跨接缝时按模绕回，别退化成空片段
tr = trefoil(120)
w_span = knot_writhe_sign(tr, 110, 20, n_beads=120)
check("30 a knot core spanning the seam wraps around", np.isfinite(w_span) and w_span != 0.0,
      f"{w_span}")


# =============================================================================
# knot_rates / state_timeline（步骤 04 加，2026-08-14）
# =============================================================================
from topolock.observables import knot_rates, state_timeline  # noqa: E402

# 时间线：按步排序，PANIC 与 None 丢弃而不是猜
tl = state_timeline({300: "UN", 100: "3_1", 200: "PANIC", 400: None})
check("31 state_timeline sorts by step and drops unjudgeable frames",
      tl == [(100, False), (300, True)], f"{tl}")

check("32 state_timeline honours burn_in",
      state_timeline({0: "UN", 100: "3_1"}, burn_in=50) == [(100, False)])

# 停留时间：闭环结型只在穿越时变，所以两个标签之间状态恒定
r = knot_rates({0: "UN", 1000: "3_1", 3000: "UN", 4000: "UN"})
check("33 dwell times partition the whole span",
      r["T_unknot"] + r["T_knotted"] == r["span"] == 4000,
      f"{r['T_unknot']} + {r['T_knotted']} vs {r['span']}")
check("34 T_unknot counts only the unknotted stretches",
      r["T_unknot"] == 1000 + 1000 and r["T_knotted"] == 2000,
      f"{r['T_unknot']} / {r['T_knotted']}")
check("35 k_create is normalised by unknotted dwell time, not by event count",
      abs(r["k_create"] - 1 / 2000) < 1e-12, f"{r['k_create']}")
check("36 tau_knot is the reciprocal of k_create",
      abs(r["tau_knot"] - 2000) < 1e-9, f"{r['tau_knot']}")

# 🔴 持久性阈值：抖动（同一并置来回穿）不算一次真打结
blip = {0: "UN", 1000: "3_1", 1030: "UN", 5000: "5_1", 9000: "5_1"}
r0 = knot_rates(blip, persist=0)
r1 = knot_rates(blip, persist=1000)
check("37 without a persistence window a 30-step blip counts as a knotting event",
      r0["n_create"] == 2, f"{r0['n_create']}")
check("38 the persistence window filters the blip out",
      r1["n_create"] == 1 and r1["n_remove"] == 0,
      f"create={r1['n_create']} remove={r1['n_remove']}")
# 去抖会把被吸收的那 30 步还给无结态 —— 停留时间与计数必须来自同一条时间线
check("39 debouncing reassigns the absorbed stretch to the surrounding state",
      r1["T_unknot"] == r0["T_unknot"] + 30 and r1["T_knotted"] == r0["T_knotted"] - 30,
      f"{r0['T_unknot']}->{r1['T_unknot']}, {r0['T_knotted']}->{r1['T_knotted']}")
check("39b create and remove stay balanced after debouncing",
      abs(r1["n_create"] - r1["n_remove"]) <= 1,
      f"create={r1['n_create']} remove={r1['n_remove']}")

# 右删失：轨迹末尾观测不足 persist 步的转变，保守丢弃并计数
r2 = knot_rates({0: "UN", 1000: "3_1", 1200: "3_1"}, persist=5000)
check("40 a transition too close to the end is censored, not counted",
      r2["n_create"] == 0 and r2["n_censored"] == 1,
      f"create={r2['n_create']} censored={r2['n_censored']}")

# 没有分母时给 nan 而不是 0 —— 否则对照跑会自动通过一个它没测的判据
r3 = knot_rates({0: "3_1", 1000: "3_1"})
check("41 an all-knotted run reports nan for k_create, not zero",
      np.isnan(r3["k_create"]) and r3["T_unknot"] == 0, f"{r3['k_create']}")
check("42 too few labels degrade gracefully",
      np.isnan(knot_rates({0: "UN"})["k_create"]))

# 数值对形式的状态（KymoKnot 侧）也要认
check("43 knot_rates accepts determinant-pair states",
      knot_rates({0: (1, 1), 1000: (3, 3)})["n_create"] == 1)


# =============================================================================
if __name__ == "__main__":
    total = _PASSED + len(_FAILED)
    if _FAILED:
        print(f"FAILED: {len(_FAILED)}/{total}")
        for f in _FAILED:
            print(f"  x {f}")
        sys.exit(1)
    print(f"observables.py self-check passed: {_PASSED}/{total}")
