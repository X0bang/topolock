"""可观测量：P_knot / P_create / P_remove / B_topo，以及 Tw, Wr, Lk。

定义（计划文档三节实验 1）：

    P_knot    给定条件下体系处于打结态的概率
    P_create  一次穿越之后，把无结局部构型变成有结的概率
    P_remove  一次穿越之后，把有结局部构型解开的概率
    B_topo    = P_create - P_remove，净打结偏置

B_topo 比 P_knot 更有诊断价值：它反映每一次穿越动作本身的倾向性，
而不是被多次穿越叠加稀释后的最终结果。

分母取的是 passage 模块检测到的**穿越事件数**，不是帧数，也不是
结型变化次数 —— 多数穿越不改变结型，那些事件同样进分母。

🔴 **但两项的分母要按起始态分开**（2026-08-13 实测发现，详见 `passage_statistics`
的「两个分母」一节）：`P_create` 除以起始于**无结**的穿越数，`P_remove` 除以起始于
**有结**的穿越数。共用同一个分母的话，`n_create` 与 `n_remove` 是同一个二值过程的
上穿与下穿次数，**最多差 1**，于是 B_topo 在任何稳态下恒等于 0 —— 那是计数恒等式，
不是物理。B 档实测：φ=0.02 是 29 vs 29，φ=0.05 是 2 vs 2。
按起始态分母重算，同一批数据给出 φ=0 是 −0.087、φ=0.02 是 +0.32。

⚠️ 为什么这件事是 03 全部设计的核心（`docs/07` 的 A2）：上游的软核机制**不是**
"以固定概率 p0 尝试穿越"，而是链段以 Boltzmann 概率自发互穿 —— 挤得越紧，两段
落进 r < r_c 的机会越多，**尝试次数本身就随密度上升**。于是"密度越高越容易打结"
里混了两个来源：(a) 构象系综真的更容易打结（要测的），(b) 尝试次数变多（平凡的）。
分母取穿越事件总数，(b) 被自动除掉。分母写成帧数或结型变化次数，就等于把 (b)
又乘回去，结论直接作废。

用法约束：实验 1 必须在**对称规则**下测（topo 段随机重定位，软核势垒
与角度/手性无关）。这样 B_topo > 0 就只能归因于构象系综本身的统计偏置，
排除了「规则自带方向偏好」这个解释 —— 这是该实验设计的全部意义所在。
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "p_knot",
    "is_unknotted",
    "passage_statistics",
    "state_timeline",
    "knot_rates",
    "writhe",
    "knot_writhe_sign",
    "twist",
    "linking_number",
]


# =============================================================================
# 结型状态的表示
# =============================================================================
#
# 判型有两个实现，输出形式不同，下游必须都认：
#
#   KymoKnot   Alexander 行列式**数值对** (adet1, adet2)，unknot = (1, 1)
#   pythonknot 字符串标签，unknot 归一化成 "UN"，查表未命中吐多项式原样
#
# 一律**不以字符串标签做素结身份**（KymoKnot 会把 3_1#3_1 误标成 8_20，
# 见 CLAUDE.md 的坑 5），但"是不是 unknot"这件事两边都可靠。
# B_topo 只需要 unknot / knotted 这个二分，所以两种表示都能直接用。

_UNKNOT_LABELS = frozenset({"UN", "unknot", "0_1", "0.1", "01", "u"})


def is_unknotted(state) -> bool:
    """这个结型状态是不是 unknot。数值对与字符串标签两种表示都认。

    数值对：Alexander 行列式 (1, 1)（KymoKnot 的 unknot 判据）。
    字符串：`_UNKNOT_LABELS` 里的任意一个，大小写不敏感。

    ⚠️ 判不出来的状态（None、NaN、空串）**报错而不是当成 unknot** ——
    静默当成 unknot 会系统性地把 P_remove 抬高、把 B_topo 压低，
    而这恰好是我们要测的那个量的符号方向。
    """
    if state is None:
        raise ValueError("knot state is None; a missing state must be dropped by the "
                         "caller, not silently counted as unknotted")
    if isinstance(state, str):
        s = state.strip()
        if not s:
            raise ValueError("knot state is an empty string")
        return s.lower() in {u.lower() for u in _UNKNOT_LABELS}
    arr = np.atleast_1d(np.asarray(state))
    if arr.size == 1:                      # 单个行列式值
        return bool(arr[0] == 1)
    if arr.size == 2:
        if np.any(np.isnan(arr.astype(float))):
            raise ValueError(f"knot state contains NaN: {state!r}")
        return bool(arr[0] == 1 and arr[1] == 1)
    raise ValueError(f"cannot interpret knot state: {state!r}")


def p_knot(determinants) -> float:
    """结型序列 -> 打结概率。unknot 以外一律算打结。

    参数收的是 KymoKnot 的 Alexander 行列式**数值对** `(adet1, adet2)` 序列，
    不是它给的字符串标签。原因：KymoKnot 的查表只覆盖素结，遇到合成结
    （3_1#3_1 等）会误标成某个素结名。数值对本身是正确的，只是查表错了 ——
    所以下游统计一律以数值对为准。unknot 判据是 (1, 1)。

    也接受 pythonknot 的字符串标签序列（见 `is_unknotted`），因为"打没打结"
    这个二分两个实现都可靠 —— 不可靠的是**具体是哪个素结**。

    返回打结帧占总帧数的比例。空序列返回 nan（不是 0：0 会被下游当成
    "测到了，结果是不打结"，而空序列的意思是"没有数据"）。
    """
    if isinstance(determinants, np.ndarray):
        arr = np.asarray(determinants)
        # ⚠️ 一维长度 2 的数组是歧义的：既可能是"一帧的 (adet1, adet2)"，也可能是
        # "两帧的单值行列式"。猜错会静默给出错误的 P_knot，所以直接报错让调用方讲清楚。
        if arr.ndim == 1 and arr.size == 2:
            raise ValueError(
                "a 1-D array of length 2 is ambiguous: it could be one frame's "
                "(adet1, adet2) pair or two frames' single determinants. Pass "
                "[(a, b)] for the first reading or [[a], [b]] for the second."
            )
        states = list(np.atleast_2d(arr))
    else:
        states = list(determinants)
    if not states:
        return float("nan")
    return float(np.mean([not is_unknotted(s) for s in states]))


# =============================================================================
# B_topo
# =============================================================================


def passage_statistics(passages, labels, *, n_boot: int = 2000, seed: int = 0) -> dict:
    """把穿越事件与结型序列对齐，返回 P_create / P_remove / B_topo 及其误差。

    Parameters
    ----------
    passages :
        穿越事件表。可以是 `datafile.read_run_passage_log()` 的结构化数组
        （用 `step_prev` / `step_curr` 两列），也可以是 `(step_prev, step_curr)`
        二元组的序列。**一行 = 一次穿越事件**，同一个取样区间里检出多次穿越
        就有多行，它们的 (step_prev, step_curr) 相同。
    labels :
        step -> 结型状态 的映射。状态的表示见 `is_unknotted`。
        只需要覆盖出现在 `passages` 里的那些步数。
    n_boot, seed :
        bootstrap 次数与种子。

    Returns
    -------
    dict，含 n_pass / n_create / n_remove / P_create / P_remove / B_topo，
    各自的 bootstrap 标准误与 95% 区间，以及若干诊断量（见下）。

    对齐规则
    --------
    结型序列与穿越检测**不同频**：穿越按 `passage_every`（10 步）取样，
    轨迹按 `dump_every`（10^5 步）。所以不能拿轨迹帧去对穿越。

    driver 的做法是：**只在有事件的取样区间两端各存一个构型**，事后判型。
    这利用了一条硬性质 —— **闭环的结型只可能在穿越发生时改变**，所以这些构型
    就足以复原整条轨迹的结型序列。本函数消费的就是那批构型判出来的结型。

    ⚠️ **一个区间里挤了多次穿越时**，无法把结型变化归给其中某一次。本函数的
    处理是：分子按**区间**数（这个区间净创造了一个结 / 净解开了一个结），
    分母按**事件**数。这正是"每次穿越平均净制造多少个结"的定义，比值不受
    归因不确定性影响。多事件区间的占比作为 `frac_multi_event` 返回 ——
    它大就说明取样间隔太粗，要加密，见 `docs/05`。

    ⚠️ knot -> 另一种 knot（5_1 -> 3_1 这种简化）**既不算 create 也不算 remove**，
    定义里 P_create / P_remove 说的是"无结变有结 / 有结解开"。这类事件仍然进分母，
    并单独作为 `n_knot_to_knot` 返回。

    两个分母：为什么共用分母的 B_topo **恒等于 0**
    ------------------------------------------------
    🔴 **2026-08-13 实测发现的定义问题，写下游脚本前必须读懂这一段。**

    计划文档三节在定义之后补了一句"分母是穿越事件总数"。照字面把**同一个**分母
    用在两项上，会得到

        B_topo = (n_create - n_remove) / n_pass

    而 `n_create` 与 `n_remove` 是同一个二值过程（unknot / knotted）的上穿次数与
    下穿次数 —— 它们**最多相差 1**，这是计数恒等式，跟物理无关。所以这个版本的
    B_topo 在任何稳态、任何密度下都恒等于 0。B 档实测正是如此：
    φ=0.02 是 29 vs 29，φ=0.05 是 2 vs 2。

    ⚠️ **把这个 0 读成"密度与打结无关"是错的。**

    定义的**文字**其实已经给出了正确的分母："把**无结**局部构型变成有结的概率"——
    条件就在句子里。所以主定义取

        P_create = n_create / (起始于**无结**的穿越数)
        P_remove = n_remove / (起始于**有结**的穿越数)

    这两个才是"一次穿越之后……的概率"，而 B_topo = P_create - P_remove 在稳态下
    **不会**平凡地归零：稳态给出的是 n_create = n_remove，于是

        P_create / P_remove = (起始于有结的穿越数) / (起始于无结的穿越数)

    也就是两个态的停留时间之比，是有物理内容的量。B 档实测：
    φ=0 给出 **-0.087**（净解结），φ=0.02 给出 **+0.32**（净打结）——
    **密度把偏置的符号翻了过来**，这正是 H1 要问的事。

    共用分母那版仍然返回（`B_topo_common_denom`），只为让人一眼看出它恒为 0。
    """
    intervals = _group_by_interval(passages)
    if not intervals:
        return _empty_result()

    # 每个单元：(n_events, is_create, is_remove, started_unknotted)
    units: list[tuple[int, int, int, int]] = []
    n_missing = 0
    n_k2k = 0
    for (s_prev, s_curr), n_ev in intervals.items():
        try:
            before, after = labels[s_prev], labels[s_curr]
        except KeyError:
            n_missing += n_ev
            continue
        if before is None or after is None:
            n_missing += n_ev
            continue
        u0, u1 = is_unknotted(before), is_unknotted(after)
        create = int(u0 and not u1)
        remove = int(u1 and not u0)
        if not u0 and not u1 and _state_key(before) != _state_key(after):
            n_k2k += 1
        units.append((n_ev, create, remove, int(u0)))

    if not units:
        out = _empty_result()
        out["n_dropped_no_label"] = n_missing
        return out

    arr = np.array(units, dtype=np.int64)
    n_pass = int(arr[:, 0].sum())
    n_create = int(arr[:, 1].sum())
    n_remove = int(arr[:, 2].sum())
    n_from_un = int(arr[arr[:, 3] == 1, 0].sum())
    n_from_kn = n_pass - n_from_un

    boot = _bootstrap(arr, n_boot=n_boot, seed=seed)
    return {
        "n_pass": n_pass,
        "n_intervals": int(arr.shape[0]),
        "n_create": n_create,
        "n_remove": n_remove,
        "n_pass_from_unknot": n_from_un,
        "n_pass_from_knot": n_from_kn,
        "n_knot_to_knot": n_k2k,
        "n_dropped_no_label": n_missing,
        "frac_multi_event": float(np.mean(arr[:, 0] > 1)),
        # **主定义**：分母按起始态分开，见 docstring 的「两个分母」一节
        # ⚠️ **小样本护栏。** 高 phi 下体系几乎不回到 unknot，`n_pass_from_unknot`
        # 可能只有个位数 —— 那时 P_create 是 2/2 = 1.000 这种"看着确定其实什么都
        # 没测到"的数。而且 bootstrap 的 B_topo_se 会被 P_remove 那个巨大的分母
        # 压得很小，误差棒看着比实际紧一个数量级。下游必须先看这一项再看 B_topo。
        "small_sample": bool(min(n_from_un, n_from_kn) < 20),
        "P_create": (n_create / n_from_un) if n_from_un else float("nan"),
        "P_remove": (n_remove / n_from_kn) if n_from_kn else float("nan"),
        "B_topo": ((n_create / n_from_un if n_from_un else float("nan"))
                   - (n_remove / n_from_kn if n_from_kn else float("nan"))),
        # 共用分母的版本。**稳态下恒等于 0**，留着是为了让人一眼看出这一点，
        # 而不是重新推导一遍（或者更糟：把它当成"密度与打结无关"的证据）。
        "B_topo_common_denom": (n_create - n_remove) / n_pass,
        "P_create_common_denom": n_create / n_pass,
        "P_remove_common_denom": n_remove / n_pass,
        **boot,
    }


# =============================================================================
# 速率版可观测量（步骤 04 加，2026-08-14）
# =============================================================================
#
# 为什么需要它：`passage_statistics` 全部工作在**事件单位**上（分母是穿越次数），
# 而实验读出的是**固定时间窗内曾经打结的分子占比**——那是一个时间量。
#
# 实测（03 的 C-fine，见 docs/07 C5）：同一批数据，`k_create` 在 φ∈[0,0.03] 上
# 跨 431×，而 `P_knot` 只跨 7×。速率对密度指数敏感、二值概率饱和，所以拿
# `P_knot` 去对实验的倍数差会系统性地差好几倍。
#
# 依据的硬性质：**闭环的结型只可能在穿越发生时改变**，而 driver 在每个有事件的
# 取样区间两端都存了构型。所以只要标签是**全覆盖**的，两个相邻标签之间状态恒定，
# 停留时间就精确可算，不需要重跑 MD。
#
# 🔴 三条前提，缺一条结果就偏（都是实测踩出来的）：
#
#   1. **标签必须全覆盖。** 若判型预算跳过了部分帧（`knot_labels.tsv` 的
#      `# from_frames` 大于实际行数），"两标签之间状态恒定"直接不成立。
#      本模块**检测不到**这件事，调用方必须自己查 —— 03 的 C-fine 里 φ=0.05
#      那两个 run 就是抽样的（3000 对 6095），必须整点排除。
#   2. **要给持久性阈值 `persist`。** 实测 24–57% 的 unknot→knot 转变活不过 10³ 步，
#      绝大多数是同一对 bead 在 10–60 步内反向穿回来的抖动，不是独立事件。
#      **剔除率随密度变**（φ=0 是 57%、φ=0.03 是 24%），所以不设阈值会直接污染
#      要测的密度依赖本身。实验读出的是能扛住去蛋白的**持久**拓扑锁。
#   3. **要做 burn-in 扫描。** 从 5₁ 初态起跑时解结瞬态混在里面：φ=0.015 上
#      burn_in=0 给 8.59、burn_in=4e6 给 12.03，差 40%。
#
# ⚠️ 这三条都**不改** `passage_statistics` 的二值定义 —— B_topo 是另一个量，
# 口径不能混。

def state_timeline(labels, *, burn_in: int = 0, drop_bad: bool = True):
    """把 `step -> 结型` 的映射整理成按步排序的 `[(step, is_unknot), ...]`。

    Parameters
    ----------
    labels :
        step -> 结型状态。状态的表示见 `is_unknotted`（数值对或字符串都认）。
    burn_in :
        丢弃 step < burn_in 的标签。从打结初态起跑时必须给，见模块注释。
    drop_bad :
        丢弃判不出来的帧（`None` / `"PANIC"`）。**默认丢弃而不是猜** ——
        猜成 unknot 会系统性抬高 P_remove，见 03 的 `knots_pk._call_resilient`。

    Returns
    -------
    list[tuple[int, bool]]，按 step 升序。
    """
    out = []
    for step, state in labels.items():
        if step < burn_in:
            continue
        if drop_bad and (state is None or (isinstance(state, str) and state.upper() == "PANIC")):
            continue
        out.append((int(step), is_unknotted(state)))
    out.sort(key=lambda x: x[0])
    return out


def knot_rates(labels, *, burn_in: int = 0, persist: int = 0, drop_bad: bool = True) -> dict:
    """按**停留时间**归一的打结 / 解结速率。

    ```
    k_create = n_create / T_unknot        单位：次 / 步
    k_remove = n_remove / T_knotted
    tau_knot = 1 / k_create               从无结态出发的平均首达时间
    ```

    与 `passage_statistics` 的关系：那个的分母是**穿越次数**（回答"每次穿越
    平均净制造多少个结"），这个的分母是**停留时间**（回答"单位时间里打结多快"）。
    两者都要，别互相替代。

    Parameters
    ----------
    persist :
        持久性阈值（步）。**做法是先去抖再计数**：把短于 `persist` 的状态段整段
        吸收进前一段，然后在去抖后的时间线上数转变、算停留时间。
        `0` = 不去抖（**不推荐**，见模块注释第 2 条）。

        为什么必须整段吸收、而不是逐个转变判断："UN → 3_1(30 步) → UN" 这种抖动里，
        回到 UN 那一步落在一个**确实持久**的无结段上，逐个判断会把它算成一次真解结 ——
        可它解的是一个从未真正形成的结。整段吸收之后这一对转变一起消失，
        `n_create` 与 `n_remove` 也不会被人为拆得不平衡。

        末尾不足 `persist` 步的那一段无法判断持久性，按**右删失**处理：
        整段连同它前面那次转变一起丢弃，并计进 `n_censored`。

    Returns
    -------
    dict，含 `k_create` / `k_remove` / `tau_knot` / `n_create` / `n_remove` /
    `T_unknot` / `T_knotted` / `n_censored` / `n_labels` / `span`。
    停留时间为 0 时对应的速率是 **nan 而不是 0** —— 那是"没有分母"，
    不是"速率为零"（同 `_empty_result` 的口径）。
    """
    tl = state_timeline(labels, burn_in=burn_in, drop_bad=drop_bad)
    empty = {"k_create": float("nan"), "k_remove": float("nan"),
             "tau_knot": float("nan"), "n_create": 0, "n_remove": 0,
             "T_unknot": 0, "T_knotted": 0, "n_censored": 0,
             "n_labels": len(tl), "span": 0}
    if len(tl) < 2:
        return empty

    end = tl[-1][0]
    span = end - tl[0][0]

    # --- 压成状态段 [start, stop, is_unknot) ------------------------------
    segs = []
    for step, u in tl:
        if segs and segs[-1][2] == u:
            segs[-1][1] = step
        else:
            if segs:
                segs[-1][1] = step
            segs.append([step, step, u])
    segs[-1][1] = end
    # ⚠️ 末段可能长度为 0（最后一个标签正好就是那次转变）。**不要把它过滤掉** ——
    # persist=0 时它是一次确实观测到的转变；persist>0 时它会在下面被判为右删失。
    # 中间段不可能为 0（标签的 step 互不相同）。

    # --- 去抖：短于 persist 的段整段吸收进前一段 --------------------------
    n_cens = 0
    if persist > 0:
        # 末段不足 persist：无法判断持久性，连同它前面那次转变一起丢弃
        while len(segs) > 1 and segs[-1][1] - segs[-1][0] < persist:
            n_cens += 1
            segs = segs[:-1]
            segs[-1][1] = segs[-1][1]  # 末段的 stop 不外推，保守只算已观测到的部分
        changed = True
        while changed:
            changed = False
            for i in range(1, len(segs) - 1):          # 首段不吸收（没有前一段）
                if segs[i][1] - segs[i][0] < persist:
                    segs[i - 1][1] = segs[i + 1][1]
                    segs[i - 1][2] = segs[i - 1][2]
                    del segs[i:i + 2]
                    changed = True
                    break

    T_un = sum(b - a for a, b, u in segs if u)
    T_kn = sum(b - a for a, b, u in segs if not u)
    n_cre = sum(1 for i in range(len(segs) - 1) if segs[i][2] and not segs[i + 1][2])
    n_rem = sum(1 for i in range(len(segs) - 1) if not segs[i][2] and segs[i + 1][2])

    return {
        "k_create": n_cre / T_un if T_un > 0 else float("nan"),
        "k_remove": n_rem / T_kn if T_kn > 0 else float("nan"),
        "tau_knot": T_un / n_cre if n_cre > 0 else float("nan"),
        "n_create": n_cre, "n_remove": n_rem,
        "T_unknot": T_un, "T_knotted": T_kn,
        "n_censored": n_cens, "n_labels": len(tl), "span": span,
    }


def _state_key(state):
    """把结型状态变成可比较的键，用于判断 knot -> 另一种 knot。

    ⚠️ 字符串标签在这里当身份用了，而 CLAUDE.md 的坑 5 说的正是"别拿字符串标签
    当素结身份"（KymoKnot 会把 3_1#3_1 误标成 8_20）。**只影响 `n_knot_to_knot`
    这个诊断量**：B_topo 全程只用 unknot / knotted 的二分，不碰具体结型。
    """
    if isinstance(state, str):
        return state.strip()
    return tuple(np.atleast_1d(np.asarray(state)).tolist())


def _group_by_interval(passages) -> dict[tuple[int, int], int]:
    """(step_prev, step_curr) -> 该区间里的事件数。保持首次出现的顺序。"""
    out: dict[tuple[int, int], int] = {}
    if isinstance(passages, np.ndarray) and passages.dtype.names:
        pairs = zip(passages["step_prev"].tolist(), passages["step_curr"].tolist())
    else:
        pairs = ((int(a), int(b)) for a, b in passages)
    for a, b in pairs:
        key = (int(a), int(b))
        out[key] = out.get(key, 0) + 1
    return out


def _bootstrap(arr: np.ndarray, *, n_boot: int, seed: int) -> dict:
    """对**取样区间**重抽样。区间是独立单元，事件不是 —— 同一区间里的多次穿越
    在几何上高度相关，把事件当独立单元会把误差低估。
    """
    # 只有一个区间时每次重抽样都抽到同一个单元，std 会给出 0.0 —— 那是"没有变异"
    # 而不是"误差为零"。n=1 上画一根零长度的误差棒比画 nan 更糟：它看起来像个
    # 已经收敛的测量。
    if n_boot <= 0 or arr.shape[0] < 2:
        return {k: float("nan") for k in
                ("B_topo_se", "B_topo_lo", "B_topo_hi", "P_create_se", "P_remove_se")
                } | {"n_boot": 0}
    rng = np.random.default_rng(seed)
    n = arr.shape[0]
    idx = rng.integers(0, n, size=(n_boot, n))
    ev_un = (arr[:, 0] * arr[:, 3])[idx].sum(axis=1)          # 起始于无结的穿越数
    ev_kn = (arr[:, 0] * (1 - arr[:, 3]))[idx].sum(axis=1)    # 起始于有结的穿越数
    cr = arr[:, 1][idx].sum(axis=1)
    rm = arr[:, 2][idx].sum(axis=1)
    ok = (ev_un > 0) & (ev_kn > 0)
    pc, pr = cr[ok] / ev_un[ok], rm[ok] / ev_kn[ok]
    b = pc - pr
    return {
        "B_topo_se": float(np.std(b, ddof=1)) if b.size > 1 else float("nan"),
        "B_topo_lo": float(np.percentile(b, 2.5)) if b.size else float("nan"),
        "B_topo_hi": float(np.percentile(b, 97.5)) if b.size else float("nan"),
        "P_create_se": float(np.std(pc, ddof=1)) if pc.size > 1 else float("nan"),
        "P_remove_se": float(np.std(pr, ddof=1)) if pr.size > 1 else float("nan"),
        "n_boot": int(b.size),
    }


def _empty_result() -> dict:
    """一次穿越都没有时的返回值。

    ⚠️ n_pass = 0 时 B_topo 是 **nan 而不是 0**。这两者在 03 里意思完全相反：
    对照跑（无 topo 段）的验收要求是"检测不到穿越"，那是 n_pass = 0；
    而 B_topo = 0 是"穿越发生了但不偏向任何一边"。混起来会让对照跑
    自动通过一个它其实没测的判据。
    """
    return {
        "n_pass": 0, "n_intervals": 0, "n_create": 0, "n_remove": 0,
        "n_pass_from_unknot": 0, "n_pass_from_knot": 0, "small_sample": True,
        "B_topo_common_denom": float("nan"),
        "P_create_common_denom": float("nan"), "P_remove_common_denom": float("nan"),
        "n_knot_to_knot": 0, "n_dropped_no_label": 0,
        "frac_multi_event": float("nan"),
        "P_create": float("nan"), "P_remove": float("nan"), "B_topo": float("nan"),
        "B_topo_se": float("nan"), "B_topo_lo": float("nan"), "B_topo_hi": float("nan"),
        "P_create_se": float("nan"), "P_remove_se": float("nan"), "n_boot": 0,
    }


# =============================================================================
# 几何量
# =============================================================================


def writhe(coords: np.ndarray, *, closed: bool = True) -> float:
    """闭合曲线的 writhe，Gauss 双重积分的离散形式。

    用 Klenin–Langowski 的 Method 1a：把曲线离散成线段，每对**不相邻**线段
    的贡献是它们张成的球面四边形面积（带号），总和除以 4*pi。相邻线段共面，
    贡献为 0，跳过即可。

    O(N^2)：N=1000 时约 5×10^5 对，**实测 0.30 s/帧**（2026-08-13）。
    只用在稀疏轨迹上，绝不要放进每 10 步的检测回路 ——
    那会比 MD 本身贵两个数量级。

    实测值（B 档，末 8 帧的 <|Wr|>）：无约束 3.07，phi=0.30 是 18.52。
    早期还打着 5_1 结的帧给出 Wr ~ +5..+10，与理想五叶结的 ±6.2 相符。

    ⚠️ **Wr 对走向不敏感，对镜像才敏感。** 反向遍历同一条曲线时 dr1 与 dr2 同时
    变号，Gauss 积分的被积函数不变 —— 所以 `contour_order()` 走哪个方向都行。
    真正会翻号的是镜像反射，这正是 Wr 能当手性代理量的原因（KymoKnot 的
    Alexander 行列式对左右手三叶结相同，区分不了）。

    但**点序必须是沿链的真实顺序**：顺序乱了就是另一条曲线，算出来的不是这条链
    的 Wr。一律走 `datafile.DataFile.contour_order()`，别假设 id 序就是 contour 序。
    """
    r = np.asarray(coords, dtype=float)
    if r.ndim != 2 or r.shape[1] != 3:
        raise ValueError(f"coords must have shape (N, 3), got {r.shape}")
    n = r.shape[0]
    if n < 4:
        return 0.0

    seg_a = r
    seg_b = np.roll(r, -1, axis=0) if closed else None
    if not closed:
        seg_a, seg_b = r[:-1], r[1:]
    n_seg = seg_a.shape[0]

    total = 0.0
    for i in range(n_seg):
        # 只算 j > i+1，且闭环上跳过绕回来相邻的那一对
        j0 = i + 2
        j1 = n_seg - 1 if (closed and i == 0) else n_seg
        if j0 >= j1:
            continue
        total += _writhe_pairs(seg_a[i], seg_b[i], seg_a[j0:j1], seg_b[j0:j1]).sum()
    return float(2.0 * total / (4.0 * np.pi))


def _writhe_pairs(p1, p2, q1, q2) -> np.ndarray:
    """一条线段对一批线段的 Gauss 积分贡献（球面四边形面积，带号）。"""
    r13 = q1 - p1
    r14 = q2 - p1
    r23 = q1 - p2
    r24 = q2 - p2

    def unit(v):
        nrm = np.linalg.norm(v, axis=-1, keepdims=True)
        return v / np.where(nrm < 1e-300, 1.0, nrm)

    n1 = unit(np.cross(r13, r14))
    n2 = unit(np.cross(r14, r24))
    n3 = unit(np.cross(r24, r23))
    n4 = unit(np.cross(r23, r13))

    def ang(a, b):
        return np.arcsin(np.clip((a * b).sum(-1), -1.0, 1.0))

    omega = ang(n1, n2) + ang(n2, n3) + ang(n3, n4) + ang(n4, n1)
    sign = np.sign(((q2 - q1) * np.cross(p2 - p1, r13)).sum(-1))
    return omega * sign


def knot_writhe_sign(
    coords: np.ndarray, start: int, end: int, *, n_beads: int | None = None
) -> float:
    """结区（KymoKnot 给出的 start/end）的平均 writhe。

    用于给三叶结定手性：正/负三叶结 Wr ~ +-3.4。
    **这是代理量，不是严格拓扑不变量**，见 knots 模块的说明。

    n_beads: 链长。闭环上结区可能跨过接缝，此时 start > end，
             索引要按模 n_beads 绕回去。默认 None = 取 len(coords)。
             显式传入是为了让调用方在只给了子段坐标时也能算对。
    """
    r = np.asarray(coords, dtype=float)
    n = int(n_beads) if n_beads is not None else r.shape[0]
    if start <= end:
        idx = np.arange(start, end + 1)
    else:
        idx = np.concatenate([np.arange(start, n), np.arange(0, end + 1)])
    if idx.size < 4:
        return 0.0
    # 结区是**开链片段**，按开链算 —— 强行闭合会把结区外的走向也算进来
    return writhe(r[idx % n], closed=False)


def twist(coords: np.ndarray, frames: np.ndarray) -> float:
    """可扭转链的总 twist。需要每个 bead 的局部参考系（patch 位置推出）。"""
    raise NotImplementedError(
        "twist belongs to the twistable-chain model of step 02, which was put on hold "
        "on 2026-08-12 (see docs/07 C4); step 03 is torsion-free"
    )


def linking_number(coords: np.ndarray, frames: np.ndarray) -> float:
    """Lk = Tw + Wr（Calugareanu-White-Fuller）。

    步骤 02 的强检验：关掉 topo 段跑长程，Lk 必须严格守恒、数值上不漂移。
    """
    raise NotImplementedError(
        "linking_number needs twist(), which belongs to step 02 (on hold since "
        "2026-08-12, see docs/07 C4)"
    )
