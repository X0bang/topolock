"""CTD 桥联：动态的 DNA-DNA 桥，用 `fix restrain bond` 实现（步骤 04）。

建模依据（逐条出处见 `04-exp2-ctd/plan.md` §3）：

  E1  lump 形成**依赖 CTD**，但**不依赖催化活性**（Y803F 照样成 lump）
      -> 桥联与 strand passage 是两个独立开关，桥的 bridger **不催化**
  E2  每个 lump 里 75% 只有单个 topo IIα 二聚体 -> **价数上限 1-2**
  E5  topo IIα 单独在 <=100 pM 就能触发聚合物塌缩，**Hill n = 10**
      -> 压实是**十来个 bridger 协同**的结果，不是单个二聚体
  E6  该压实抗张力可达 **1.5 pN**，不需要 ATP -> `k` 的标定手柄
  E9  CTD 的作用等价于"提高酶在底物附近的局部浓度"（PEG 可替代）
  E11 WT 扣住 DNA 不放、ΔCTD 放掉 -> `k_off` 就是 CTD 的建模位置

为什么用 `fix restrain` 而不是 `fix bond/create`（三条都是 2026-08-14 实测）：

  1. `fix bond/create` 的 cutoff **不能超过 pair cutoff**（本项目是 1.12246 sigma），
     而 r_bind 要 1.2-2 sigma -> 硬 ERROR。
  2. `special_bonds fene` = `lj/coul 0 1 1`，建一条真 bond 会**关掉这一对的
     pairwise**，等于给拓扑体系开一条零排斥的假穿越通道。
     `fix restrain` **不排除 pairwise** —— 实测被桥的一对停在 0.965 sigma、
     E_pair 均值 2.61 kT、200/200 帧非零。
  3. 真 bond 会让 `datafile.contour_order()` 直接抛 ValueError（它要求
     n_bonds == n_atoms 且每珠度数 2），判型链路全线失效。
     `fix restrain` **不进 bond topology**，`bonds` 计数全程不变。

🔴 三条硬约束，违反了不报错或者崩得莫名其妙：

  A. **`fix` / `unfix` 之后的下一条 `run` 必须 `pre yes`。**
     加桥后接 `pre no` -> 桥**静默失效**；拆桥后接 `pre no` -> **SIGSEGV**，
     无任何 LAMMPS 报错。所以桥只能在 **cycle 边界**增删（driver 的下一个
     cycle 起手就是 `pre yes`），**不能**在 `passage_every` 的子 run 之间动。
     附带后果：`tau_res` 的时间分辨率下限 = `chunk`。
  B. **`fix restrain` 不进 restart**，续跑时静默消失（实测被桥两珠 20000 步内
     从 1.34 飘到 12.38 sigma）。桥的状态必须自己存进 checkpoint 再重发，
     且 `born_step` 要一起存 —— 否则 `k_off` 的时钟在续跑点被重置。
  C. **谐振子没有 cutoff，力线性无界**，实测拉力 ~1140 eps/sigma 就
     `Bad FENE bond`。建桥前必须查 `2K|d-r0| < max_force`。

本模块**不 import lammps**（纯计算层），只吐命令字符串，跟 `topo_segment` 同构。
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np

__all__ = ["Bridge", "BridgeSet", "candidate_pairs", "cell_neighbors"]


# =============================================================================
# 候选对搜索
# =============================================================================
#
# 为什么要 cell list 而不是朴素 O(N^2)：实测 `c[:,None]-c[None,:]` 在 N=1000 上是
# **36.7 ms/次**，而一个 chunk=1000 步只要 159 ms —— 白丢 23%。cell list 是 1-2 ms。
#
# 🔴 挑法必须是 **r_bind 球内均匀随机**。任何带几何偏好的挑法（"挑最近的"、
# "挑局部密度最高的"）都会把方向性偏好塞进本该对称的规则里，用它测出
# `B_topo > 0` 是循环论证 —— 同 `topo_segment.max_density` 那条禁令。

_HASH = np.array([73856093, 19349663, 83492791], dtype=np.int64)


def cell_neighbors(coords: np.ndarray, cell: float) -> tuple[np.ndarray, dict]:
    """把珠子分箱，返回 (每珠的格坐标哈希, 哈希 -> 珠子下标数组)。"""
    ijk = np.floor((coords - coords.min(axis=0)) / cell).astype(np.int64)
    key = (ijk * _HASH).sum(axis=1)
    order = np.argsort(key, kind="stable")
    ks = key[order]
    starts = np.flatnonzero(np.r_[True, ks[1:] != ks[:-1]])
    lut = {int(ks[s]): g for s, g in zip(starts, np.split(order, starts[1:]))}
    return ijk, lut


_SHIFTS = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)],
                   dtype=np.int64)


def candidate_pairs(coords: np.ndarray, *, r_bind: float, min_sep: int,
                    rng: np.random.Generator, n_want: int,
                    exclude: set[int] | None = None, ring: bool = True) -> list[tuple[int, int]]:
    """在 r_bind 内、沿链间隔 > min_sep 的珠对里**均匀随机**取最多 n_want 对。

    Parameters
    ----------
    coords : (N, 3)
        **必须是 unwrapped 坐标**。折叠坐标会造出跨盒子的假邻近，同
        `knots.py` 的那条约束。
    min_sep :
        沿链最小间隔，对应计划文档 2.4 的 n_local。排除"链自己拐了个弯"造成的
        假并置。必须 >= 2。
    exclude :
        已经被占用的珠子下标（价数上限：一个珠子最多进一条桥）。
    ring :
        True 时沿链距离按环取模。

    Returns
    -------
    list[(i, j)]，0-based 珠子下标，i < j，互不共用珠子。
    """
    if min_sep < 2:
        raise ValueError(f"min_sep must be at least 2, got {min_sep}")
    n = len(coords)
    taken = set(exclude or ())
    _, lut = cell_neighbors(coords, r_bind)
    ijk = np.floor((coords - coords.min(axis=0)) / r_bind).astype(np.int64)

    out: list[tuple[int, int]] = []
    for i in rng.permutation(n):
        if len(out) >= n_want:
            break
        i = int(i)
        if i in taken:
            continue
        keys = ((ijk[i] + _SHIFTS) * _HASH).sum(axis=1)
        near = [lut[int(kk)] for kk in keys if int(kk) in lut]
        if not near:
            continue
        j = np.concatenate(near)
        j = j[j != i]
        if j.size == 0:
            continue
        sep = np.abs(j - i)
        if ring:
            sep = np.minimum(sep, n - sep)
        j = j[sep > min_sep]
        if j.size == 0:
            continue
        j = j[np.linalg.norm(coords[j] - coords[i], axis=1) < r_bind]
        j = np.array([x for x in j if int(x) not in taken], dtype=np.int64)
        if j.size == 0:
            continue
        pick = int(rng.choice(j))
        out.append((min(i, pick), max(i, pick)))
        taken.add(i)
        taken.add(pick)
    return out


# =============================================================================
# 桥的账本
# =============================================================================

@dataclass
class Bridge:
    """一条桥。`fid` 是 LAMMPS 的 fix ID，全局唯一（复用 ID 也可以，实测吞吐
    完全一样，但唯一 ID 让日志能对上）。`i`/`j` 是 0-based 珠子下标。"""

    fid: str
    i: int
    j: int
    born_step: int


class BridgeSet:
    """维护同时存在的若干条桥，按 cycle 边界增删。

    生命周期与 driver 的耦合点只有两处：`update()` 在 cycle 末尾调用（那时下一条
    `run` 必然是 `pre yes`，满足约束 A），`state()` / `restore_commands()` 供
    checkpoint 用（约束 B）。
    """

    def __init__(self, *, n_bridge: int, r_bind: float, k: float, r0: float,
                 k_off: float, min_sep: int = 10, max_force: float = 300.0,
                 max_attempts: int = 3) -> None:
        if n_bridge < 0:
            raise ValueError(f"n_bridge must be >= 0, got {n_bridge}")
        if not 0.0 <= k_off <= 1.0:
            raise ValueError(f"k_off is a per-cycle probability, got {k_off}")
        self.n_bridge = n_bridge
        self.r_bind = r_bind
        self.k = k
        self.r0 = r0
        self.k_off = k_off
        self.min_sep = min_sep
        self.max_force = max_force
        self.max_attempts = max_attempts
        self.live: dict[str, Bridge] = {}
        self._next = 0
        self.n_formed = 0
        self.n_broken = 0
        self.n_rejected_force = 0

    # -- 查询 ---------------------------------------------------------------
    @property
    def busy(self) -> set[int]:
        """已经进了桥的珠子下标（价数上限用）。"""
        return {b for br in self.live.values() for b in (br.i, br.j)}

    def state(self) -> list[dict]:
        """存进 checkpoint 的载荷。**`born_step` 必须一起存**（约束 B）。"""
        return [asdict(b) for b in self.live.values()]

    # -- 主入口 -------------------------------------------------------------
    def update(self, coords: np.ndarray, rng: np.random.Generator, step: int
               ) -> tuple[list[str], list[dict]]:
        """在一个 cycle 边界上断桥 + 建桥。

        Returns
        -------
        (commands, events)
            `commands` 按顺序发给 LAMMPS；`events` 写进 `ctd_log.tsv`。
        """
        cmds: list[str] = []
        events: list[dict] = []
        if self.n_bridge == 0:
            return cmds, events

        # --- 断：每条桥独立掷骰子，tau_res = chunk / k_off -------------------
        for fid in [f for f, b in self.live.items() if rng.random() < self.k_off]:
            b = self.live.pop(fid)
            cmds.append(f"unfix {fid}")
            self.n_broken += 1
            events.append({"step": step, "action": "break", "fid": fid,
                           "i": b.i, "j": b.j, "age": step - b.born_step})

        # --- 建：补到 n_bridge ----------------------------------------------
        need = self.n_bridge - len(self.live)
        if need <= 0:
            return cmds, events
        pairs = candidate_pairs(
            coords, r_bind=self.r_bind, min_sep=self.min_sep, rng=rng,
            n_want=need * self.max_attempts, exclude=self.busy,
        )
        for i, j in pairs:
            if len(self.live) >= self.n_bridge:
                break
            d = float(np.linalg.norm(coords[i] - coords[j]))
            # 约束 C：谐振子无 cutoff，拉力过大会拉爆 FENE（实测 ~1140 eps/sigma）
            if 2.0 * self.k * abs(d - self.r0) > self.max_force:
                self.n_rejected_force += 1
                continue
            self._next += 1
            fid = f"ctd{self._next}"
            self.live[fid] = Bridge(fid, i, j, step)
            cmds.append(self._fix_command(fid, i, j))
            self.n_formed += 1
            events.append({"step": step, "action": "form", "fid": fid,
                           "i": i, "j": j, "age": 0})
        return cmds, events

    def adopt(self, entries: list[dict]) -> None:
        """把**已经在 LAMMPS 里活着**的桥登记进账本，**不发任何命令**。

        用在制备段之后：制备用 N_prep 条桥把链压实，收尾时只 `unfix` 多余的，
        留下的那 `n_bridge` 条**继续有效**，由生产段的账本接管。

        🔴 **为什么不能像先前那样"全拆掉让生产段重建"**（2026-08-15 pilot 抓到）：
        拆到重建之间有个**零桥窗口**，团会趁机胀开（实测 R_g 从约 10.5 胀到 15–21），
        然后生产段得从头把它压回去 —— 而压实是**成核受限**的慢过程，
        2×10⁶ 步都不够，导致**整个主测量段都是瞬态**。
        用一个干净的 `born_step` 换来这个，账算反了。

        `born_step` 允许为**负**，表示"生产计时开始之前就存在"。
        这样 `age = step - born_step` 仍然是真实寿命，τ_res 统计是精确的而不是近似。
        """
        for e in entries:
            fid = str(e["fid"])
            self.live[fid] = Bridge(fid, int(e["i"]), int(e["j"]), int(e["born_step"]))
            self._next = max(self._next, int(fid.removeprefix("ctd") or 0))

    # -- 续跑 ---------------------------------------------------------------
    def restore_commands(self, entries: list[dict], coords: np.ndarray) -> list[str]:
        """从 checkpoint 恢复：重发 fix，并保留原来的 `born_step`。

        ⚠️ 重发前仍要查约束 C —— 被拉开的旧桥（实测可到 12 sigma）重发时的瞬时
        拉力可能已经超标。超标的桥**丢弃并计数**，不要硬发，那是一小时后的
        `Bad FENE bond`。
        """
        cmds: list[str] = []
        for e in entries:
            i, j = int(e["i"]), int(e["j"])
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if 2.0 * self.k * abs(d - self.r0) > self.max_force:
                self.n_rejected_force += 1
                continue
            fid = str(e["fid"])
            self.live[fid] = Bridge(fid, i, j, int(e["born_step"]))
            self._next = max(self._next, int(fid.removeprefix("ctd") or 0))
            cmds.append(self._fix_command(fid, i, j))
        return cmds

    def _fix_command(self, fid: str, i: int, j: int) -> str:
        # LAMMPS 的 atom ID 是 1-based
        return (f"fix {fid} all restrain bond {i + 1} {j + 1} "
                f"{self.k} {self.k} {self.r0}")
