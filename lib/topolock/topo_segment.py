"""topo II 结合段的选取与重定位。

上游 NAR 50:4659 (2022) 的实现是：把 topo 结合的那一段（默认 50 bead）换成另一种
原子类型，对该类型用 `pair_style soft` 代替 WCA，于是链段以 Boltzmann 概率
~exp(-dE) 互穿。软核势垒 A = 2 k_BT。

    pair_style hybrid lj/cut 1.12246 soft 1.12246
    pair_coeff * * lj/cut 1.0 1.0 1.12246
    pair_coeff * 4 soft  2.0 1.12246
    pair_coeff * 5 soft 20.0 1.12246

**`*` 通配符只展开成上三角**（这是唯一值得注意的地方）：LAMMPS `Pair::coeff` 的
内层循环是 `for (j = MAX(jlo, i); j <= jhi; j++)`，所以

    pair_coeff * 4    ->  只写 (1,4) (2,4) (3,4) (4,4)     i=5 那轮 MAX(4,5)=5 > 4，跳过
    pair_coeff * 5    ->  只写 (1,5) (2,5) (3,5) (4,5) (5,5)

即 `* 4` **从不触及 (4,5)**；(4,5) 的高势垒完全来自 `* 5` 那一行。两行触及的 pair
集合互不相交，**先后顺序无关**（实测互换后 15 个 pair 的能量逐一相同）。

净效果：type 4 对 type 1/2/3/4 都软（A=2，可穿 —— 自由 DNA 的 type 1 穿过 topo 段
正是靠这条），type 5 对所有类型都硬（A=20）。
实测 r=0.5σ：E(1-4)=E(4-4)=2.34，E(4-5)=E(1-5)=23.41 k_BT，E(1-1)=16129（LJ 硬核）。

真正的风险是**漏写 `* 5` 那一行**：那样 (4,5) 会退回 `* * lj/cut` 的 LJ 硬核。数值上
仍然挡得住，但机制就跟设计不符了（记忆势垒本该是可调的 softMem，不是 WCA）。

这条规则**不带角度、弯折、手性偏好**，即计划文档 2.4 节的「规则一：随机近接
规则」—— 正是实验 1 明确要求使用的对称规则。

## 三种原子类型的语义（读上游 C++ 源码确认，与直觉不同）

    type 1  自由 DNA
    type 4  topo II 当前占据的段，软核 A=2，**可以被穿过**
    type 5  topo II **刚刚离开**的段，软核 A=20，实际穿不过去

type 5 不是"段边界"，而是**一次跳跃的记忆**：跳走后旧段先变成 5，再下一次成功
跳跃时才恢复成 1。所以任意时刻链上最多有一个 type 4 段和一个 type 5 段。
上游 `2.RandomJump/README.md` 明确写了这个三类型方案。

重定位时三步的**顺序不能颠倒**：

    1. 所有 type 5 -> type 1     （抹掉上上次的记忆）
    2. 所有 type 4 -> type 5     （这次离开的段变成记忆）
    3. 新段        -> type 4

先做 2 再做 1 会把刚写进去的 5 立刻抹掉，记忆机制失效。

## 上游的 srand bug —— 不要复制

`1.Static/MASTERFILES/Topo2_random_region.c++` 读了 `argv[4]` 当种子却**从未调用
`srand()`**，所以 `rand()` 从默认种子 1 开始，上游 64 个副本的 topo 段落在**完全
相同**的位置。这是 bug，不是设计。本模块一律用调用方传入的
`numpy.random.Generator`，每个副本独立播种。

## 两种窗口约定（上游自己不一致）

    behind   ids = [loc-L, loc-1]           Static / RandomJump 外部程序，
                                            以及 fix topoII 的全部四种模式
    centred  ids = [loc-L//2, loc+L//2-1]   JumpToMaxDens 外部程序

即上游的 `fix topoII jump2maxdens` 和外部程序 `Topo2_maxdens_jump.c++` 对同一个
中心点放的**不是同一段**。本模块把它做成显式参数，默认 "behind"（覆盖上游三个
外部程序里的两个，也是 步骤 01 复现要对齐的那个）。

## 重定位改用 set 命令

上游每 1000 步 `write_data` -> 外部 C++ 改文件 -> `clear` + `read_data`，这是
288 GB 日志膨胀的来源（上游 README 自述，对比走 fix 只要 14.5 GB）。这里改用
LAMMPS 的 `set` 命令在驱动进程内完成，逻辑等价，不落盘、不 clear、时间步连续。
"""

from __future__ import annotations

from typing import Literal, Sequence

import numpy as np

Placement = Literal["static", "random", "max_density"]
Window = Literal["behind", "centred"]

__all__ = [
    "Placement",
    "Window",
    "segment_beads",
    "infer_loc",
    "choose_loc",
    "choose_segment",
    "max_density_loc",
    "set_commands",
    "id_ranges",
    "DENSITY_EXPONENT",
]

# 上游 Topo2_maxdens_jump.c++ 用 R = w^0.588 作为统计局部密度的球半径，
# 0.588 是自回避行走的 Flory 指数，w = topo 段长度，所以 R 恰是一段
# 长度为 w 的 SAW 子链的典型回转尺度。
DENSITY_EXPONENT = 0.588


def segment_beads(
    loc: int,
    seg_len: int,
    n_beads: int,
    *,
    window: Window = "behind",
) -> np.ndarray:
    """返回 topo 段覆盖的 bead 序号（0-based，已对 n_beads 取模）。

    loc 是"锚点"bead 的 0-based 序号，其含义取决于 window：

        behind   段落在 loc **之前**：[loc-seg_len, loc-1]，不含 loc
        centred  段以 loc 为中心：    [loc-seg_len//2, loc+seg_len//2-1]

    返回的数组按沿链顺序排列，长度恰为 seg_len。闭环上任何 loc 都合法。
    """
    if seg_len <= 0:
        raise ValueError(f"seg_len must be positive, got {seg_len}")
    if seg_len > n_beads:
        raise ValueError(f"seg_len={seg_len} exceeds chain length n_beads={n_beads}")

    if window == "behind":
        offset = -seg_len
    elif window == "centred":
        # 上游写的是 int(loc - topo2size/2. + i)，即 seg_len//2 向下取整
        offset = -(seg_len // 2)
    else:
        raise ValueError(f"unknown window: {window!r}")

    return (loc + offset + np.arange(seg_len)) % n_beads


def infer_loc(
    beads: Sequence[int],
    n_beads: int,
    *,
    window: Window = "behind",
) -> int:
    """`segment_beads` 的逆运算：从段覆盖的 bead 序号反推锚点 loc。

    热重启时用：老 run 只留下轨迹，段的位置得从"哪些珠子是 type 4"读回来，
    再折算成 topo_log 里记的那个 loc，续跑前后的事件表才对得上。

    段在闭环上连续，但 atom id 会在接缝处断开（如 980..999 + 0..29），
    所以不能直接取 min/max。判据是**闭环上的端点**：唯一那个后继不在段内的
    珠子是段尾，唯一那个前驱不在段内的是段首。
    """
    ids = set(int(b) % n_beads for b in beads)
    if not ids:
        raise ValueError("the segment is empty")
    head = [b for b in ids if (b - 1) % n_beads not in ids]
    tail = [b for b in ids if (b + 1) % n_beads not in ids]
    if len(head) != 1 or len(tail) != 1:
        raise ValueError(
            f"the segment is not contiguous on the ring: {len(head)} starts, "
            f"{len(tail)} ends, {len(ids)} beads"
        )

    if window == "behind":
        return (tail[0] + 1) % n_beads
    if window == "centred":
        return (head[0] + len(ids) // 2) % n_beads
    raise ValueError(f"unknown window: {window!r}")


def max_density_loc(coords: np.ndarray, seg_len: int) -> int:
    """按上游 `Topo2_maxdens_jump.c++:177-203` 的判据找局部密度最高的 bead。

    coords 必须是 **unwrapped** 坐标 (n_beads, 3)。上游外部程序用的是
    `x + Lx*ix`，即 unwrapped，且**不做最小镜像**；LAMMPS 里那个 `fix topoII`
    反而用了 wrapped 坐标（`fix_topo2.cpp:494-499` 没调 `domain->unmap`），
    两者行为不同。以外部程序为准 —— 论文的结果是它跑出来的。

    密度定义：以每个 bead 为心、半径 R = seg_len**0.588 的球内的 bead 计数
    （含自身，故恒 >= 1），严格小于号。取计数最大者；并列时取序号最小的
    （上游用严格 > 做单趟 argmax，等价于首个命中者胜出，np.argmax 语义相同）。
    """
    coords = np.ascontiguousarray(coords, dtype=float)
    if coords.ndim != 2 or coords.shape[1] != 3:
        raise ValueError(f"coords must have shape (n,3), got {coords.shape}")

    radius = float(seg_len) ** DENSITY_EXPONENT
    # 上游是 O(N^2) 双重循环。N ~ 10^3 时距离矩阵只有 8 MB，直接算比建
    # KD-tree 更快，也避免依赖 scipy（conda 的 lammps 环境里没有 scipy）。
    d2 = np.sum((coords[:, None, :] - coords[None, :, :]) ** 2, axis=-1)
    counts = np.count_nonzero(d2 < radius * radius, axis=1)
    return int(np.argmax(counts))


def choose_loc(
    n_beads: int,
    placement: Placement,
    *,
    rng: np.random.Generator,
    seg_len: int = 50,
    coords: np.ndarray | None = None,
) -> int:
    """按放置策略选出锚点 bead 序号（0-based）。

    static / random 都是沿链均匀随机；两者的区别在于**调用频率**（static 只在
    t=0 调一次，random 每个周期调一次），不在选法，所以这里走同一条路径。
    max_density 需要传 unwrapped 的 coords。
    """
    if placement in ("static", "random"):
        return int(rng.integers(n_beads))
    if placement == "max_density":
        if coords is None:
            raise ValueError("placement='max_density' requires unwrapped coords")
        return max_density_loc(coords, seg_len)
    raise ValueError(f"unknown placement: {placement!r}")


def choose_segment(
    n_beads: int,
    seg_len: int,
    placement: Placement,
    *,
    rng: np.random.Generator,
    coords: np.ndarray | None = None,
    window: Window | None = None,
) -> np.ndarray:
    """选点 + 展开成 bead 序号数组，是 choose_loc + segment_beads 的组合。

    window 为 None 时按上游各自的约定取默认：max_density 用 centred，
    其余用 behind。想要跨策略统一就显式传值。
    """
    if window is None:
        window = "centred" if placement == "max_density" else "behind"
    loc = choose_loc(n_beads, placement, rng=rng, seg_len=seg_len, coords=coords)
    return segment_beads(loc, seg_len, n_beads, window=window)


def id_ranges(bead_ids: Sequence[int]) -> list[tuple[int, int]]:
    """把一组 atom id 压成连续区间 [(lo, hi), ...]，供 `set atom lo*hi` 使用。

    topo 段在闭环上连续，但跨接缝时 atom id 会断成两段（例如 N=1000、
    段覆盖 bead 980..1029 -> id 981..1000 和 1..30），所以最多两个区间；
    这里不假设这一点，通用地做游程压缩。
    """
    ids = np.unique(np.asarray(bead_ids, dtype=np.int64))
    if ids.size == 0:
        return []
    breaks = np.nonzero(np.diff(ids) != 1)[0]
    starts = np.concatenate(([0], breaks + 1))
    ends = np.concatenate((breaks, [ids.size - 1]))
    return [(int(ids[s]), int(ids[e])) for s, e in zip(starts, ends)]


def set_commands(
    beads: np.ndarray,
    *,
    core_type: int = 4,
    memory_type: int = 5,
    bulk_type: int = 1,
    id_of_bead: np.ndarray | None = None,
    recycle: bool = True,
) -> list[str]:
    """生成把 topo 段挪到 `beads` 的 LAMMPS `set` 命令序列。

    beads: 新 topo 段覆盖的 bead 序号（0-based），一般来自 segment_beads()。
    id_of_bead: bead 序号 -> LAMMPS atom id 的映射。为 None 时用恒等映射
        (bead i -> atom id i+1)。上游的 Eq.5_1.N1000.data 满足恒等映射
        （已用 datafile.contour_order() 验证：沿 bond 走一圈恰好是 1..N），
        但**这不是 LAMMPS data 文件的普遍性质** —— 该文件的 Atoms 行本身
        就不是按 id 排序的。用自己生成的构型时请显式传入映射。
    recycle: 是否发出前两条"回收"命令。首次放置（t=0，链上还没有 4/5）时
        传 False 可以省掉两条空操作。

    返回的命令按顺序喂给 lammps.command() 即可。顺序是语义的一部分，
    见模块 docstring 里的三步说明。
    """
    beads = np.asarray(beads, dtype=np.int64)
    if id_of_bead is None:
        atom_ids = beads + 1
    else:
        atom_ids = np.asarray(id_of_bead, dtype=np.int64)[beads]

    cmds: list[str] = []
    if recycle:
        # 顺序不能反：先清掉上上次的记忆，再把这次离开的段标成记忆。
        cmds.append(f"set type {memory_type} type {bulk_type}")
        cmds.append(f"set type {core_type} type {memory_type}")
    for lo, hi in id_ranges(atom_ids):
        cmds.append(f"set atom {lo}*{hi} type {core_type}")
    return cmds
