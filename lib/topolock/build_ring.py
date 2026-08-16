"""生成闭环 (ring) DNA 的 LAMMPS data 文件。

两种链模型：

**plain**  —— 无扭转，1 原子/bead。对应 NAR 2022 的 nicked plasmid 模型，
             步骤 01 复现和 步骤 03 压缩组用这个。

**twistable** —— Brackley Model 1 的 patchy bead，4 原子/bead
             （core + 沿 u/f/v 三个轴的 patch），配 fix rigid 积分。
             弯曲 = angle cosine(core,core,core)，
             扭转 = 两个 dihedral harmonic(K=kt/2, n=1, d=-1)，
             对齐 = angle cosine(patch_u, core, core_next)。
             步骤 02 之后用这个。

**ΔLk 的施加**：不改势函数，在构型生成时以拓扑方式注入 —— 沿链给相邻 bead 的
参考系加恒定扭转偏置，闭合条件保证 Lk 取整数。闭环 + topo 段以外全硬核 WCA
的情况下 MD 过程中 Lk 严格守恒，这是超螺旋质粒模拟的标准做法。

依据：《Models for twistable elastic polymers in Brownian dynamics, and their
implementation for LAMMPS》，J. Chem. Phys. 140:135103 (2014)。
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .datafile import DataFile, read_data, write_data

__all__ = ["build_plain_ring", "build_twistable_ring", "add_proteins"]

# 上游 Eq.5_1.N1000.data 实测的平均键长。FENE(K=30, R0=1.6, eps=1, sigma=1) 加
# WCA 在 T=1 下的平衡键长就在这附近，照抄省得再标定一次。
DEFAULT_BOND_LENGTH = 0.97


def _coiled_torus(n: int, m: int, aspect: float) -> np.ndarray:
    """绕在环面上、沿大圆只走一圈的盘绕闭曲线，(m, 1) 环面结 —— **即 unknot**。

        x = (A + a cos(m t)) cos t
        y = (A + a cos(m t)) sin t
        z =      a sin(m t)                 t in [0, 2 pi),  a = aspect * A

    (p, q) 环面结在 q = 1 时是平凡结，与 p 无关。所以不管绕多少圈，这条曲线
    一定不打结 —— 跟蛇形回路一样是**构造上保证**，不是事后判型判出来的。

    比蛇形回路好在**没有角点**。等弧长重采样在直角处会把弦长压到弧长的 1/sqrt(2)
    （实测最短键 0.72 sigma，加扰动后 0.55），而 `bond_style fene` 自带的那份 WCA
    在 r=0.55 时约 5e3 k_BT —— 第一个时间步就炸。光滑曲线上弦长约等于弧长，
    键长天然均匀。（磨圆重采样试过，12 轮只把 0.711 抬到 0.721，救不回来。）

    这里返回的是 A = 1 的形状，总长由调用方缩放到 n * bond_length。
    """
    t = np.linspace(0.0, 2.0 * np.pi, 8 * n, endpoint=False)   # 先密采样再按弧长抽稀
    rr = 1.0 + aspect * np.cos(m * t)
    dense = np.stack([rr * np.cos(t), rr * np.sin(t), aspect * np.sin(m * t)], axis=1)
    return _resample_closed(np.vstack([dense, dense[:1]]), n)


def _resample_closed(waypoints: np.ndarray, n: int) -> np.ndarray:
    """把闭合折线按弧长等距重采样成 n 个点（不重复首点）。"""
    seg = np.diff(waypoints, axis=0)
    length = np.concatenate([[0.0], np.cumsum(np.linalg.norm(seg, axis=1))])
    total = length[-1]
    want = np.linspace(0.0, total, n, endpoint=False)
    k = np.clip(np.searchsorted(length, want, side="right") - 1, 0, len(seg) - 1)
    frac = ((want - length[k]) / np.maximum(np.linalg.norm(seg[k], axis=1), 1e-12))[:, None]
    return waypoints[k] + frac * seg[k]


def build_plain_ring(n_beads: int, out_path: Path, *, seed: int, n_atom_types: int = 5,
                     bond_length: float = DEFAULT_BOND_LENGTH,
                     jitter: float = 0.02, aspect: float = 0.25,
                     box_half: float = 80.0) -> Path:
    """写出无扭转闭环的 LAMMPS data 文件，返回写出的路径。

    n_atom_types 默认 5，是为了给 topo 段留出类型位：
    type 1 = 普通 DNA bead，type 4 = topo 当前占据的软核段（可穿），
    type 5 = topo **刚离开**的段。

    type 5 不是"段边界"—— 它是一次跳跃的记忆：势垒 A=20 k_BT，让刚穿完的地方
    在下一次重定位前不会被穿回去。详见 topo_segment 模块的说明。

    类型的实际指派由 topo_segment 在运行时用 `set` 命令完成，本函数写出的链
    **全是 type 1**。

    形状：**环面盘绕曲线**（见 `_coiled_torus`），N=1000 时外径约 25 sigma。

    ⚠️ **为什么不用"一个平面大圆"** —— 那是最直观的写法，实测是个性能陷阱：
    N=1000 的圆半径 154 sigma，盒子被撑到 ±174，`neighbor bin` 的分箱数是上游
    ±80 盒子的约 10 倍，**吞吐掉到 1/5.8**（7368 -> 1260 步/秒，2026-08-12 实测）。
    而且这个代价跟着整条生产轨迹走，不只是压缩阶段。

    ⚠️ 拓扑上为什么可靠：(m, 1) 环面结**恒为平凡结**，与 m 无关；而步骤 03 的
    压缩阶段**全程硬核 WCA**（topo 段要等压缩结束才放），链不可能自穿。所以压完
    仍然是 unknot —— 这正是 03 需要的干净无结起点，实测已验证。

    盘绕圈数 m 由链长定：相邻两圈沿大圆的间距是 2*pi*A/m，而 A 由总弧长定，
    解出来 m ~ sqrt(n * bond_length) 时间距落在 4 sigma 左右，既不重叠也不浪费体积。

    jitter 是各向同性扰动。不能省：完美对称构型是驻点，压缩时容易保持对称性、
    塌成一个盘而不是球状线团。

    box_half 是盒子半边长，默认 80 与上游 `Eq.5_1.N1000.data` 一致 —— 无 confinement
    的基准跑要让链自由伸展到 R_g ~ 22，盒子小了会自己跟自己的镜像相互作用。
    """
    if n_beads < 4:
        raise ValueError(f"a ring needs at least 4 beads, got {n_beads}")
    if n_atom_types < 5:
        raise ValueError(
            f"n_atom_types must be at least 5 to leave room for the topo segment "
            f"(type 4 = soft, type 5 = just-left memory), got {n_atom_types}"
        )

    rng = np.random.default_rng(seed)
    target = n_beads * bond_length            # 想要的总弧长

    m = max(2, int(round(np.sqrt(target))))
    shape = _coiled_torus(n_beads, m, aspect)
    # 各向同性缩放到目标总弧长。缩放不改变拓扑，也不改变"无角点"这个性质。
    total = np.linalg.norm(np.diff(np.vstack([shape, shape[:1]]), axis=0), axis=1).sum()
    coords = shape * (target / total)
    coords -= coords.mean(axis=0)             # 摆到原点，压缩阶段少走一步
    coords += rng.normal(scale=jitter, size=coords.shape)

    extent = np.abs(coords).max()
    if extent >= box_half:
        raise ValueError(
            f"the generated ring reaches {extent:.1f} sigma but the box half-width is "
            f"{box_half}; raise box_half or lower n_beads"
        )
    box = np.array([[-box_half, box_half]] * 3, dtype=float)

    # 键 k 连 bead k 与 bead k+1（最后一条绕回 bead 1），角 k 以 bead k+1 为顶点。
    # **id 顺序即 contour 顺序**，这是 contour_order() 会验证的性质。
    ids = np.arange(1, n_beads + 1)
    nxt = np.roll(ids, -1)
    bonds = np.stack([np.ones(n_beads, dtype=np.int64), ids, nxt], axis=1)
    prv = np.roll(ids, 1)
    angles = np.stack([np.ones(n_beads, dtype=np.int64), prv, ids, nxt], axis=1)

    df = DataFile(
        n_atoms=n_beads,
        n_atom_types=n_atom_types,
        # 上游的力场给 bond_coeff 1 和 2 都赋了值，所以 data 文件要声明 2 种键型，
        # 否则 read_data 之后 `bond_coeff 2` 会报 "Invalid bond type"。
        n_bond_types=2,
        n_angle_types=1,
        box=box,
        masses={i: 1.0 for i in range(1, n_atom_types + 1)},
        mol=np.ones(n_beads, dtype=np.int64),
        types=np.ones(n_beads, dtype=np.int64),
        coords=coords,
        images=np.zeros((n_beads, 3), dtype=np.int64),
        velocities=None,
        bonds=bonds,
        angles=angles,
        title=(f"plain unknotted ring, N={n_beads}, b={bond_length}, seed={seed} "
               "-- topolock.build_ring.build_plain_ring"),
    )

    # 自检：写出去之前先确认它真的是一条单闭环，且 id 序 == contour 序。
    # 这两条是下游所有拓扑分析的前提，错了不会报错，只会把结型算错。
    order = df.contour_order()
    if not np.array_equal(order, ids):
        raise RuntimeError(
            f"the generated ring is not in contour order: order[:5]={order[:5]}"
        )
    b = np.linalg.norm(np.diff(np.vstack([coords, coords[:1]]), axis=0), axis=1)
    if b.max() >= 1.6:
        raise RuntimeError(
            f"bond length {b.max():.3f} reaches the FENE limit R0=1.6; lower jitter "
            f"or raise bond_length"
        )

    # 键长下界也要查：`bond_style fene` **自带一份 WCA**（`special_bonds fene` 关掉的
    # 是 pairwise 那份），r=0.55 时那一项约 5e3 k_BT，第一个时间步就给出天文数字的力。
    if b.min() < 0.80:
        raise RuntimeError(
            f"bond length {b.min():.3f} is deep inside the WCA core carried by "
            "bond_style fene itself; the first timestep would blow up"
        )

    # 非键最近距离。**这条检查是有来历的**：中间试过的平面蛇形回路，回程直接从最后
    # 一行竖直穿了回去，曲线自交，最近距离只有 0.09 sigma —— 拓扑上也不再是平面
    # 简单闭曲线。O(N^2) 对 N ~ 10^3 只要几十毫秒，一次性开销，别为了省它放过 bug。
    d2 = ((coords[:, None, :] - coords[None, :, :]) ** 2).sum(-1)
    np.fill_diagonal(d2, np.inf)
    k = np.arange(n_beads)
    d2[k, (k + 1) % n_beads] = np.inf          # 成键相邻不算（special_bonds fene 关掉了）
    d2[(k + 1) % n_beads, k] = np.inf
    d_min = float(np.sqrt(d2.min()))
    if d_min < 0.85:
        raise RuntimeError(
            f"two non-bonded beads are only {d_min:.3f} sigma apart, well inside the "
            "WCA core -- the generated curve is self-intersecting, so it is neither a "
            "valid starting configuration nor provably unknotted"
        )

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    write_data(df, out_path, timestep=0)
    return out_path


def add_proteins(src: Path, out_path: Path, *, n_prot: int, seed: int,
                 prot_type: int = 6, r_min: float = 1.1,
                 max_tries_per_atom: int = 2000) -> Path:
    """往已有的 data 文件里**追加 n_prot 个自由扩散的蛋白珠**，写出新文件。

    Brackley 线（显式模型）的初态构建。与 `build_plain_ring` 分成两步而不是
    合成一个函数，是因为**环的那些自检必须在没有蛋白时跑** ——
    `contour_order()` 要求 `n_bonds == n_atoms` 且每个珠子度数恰好 2，
    加完蛋白就再也过不了（蛋白无键，度数 0）。所以顺序只能是
    「建环 -> 自检 -> 追加蛋白」，反过来自检就成了摆设。

    约定（下游好几处默认它，改之前先全仓库搜一遍）:

      🔴 **DNA 占 atom id 1..N，蛋白占 N+1..N+M。** `lmp.gather_atoms` 按 id 升序
         返回，所以 `driver._unwrapped_coords` 只要取前 N 行就是 DNA，
         穿越检测、判型、topo 段全都不用改。id 顺序反过来的话这些全部静默错位。

      蛋白 **type = prot_type（默认 6）**，**mol id = 2**（DNA 是 1）。
      给一个独立的 mol id 是为了 LAMMPS 里能用 `group prot molecule 2`；
      本模型的蛋白不是刚体，所以不需要一个蛋白一个 mol。

      蛋白**没有 bond、没有 angle**：它跟 DNA 之间靠 pair 势吸引，
      这正是「显式」相对于「restraint 桥」的全部区别。

    放置：盒子里均匀随机，拒绝掉离任何 DNA 珠或已放蛋白近于 `r_min` 的位置。
    ⚠️ **均匀**是有意的，不是偷懒 —— 蛋白必须**自己扩散过去结合**。把它们预先
    撒在链附近等于人为提高了局部浓度，那正是这条路线想避免的那种手工干预。
    代价是要给足平衡时间：Langevin（t_damp=1、m=1）下 D ≈ 1 sigma^2/tau，
    走过半个盒子（80 sigma）要 t = L^2/6D ≈ 1.1e3 tau = 1.1e5 步，
    所以 `n_equil` 不能低于这个量级，否则测到的是「初始撒点」而不是平衡分布。

    r_min 默认 1.1 sigma：略大于 WCA 的 2^(1/6)=1.1225 的核心，让第一个时间步
    不会有天文数字的力。比 1.1225 稍小一点点是可以的（LJ 在那里还是有限值），
    但没有理由去贴边。
    """
    src, out_path = Path(src), Path(out_path)
    if n_prot < 0:
        raise ValueError(f"n_prot must be >= 0, got {n_prot}")

    df = read_data(src)
    if prot_type <= df.n_atom_types and n_prot:
        # 撞上 topo 段用的 4/5 就完了：`set` 命令会把蛋白也改成软核段。
        raise ValueError(
            f"prot_type={prot_type} collides with the {df.n_atom_types} types already "
            "declared (1=DNA, 4=topo soft, 5=topo memory); use a fresh type index"
        )
    if n_prot == 0:
        write_data(df, out_path, timestep=0)
        return out_path

    n_dna = df.n_atoms
    dna = df.unwrapped()
    lo, hi = df.box[:, 0], df.box[:, 1]
    rng = np.random.default_rng(seed)

    # 逐个放，每放一个就把它加进"已占位"的点集。O(M*N) 对 M~2e3 / N~1e3 是
    # 2e6 次距离，numpy 下不到一秒，一次性开销，不值得上 cell list。
    placed = np.empty((n_prot, 3), dtype=float)
    n_ok = 0
    tries = 0
    r_min2 = r_min * r_min
    while n_ok < n_prot:
        tries += 1
        if tries > max_tries_per_atom * n_prot:
            raise RuntimeError(
                f"could not place protein {n_ok + 1}/{n_prot} after {tries} tries; "
                f"the box ({lo} .. {hi}) is too crowded for r_min={r_min}"
            )
        p = lo + rng.random(3) * (hi - lo)
        if ((dna - p) ** 2).sum(1).min() < r_min2:
            continue
        if n_ok and ((placed[:n_ok] - p) ** 2).sum(1).min() < r_min2:
            continue
        placed[n_ok] = p
        n_ok += 1

    out = DataFile(
        n_atoms=n_dna + n_prot,
        n_atom_types=prot_type,
        n_bond_types=df.n_bond_types,
        n_angle_types=df.n_angle_types,
        box=df.box,
        masses={**df.masses, **{i: 1.0 for i in range(1, prot_type + 1)
                                if i not in df.masses}},
        mol=np.concatenate([df.mol, np.full(n_prot, 2, dtype=np.int64)]),
        types=np.concatenate([df.types,
                              np.full(n_prot, prot_type, dtype=np.int64)]),
        coords=np.vstack([df.coords, placed]),
        # 放置时就在盒内，image flag 全 0。unwrapped == coords，与 DNA 一致。
        images=np.vstack([df.images, np.zeros((n_prot, 3), dtype=np.int64)]),
        velocities=None,
        # 键与角**原样保留**：只有 DNA 有，蛋白一条都不加。
        bonds=df.bonds,
        angles=df.angles,
        title=(f"{df.title} + {n_prot} explicit bridging proteins (type {prot_type}), "
               f"seed={seed} -- topolock.build_ring.add_proteins"),
    )

    # 自检：id 分区必须是 [1..N]=DNA、[N+1..N+M]=蛋白，且键只落在 DNA 上。
    # 这两条是上面那段约定的全部内容，错了下游不会报错、只会静默算错几何。
    if not np.all(out.types[:n_dna] == df.types):
        raise RuntimeError("DNA atom types were disturbed while appending proteins")
    if out.bonds.size and int(out.bonds[:, 1:].max()) > n_dna:
        raise RuntimeError(
            f"a bond reaches atom id {int(out.bonds[:, 1:].max())} > n_dna={n_dna}: "
            "proteins must stay bond-free"
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    write_data(out, out_path, timestep=0)
    return out_path


def build_twistable_ring(
    n_beads: int,
    out_path: Path,
    *,
    seed: int,
    delta_lk: float = 0.0,
    kappa_b: float,
    kappa_t: float,
    kappa_a: float = 90.0,
):
    """写出 patchy-bead 可扭转闭环的 LAMMPS data 文件。

    delta_lk: 相对松弛态注入的净 linking number 变化。正值 = 正超螺旋。
              注意计划文档 2.2 节的提醒 —— 本体系该用什么符号需要单独核对，
              不要照搬 SMC 单步 ΔLk≈-0.6 的测量语境。
    kappa_*:  已按 bond 长度归一化的弯曲/扭转/对齐刚度（k_BT 单位）。
    """
    raise NotImplementedError(
        "the twistable chain belongs to step 02, which was put on hold on 2026-08-12 "
        "(see docs/07 C4: the experimental substrate is anchored by a single biotin at "
        "each end, so it cannot hold supercoils); step 03 is torsion-free"
    )
