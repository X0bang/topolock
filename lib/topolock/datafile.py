"""LAMMPS data 文件（``atom_style angle``）的读写。

本模块只做纯文本 I/O，不含任何路径字面量：输入输出路径一律由调用方传入。

解决的问题
----------
Level 1 要反复在 Python 侧生成 / 修改 / 检查闭环 DNA 的初始构型，而 LAMMPS 的
``read_data`` / ``write_data`` 是唯一的交换格式。这里提供一个**无损**的往返读写：
读进来是 numpy 数组，改完写回去 LAMMPS 能原样读，坐标不掉精度（写出用 ``%.17e``）。

**最大的坑：Atoms / Velocities / Bonds / Angles 段的行序不等于 id 序。**
LAMMPS 的 ``write_data`` 按内部 atom map（受空间分解、近邻表重排影响）输出，
上游示例文件 ``Eq.5_1.N1000.data`` 的 Atoms 段前几行就是 104, 102, 103, 101, 94, ...
任何 "第 k 行就是第 k 个珠子" 的读法都会**静默地**把链的连接顺序读错 ——
不报错，只是拿到一条乱序的链，后面算 R_g、写 KymoKnot 输入、判结型全是错的。
本模块一律按 ``id`` 重新索引：`DataFile` 里所有 per-atom 数组都是 id 升序，
``coords[0]`` 就是 id 1。Bonds/Angles 的 id 同样不保证有序，但它们只作为
(type, atom...) 的集合使用，行序无意义，读进来保持文件原序即可。

沿链的真实顺序要用 `DataFile.contour_order` 从 bond 连接关系推，而不是靠 id ——
虽然上游文件恰好是 id 沿 contour 递增（bond 275 连 1000-1），但这是约定不是保证。

支持范围
--------
- 只支持正交盒子（有 ``xy xz yz`` 倾斜因子会直接报错，不静默丢掉）。
- Atoms 段按 ``atom_style angle`` 解析：``id mol type x y z [ix iy iz]``。
- 无视 Dihedrals / Impropers / *Coeffs 等段（读到会报错，避免静默丢数据）。
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

__all__ = [
    "DataFile",
    "Trajectory",
    "read_data",
    "read_dump",
    "write_data",
    "TRAJ_FILE",
    "TOPO_LOG_FILE",
    "PASSAGE_LOG_FILE",
    "PASSAGE_FRAMES_FILE",
    "PASSAGE_FRAMES_INDEX",
    "part_file",
    "run_parts",
    "next_part",
    "read_run_trajectory",
    "read_run_topo_log",
    "read_run_passage_log",
    "read_run_passage_summary",
    "read_run_passage_frames",
    "data_from_frame",
]


# ---------------------------------------------------------------------------
# 解析辅助
# ---------------------------------------------------------------------------

# 本模块认识并会解析的段。其余合法的 LAMMPS 段名列在 _KNOWN_SECTIONS 里，
# 遇到时明确报错而不是当成数据行硬解析。
_PARSED_SECTIONS = ("Masses", "Atoms", "Velocities", "Bonds", "Angles")

_KNOWN_SECTIONS = _PARSED_SECTIONS + (
    "Dihedrals",
    "Impropers",
    "Pair Coeffs",
    "PairIJ Coeffs",
    "Bond Coeffs",
    "Angle Coeffs",
    "Dihedral Coeffs",
    "Improper Coeffs",
    "BondBond Coeffs",
    "BondAngle Coeffs",
    "MiddleBondTorsion Coeffs",
    "EndBondTorsion Coeffs",
    "AngleTorsion Coeffs",
    "AngleAngleTorsion Coeffs",
    "BondBond13 Coeffs",
    "AngleAngle Coeffs",
    "Ellipsoids",
    "Lines",
    "Triangles",
    "Bodies",
    "Atom Type Labels",
    "Bond Type Labels",
    "Angle Type Labels",
)

# header 行的关键词 -> 正则。注意 "atoms" 与 "atom types" 必须靠 \b 区分开，
# 否则 "5 atom types" 会被 "atoms" 的正则误吃（这里用 \s+types 显式区分）。
_HEADER_COUNT_PATTERNS = {
    "n_atoms": re.compile(r"^(\d+)\s+atoms\b"),
    "n_bonds": re.compile(r"^(\d+)\s+bonds\b"),
    "n_angles": re.compile(r"^(\d+)\s+angles\b"),
    "n_atom_types": re.compile(r"^(\d+)\s+atom\s+types\b"),
    "n_bond_types": re.compile(r"^(\d+)\s+bond\s+types\b"),
    "n_angle_types": re.compile(r"^(\d+)\s+angle\s+types\b"),
}

_BOX_PATTERN = re.compile(
    r"^(\S+)\s+(\S+)\s+([xyz])lo\s+[xyz]hi\b", re.IGNORECASE
)
_TILT_PATTERN = re.compile(r"\bxy\s+xz\s+yz\b")

# header 里允许出现但本模块用不到的计数行（有值非 0 时报错，避免静默丢数据）
_IGNORABLE_COUNTS = {
    "dihedrals": re.compile(r"^(\d+)\s+dihedrals\b"),
    "impropers": re.compile(r"^(\d+)\s+impropers\b"),
    "dihedral types": re.compile(r"^(\d+)\s+dihedral\s+types\b"),
    "improper types": re.compile(r"^(\d+)\s+improper\s+types\b"),
    "extra bond per atom": re.compile(r"^(\d+)\s+extra\s+bond\s+per\s+atom\b"),
}


def _strip_comment(line: str) -> tuple[str, str]:
    """把一行拆成 (正文, 注释)。

    LAMMPS 的 ``#`` 注释可以出现在任何位置，段名行更是常带风格提示
    （``Atoms # angle``）。返回的正文已 strip，注释含 ``#`` 之后的内容（已 strip）。
    """
    idx = line.find("#")
    if idx < 0:
        return line.strip(), ""
    return line[:idx].strip(), line[idx + 1 :].strip()


def _is_section_header(body: str) -> bool:
    """判断一行正文是不是段名。

    数据行和 header 行都以数字（或正负号 / 小数点）开头，段名行以字母开头。
    用这个特征判定，比枚举段名更宽松，也就不会被大小写/多余空格绊倒。
    """
    if not body:
        return False
    return not (body[0].isdigit() or body[0] in "+-.")


def _canonical_section(body: str) -> str:
    """把段名规范化（压掉多余空格）并校验是否认识。"""
    name = " ".join(body.split())
    for known in _KNOWN_SECTIONS:
        if name.lower() == known.lower():
            return known
    raise ValueError(f"unrecognised section name in data file: {name!r}")


# ---------------------------------------------------------------------------
# 数据类
# ---------------------------------------------------------------------------


@dataclass
class DataFile:
    """LAMMPS ``atom_style angle`` 的 data 文件内容。

    所有 per-atom 数组按 atom id 升序排列（index 0 = id 1），
    **与文件里的行序无关** —— 上游 write_data 出来的行序是乱的，见模块 docstring。

    Attributes
    ----------
    box : (3,2) float
        ``[[xlo,xhi],[ylo,yhi],[zlo,zhi]]``，只支持正交盒子。
    coords : (N,3) float
        文件里存的原始坐标，即 **wrapped**（周期性折叠后）坐标。
        要连续的链坐标请用 `unwrapped`。
    images : (N,3) int
        周期性镜像标志 ix iy iz。文件里没有这三列时全填 0。
    velocities : (N,3) float or None
        没有 ``Velocities`` 段时为 None（LAMMPS 此时默认全 0）。
    bonds : (Nb,3) int
        每行 ``[type, atom1, atom2]``。**不含 bond id** —— id 只是标签，
        在文件里也不按 contour 顺序排，保留它没有意义，写出时重新编号 1..Nb。
    angles : (Na,4) int
        每行 ``[type, atom1, atom2, atom3]``，同上不含 angle id。
    """

    n_atoms: int
    n_atom_types: int
    n_bond_types: int
    n_angle_types: int
    box: np.ndarray
    masses: dict[int, float]
    mol: np.ndarray
    types: np.ndarray
    coords: np.ndarray
    images: np.ndarray
    velocities: np.ndarray | None
    bonds: np.ndarray
    angles: np.ndarray

    # 第一行的标题注释。LAMMPS 忽略它，但保留下来方便追溯来源。
    title: str = field(default="LAMMPS data file via topolock.datafile")

    def __post_init__(self) -> None:
        # 统一 dtype 并做形状自检。构造错的数组比读错文件更难查，
        # 所以在入口处一次性挡住。
        self.box = np.asarray(self.box, dtype=float).reshape(3, 2)
        self.mol = np.asarray(self.mol, dtype=np.int64).reshape(-1)
        self.types = np.asarray(self.types, dtype=np.int64).reshape(-1)
        self.coords = np.asarray(self.coords, dtype=float).reshape(-1, 3)
        self.images = np.asarray(self.images, dtype=np.int64).reshape(-1, 3)
        if self.velocities is not None:
            self.velocities = np.asarray(self.velocities, dtype=float).reshape(-1, 3)
        self.bonds = np.asarray(self.bonds, dtype=np.int64).reshape(-1, 3)
        self.angles = np.asarray(self.angles, dtype=np.int64).reshape(-1, 4)

        n = self.n_atoms
        for name in ("mol", "types", "coords", "images"):
            arr = getattr(self, name)
            if arr.shape[0] != n:
                raise ValueError(
                    f"{name} has length {arr.shape[0]}, expected n_atoms={n}"
                )
        if self.velocities is not None and self.velocities.shape[0] != n:
            raise ValueError(
                f"velocities has length {self.velocities.shape[0]}, expected n_atoms={n}"
            )

    # -- 便捷属性 ---------------------------------------------------------

    @property
    def n_bonds(self) -> int:
        return int(self.bonds.shape[0])

    @property
    def n_angles(self) -> int:
        return int(self.angles.shape[0])

    @property
    def box_length(self) -> np.ndarray:
        """(3,) 的盒子边长 ``[Lx, Ly, Lz]``。"""
        return self.box[:, 1] - self.box[:, 0]

    # -- 坐标 -------------------------------------------------------------

    def unwrapped(self) -> np.ndarray:
        """返回 (N,3) 的 unwrapped 坐标：``coords + box_length * images``。

        为什么必须用它：`coords` 是折叠回盒子里的坐标，相邻珠子跨越边界时
        会突然差一个盒长。算 R_g、写 KymoKnot 输入、判结型都必须用连续坐标。

        坑：如果 data 文件本身没有 image flags 段（只有 6 列），`images` 全是 0，
        这时返回值等于 `coords` —— 链是不是真的连续得自己检查（相邻 bond 长度）。
        """
        return self.coords + self.box_length[None, :] * self.images

    # -- 连接关系 ---------------------------------------------------------

    def _neighbors(self) -> list[list[int]]:
        """按 atom id 建邻接表（下标 0 空置，下标 i = id i 的邻居 id 列表）。"""
        nbr: list[list[int]] = [[] for _ in range(self.n_atoms + 1)]
        for btype, a, b in self.bonds:
            a_i, b_i = int(a), int(b)
            if not (1 <= a_i <= self.n_atoms and 1 <= b_i <= self.n_atoms):
                raise ValueError(
                    f"bond references an out-of-range atom id: ({a_i}, {b_i}), n_atoms={self.n_atoms}"
                )
            if a_i == b_i:
                raise ValueError(f"self-bond: atom {a_i}")
            nbr[a_i].append(b_i)
            nbr[b_i].append(a_i)
        return nbr

    def contour_order(self) -> np.ndarray:
        """从 bond 连接关系推出沿链的珠子顺序，返回 (N,) 的 atom id 数组。

        用于闭环：从 id 1 出发沿 bond 走一圈，回到 id 1 时应恰好走过全部 N 个珠子。

        为什么需要它：**不要假设 id 顺序 = contour 顺序**。上游文件恰好满足，
        但 strand passage 之后我们自己重排 bond 时就不一定了；而 KymoKnot 的输入
        必须是沿链有序的坐标序列，顺序错了结型判定直接失效。

        走向是确定性的：id 1 的两个邻居里先走 id 较小的那个。对 1-2-…-N-1 这种
        自然编号的环，结果就是 [1, 2, …, N]。环有两个走向，选哪个不影响拓扑，
        但会翻转手性相关量（Wr 符号）的定义 —— 需要固定手性时以本函数为准。

        Raises
        ------
        ValueError
            不是单一闭环时抛出，并说明具体原因（分支 / 断裂 / 多条链）。
        """
        n = self.n_atoms
        if self.n_bonds != n:
            raise ValueError(
                f"not a single closed ring: a ring needs n_bonds == n_atoms, got "
                f"{self.n_bonds} bonds vs {n} atoms"
                + (" (one short, looks like an open chain)"
                   if self.n_bonds == n - 1 else "")
            )

        nbr = self._neighbors()

        # 度数自检：闭环上每个珠子恰好 2 个邻居。度 !=2 就是分支或断点。
        bad = [i for i in range(1, n + 1) if len(nbr[i]) != 2]
        if bad:
            detail = ", ".join(f"id {i} has {len(nbr[i])} bonds" for i in bad[:5])
            more = f" and {len(bad)} more" if len(bad) > 5 else ""
            raise ValueError(f"not a single closed ring: beads with degree != 2 ({detail}{more})")

        # 重边自检：a-b 连了两次也会让度数看着像 2（N=2 的退化情形）。
        for i in range(1, n + 1):
            if nbr[i][0] == nbr[i][1]:
                raise ValueError(f"not a single closed ring: duplicate bond between atom {i} and {nbr[i][0]}")

        order = np.empty(n, dtype=np.int64)
        prev, cur = 0, 1
        for k in range(n):
            order[k] = cur
            a, b = nbr[cur]
            if k == 0:
                nxt = min(a, b)  # 起点没有 prev，用较小 id 定走向
            else:
                nxt = b if a == prev else a
            prev, cur = cur, nxt

        # 走回起点才算闭合；提前回到 1 说明图里有多个不相连的环。
        if cur != 1:
            raise ValueError(
                "not a single closed ring: walking N bonds did not return to id 1 "
                f"(stopped at id {cur}); connectivity is inconsistent"
            )
        if len(np.unique(order)) != n:
            visited = len(np.unique(order))
            raise ValueError(
                f"not a single closed ring: the walk from id 1 covered only "
                f"{visited}/{n} beads, so the system holds several chains or rings"
            )
        return order

    def is_ring(self) -> bool:
        """连接关系是否构成单一闭环。

        就是 `contour_order` 能不能跑通；失败原因不关心时用这个。
        """
        try:
            self.contour_order()
        except ValueError:
            return False
        return True


# ---------------------------------------------------------------------------
# 读
# ---------------------------------------------------------------------------


def _parse_sections(path: Path) -> tuple[str, dict[str, str | int], dict[str, list[str]]]:
    """把文件切成 (标题行, header 字典, 段名 -> 数据行列表)。

    容错点：段名可带 ``# angle`` 之类的风格提示；段之间空行数量不限；
    任意行尾可带注释；header 各行顺序不固定（全部按关键词匹配，不按行号取）。
    """
    with open(path, "r") as fh:
        raw_lines = fh.readlines()

    if not raw_lines:
        raise ValueError(f"empty file: {path}")

    title = raw_lines[0].strip()

    header: dict[str, str | int] = {}
    sections: dict[str, list[str]] = {}
    cur_section: str | None = None

    for lineno, raw in enumerate(raw_lines[1:], start=2):
        body, _comment = _strip_comment(raw)
        if not body:
            continue

        if _is_section_header(body):
            cur_section = _canonical_section(body)
            if cur_section not in _PARSED_SECTIONS:
                raise ValueError(
                    f"line {lineno}: only the basic atom_style angle sections are "
                    f"supported; section {cur_section!r} is not handled (it is not "
                    f"dropped silently, extend this module explicitly)"
                )
            if cur_section in sections:
                raise ValueError(f"line {lineno}: section {cur_section!r} appears twice")
            sections[cur_section] = []
            continue

        if cur_section is None:
            _parse_header_line(body, header, lineno)
        else:
            sections[cur_section].append(body)

    return title, header, sections


def _parse_header_line(body: str, header: dict[str, str | int], lineno: int) -> None:
    """解析 header 区的一行，按关键词匹配（顺序不固定，不能按行号硬取）。"""
    if _TILT_PATTERN.search(body):
        raise ValueError(
            f"line {lineno}: xy xz yz tilt factors found; this module supports orthogonal boxes only"
        )

    for key, pat in _HEADER_COUNT_PATTERNS.items():
        m = pat.match(body)
        if m:
            header[key] = int(m.group(1))
            return

    m = _BOX_PATTERN.match(body)
    if m:
        lo, hi, axis = float(m.group(1)), float(m.group(2)), m.group(3).lower()
        header[f"{axis}lo"] = lo
        header[f"{axis}hi"] = hi
        return

    for name, pat in _IGNORABLE_COUNTS.items():
        m = pat.match(body)
        if m:
            if int(m.group(1)) != 0:
                raise ValueError(
                    f"line {lineno}: non-zero {name} is not supported ({m.group(1)})"
                )
            return

    raise ValueError(f"line {lineno}: unrecognised header line {body!r}")


def read_data(path: str | Path) -> DataFile:
    """读一个 ``atom_style angle`` 的 LAMMPS data 文件。

    返回的 `DataFile` 里 per-atom 数组一律按 **atom id 升序** 重排 ——
    文件里的行序是乱的（见模块 docstring），照抄行序会静默读错结构。

    容错：段名可写作 ``Atoms`` 或 ``Atoms # angle``；段间空行任意；行尾注释任意；
    数值可用科学计数法；header 各行顺序不固定。

    Atoms 行支持 9 列（``id mol type x y z ix iy iz``）和 6 列（无 image flags，
    此时 images 填 0）两种；列数不对会直接报错而不是猜。
    """
    path = Path(path)
    title, header, sections = _parse_sections(path)

    for key in ("n_atoms", "n_atom_types"):
        if key not in header:
            raise ValueError(f"{path}: header is missing the line for {key}")
    n_atoms = int(header["n_atoms"])

    box = np.empty((3, 2), dtype=float)
    for i, axis in enumerate("xyz"):
        if f"{axis}lo" not in header:
            raise ValueError(f"{path}: header is missing the {axis}lo {axis}hi line")
        box[i, 0] = header[f"{axis}lo"]
        box[i, 1] = header[f"{axis}hi"]

    # -- Masses -----------------------------------------------------------
    masses: dict[int, float] = {}
    for line in sections.get("Masses", []):
        parts = line.split()
        if len(parts) != 2:
            raise ValueError(f"Masses line must have 2 columns, got {len(parts)}: {line!r}")
        masses[int(parts[0])] = float(parts[1])

    # -- Atoms ------------------------------------------------------------
    if "Atoms" not in sections:
        raise ValueError(f"{path}: Atoms section missing")
    atom_lines = sections["Atoms"]
    if len(atom_lines) != n_atoms:
        raise ValueError(
            f"Atoms section has {len(atom_lines)} lines but the header declares {n_atoms} atoms"
        )

    mol = np.zeros(n_atoms, dtype=np.int64)
    types = np.zeros(n_atoms, dtype=np.int64)
    coords = np.zeros((n_atoms, 3), dtype=float)
    images = np.zeros((n_atoms, 3), dtype=np.int64)
    seen = np.zeros(n_atoms + 1, dtype=bool)

    for line in atom_lines:
        p = line.split()
        if len(p) not in (6, 9):
            raise ValueError(
                f"Atoms line must have 6 or 9 columns (atom_style angle), got {len(p)}: {line!r}"
            )
        aid = int(p[0])
        if not 1 <= aid <= n_atoms:
            raise ValueError(f"atom id {aid} out of range (expected 1..{n_atoms})")
        if seen[aid]:
            raise ValueError(f"atom id {aid} appears twice in the Atoms section")
        seen[aid] = True
        k = aid - 1  # 按 id 索引，不按行号 —— 这是本模块存在的主要理由
        mol[k] = int(p[1])
        types[k] = int(p[2])
        coords[k] = (float(p[3]), float(p[4]), float(p[5]))
        if len(p) == 9:
            images[k] = (int(p[6]), int(p[7]), int(p[8]))

    if not seen[1:].all():
        missing = np.flatnonzero(~seen[1:]) + 1
        raise ValueError(
            f"atom ids are not contiguous, missing {missing[:10].tolist()}"
            f"{' and more' if missing.size > 10 else ''}; this module requires "
            f"ids to be exactly 1..N"
        )

    # -- Velocities -------------------------------------------------------
    velocities: np.ndarray | None = None
    if "Velocities" in sections:
        vel_lines = sections["Velocities"]
        if len(vel_lines) != n_atoms:
            raise ValueError(
                f"Velocities section has {len(vel_lines)} lines but the header declares {n_atoms} atoms"
            )
        velocities = np.zeros((n_atoms, 3), dtype=float)
        vseen = np.zeros(n_atoms + 1, dtype=bool)
        for line in vel_lines:
            p = line.split()
            if len(p) != 4:
                raise ValueError(f"Velocities line must have 4 columns, got {len(p)}: {line!r}")
            aid = int(p[0])
            if not 1 <= aid <= n_atoms:
                raise ValueError(f"atom id {aid} in Velocities is out of range")
            if vseen[aid]:
                raise ValueError(f"atom id {aid} appears twice in the Velocities section")
            vseen[aid] = True
            velocities[aid - 1] = (float(p[1]), float(p[2]), float(p[3]))
        if not vseen[1:].all():
            raise ValueError("Velocities section does not cover every atom id")

    # -- Bonds / Angles ---------------------------------------------------
    bonds = _parse_topology(sections.get("Bonds", []), n_cols=4, name="Bonds")
    angles = _parse_topology(sections.get("Angles", []), n_cols=5, name="Angles")

    for key, got, label in (
        ("n_bonds", bonds.shape[0], "bonds"),
        ("n_angles", angles.shape[0], "angles"),
    ):
        if key in header and int(header[key]) != got:
            raise ValueError(
                f"header declares {header[key]} {label} but {got} lines were read"
            )

    return DataFile(
        n_atoms=n_atoms,
        n_atom_types=int(header["n_atom_types"]),
        n_bond_types=int(header.get("n_bond_types", 0)),
        n_angle_types=int(header.get("n_angle_types", 0)),
        box=box,
        masses=masses,
        mol=mol,
        types=types,
        coords=coords,
        images=images,
        velocities=velocities,
        bonds=bonds,
        angles=angles,
        title=title,
    )


def _parse_topology(lines: list[str], n_cols: int, name: str) -> np.ndarray:
    """解析 Bonds / Angles 段，丢掉第一列的 id。

    id 只是标签，且在文件里不按 contour 顺序排（上游 Bonds 段第一行是
    ``1 1 104 105``，而闭环 bond 是第 277 行的 ``277 1 1000 1``），
    保留它没用；写出时按行号重新编号 1..M。
    """
    out = np.zeros((len(lines), n_cols - 1), dtype=np.int64)
    for i, line in enumerate(lines):
        p = line.split()
        if len(p) != n_cols:
            raise ValueError(f"{name} line must have {n_cols} columns, got {len(p)}: {line!r}")
        out[i] = [int(x) for x in p[1:]]
    return out


# ---------------------------------------------------------------------------
# 写
# ---------------------------------------------------------------------------

# 17 位有效数字，double 往返无损。少于 17 位会在 round-trip 里丢末位。
_FLOAT_FMT = "%.17e"

# 标题行里已有的 ", timestep = N" 子句，写出前剥掉再重新加。
_TITLE_TIMESTEP_PATTERN = re.compile(r",?\s*timestep\s*=\s*-?\d+\s*$", re.IGNORECASE)


def write_data(df: DataFile, path: str | Path, *, timestep: int = 0) -> None:
    """把 `DataFile` 写成 LAMMPS data 文件，`read_data` 能原样读回。

    与上游 ``write_data`` 的差别（都是有意的）：
    - Atoms / Velocities 段按 **atom id 升序** 写，比上游整齐，也便于 diff。
    - Bond / Angle 的 id 按行号重新编号 1..M。
    - 坐标、速度用 ``%.17e``，double 往返无损。

    `velocities` 为 None 时不写 Velocities 段（LAMMPS 此时默认全 0，语义一致）。
    `masses` 为空时不写 Masses 段 —— 此时 input 脚本里必须自己给 ``mass`` 命令，
    否则 LAMMPS 会在 run 之前报 "All masses are not set"。
    """
    path = Path(path)
    n = df.n_atoms
    lines: list[str] = []

    # 第一行是标题注释，LAMMPS 忽略内容，但很多工具靠它认 timestep。
    # 读进来的 title 里通常已经带一段 ", timestep = 0"，先剥掉再换成本次的，
    # 否则反复读写会把 timestep 子句越堆越长。
    base_title = _TITLE_TIMESTEP_PATTERN.sub("", df.title.lstrip("# ").strip()).strip()
    if not base_title:
        base_title = "LAMMPS data file via topolock.datafile"
    lines.append(f"{base_title}, timestep = {timestep}")
    lines.append("")

    lines.append(f"{n} atoms")
    lines.append(f"{df.n_bonds} bonds")
    lines.append(f"{df.n_angles} angles")
    lines.append("")
    lines.append(f"{df.n_atom_types} atom types")
    lines.append(f"{df.n_bond_types} bond types")
    lines.append(f"{df.n_angle_types} angle types")
    lines.append("")
    for i, axis in enumerate("xyz"):
        lines.append(
            f"{_FLOAT_FMT % df.box[i, 0]} {_FLOAT_FMT % df.box[i, 1]} "
            f"{axis}lo {axis}hi"
        )

    if df.masses:
        lines.append("")
        lines.append("Masses")
        lines.append("")
        for t in sorted(df.masses):
            lines.append(f"{t} {df.masses[t]!r}")

    lines.append("")
    lines.append("Atoms # angle")
    lines.append("")
    for k in range(n):
        x, y, z = df.coords[k]
        ix, iy, iz = df.images[k]
        lines.append(
            f"{k + 1} {df.mol[k]} {df.types[k]} "
            f"{_FLOAT_FMT % x} {_FLOAT_FMT % y} {_FLOAT_FMT % z} "
            f"{ix} {iy} {iz}"
        )

    if df.velocities is not None:
        lines.append("")
        lines.append("Velocities")
        lines.append("")
        for k in range(n):
            vx, vy, vz = df.velocities[k]
            lines.append(
                f"{k + 1} {_FLOAT_FMT % vx} {_FLOAT_FMT % vy} {_FLOAT_FMT % vz}"
            )

    if df.n_bonds:
        lines.append("")
        lines.append("Bonds")
        lines.append("")
        for i, (btype, a, b) in enumerate(df.bonds, start=1):
            lines.append(f"{i} {btype} {a} {b}")

    if df.n_angles:
        lines.append("")
        lines.append("Angles")
        lines.append("")
        for i, (atype, a, b, c) in enumerate(df.angles, start=1):
            lines.append(f"{i} {atype} {a} {b} {c}")

    lines.append("")
    path.write_text("\n".join(lines))


# ---------------------------------------------------------------------------
# 轨迹（dump custom）
# ---------------------------------------------------------------------------


@dataclass
class Trajectory:
    """一条 `dump ... custom` 轨迹。

    steps  : (n_frames,)            每帧的时间步
    types  : (n_frames, n_atoms)    每帧的原子类型 —— topo 段在轨迹里就是
             type 4，**不必再去跟 topo_log.tsv 对齐时间**，直接从这里取
    coords : (n_frames, n_atoms, 3) unwrapped 坐标，按 atom id 升序
    """

    steps: np.ndarray
    types: np.ndarray
    coords: np.ndarray

    def __len__(self) -> int:
        return len(self.steps)

    @property
    def n_atoms(self) -> int:
        return self.coords.shape[1]

    @property
    def stride(self) -> int:
        """取样间隔（步）。帧间不等距时报错 —— 下游的穿越计数假定等距。"""
        if len(self.steps) < 2:
            return 0
        d = np.diff(self.steps)
        if not np.all(d == d[0]):
            raise ValueError(f"non-uniform trajectory sampling interval: {np.unique(d).tolist()}")
        return int(d[0])

    def active_ids(self, frame: int, *, atom_type: int = 4) -> np.ndarray:
        """某一帧里属于 topo 软核段的 bead 序号（0-based）。"""
        return np.nonzero(self.types[frame] == atom_type)[0]


def read_dump(path: str | Path, *, every: int = 1, max_frames: int | None = None) -> Trajectory:
    """读 driver 写出的 `traj.lammpstrj`（列格式 `id type xu yu zu`）。

    every / max_frames 用来抽稀 —— 密集取样的轨迹动辄上 GB，标定采样间隔时
    常要先用粗一档看看。

    > ⚠️ **必须是 unwrapped 坐标（`xu yu zu`）**。folded 的 `x y z` 会造出
    > 跨盒子的假键，KymoKnot 判型和穿越检测全错。本函数因此**只认 `xu/yu/zu`**，
    > 遇到 `x/y/z` 直接报错，不做静默回退。

    dump 的行序不保证按 id 升序（driver 加了 `dump_modify traj sort id`，但
    别人手写的输入未必），所以这里一律按 id 重排，与 read_data 的约定一致。
    """
    path = Path(path)
    steps: list[int] = []
    types: list[np.ndarray] = []
    coords: list[np.ndarray] = []
    n_atoms = 0
    kept = 0
    seen = 0

    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ITEM: TIMESTEP"):
                step = int(next(fh))
            elif line.startswith("ITEM: NUMBER OF ATOMS"):
                n_atoms = int(next(fh))
            elif line.startswith("ITEM: ATOMS"):
                cols = line.split()[2:]
                missing = {"id", "type", "xu", "yu", "zu"} - set(cols)
                if missing:
                    raise ValueError(
                        f"{path}: dump columns are missing {sorted(missing)}; this "
                        f"function requires unwrapped coordinates (xu yu zu), "
                        f"columns present: {cols}"
                    )
                take = seen % every == 0
                seen += 1
                if not take:
                    for _ in range(n_atoms):
                        next(fh)
                    continue
                block = np.array([next(fh).split() for _ in range(n_atoms)], dtype=float)
                order = np.argsort(block[:, cols.index("id")].astype(np.int64))
                block = block[order]
                xi = cols.index("xu")
                if cols[xi : xi + 3] != ["xu", "yu", "zu"]:  # 允许列序打乱，但别猜
                    xyz = np.stack(
                        [block[:, cols.index(c)] for c in ("xu", "yu", "zu")], axis=1
                    )
                else:
                    xyz = block[:, xi : xi + 3]
                steps.append(step)
                types.append(block[:, cols.index("type")].astype(np.int32))
                coords.append(xyz)
                kept += 1
                if max_frames is not None and kept >= max_frames:
                    break

    if not steps:
        raise ValueError(f"{path}: no frame could be read")
    return Trajectory(np.array(steps), np.array(types), np.array(coords))


# ---------------------------------------------------------------------------
# 分段产物（续跑）
#
# 一个 run 被中断后续跑，新的一段不能往老文件里追加：老文件可能停在半帧上，
# 追加就是一个静默损坏的轨迹。所以每续一次就多写一个 part 文件：
#
#     traj.lammpstrj  traj.part1.lammpstrj  traj.part2.lammpstrj  ...
#     topo_log.tsv    topo_log.part1.tsv    topo_log.part2.tsv    ...
#
# 下游一律用 read_run_* 读，看到的还是一条连续轨迹。拼接规则见 _concat_parts。
# ---------------------------------------------------------------------------

TRAJ_FILE = "traj.lammpstrj"
TOPO_LOG_FILE = "topo_log.tsv"

# 压缩阶段的轨迹（RunSpec.compress_dump_every > 0 时才有），**只为做动画**。
# 刻意不进 part 序列：它的时间步是压缩阶段自己的，跟 reset_timestep 0 之后的
# 生产轨迹不在同一条时间轴上，混进去会被 _concat_parts 当成"被放弃的分支"。
# 要读它用 read_dump()，不要用 read_run_trajectory()。
COMPRESS_TRAJ_FILE = "traj_compress.lammpstrj"

# 步骤 03 的进程内穿越检测产物。轨迹按 dump_every（10^5 步）取样，穿越按
# passage_every（10 步）取样 —— 两者**不同频**，这正是 03 全部对齐工作的来源。
PASSAGE_LOG_FILE = "passage_log.tsv"
CTD_LOG_FILE = "ctd_log.tsv"
CTD_LOG_COLUMNS = ("step", "action", "fid", "i", "j", "age")
PASSAGE_FRAMES_FILE = "passage_frames.f32"
PASSAGE_FRAMES_INDEX = "passage_frames.tsv"

# topo_log.tsv 的列，供 np.genfromtxt(names=...) 用
TOPO_LOG_COLUMNS = ("step", "moved", "loc", "seg_start", "seg_end")

# passage_log.tsv 的列。一行 = 一次穿越事件。
#   step_prev / step_curr  事件所在取样区间的两端（相差 passage_every）
#   i, j                   两条键的序号（键 k 连 bead k 与 bead (k+1)%N）
#   s                      帧间时间分数 [0,1]
#   sign                   Gauss 交叉符号 +-1
PASSAGE_LOG_COLUMNS = ("step_prev", "step_curr", "i", "j", "s", "sign")

# passage_frames.tsv 的列。一行 = 一个被存下来的构型在 .f32 里的位置。
#   step   该构型的时间步
#   row    在 (n_frames, n_beads, 3) float32 数组里的行号
PASSAGE_FRAMES_COLUMNS = ("step", "row")


def part_file(base: str, part: int) -> str:
    """第 part 段的文件名。part=0 就是原名，不加后缀。

        part_file("traj.lammpstrj", 0) -> "traj.lammpstrj"
        part_file("traj.lammpstrj", 2) -> "traj.part2.lammpstrj"
    """
    if part < 0:
        raise ValueError(f"part must be non-negative, got {part}")
    if part == 0:
        return base
    stem, dot, suffix = base.partition(".")
    return f"{stem}.part{part}{dot}{suffix}"


def run_parts(run_dir: str | Path, base: str) -> list[Path]:
    """按段序返回一个 run 里存在的所有分段文件。

    **不要求 part 0 存在**：热重启抢救老 run 时，老 run 可能根本没写出
    `topo_log.tsv`（旧版 driver 只在收尾时写），续跑段只能从 part1 起编号。
    """
    run_dir = Path(run_dir)
    if not run_dir.is_dir():
        return []
    stem, dot, suffix = base.partition(".")
    pat = re.compile(
        rf"^{re.escape(stem)}(?:\.part(\d+))?{re.escape(dot + suffix)}$"
    )
    found: list[tuple[int, Path]] = []
    for p in run_dir.iterdir():
        if m := pat.match(p.name):
            found.append((int(m.group(1) or 0), p))
    return [p for _, p in sorted(found)]


def next_part(run_dir: str | Path, base: str) -> int:
    """下一段该用的段号：现有最大段号 + 1，一个都没有时为 0。"""
    parts = run_parts(run_dir, base)
    if not parts:
        return 0
    stem = base.partition(".")[0]
    last = parts[-1].name
    m = re.search(rf"^{re.escape(stem)}\.part(\d+)\.", last)
    return int(m.group(1)) + 1 if m else 1


def read_run_trajectory(run_dir: str | Path, *, every: int = 1) -> Trajectory:
    """读一个 run 的完整轨迹，自动拼接所有 part。

    续跑点之后的老帧要丢掉：它们属于被放弃的那条分支。重叠通常只有一帧
    （续跑起点恰是上一段最后一次 dump 的步数），崩溃时机不巧才会多几帧。

    `every` 是**拼接之后**的抽稀间隔，这样分段位置不影响抽出来的帧。
    """
    files = run_parts(run_dir, TRAJ_FILE)
    if not files:
        raise FileNotFoundError(f"{Path(run_dir)}: {TRAJ_FILE} not found")

    blocks: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    for f in files:
        tr = read_dump(f)
        s0 = int(tr.steps[0])
        blocks = [(s[s < s0], t[s < s0], c[s < s0]) for s, t, c in blocks]
        blocks.append((tr.steps, tr.types, tr.coords))

    out = Trajectory(*(np.concatenate(a) for a in zip(*blocks)))
    if every > 1:
        out = Trajectory(out.steps[::every], out.types[::every], out.coords[::every])
    return out


def read_run_topo_log(run_dir: str | Path) -> np.ndarray:
    """读一个 run 的完整 topo 事件表，自动拼接所有 part。

    返回结构化数组，字段见 TOPO_LOG_COLUMNS。
    """
    files = run_parts(run_dir, TOPO_LOG_FILE)
    if not files:
        raise FileNotFoundError(f"{Path(run_dir)}: {TOPO_LOG_FILE} not found")

    blocks: list[np.ndarray] = []
    for f in files:
        arr = np.atleast_1d(
            np.genfromtxt(f, names=list(TOPO_LOG_COLUMNS), dtype=None, comments="#")
        )
        # 续跑段的第一行是 t=start_step 的重新放置，与上一段末行同步数，去重。
        blocks = [b[b["step"] < arr["step"][0]] for b in blocks]
        blocks.append(arr)
    return np.concatenate(blocks)


def _has_data_rows(path: Path) -> bool:
    """文件里除注释与空行之外还有没有内容。"""
    with open(path, encoding="utf-8") as fh:
        return any(line.strip() and not line.lstrip().startswith("#") for line in fh)


def _start_step(path: Path) -> int | None:
    """读 `# start_step <S>` 头。没有这一行时返回 None（旧产物）。

    穿越事件是**稀疏**的：一段里第一个事件可能在接续点之后几百个区间。所以
    拼接分段时不能像轨迹那样拿"新段第一条记录"当分界 —— 那会把被放弃分支在
    接续点之后记下的事件全留下来。driver 把接续步显式写在头里，就是为了这个。
    """
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.lstrip().startswith("#"):
                return None
            parts = line.lstrip("# \t").split()
            if len(parts) == 2 and parts[0] == "start_step":
                return int(parts[1])
    return None


def read_run_passage_log(run_dir: str | Path) -> np.ndarray:
    """读一个 run 的完整穿越事件表，自动拼接所有 part。字段见 PASSAGE_LOG_COLUMNS。

    与 `read_run_topo_log` 的差别：穿越事件表**可以是空的**（一次穿越都没检出
    是合法结果，无 topo 段的对照跑就必须是空的），所以文件不存在时不报错，
    返回空的结构化数组 —— 否则对照跑会在"验收通过"的那一刻抛异常。
    """
    dtype = np.dtype([("step_prev", "i8"), ("step_curr", "i8"), ("i", "i8"),
                      ("j", "i8"), ("s", "f8"), ("sign", "i8")])
    files = run_parts(run_dir, PASSAGE_LOG_FILE)
    if not files:
        return np.empty(0, dtype=dtype)

    blocks: list[np.ndarray] = []
    for f in files:
        # 分界点取自这一段的 `# start_step` 头，**不是**取自它第一条数据。
        # 理由见 `_start_step`：事件稀疏，拿第一条当分界会留下被放弃分支的事件。
        start = _start_step(f)
        if start is not None and blocks:
            blocks = [b[b["step_curr"] <= start] for b in blocks]
        # 只有表头的文件是常态（对照跑必须一个事件都没有），而 genfromtxt 对
        # "没有数据行" 会发 UserWarning。先自己数一遍，别让正常结果刷警告。
        if not _has_data_rows(f):
            continue
        arr = np.atleast_1d(
            np.genfromtxt(f, names=list(PASSAGE_LOG_COLUMNS), dtype=dtype, comments="#")
        )
        if start is None and arr.size and blocks:
            # 旧产物没有头，只能退回"第一条数据"这条弱规则，并明说它不够严。
            blocks = [b[b["step_curr"] <= arr["step_prev"][0]] for b in blocks]
        blocks.append(arr)
    return np.concatenate(blocks) if blocks else np.empty(0, dtype=dtype)


def read_run_ctd_log(run_dir: str | Path) -> np.ndarray:
    """读一个 run 的 CTD 桥事件表（建/断），自动拼接所有 part。

    与 `read_run_passage_log` 同构，**同样按 `# start_step` 锚点截断**：桥事件
    也是稀疏的（k_off=0.02 时平均每 50 个 cycle 才断一条），拿"新段的第一条数据"
    当分界会把被放弃分支的事件留下来 —— 而那些正好会污染 tau_res 的统计。

    文件不存在时返回空表而不报错：`ctd_n_bridge=0` 的对照跑本来就没有这个文件。
    """
    dtype = np.dtype([("step", "i8"), ("action", "U8"), ("fid", "U16"),
                      ("i", "i8"), ("j", "i8"), ("age", "i8")])
    files = run_parts(run_dir, CTD_LOG_FILE)
    if not files:
        return np.empty(0, dtype=dtype)

    blocks: list[np.ndarray] = []
    for f in files:
        start = _start_step(f)
        if start is not None and blocks:
            blocks = [b[b["step"] <= start] for b in blocks]
        if not _has_data_rows(f):
            continue
        arr = np.atleast_1d(
            np.genfromtxt(f, names=list(CTD_LOG_COLUMNS), dtype=dtype, comments="#",
                          encoding="utf-8")
        )
        if start is None and arr.size and blocks:
            blocks = [b[b["step"] <= arr["step"][0]] for b in blocks]
        blocks.append(arr)
    return np.concatenate(blocks) if blocks else np.empty(0, dtype=dtype)


def read_run_passage_summary(run_dir: str | Path) -> dict:
    """把各分段的 passage_summary 合并成一份。

    ⚠️ 每一段都有自己的 `passage_summary.part<k>.json`，**直接读不带后缀的那个
    只会拿到第一段**——续跑之后事件数就对不上了，而"事件数对不上"恰好是
    check_artifacts 的一条判据，会变成必然误报。

    `frames_truncated_at_step` 取各段里最早的那个截断步（保守）：截断之后的事件
    没有构型可判型，只能整段丢掉。
    """
    files = run_parts(run_dir, "passage_summary.json")
    if not files:
        return {}
    parts = [json.loads(f.read_text(encoding="utf-8")) for f in files]
    cuts = [p["frames_truncated_at_step"] for p in parts
            if p.get("frames_truncated_at_step") is not None]
    out = dict(parts[0])
    out.update({
        "n_intervals": sum(p.get("n_intervals", 0) for p in parts),
        "n_events": sum(p.get("n_events", 0) for p in parts),
        "n_frames_stored": sum(p.get("n_frames_stored", 0) for p in parts),
        "frames_truncated_at_step": min(cuts) if cuts else None,
        "n_parts": len(parts),
    })
    return out


def read_run_passage_frames(run_dir: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """读被存下来的"事件相邻构型"，返回 (steps (F,), coords (F, N, 3))。

    存的是 float32 原始字节流（12 KB/帧 @ N=1000），索引在 passage_frames.tsv。
    单精度足够：这些坐标只用来判结型（拓扑量，对 1e-7 的坐标误差完全不敏感），
    不进任何几何计算。
    """
    run_dir = Path(run_dir)
    idx_files = run_parts(run_dir, PASSAGE_FRAMES_INDEX)
    if not idx_files:
        return np.empty(0, np.int64), np.empty((0, 0, 3), np.float32)

    # 链长从 spec.json 取，不从文件名或头部注释里猜 —— spec.json 一定在，
    # 且它就是这次 run 的权威参数存档。
    n_beads = int(json.loads((run_dir / "spec.json").read_text(encoding="utf-8"))["n_beads"])

    steps: list[np.ndarray] = []
    coords: list[np.ndarray] = []
    for idx in idx_files:
        # 同 read_run_passage_log：按 `# start_step` 头丢掉被放弃分支的构型。
        # **这一步以前完全没做**，两个分支在同一步各存一个构型时，下游按 step 建
        # 字典会让其中一个静默覆盖另一个，凭空造出一次结型变化。
        start = _start_step(idx)
        if start is not None and steps:
            keep = [s <= start for s in steps]
            steps = [s[k] for s, k in zip(steps, keep)]
            coords = [c[k] for c, k in zip(coords, keep)]
        m = re.search(r"\.part(\d+)\.", idx.name)
        raw = run_dir / part_file(PASSAGE_FRAMES_FILE, int(m.group(1)) if m else 0)
        if not raw.exists() or raw.stat().st_size == 0 or not _has_data_rows(idx):
            continue
        arr = np.atleast_1d(np.genfromtxt(idx, names=list(PASSAGE_FRAMES_COLUMNS),
                                          dtype=None, comments="#"))
        if not arr.size:
            continue
        # memmap 而不是 fromfile：phi=0.30 的 .f32 有 2.3 GB（撞上 frames_max 上限），
        # 而下游通常只抽样其中几千帧。memmap 让 `buf[rows]` 只把要的那几页读进内存。
        buf = np.memmap(raw, dtype=np.float32, mode="r").reshape(-1, n_beads, 3)
        rows = np.asarray(arr["row"], dtype=np.int64)
        if rows.max(initial=-1) >= len(buf):
            # 被 kill 的 run 可能索引已写、构型只写了一半。丢掉尾部不完整的那些。
            keep = rows < len(buf)
            arr, rows = arr[keep], rows[keep]
        steps.append(np.asarray(arr["step"], dtype=np.int64))
        coords.append(np.array(buf[rows]))      # 物化成普通数组，别把 memmap 传出去
    if not steps:
        return np.empty(0, np.int64), np.empty((0, 0, 3), np.float32)
    return np.concatenate(steps), np.concatenate(coords)


def data_from_frame(template: DataFile, traj: Trajectory, frame: int) -> DataFile:
    """把轨迹某一帧的坐标与原子类型贴回模板构型，得到可 read_data 的构型。

    用于**热重启**：老的 run 没留 LAMMPS restart 文件，只能从轨迹末帧接着跑。
    键、角、盒子、质量全部沿用模板（闭环拓扑在 01 里不变）。

    丢失的只有速度 —— dump 里没有。调用方应在 read_data 之后用
    `velocity all create` 按 Maxwell 分布重新抽，Langevin 热浴下这不改变系综，
    只相当于换了一次热噪声的随机数流。

    轨迹存的是 unwrapped 坐标，这里显式折回盒子并算出 image flag，
    不依赖 read_data 的自动 remap。
    """
    if traj.n_atoms != template.n_atoms:
        raise ValueError(
            f"frame has {traj.n_atoms} atoms but the template has {template.n_atoms}"
        )
    xu = traj.coords[frame]
    lo, L = template.box[:, 0], template.box_length
    images = np.floor((xu - lo[None, :]) / L[None, :]).astype(np.int64)
    return replace(
        template,
        types=traj.types[frame].astype(np.int64),
        coords=xu - images * L[None, :],
        images=images,
        velocities=None,
        title=f"{template.title} | restarted from trajectory step {int(traj.steps[frame])}",
    )
