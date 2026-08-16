#!/usr/bin/env python
"""ctd.py 的自检。手写断言，不是 pytest —— 直接 python 跑，全过打印 N/N。

两个 conda 环境都要能跑（`ctd.py` 在纯计算层，不 import lammps）。

    "${LAMMPS_PY}"   lib/tests/test_ctd.py
    "${ANALYSIS_PY}" lib/tests/test_ctd.py

覆盖的重点是**违反了不报错**的那几条：价数上限、对称挑法、断链保护、
续跑时 born_step 不能丢。几何判据本身（距离 + 沿链间隔）在 `test_passage.py`
里已经有独立实现，这里只查 ctd 自己那套。
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from topolock.ctd import Bridge, BridgeSet, candidate_pairs, cell_neighbors  # noqa: E402

_PASSED = 0
_FAILED: list[str] = []


def check(name: str, cond: bool, detail: str = "") -> None:
    global _PASSED
    if cond:
        _PASSED += 1
    else:
        _FAILED.append(f"{name}{'  -- ' + detail if detail else ''}")


def _try(fn) -> bool:
    """断言某个调用抛 ValueError。"""
    try:
        fn()
    except ValueError:
        return True
    return False


def globule(n=1000, scale=6.0, seed=0):
    return np.random.default_rng(seed).normal(scale=scale, size=(n, 3))


def line(n=1000, spacing=1.0):
    """一条直链：任何两珠的距离 = |i-j| * spacing，可以精确预期候选集。"""
    x = np.zeros((n, 3))
    x[:, 0] = np.arange(n) * spacing
    return x


rng = np.random.default_rng(12345)

# =============================================================================
# 候选对搜索
# =============================================================================
xyz = globule()
pairs = candidate_pairs(xyz, r_bind=1.5, min_sep=10, rng=rng, n_want=60)

check("01 candidate_pairs returns pairs within r_bind",
      all(np.linalg.norm(xyz[i] - xyz[j]) < 1.5 for i, j in pairs))

check("02 candidate_pairs respects the along-chain minimum separation",
      all(min(abs(i - j), len(xyz) - abs(i - j)) > 10 for i, j in pairs))

beads = [b for p in pairs for b in p]
check("03 a bead never appears in two pairs (valence cap)",
      len(beads) == len(set(beads)), f"{len(beads)} vs {len(set(beads))}")

check("04 pairs are ordered i < j", all(i < j for i, j in pairs))

check("05 exclude keeps the listed beads out",
      not ({0, 1, 2, 3} & {b for p in candidate_pairs(
          xyz, r_bind=1.5, min_sep=10, rng=rng, n_want=50,
          exclude={0, 1, 2, 3}) for b in p}))

check("06 min_sep below 2 is rejected",
      _try(lambda: candidate_pairs(xyz, r_bind=1.5, min_sep=1, rng=rng, n_want=1)))

# 直链上 r_bind 之内、间隔 > min_sep 的对**根本不存在** —— 必须返回空而不是硬凑
check("07 a stretched chain yields no candidates at all",
      candidate_pairs(line(), r_bind=1.5, min_sep=10, rng=rng, n_want=10) == [])

# 🔴 对称性：挑法必须是球内均匀随机，不能偏向更近的对。
# 做法：在同一构型上重复抽样，比较被抽中对的距离分布与全部合法对的距离分布。
allowed = []
g = globule(n=300, scale=3.0, seed=7)
for i in range(300):
    for j in range(i + 1, 300):
        if min(j - i, 300 - (j - i)) > 10 and np.linalg.norm(g[i] - g[j]) < 1.5:
            allowed.append(np.linalg.norm(g[i] - g[j]))
sampled = []
r2 = np.random.default_rng(1)
for _ in range(200):
    for i, j in candidate_pairs(g, r_bind=1.5, min_sep=10, rng=r2, n_want=3):
        sampled.append(float(np.linalg.norm(g[i] - g[j])))
check("08 there are enough legal pairs to make the symmetry test meaningful",
      len(allowed) > 50 and len(sampled) > 200, f"{len(allowed)} / {len(sampled)}")
check("09 sampling is not biased towards the closest pairs",
      abs(np.mean(sampled) - np.mean(allowed)) < 0.12 * np.mean(allowed),
      f"sampled {np.mean(sampled):.3f} vs allowed {np.mean(allowed):.3f}")

# cell list 与朴素 O(N^2) 必须给出同一个合法集合
small = globule(n=200, scale=3.0, seed=3)
naive = {(i, j) for i in range(200) for j in range(i + 1, 200)
         if min(j - i, 200 - (j - i)) > 10 and np.linalg.norm(small[i] - small[j]) < 1.5}
got = set()
r3 = np.random.default_rng(5)
for _ in range(120):
    got |= set(candidate_pairs(small, r_bind=1.5, min_sep=10, rng=r3, n_want=8))
check("10 the cell list never invents a pair the brute force does not have",
      got <= naive, f"{len(got - naive)} spurious")

_, lut = cell_neighbors(small, 1.5)
check("11 every bead lands in exactly one cell",
      sum(len(v) for v in lut.values()) == len(small))

# =============================================================================
# BridgeSet
# =============================================================================
bs = BridgeSet(n_bridge=20, r_bind=1.5, k=10.0, r0=1.0, k_off=0.0)
cmds, evs = bs.update(xyz, np.random.default_rng(2), step=1000)

check("12 update fills up to n_bridge", len(bs.live) == 20, f"{len(bs.live)}")
check("13 every formed bridge emits one fix command",
      sum(c.startswith("fix ") for c in cmds) == 20)
check("14 fix commands use 1-based atom ids",
      all(int(c.split()[5]) >= 1 and int(c.split()[6]) >= 1
          for c in cmds if c.startswith("fix ")))
check("15 the command names the restrain style and both spring constants",
      cmds[0].split()[3:5] == ["restrain", "bond"] and cmds[0].split()[7:9] == ["10.0", "10.0"],
      cmds[0])
check("16 every form is logged with its step", all(e["step"] == 1000 for e in evs))
check("17 busy tracks exactly the bridged beads", len(bs.busy) == 40)

# k_off = 0 -> 一条都不该断
c2, e2 = bs.update(xyz, np.random.default_rng(3), step=2000)
check("18 with k_off = 0 no bridge is broken",
      not any(c.startswith("unfix") for c in c2) and len(bs.live) == 20)

# k_off = 1 -> 全断，且下一轮补回来
bs_all = BridgeSet(n_bridge=10, r_bind=1.5, k=10.0, r0=1.0, k_off=1.0)
bs_all.update(xyz, np.random.default_rng(4), step=1000)
c3, e3 = bs_all.update(xyz, np.random.default_rng(4), step=2000)
check("19 with k_off = 1 every bridge is broken and then refilled",
      sum(c.startswith("unfix") for c in c3) == 10 and len(bs_all.live) == 10,
      f"unfix={sum(c.startswith('unfix') for c in c3)} live={len(bs_all.live)}")
check("20 breaking logs the bridge age",
      any(e["action"] == "break" and e["age"] == 1000 for e in e3))

# 🔴 断链保护：谐振子无 cutoff，实测拉力 ~1140 eps/sigma 就 Bad FENE bond
far = np.array([[0.0, 0, 0], [40.0, 0, 0]])
bs_f = BridgeSet(n_bridge=1, r_bind=1e9, k=10.0, r0=1.0, k_off=0.0, min_sep=0 + 2,
                 max_force=300.0)
restored = bs_f.restore_commands([{"fid": "ctd1", "i": 0, "j": 1, "born_step": 0}], far)
check("21 restoring an over-stretched bridge is refused, not issued",
      restored == [] and bs_f.n_rejected_force == 1, f"{restored}")

near = np.array([[0.0, 0, 0], [1.2, 0, 0]])
bs_n = BridgeSet(n_bridge=1, r_bind=1e9, k=10.0, r0=1.0, k_off=0.0, max_force=300.0)
check("22 restoring a relaxed bridge is issued",
      len(bs_n.restore_commands([{"fid": "ctd7", "i": 0, "j": 1, "born_step": 500}], near)) == 1)
check("23 🔴 restore keeps born_step -- otherwise the k_off clock resets on resume",
      bs_n.live["ctd7"].born_step == 500, f"{bs_n.live['ctd7'].born_step}")
check("24 restore keeps the fix id so the checkpoint and LAMMPS agree",
      "ctd7" in bs_n.live)
check("25 the id counter does not rewind after restore (no duplicate ids)",
      bs_n._next >= 7, f"{bs_n._next}")

# n_bridge = 0 -> 一条命令都不发（01/03 的行为必须逐字不变）
bs0 = BridgeSet(n_bridge=0, r_bind=1.5, k=10.0, r0=1.0, k_off=0.5)
c0, e0 = bs0.update(xyz, np.random.default_rng(9), step=1000)
check("26 n_bridge = 0 emits no command at all", c0 == [] and e0 == [])

check("27 a negative bridge count is rejected",
      _try(lambda: BridgeSet(n_bridge=-1, r_bind=1.5, k=1.0, r0=1.0, k_off=0.1)))
check("28 k_off outside [0, 1] is rejected -- it is a per-cycle probability",
      _try(lambda: BridgeSet(n_bridge=1, r_bind=1.5, k=1.0, r0=1.0, k_off=1.7)))

# state() 是 checkpoint 的载荷，四个字段一个都不能少
st = bs.state()
check("29 state carries fid, i, j and born_step for every live bridge",
      len(st) == 20 and all({"fid", "i", "j", "born_step"} <= set(s) for s in st))

# 直链上补不满也不能崩，也不能硬凑
bs_line = BridgeSet(n_bridge=5, r_bind=1.5, k=10.0, r0=1.0, k_off=0.0)
cl, el = bs_line.update(line(), np.random.default_rng(11), step=1000)
check("30 no candidates means no bridges, not a crash",
      cl == [] and len(bs_line.live) == 0)


# =============================================================================
if __name__ == "__main__":
    total = _PASSED + len(_FAILED)
    if _FAILED:
        print(f"FAILED: {len(_FAILED)}/{total}")
        for f in _FAILED:
            print(f"  x {f}")
        sys.exit(1)
    print(f"ctd.py self-check passed: {_PASSED}/{total}")
