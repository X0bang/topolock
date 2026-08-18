#!/usr/bin/env python
"""Brackley 线（显式桥联蛋白）的自检。**纯 numpy，不起 LAMMPS**，两个环境都能跑。

    "${LAMMPS_PY}"   lib/tests/test_brackley.py
    "${ANALYSIS_PY}" lib/tests/test_brackley.py

覆盖四类"错了不报错"的失败模式：

  A. `add_proteins` 的 id 分区约定 —— 破了它，穿越检测与判型会静默错位
  B. `driver.run_axes` 的两条线判别 —— 错了，Brackley 批次会全部塌进一格
  C. `_validate` 的四条守卫 —— 忘了换力场是最静默的一个
  D. **默认值下命令序列逐字不变** —— 01/03/restraint 线不能被这次改动碰到

写法照 `test_ctd.py`：手写断言、直接 `python` 跑，不是 pytest。
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from topolock import build_ring, datafile as df, driver, paths  # noqa: E402

ok = fail = 0


def check(name, cond, detail=""):
    global ok, fail
    if cond:
        ok += 1
    else:
        fail += 1
        print(f"  FAIL {name}  {detail}")


def raises(name, fn, needle=""):
    global ok, fail
    try:
        fn()
    except Exception as e:  # noqa: BLE001
        if needle and needle not in str(e):
            fail += 1
            print(f"  FAIL {name}: raised but message lacks {needle!r}: {e}")
        else:
            ok += 1
        return
    fail += 1
    print(f"  FAIL {name}: expected an exception, none raised")


tmp = Path(tempfile.mkdtemp(prefix="test_brackley_"))
N, M = 200, 40
FF_B = paths.FORCEFIELD_DIR / "ff_brackley2013.lam"
FF_N = paths.FORCEFIELD_DIR / "ff_nar2022.lam"

# ===========================================================================
# A. add_proteins 的 id 分区约定
# ===========================================================================
ring = build_ring.build_plain_ring(N, tmp / "ring.data", seed=3)
data = build_ring.add_proteins(ring, tmp / "init.data", n_prot=M, seed=3)
d = df.read_data(data)

check("A1 原子数 = N + M", d.n_atoms == N + M, f"{d.n_atoms}")
check("A2 DNA 占 id 1..N", bool(np.all(d.types[:N] == 1)))
check("A3 蛋白占 id N+1..N+M", bool(np.all(d.types[N:] == 6)))
check("A4 类型数升到 6", d.n_atom_types == 6, f"{d.n_atom_types}")
check("A5 键数不变（蛋白无键）", d.n_bonds == N, f"{d.n_bonds}")
check("A6 键不触及蛋白", int(d.bonds[:, 1:].max()) == N)
check("A7 角数不变", d.n_angles == N, f"{d.n_angles}")
check("A8 蛋白 mol id = 2", bool(np.all(d.mol[N:] == 2)))
check("A9 六种类型都有质量", set(d.masses) == set(range(1, 7)), f"{sorted(d.masses)}")
# 放置：与 DNA、与彼此都不重叠
x = d.unwrapped()
dd = np.sqrt(((x[N:, None, :] - x[None, :, :]) ** 2).sum(-1))
dd[np.arange(M), np.arange(N, N + M)] = np.inf
check("A10 放置无重叠 >= 1.1", float(dd.min()) >= 1.1 - 1e-9, f"{dd.min():.3f}")
check("A11 蛋白全在盒内",
      bool(np.all(x[N:] >= d.box[:, 0]) and np.all(x[N:] <= d.box[:, 1])))

# n_prot=0 走同一条代码路径，只是不加蛋白 —— 无蛋白对照要与生产跑格式一致
zero = build_ring.add_proteins(ring, tmp / "zero.data", n_prot=0, seed=3)
dz = df.read_data(zero)
check("A12 n_prot=0 原子数不变", dz.n_atoms == N, f"{dz.n_atoms}")
check("A13 n_prot=0 仍是单闭环", dz.is_ring())

# 🔴 顺序反了要挡住：环的自检必须在加蛋白之前跑完
raises("A14 prot_type 撞上 topo 类型要报错",
       lambda: build_ring.add_proteins(ring, tmp / "bad.data", n_prot=5, seed=3,
                                       prot_type=4),
       "collides")
raises("A15 n_prot 为负要报错",
       lambda: build_ring.add_proteins(ring, tmp / "bad2.data", n_prot=-1, seed=3))

# 加完蛋白之后 contour_order 必然失效 —— 这不是 bug，是 A14/A15 那条顺序约定的来由
check("A16 加蛋白后不再是单闭环（所以自检必须先跑）", not d.is_ring())

# ===========================================================================
# B. run_axes 的两条线判别
# ===========================================================================
b = driver.run_axes({"prot_n": 300, "prot_eps": 3.0, "chunk": 1000})
r = driver.run_axes({"prot_n": 0, "ctd_n_bridge": 75, "ctd_k_off": 0.02, "chunk": 1000})
o = driver.run_axes({"ctd_n_bridge": 0, "ctd_k_off": 0.0, "chunk": 1000})

check("B1 认出 brackley", b["line"] == "brackley" and b["a1"] == 300 and b["a2"] == 3.0)
check("B2 brackley 没有 tau_res", np.isnan(b["tau_res"]))
check("B3 认出 restraint", r["line"] == "restraint" and r["a1"] == 75)
check("B4 restraint 的 tau_res = chunk/k_off", r["tau_res"] == 50000.0, f"{r['tau_res']}")
check("B5 轴名不同", (b["a1_name"], b["a2_name"]) == ("N_prot", "eps_P")
      and (r["a1_name"], r["a2_name"]) == ("N_bridge", "k_off"))
# 🔴 restraint 线的 spec.json 里也有 prot_n: 0，判据必须是 >0 而不是 in dict
check("B6 prot_n=0 仍判为 restraint", o["line"] == "restraint")
check("B7 k_off=0 时 tau_res 是 nan 而不是除零", np.isnan(o["tau_res"]))


def spec(**kw):
    base = dict(stage="exp2_ctd", tag="t", data_file=Path("x.data"), n_beads=N, seed=1)
    return driver.RunSpec(**{**base, **kw})


# ===========================================================================
# C. _validate 的守卫
# ===========================================================================
raises("C1 忘了换力场要报错",
       lambda: driver._validate(spec(prot_n=10)), "ff_brackley2013")
raises("C2 prot_type 撞 DNA/topo 要报错",
       lambda: driver._validate(spec(prot_n=10, ff_include=FF_B, prot_type=4)),
       "collides")
raises("C3 两条线同时开要报错",
       lambda: driver._validate(spec(prot_n=10, ff_include=FF_B, ctd_n_bridge=5)),
       "Pick one")
raises("C4 prot_n=0 却设了制备参数要报错",
       lambda: driver._validate(spec(prot_eps_prep=6.0)), "nothing to prepare")
# 反方向：勾了 Brackley 力场却一个蛋白都不放 —— 2026-08-15 在 B-pilot 上真栽过，
# LAMMPS 报 `Substitution for illegal variable cutP`，看不出跟力场有关。
raises("C4b Brackley 力场 + prot_n=0 要报错",
       lambda: driver._validate(spec(ff_include=FF_B)), "no-protein control")
try:
    driver._validate(spec(ff_include=FF_N))          # 无蛋白对照的正确配法
    ok += 1
except Exception as e:  # noqa: BLE001
    fail += 1
    print(f"  FAIL C4c 无蛋白对照 + 原力场被拒: {e}")
raises("C5 prep_steps 不是 chunk 的整数倍要报错",
       lambda: driver._validate(spec(prot_n=10, ff_include=FF_B,
                                     prot_eps_prep=6.0, prot_prep_steps=1500)))
try:
    driver._validate(spec(prot_n=10, ff_include=FF_B, prot_eps_prep=6.0,
                          prot_prep_steps=100000))
    ok += 1
except Exception as e:  # noqa: BLE001
    fail += 1
    print(f"  FAIL C6 合法配置被拒: {e}")
raises("C7 release mode 拼错要报错",
       lambda: driver._validate(spec(prot_release_mode="vanish")),
       "prot_release_mode")
raises("C8 remove 但 source 无 protein 要报错",
       lambda: driver._validate(spec(prot_release_mode="remove",
                                     resume_harden_topo=True, topo_enabled=False)),
       "prot_n>0")
raises("C9 binding_off 不硬化 topo 要报错",
       lambda: driver._validate(spec(prot_n=10, ff_include=FF_B,
                                     prot_release_mode="binding_off",
                                     topo_enabled=False)),
       "resume_harden_topo")
raises("C10 harden 与 topo_enabled=True 冲突",
       lambda: driver._validate(spec(prot_n=10, ff_include=FF_B,
                                     resume_harden_topo=True)),
       "topo_enabled=False")

# ===========================================================================
# D. 默认值下命令序列逐字不变（01 / 03 / restraint 线不能被碰到）
# ===========================================================================
out = tmp / "o"

s01 = spec()                                          # 01 形态
c01 = driver._setup_commands(s01, out, state=None, part=0)
check("D1 01 不发 atom_modify / group / epsP",
      not any(k in c for c in c01 for k in ("atom_modify", "group ", "epsP", "cutP")),
      str(c01))
check("D2 01 的 dump 是 all", driver._dump_commands(s01, out, 0)[0]
      .startswith("dump traj all custom"))
check("D3 01 只有一条 dump", len(driver._dump_commands(s01, out, 0)) == 2)

s03 = spec(passage_every=10, sphere_radius=12.0)      # 03 形态
c03 = driver._setup_commands(s03, out, state=None, part=0)
check("D4 03 只多 atom_modify sort（不多 group / epsP）",
      sum("atom_modify" in c for c in c03) == 1
      and not any(("group " in c or "epsP" in c) for c in c03), str(c03))

sct = spec(ctd_n_bridge=50, passage_every=10)         # restraint 线
cct = driver._setup_commands(sct, out, state=None, part=0)
check("D5 restraint 线发 map array、但不发 group / epsP",
      any("map array" in c for c in cct)
      and not any(("group " in c or "epsP" in c) for c in cct), str(cct))
check("D6 restraint 线的 dump 仍是 all，仍只有一条",
      driver._dump_commands(sct, out, 0)[0].startswith("dump traj all custom")
      and len(driver._dump_commands(sct, out, 0)) == 2)

# Brackley 线：该有的都有
sbr = spec(prot_n=300, ff_include=FF_B, passage_every=10)
cbr = driver._setup_commands(sbr, out, state=None, part=0)
check("D7 Brackley 发 epsP / cutP", sum(("epsP" in c or "cutP" in c) for c in cbr) == 2)
check("D8 变量在 include setup 之前",
      max(i for i, c in enumerate(cbr) if "epsP" in c)
      < next(i for i, c in enumerate(cbr) if "include" in c and "setup" in c))
check("D9 group dna 按 id 而不是按 type",
      any(c == f"group dna id <= {N}" for c in cbr), str(cbr))
check("D10 group prot 也在", any(c == f"group prot id > {N}" for c in cbr))
check("D11 group 在 read_data 之后",
      next(i for i, c in enumerate(cbr) if c.startswith("group dna"))
      > next(i for i, c in enumerate(cbr) if c.startswith("read_data")))
dbr = driver._dump_commands(sbr, out, 0)
check("D12 主轨迹只写 dna", dbr[0].startswith("dump traj dna custom"), dbr[0])
check("D13 蛋白单独一份", len(dbr) == 4 and "traj_prot" in dbr[2], str(dbr))

# 制备段：起手的 epsP 用 eps_prep，续跑时用生产值
sprep = spec(prot_n=300, ff_include=FF_B, prot_eps=3.0,
             prot_eps_prep=6.0, prot_prep_steps=100000)
c_fresh = driver._setup_commands(sprep, out, state=None, part=0)
check("D14 从头跑用 eps_prep",
      any("epsP" in c and "6" in c for c in c_fresh), str(c_fresh[:6]))
st = driver._Resume(kind="checkpoint", step=1000, cycle=1, loc=0,
                    beads=np.array([0]), part=1, source=Path("r.lmp"), rng_state=None)
c_res = driver._setup_commands(sprep, out, state=st, part=1)
check("D15 续跑用生产 eps（制备属于初态，不重跑）",
      any("epsP" in c and "3" in c for c in c_res), str(c_res[:6]))

# matched-release：默认不发命令；三种分支只改变预注册的那一项
check("D16 默认 retain 不发 restart transform",
      driver._resume_transform_commands(sbr) == [])
sretain = spec(prot_n=30, ff_include=FF_B, topo_enabled=False,
               topo_placement="static", resume_harden_topo=True)
driver._validate(sretain)
check("D17 retain 只硬化 type 4/5 并 setup",
      driver._resume_transform_commands(sretain) == [
          "set type 4 type 1", "set type 5 type 1", "run 0 pre yes post no"
      ])
soff = spec(prot_n=30, ff_include=FF_B, topo_enabled=False,
            topo_placement="static", resume_harden_topo=True,
            prot_release_mode="binding_off")
driver._validate(soff)
coff = driver._resume_transform_commands(soff)
check("D18 binding_off 将 (*,6) 改成 WCA",
      "pair_style hybrid lj/cut 1.12246 soft 1.12246" in coff
      and "pair_coeff * * lj/cut 1.0 1.0 1.12246" in coff
      and not any("lj/cut 2" in c for c in coff), str(coff))
sremove = spec(prot_n=30, ff_include=FF_B, topo_enabled=False,
               topo_placement="static", resume_harden_topo=True,
               prot_release_mode="remove")
driver._validate(sremove)
cremove = driver._resume_transform_commands(sremove)
check("D19 remove 删除 prot 且禁止重编号",
      "delete_atoms group prot compress no" in cremove, str(cremove))
raises("D20 release transform 拒绝 fresh start",
       lambda: driver._validate_resume_transform(sremove, None), "exact checkpoint")
driver._validate_resume_transform(sremove, st)
ok += 1

print(f"\nbrackley self-check: {ok}/{ok + fail}")
if fail:
    print(f"（{fail} 项失败，保留 {tmp}）")
    sys.exit(1)
import shutil  # noqa: E402
shutil.rmtree(tmp, ignore_errors=True)
