"""软核段到底让链"软"了多少？—— 静态测量，无动力学、无涨落。

做法：拿同一个构型，把 50 个珠子在 type 1（硬核 WCA）与 type 4（软核 A=2）之间切换，
比较**总 pair 能量**与**这 50 个珠子承担的那部分**。差值就是软化的全部代价。
"""
import sys
from pathlib import Path
import numpy as np
ROOT=Path("/home/boyue/project/topoLock-v1-26-08-10"); sys.path.insert(0,str(ROOT/"lib"))
from lammps import lammps
FF=ROOT/"forcefield"

def measure(data, seg=None, nocoeff=True):
    lmp=lammps(cmdargs=["-log","none","-screen","none"]); c=lmp.command
    for s in ["units lj","atom_style angle","atom_modify map array","boundary p p p",
              "neighbor 1.2 bin","neigh_modify every 1 delay 1 check yes"]: c(s)
    for v,val in [("Temp",1.0),("tdamp",1.0),("seedthermo",1),("softA",2.0),("softMem",20.0)]:
        c(f"variable {v} equal {val}")
    c(f"read_data {data}" + (" nocoeff" if nocoeff else ""))
    c(f"include {FF}/ff_nar2022.lam")
    if seg is not None:
        c(f"group topo id {seg[0]}:{seg[1]}")
        c("set group topo type 4")
    c("compute pe all pe/atom pair")
    c("compute tot all reduce sum c_pe")
    c("thermo_style custom step pe evdwl c_tot")
    c("run 0 post no")
    e_pair=lmp.get_thermo("evdwl"); lmp.close()
    return e_pair

for tag,data in [("压实态（100 条桥的生产构型）", "cK10_s1.data")]:
    p=Path(data)
    if not p.exists(): print("找不到", data); continue
    e_hard = measure(p)                 # 全链 type 1
    e_soft = measure(p, seg=(476,525))  # 中间 50 个珠子改成 type 4
    print(f"{tag}")
    print(f"  全硬核        总 pair 能量 = {e_hard:12.4f} kT")
    print(f"  50 珠改软核   总 pair 能量 = {e_soft:12.4f} kT")
    print(f"  差值          = {e_soft-e_hard:+12.4f} kT  （占 {abs(e_soft-e_hard)/max(abs(e_hard),1e-9)*100:.2f}%）")
    print(f"  每个软核珠平均 = {(e_soft-e_hard)/50:+.4f} kT")
