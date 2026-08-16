"""复现 driver 的真实流程：自由弛豫（无桥）-> 开桥 -> 看塌不塌。

上一版 probe_equil.py 一上来就开桥，那不是 driver 的流程 ——
driver 的 `run n_equil` 发生在主循环之前，那时 BridgeSet 还没开始 update。

要回答两件事：
  1. 从 build_plain_ring 的环面盘绕构型出发，**自由弛豫多久**才有足够的
     非局部接触让桥成核？（实测 t=0 时是 **0 个**）
  2. 接上桥之后塌到多少、要多久？
"""
import sys, time, tempfile
from pathlib import Path
import numpy as np
ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10"); sys.path.insert(0, str(ROOT/"lib"))
from lammps import lammps
from topolock.ctd import BridgeSet
from topolock.build_ring import build_plain_ring
FF = ROOT/"forcefield"; N = 1000

def contacts(xyz, r=1.5, min_sep=10):
    n=len(xyz); tot=0
    for i in range(0, n, 5):                     # 抽样 1/5，够看量级
        j=np.arange(n); sep=np.minimum(np.abs(j-i), n-np.abs(j-i))
        tot += int((((sep>min_sep) & (np.linalg.norm(xyz-xyz[i],axis=1)<r))).sum())
    return tot*5//2

def go(n_bridge, t_free, t_bridge, chunk=1000, seed=3):
    d = Path(tempfile.mkdtemp())/"i.data"; build_plain_ring(N, d, seed=seed)
    lmp = lammps(cmdargs=["-log","none","-screen","none"]); c=lmp.command
    for s in ["units lj","atom_style angle","atom_modify map array","boundary p p p",
              "neighbor 1.2 bin","neigh_modify every 1 delay 1 check yes"]: c(s)
    for v,val in [("Temp",1.0),("tdamp",1.0),("seedthermo",seed),("softA",2.0),("softMem",20.0)]:
        c(f"variable {v} equal {val}")
    c(f"read_data {d}"); c(f"include {FF}/ff_nar2022.lam"); c("compute rg all gyration"); c("thermo 1000000")
    def xyz():
        x=np.array(lmp.gather_atoms("x",1,3)).reshape(-1,3); ids=np.array(lmp.gather_atoms("id",0,1))
        o=np.empty_like(x); o[ids-1]=x; return o
    print(f"--- 自由弛豫（无桥）{t_free:.0e} 步 ---", flush=True)
    print(f"{'步(1e5)':>8}{'R_g':>8}{'可成桥接触':>11}")
    for k in range(t_free//100000):
        c("run 100000 pre yes post no")
        x=xyz(); print(f"{(k+1):>8}{lmp.extract_compute('rg',0,0):>8.2f}{contacts(x):>11d}", flush=True)
    print(f"--- 开桥 N={n_bridge}，{t_bridge:.0e} 步 ---", flush=True)
    bs=BridgeSet(n_bridge=n_bridge,r_bind=1.5,k=10.0,r0=1.0,k_off=0.02,min_sep=10)
    rng=np.random.default_rng(seed); t0=time.time()
    for cyc in range(t_bridge//chunk):
        c(f"run {chunk} pre yes post no"); x=xyz()
        cmds,_=bs.update(x,rng,cyc*chunk)
        for cc in cmds: c(cc)
        if cyc % 200 == 0:
            print(f"{(t_free+cyc*chunk)//100000:>8}{lmp.extract_compute('rg',0,0):>8.2f}"
                  f"{contacts(x):>11d}   活桥 {len(bs.live)}", flush=True)
    rg=lmp.extract_compute("rg",0,0)
    print(f"末 R_g={rg:.2f}  活桥={len(bs.live)}  ({time.time()-t0:.0f}s)")
    lmp.close()

if __name__ == "__main__":
    go(int(sys.argv[1]) if len(sys.argv)>1 else 50,
       int(float(sys.argv[2])) if len(sys.argv)>2 else 1_000_000,
       int(float(sys.argv[3])) if len(sys.argv)>3 else 2_000_000)
