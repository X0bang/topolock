"""滞后检验：同一个 N_bridge 从两个方向逼近，看收不收敛到同一个 R_g。

  上行 up  ：自由伸展态 -> 直接开 N 条桥
  下行 down：先用 N_STRONG=200 条桥强行压实 -> 降到 N 条

两支收敛 ⇒ 该 N 处于单一稳定态，φ_eff 是格点的可测量属性；
不收敛 ⇒ 该点在两相共存区，必须报**滞后区间**，且"从哪个方向逼近"本身
就是一个实验条件，要写进批次设计。

这是判断 b0'' 那条（塌缩成核受限）的标准做法。
"""
import sys, time, tempfile
from pathlib import Path
import numpy as np
ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10"); sys.path.insert(0, str(ROOT/"lib"))
from lammps import lammps
from topolock.ctd import BridgeSet
from topolock.build_ring import build_plain_ring
FF = ROOT/"forcefield"; N = 1000
T_FREE, T_STRONG, T_HOLD = 500_000, 1_500_000, 2_000_000
N_STRONG = 200

def boot(seed):
    d = Path(tempfile.mkdtemp())/"i.data"; build_plain_ring(N, d, seed=seed)
    lmp = lammps(cmdargs=["-log","none","-screen","none"]); c=lmp.command
    for s in ["units lj","atom_style angle","atom_modify map array","boundary p p p",
              "neighbor 1.2 bin","neigh_modify every 1 delay 1 check yes"]: c(s)
    for v,val in [("Temp",1.0),("tdamp",1.0),("seedthermo",seed),("softA",2.0),("softMem",20.0)]:
        c(f"variable {v} equal {val}")
    c(f"read_data {d}"); c(f"include {FF}/ff_nar2022.lam")
    c("compute rg all gyration"); c("thermo 1000000")
    return lmp

def xyz_of(lmp):
    x=np.array(lmp.gather_atoms("x",1,3)).reshape(-1,3); ids=np.array(lmp.gather_atoms("id",0,1))
    o=np.empty_like(x); o[ids-1]=x; return o

def phase(lmp, bs, rng, steps, step0, chunk=1000, tag=""):
    rgs=[]
    for cyc in range(steps//chunk):
        lmp.command(f"run {chunk} pre yes post no")
        x=xyz_of(lmp)
        if bs is not None:
            for cc in bs.update(x, rng, step0+cyc*chunk)[0]: lmp.command(cc)
        if cyc % 200 == 0:
            rgs.append(lmp.extract_compute("rg",0,0))
            print(f"  [{tag}] {(step0+cyc*chunk)//100000:>4} x1e5  R_g={rgs[-1]:6.2f}"
                  f"  活桥 {len(bs.live) if bs else 0}", flush=True)
    return lmp.extract_compute("rg",0,0), np.mean(rgs[-3:]) if len(rgs)>=3 else rgs[-1]

def mk(n,K=10.0): return BridgeSet(n_bridge=n,r_bind=1.5,k=K,r0=1.0,k_off=0.02,min_sep=10)

def branch(direction, n_target, seed=17):
    lmp=boot(seed); rng=np.random.default_rng(seed); t0=time.time()
    phase(lmp,None,rng,T_FREE,0,tag=f"{direction}-free")
    step=T_FREE
    if direction=="down":
        bs=mk(N_STRONG); phase(lmp,bs,rng,T_STRONG,step,tag="down-strong"); step+=T_STRONG
        # 降到目标：把多余的桥拆掉，账本换成新的上限
        for fid in list(bs.live)[n_target:]:
            lmp.command(f"unfix {fid}"); del bs.live[fid]
        bs.n_bridge=n_target
    else:
        bs=mk(n_target)
    rg_end, rg_tail = phase(lmp,bs,rng,T_HOLD,step,tag=f"{direction}-hold")
    lmp.close()
    return rg_end, rg_tail, time.time()-t0

if __name__=="__main__":
    n=int(sys.argv[1])
    print(f"##### N_bridge = {n} #####", flush=True)
    res={}
    for d in ("up","down"):
        e,tl,w=branch(d,n); res[d]=(e,tl)
        print(f"  ==> {d:4s} 末 R_g={e:.2f}  末段均值={tl:.2f}  ({w:.0f}s)", flush=True)
    gap=abs(res["up"][1]-res["down"][1])
    print(f"\n##### N={n}: up={res['up'][1]:.2f}  down={res['down'][1]:.2f}  "
          f"差={gap:.2f}  -> {'收敛（单相）' if gap<1.5 else '不收敛（滞后 / 两相共存）'}")
