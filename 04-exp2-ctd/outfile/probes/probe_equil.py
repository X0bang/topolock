"""从 build_plain_ring 的无结环起跑，测塌缩到 R_g 平台要多少步。

决定 n_equil 该取多大 —— 而它直接决定批次是 4 小时还是 38 小时。
对照组是 probe_compact.py（从上游 Eq.5_1 构型起跑，那个很伸展，max|r|=36.7 sigma）。
"""
import sys, time, tempfile
from pathlib import Path
import numpy as np
ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10")
sys.path.insert(0, str(ROOT/"lib"))
from lammps import lammps
from topolock.ctd import BridgeSet
from topolock.build_ring import build_plain_ring

FF = ROOT/"forcefield"; N = 1000

def run(n_bridge, seed=3, n_cycles=3000, chunk=1000):
    d = Path(tempfile.mkdtemp())/"init.data"
    build_plain_ring(N, d, seed=seed)
    lmp = lammps(cmdargs=["-log","none","-screen","none"]); c = lmp.command
    for s in ["units lj","atom_style angle","atom_modify map array","boundary p p p",
              "neighbor 1.2 bin","neigh_modify every 1 delay 1 check yes"]:
        c(s)
    for v,val in [("Temp",1.0),("tdamp",1.0),("seedthermo",seed),("softA",2.0),("softMem",20.0)]:
        c(f"variable {v} equal {val}")
    c(f"read_data {d}"); c(f"include {FF}/ff_nar2022.lam")
    c("compute rg all gyration"); c("thermo 1000000")
    bs = BridgeSet(n_bridge=n_bridge, r_bind=1.5, k=10.0, r0=1.0, k_off=0.02, min_sep=10)
    rng = np.random.default_rng(seed)
    traj = []
    t0 = time.time()
    for cyc in range(n_cycles):
        c(f"run {chunk} pre yes post no")
        x = np.array(lmp.gather_atoms("x",1,3)).reshape(-1,3)
        ids = np.array(lmp.gather_atoms("id",0,1)); xyz = np.empty_like(x); xyz[ids-1] = x
        cmds,_ = bs.update(xyz, rng, cyc*chunk)
        for cc in cmds: c(cc)
        if cyc % 50 == 0:
            traj.append((cyc*chunk, lmp.extract_compute("rg",0,0), len(bs.live)))
    rg = lmp.extract_compute("rg",0,0); lmp.close()
    return traj, rg, time.time()-t0

if __name__ == "__main__":
    for nb in [int(a) for a in sys.argv[1:]] or [50]:
        traj, rg, wall = run(nb)
        print(f"\n=== N_bridge={nb}  末 R_g={rg:.2f}  {wall:.0f}s ===", flush=True)
        print("  步(1e5)  " + " ".join(f"{s//100000:>5d}" for s,_,_ in traj[::2]))
        print("  R_g      " + " ".join(f"{g:5.1f}" for _,g,_ in traj[::2]))
        # 平台判据：R_g 落进末 20% 的均值 ±5% 的第一个时刻
        tail = np.mean([g for _,g,_ in traj[-len(traj)//5:]])
        hit = next((s for s,g,_ in traj if abs(g-tail) <= 0.05*tail), None)
        print(f"  末段均值 R_g={tail:.2f}；首次进入 ±5% 带 = {hit} 步")
