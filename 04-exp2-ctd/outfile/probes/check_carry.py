"""验证制备段交棒：生产段起点应当直接是压实态，不该先胀回去。"""
import sys, json, tempfile
from pathlib import Path
import numpy as np
ROOT=Path("/home/boyue/project/topoLock-v1-26-08-10"); sys.path.insert(0,str(ROOT/"lib"))
from topolock.driver import RunSpec, run_simulation
from topolock.build_ring import build_plain_ring
from topolock import datafile as df

base=Path(tempfile.mkdtemp()); init=base/"init.data"; build_plain_ring(1000, init, seed=31)
out=base/"carry"; out.mkdir()
spec=RunSpec(stage="exp2_ctd", tag="carry", data_file=init, n_beads=1000, seed=13,
             n_equil=500_000, n_prod=600_000, chunk=1000, dump_every=50_000,
             passage_every=None, sphere_radius=None, compress_steps=0,
             ctd_n_bridge=100, ctd_k_off=0.02,
             ctd_n_bridge_prep=200, ctd_prep_steps=1_500_000)
run_simulation(spec, out, verbose=True)
t=df.read_run_trajectory(out)
g=[float(np.sqrt(((c-c.mean(0))**2).sum(1).mean())) for c in t.coords]
print("\n生产段 R_g:", " ".join(f"{x:.1f}" for x in g))
print(f"起点 {g[0]:.1f} -> 末点 {g[-1]:.1f}   漂移 {(g[-1]-g[0])/g[0]*100:+.1f}%")
log=df.read_run_ctd_log(out)
neg=[int(a) for a in log[log['action']=='break']['age']]
print(f"断桥寿命最大 {max(neg) if neg else 0} 步（>600000 说明确实是制备期继承来的）")
