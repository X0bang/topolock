"""催化 topo 段本身会不会把桥联压实的团拆开？

维持阈值扫描（无催化段）说 100 条桥能稳住 R_g≈12.9；
生产（有催化段）却从 14.0 漂到 17.9。唯一的差别就是催化段。

⚠️ 若催化段显著拆台，那是**模型与实验的出入**：实验说 lump 形成不依赖催化活性
（Y803F 照样成团，E1），所以催化开关不该大幅改变压实程度。
"""
import sys, tempfile
from pathlib import Path
import numpy as np
ROOT=Path("/home/boyue/project/topoLock-v1-26-08-10"); sys.path.insert(0,str(ROOT/"lib"))
from topolock.driver import RunSpec, run_simulation
from topolock.build_ring import build_plain_ring
from topolock import datafile as df

topo_on = sys.argv[1] == "on"
base=Path(tempfile.mkdtemp()); init=base/"init.data"; build_plain_ring(1000, init, seed=31)
out=base/"r"; out.mkdir()
spec=RunSpec(stage="exp2_ctd", tag="t", data_file=init, n_beads=1000, seed=13,
             n_equil=500_000, n_prod=1_000_000, chunk=1000, dump_every=50_000,
             passage_every=None, sphere_radius=None, compress_steps=0,
             topo_enabled=topo_on,
             ctd_n_bridge=100, ctd_k_off=0.02,
             ctd_n_bridge_prep=200, ctd_prep_steps=1_500_000)
run_simulation(spec, out, verbose=False)
t=df.read_run_trajectory(out)
g=[float(np.sqrt(((c-c.mean(0))**2).sum(1).mean())) for c in t.coords]
print(f"RESULT topo={'on ' if topo_on else 'OFF'}  R_g: " + " ".join(f"{x:.1f}" for x in g)
      + f"   起点 {g[0]:.1f} -> 末点 {g[-1]:.1f}  ({(g[-1]-g[0])/g[0]*100:+.1f}%)", flush=True)
