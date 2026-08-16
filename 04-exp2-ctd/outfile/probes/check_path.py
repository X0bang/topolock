"""对拍：driver 路径 vs 维持阈值扫描路径，同为 N=100/K=10。

扫描（probe_hold.py）：读压实构型 -> **现建** 100 条桥 -> 保持 2e6 步  => R_g 12.89
driver：制备 200 条 -> **留下最老的 100 条**交棒 -> 生产 2e6 步        => ?

若两者一致 -> 先前的差异是种子涨落（那个测试只有 n=1）
若不一致   -> 两条路径有实质差别，多半是"继承来的桥位置不适合 100 条的构型"
"""
import sys, tempfile
from pathlib import Path
import numpy as np
ROOT=Path("/home/boyue/project/topoLock-v1-26-08-10"); sys.path.insert(0,str(ROOT/"lib"))
from topolock.driver import RunSpec, run_simulation
from topolock.build_ring import build_plain_ring
from topolock import datafile as df

seed=int(sys.argv[1])
base=Path(tempfile.mkdtemp()); init=base/"init.data"; build_plain_ring(1000, init, seed=seed)
out=base/"r"; out.mkdir()
spec=RunSpec(stage="exp2_ctd", tag="t", data_file=init, n_beads=1000, seed=seed,
             n_equil=500_000, n_prod=2_000_000, chunk=1000, dump_every=100_000,
             passage_every=None, sphere_radius=None, compress_steps=0,
             ctd_n_bridge=100, ctd_k_off=0.02,
             ctd_n_bridge_prep=200, ctd_prep_steps=1_500_000)
run_simulation(spec, out, verbose=False)
t=df.read_run_trajectory(out)
g=[float(np.sqrt(((c-c.mean(0))**2).sum(1).mean())) for c in t.coords]
h=len(g)//2
print(f"PATH\t{seed}\t{np.mean(g[:h]):.3f}\t{np.mean(g[h:]):.3f}\t{(np.mean(g[h:])-np.mean(g[:h]))/np.mean(g[:h]):+.4f}\t"
      + ",".join(f"{x:.1f}" for x in g), flush=True)
