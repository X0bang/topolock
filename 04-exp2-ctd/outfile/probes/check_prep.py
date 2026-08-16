"""验证 driver 的 CTD 制备阶段真的把体系送进压实相（down 支）。

判据：带制备的 R_g 应落在 down 支（约 20），不带制备的落在 up 支（约 29）。
两者只差 ctd_n_bridge_prep / ctd_prep_steps 两个字段。
"""
import sys, json, tempfile
from pathlib import Path
import numpy as np
ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10"); sys.path.insert(0, str(ROOT/"lib"))
from topolock.driver import RunSpec, run_simulation
from topolock.build_ring import build_plain_ring
from topolock import datafile as df

base = Path(tempfile.mkdtemp())
init = base/"init.data"; build_plain_ring(1000, init, seed=21)

for tag, prep_n, prep_t in [("with_prep", 200, 1_000_000), ("no_prep", 0, 0)]:
    out = base/tag; out.mkdir()
    spec = RunSpec(stage="exp2_ctd", tag=tag, data_file=init, n_beads=1000, seed=9,
                   n_equil=500_000, n_prod=400_000, chunk=1000, dump_every=50_000,
                   passage_every=None, sphere_radius=None, compress_steps=0,
                   ctd_n_bridge=50, ctd_k_off=0.02,
                   ctd_n_bridge_prep=prep_n, ctd_prep_steps=prep_t)
    run_simulation(spec, out, verbose=False)
    traj = df.read_run_trajectory(out)
    rgs = [float(np.sqrt(((c-c.mean(0))**2).sum(1).mean())) for c in traj.coords]
    print(f"{tag:10s} prep={prep_n:3d}x{prep_t:>8}  生产段 R_g: "
          + " ".join(f"{g:.1f}" for g in rgs) + f"   末段均值={np.mean(rgs[-3:]):.2f}")
print("\n判据：with_prep 落在 down 支（约 20），no_prep 落在 up 支（约 29）")
