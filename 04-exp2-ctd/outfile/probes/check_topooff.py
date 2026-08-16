"""验收第一条的便宜版：带桥、但 topo_enabled=False，穿越检测必须报 0。

全链留在 type 1 的硬核 WCA 上，物理上不可能发生穿越 —— 检出任何一次都是
检测器的假阳性。桥联是新引入的几何机制，这条是唯一能查出它有没有制造假事件的自检。
"""
import sys, json, shutil, tempfile
from pathlib import Path
ROOT = Path("/home/boyue/project/topoLock-v1-26-08-10"); sys.path.insert(0, str(ROOT/"lib"))
from topolock.driver import RunSpec, run_simulation
from topolock.build_ring import build_plain_ring
from topolock import datafile as df

base = Path(tempfile.mkdtemp())
init = base/"init.data"; build_plain_ring(1000, init, seed=11)

for tag, topo_on, nb in [("topooff_withbridges", False, 50),
                         ("topooff_nobridges",   False, 0),
                         ("topoon_withbridges",  True,  50)]:
    out = base/tag; out.mkdir()
    spec = RunSpec(stage="exp2_ctd", tag=tag, data_file=init, n_beads=1000, seed=5,
                   n_prod=100000, chunk=1000, dump_every=50000, passage_every=10,
                   sphere_radius=None, compress_steps=0, n_equil=0,
                   topo_enabled=topo_on, ctd_n_bridge=nb, ctd_k_off=0.02)
    run_simulation(spec, out, verbose=False)
    s = json.loads((out/"passage_summary.json").read_text())
    ctd = json.loads((out/"ctd_summary.json").read_text()) if nb else {"n_formed": 0}
    print(f"{tag:24s} topo={'on ' if topo_on else 'OFF'} 桥={nb:3d}  "
          f"取样区间={s['n_intervals']:6d}  **检出穿越={s['n_events']}**  建桥={ctd['n_formed']}")
print("\n判据：前两行的 n_events 必须是 0。第一行是关键 —— 有桥且 topo 关掉。")
print("     第三行（topo 开 + 有桥）应当 > 0，否则说明检测器根本没在工作。")
