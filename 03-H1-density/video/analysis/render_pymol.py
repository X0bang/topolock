"""在 PyMOL 进程内执行的渲染脚本。**不要用普通 python 跑它。**

调用方式（由 make_clips.py 组装，这里写出来是为了能手工复现）：

    env -u PYTHONHOME -u PYTHONPATH PATH=/usr/bin:/bin /usr/bin/python3 -m pymol \
        -cq render_pymol.py -- <job.json>

`job.json` 的字段见 make_clips.py 的 _render_job()。

为什么要单独一个进程：PyMOL 装在系统 python 3.10 下，而本项目的分析环境是
miniforge 的 3.12。两边不能 import 到一起，所以 PyMOL 只负责"读 PDB、摆相机、
出 PNG"，所有数据处理留在分析环境里。

三条会静默出错的设置：

1. `connect_mode = 1` —— 只认 CONECT。bead 间距 0.97 sigma 而非键最近接触能到
   0.85，按距离自动成键会在穿越点画出假键。检查判据是 `get_model().nBond == N`
   （闭环恰好 N 条键），**不是** `count_atoms("bound_to")` —— 后者数的是原子，
   多出假键时它照样等于 N。

2. **相机必须 `set_view` 逐帧显式设。** 只调一次 `orient` 是不够的：
   `cmd.set("state", k)` 之后某些操作会重置视角，而画面抖动在单帧截图上看不出来。
   VIEW 由第一帧算出后固定，三宫格的三格共用同一个 VIEW（否则密度差异被缩掉）。

3. **笼子用 CGO 球，不用 pseudoatom。** pseudoatom 只有 1 个 state，而链是多 state
   对象；`cmd.set("state", 21)` 之后单 state 的 pseudoatom 直接不显示 ——
   实测过，压缩动画后半段笼子会凭空消失。CGO 与 state 无关。
"""

import json
import math
import sys

from pymol import cmd
from pymol.cgo import ALPHA, COLOR, SPHERE

# 与报告里的图保持一个视觉体系：自由 DNA 中性灰，topo 段用暖色区分。
# ⚠️ 上色**不靠 element**（那样会把对象变成 discrete，见 traj_to_pdb.ELEMENT），
# 而是逐帧按 job["colors"] 里的 bead 区间现发 cmd.color。
BULK_COLOR = "grey70"        # type 1 自由 DNA
TYPE_COLOR = {
    "4": "orange",           # topo 结合段（2 k_BT 软核，可被穿过）
    "5": "firebrick",        # 刚离开的段（20 k_BT 记忆）
}


def setup_scene(pdb: str, obj: str = "dna") -> int:
    cmd.set("connect_mode", 1)          # 见模块 docstring 第 1 条
    cmd.load(pdb, obj)

    n = cmd.count_atoms(obj)
    n_bond = cmd.get_model(obj, state=1).nBond
    if n_bond != n:
        raise RuntimeError(
            f"{obj}: {n_bond} bonds for {n} beads. A closed ring must have exactly "
            f"{n}. Distance-based autobonding is on (or CONECT records are missing), "
            "and the render would show spurious crosslinks exactly where strands "
            "come close -- i.e. at the passage events this animation is about."
        )

    cmd.hide("everything")
    cmd.show("spheres", obj)
    cmd.show("sticks", obj)
    cmd.set("sphere_scale", 0.28)
    cmd.set("stick_radius", 0.18)
    cmd.color(BULK_COLOR, obj)

    cmd.bg_color("white")
    for k, v in (("ray_opaque_background", 1), ("ray_shadows", 0), ("antialias", 2),
                 ("specular", 0.15), ("ambient", 0.30), ("direct", 0.50),
                 ("depth_cue", 0), ("transparency_mode", 2), ("orthoscopic", 1)):
        cmd.set(k, v)
    return cmd.count_states(obj)


def draw_cage(radius, alpha=0.16):
    cmd.delete("cage")
    if radius is None:
        return
    cmd.load_cgo([ALPHA, alpha, COLOR, 0.45, 0.62, 0.85,
                  SPHERE, 0.0, 0.0, 0.0, float(radius)], "cage")


def rotated_view(view, degrees):
    """绕画面竖直轴转 `degrees` 度。view[0:9] 是旋转矩阵（行主序）。"""
    if not degrees:
        return view
    a = math.radians(degrees)
    ca, sa = math.cos(a), math.sin(a)
    m = list(view[:9])
    # R_y * M
    out = []
    for r in range(3):
        row = m[3 * r:3 * r + 3]
        out += [row[0] * ca + row[2] * sa, row[1], -row[0] * sa + row[2] * ca]
    return tuple(out) + tuple(view[9:])


def apply_focus(focus, obj="dna"):
    """B 段的特写：只显示事件涉及的两段链，其余隐藏。

    穿越发生在两段链之间，而整条链在 phi=0.03 下是个致密团 —— 不隐藏其余部分，
    穿越动作被前后几百个 bead 完全挡住（实测过，整条链的视角下什么都看不见）。

    段的边界做**渐变淡出**而不是硬切：只显示 [i-half, i+half] 的话，
    两端会出现突兀的断口，看起来像链断了。这里把最外侧 fade 个 bead 的
    球半径与棒半径按线性收细，视觉上像是"淡出到别处"。
    """
    i, j, half = int(focus["i"]), int(focus["j"]), int(focus["half"])
    fade = int(focus.get("fade", 8))
    n = cmd.count_atoms(obj)

    def ring_span(c, r):
        # bead 序号 0-based，PyMOL index 1-based；环上要取模
        return [((c + k) % n) + 1 for k in range(-r, r + 1)]

    keep = sorted(set(ring_span(i, half + fade)) | set(ring_span(j, half + fade)))
    cmd.hide("everything", obj)
    sel = f"{obj} and index " + "+".join(str(x) for x in keep)
    cmd.show("spheres", sel)
    cmd.show("sticks", sel)

    # 外侧 fade 段收细。从最外一圈往内逐步恢复到正常粗细。
    for c in (i, j):
        for k in range(fade):
            f = (k + 1) / (fade + 1)
            edge = [((c + s * (half + fade - k)) % n) + 1 for s in (-1, 1)]
            e = f"{obj} and index " + "+".join(str(x) for x in edge)
            cmd.set("sphere_scale", 0.28 * f, e)
            cmd.set("stick_radius", 0.18 * f, e)


def focus_view(focus, span):
    """按穿越几何摆相机，返回 18 元的 set_view 元组。

    穿越是"一段链刺穿另一段链扫过的面"。最清楚的视角是**沿该面的法向**看进去 ——
    此时两股链在画面上一横一竖，交叉动作正对观众。法向 = cross(t_i, t_j)。

    `cmd.orient` 做不到这件事：它按惯量主轴摆，跟穿越的几何无关，
    而且逐帧调会让画面抖。

    set_view 的 18 个数：[0:9] 旋转矩阵（行主序，世界 -> 相机）、
    [9:12] 相机相对 origin 的位置、[12:15] 旋转中心（look-at 点）、
    [15] 近平面、[16] 远平面、[17] 视场角（负 = 正交投影）。
    """
    z = _unit(focus["camera_dir"])          # 指向观众
    ti = _unit(focus["seg_i_tangent"])
    x = _unit([ti[k] - z[k] * sum(ti[m] * z[m] for m in range(3)) for k in range(3)])
    y = [z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]]
    ctr = focus["centre"]
    dist = 3.0 * span
    # 🔴 第 18 个数是视场角，**必须是正值**。实测：
    #     cmd.set("orthoscopic", 1)  -> on
    #     set_view 里第 18 个给 -20  -> orthoscopic 变成 off
    # 也就是负值会把正交投影**关掉**，跟直觉相反（我先按"负 = 正交"写，
    # 结果整段特写都是透视，同一根链上远近珠子大小差一倍，看着像粗细不匀）。
    # 特写必须正交：链的粗细是常量，画面上就不该变。
    return (x[0], x[1], x[2], y[0], y[1], y[2], z[0], z[1], z[2],
            0.0, 0.0, -dist, ctr[0], ctr[1], ctr[2],
            max(1.0, dist - 2 * span), dist + 2 * span, 20.0)


def _unit(v):
    m = sum(c * c for c in v) ** 0.5
    return [c / m for c in v] if m > 1e-12 else [0.0, 0.0, 1.0]


def recolour(spans, obj="dna"):
    """按当前帧的 topo 段范围重新上色。spans: {"4": [[lo,hi],...], "5": [...]}。

    bead 序号是 0-based，PyMOL 的 `index` 是 1-based 且是对象内序号 ——
    我们的 PDB 按 bead 顺序写、每 bead 一个原子，所以 index = bead + 1。
    """
    cmd.color(BULK_COLOR, obj)
    if not spans:
        return
    for t, col in TYPE_COLOR.items():
        for lo, hi in spans.get(t, ()):
            cmd.color(col, f"{obj} and index {lo + 1}-{hi + 1}")


def main(job_path):
    job = json.loads(open(job_path).read())

    # ⚠️ 默认 max_threads = nproc = 64。一个进程闷声抢光全部逻辑核，
    # 在 13 人共享的机器上是不能接受的默认值（跟 pythonknot 的 rayon 同一个病）。
    # 而且实测帧内并行效率很差：32 线程只有 7.3x（23% 效率），32->64 仅 +7%。
    # 帧间并行好得多，所以这里把每进程压到几条线程，由调用方开多个进程。
    cmd.set("max_threads", int(job.get("max_threads", 4)))

    n_states = setup_scene(job["pdb"])

    # B 段特写：先隐藏无关链段，再按穿越几何摆相机。顺序不能反 ——
    # 隐藏之后可见范围才是特写该框的范围。
    focus = job.get("focus")
    if focus:
        apply_focus(focus)

    # 相机：按指定的那一帧 orient，然后**锁死**。三宫格的三格由 make_clips.py
    # 传同一个 view，密度差异才不会被自动缩放抹掉。
    if focus and not job.get("view"):
        view = focus_view(focus, float(focus.get("span", 12.0)))
    elif job.get("view"):
        view = tuple(job["view"])
    else:
        cmd.set("state", job.get("view_state", 1))
        cmd.orient("dna")
        cmd.zoom("dna", job.get("zoom_buffer", 4))
        view = cmd.get_view()
    if job.get("dump_view"):
        open(job["dump_view"], "w").write(json.dumps(list(view)))

    radii = job.get("radii")           # 每帧一个（A 段变半径）或 None
    fixed_radius = job.get("radius")   # 定半径（B/C 段）
    colours = job.get("colors")        # 每帧一份 topo 段区间，见 recolour
    spin = float(job.get("spin_per_frame", 0.0))
    w, h = job.get("size", [900, 700])
    out_fmt = job["out_fmt"]           # 例如 ".../frames/A/f%04d.png"

    # 帧间并行：调用方把 [first, last] 切成若干段，每段一个进程。
    # `offset` 是这一段在全片里的起始序号 —— 旋转角与输出文件名都按它算，
    # 否则分段渲染出来的相机角度会在段边界跳回去。
    offset = int(job.get("index_offset", 0))
    states = job.get("states") or list(range(1, n_states + 1))

    for k, st in enumerate(states):
        idx = offset + k
        r = radii[idx] if radii else fixed_radius
        draw_cage(r, alpha=job.get("cage_alpha", 0.16))
        recolour(colours[idx] if colours else None)
        cmd.set("state", st)
        cmd.set_view(rotated_view(view, spin * idx))
        cmd.ray(w, h)
        cmd.png(out_fmt % idx, dpi=150)
        if k % 50 == 0:
            print(f"  rendered {k + 1}/{len(states)}", flush=True)
    print(f"DONE {len(states)} frames", flush=True)


# ⚠️ **不要**把下面这句包进 `if __name__ == "__main__":`。
# PyMOL 用 `-cq script.py` 执行时 `__name__` 不是 "__main__"，包起来就整个不执行，
# 而且 PyMOL 退出码仍是 0 —— 调用方看到的是"成功了但一帧都没有"，静默失败。
_args = [a for a in sys.argv[1:] if a != "--" and a.endswith(".json")]
if not _args:
    raise SystemExit(f"no job json in argv: {sys.argv}")
main(_args[-1])
