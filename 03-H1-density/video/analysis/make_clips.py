#!/usr/bin/env python
"""动画的顶层入口：轨迹 -> PDB -> PyMOL PNG 序列 -> GIF。

用法（分析环境）：

    "${ANALYSIS_PY}" 03-H1-density/video/analysis/make_clips.py --clip A
    "${ANALYSIS_PY}" 03-H1-density/video/analysis/make_clips.py --clip ABC --gif

分三段，各自的规格见 ../video_plan.md §3。

**输出格式**：主素材是全分辨率 PNG 序列，留在 `outfile/frames/<clip>/`。
交付的 GIF 用 PIL 合成 —— 这台机器上没有 ffmpeg，出不了 MP4。
PNG 还在，将来 `mamba install -c conda-forge ffmpeg` 之后 10 秒就能转，
所以这里不做任何有损的中间步骤。

⚠️ **不用 ImageMagick 的 `convert` 合成**：实测 401 张 900x700 会撞上
/etc/ImageMagick-6/policy.xml 的 cache 上限（`cache resources exhausted`），
而那个文件没有 sudo 改不了，`-limit memory` 限的是另一个池子。详见 make_gif。

**并发**：PyMOL 的 `ray` 是多线程 CPU 光追，默认 max_threads = nproc = 64，
一个进程就抢光全部逻辑核。这里改成帧间并行（默认 8 进程 x 4 线程），
理由与实测数据见 run_pymol 的 docstring。GPU 用不上：`ray` 是纯 CPU，
PyMOL 的 GPU 路径是 OpenGL 光栅化，无头环境没有 GL context。
"""

from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

import numpy as np

_PROJECT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(_PROJECT / "lib"))

from topolock import datafile, paths  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from traj_to_pdb import write_multistate_pdb  # noqa: E402

VIDEO_DIR = Path(__file__).resolve().parents[1]
OUT = VIDEO_DIR / "outfile"

# PyMOL 装在系统 python 下，跟本项目的 miniforge 环境不能 import 到一起。
# 默认值定义在这里、可用 TOPOLOCK_PYMOL_CMD 覆盖 —— 跟 paths.py 读 TOPOLOCK_OUT
# 是同一个约定。`-u PYTHONPATH` 是无成本的保险：common.sh 会把 <project>/lib
# 塞进 PYTHONPATH，没理由让它泄漏进 PyMOL 的解释器。
DEFAULT_PYMOL_CMD = ("env -u PYTHONHOME -u PYTHONPATH PATH=/usr/bin:/bin "
                     "/usr/bin/python3 -m pymol")


def pymol_argv() -> list[str]:
    return shlex.split(os.environ.get("TOPOLOCK_PYMOL_CMD", DEFAULT_PYMOL_CMD))


_RENDERER = Path(__file__).resolve().parent / "render_pymol.py"


def _launch(job: dict, tag: str) -> tuple[subprocess.Popen, str, Path]:
    job_file = OUT / "frames" / f"{tag}.job.json"
    job_file.parent.mkdir(parents=True, exist_ok=True)
    job_file.write_text(json.dumps(job), encoding="utf-8")
    argv = pymol_argv() + ["-cq", str(_RENDERER), "--", str(job_file)]
    # shell=False：命令串已经 shlex.split 过，交给 shell 再解析一层既多余又危险。
    return subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True), tag, job_file


def _wait(procs) -> None:
    for p, tag, _ in procs:
        out = p.communicate()[0]
        tail = "\n".join(out.strip().splitlines()[-8:])
        if p.returncode != 0 or "DONE" not in out:
            raise RuntimeError(f"pymol render failed for {tag}:\n{tail}")


def run_pymol(job: dict, tag: str, *, n_proc: int = 8, threads: int = 4) -> None:
    """帧间并行渲染。

    为什么不靠 PyMOL 自己的多线程：`ray` 的 max_threads 默认 = nproc = 64，
    一个进程就把全部逻辑核抢光（13 人共享的机器上不能这么干），而且帧内并行
    效率很差。实测单帧 900x700、1000 个 bead：

        线程   1      2      4      8     16     32     64
        ms   924.0  553.4  343.1  228.7  168.2  126.9  118.3

    32 线程只有 7.3x（23% 效率），32->64 仅 +7%（SMT 兄弟核对满载计算无贡献）。
    帧与帧之间完全独立，所以 8 进程 x 4 线程 = 32 逻辑核、约 23 帧/秒，
    比 1 进程 x 64 线程的 7.9 帧/秒快三倍，占用还少一半。
    """
    n_states = job.get("n_states")
    states = job.get("states") or list(range(1, n_states + 1))
    job = {**job, "max_threads": threads}

    # 相机必须全片一致。分段渲染时先跑一个只算 view 的极短任务，
    # 后面每段都拿同一份 —— 各段自己 orient 的话，段边界上视角会跳。
    if not job.get("view"):
        view_file = OUT / "frames" / f"{tag}.view.json"
        probe = {**job, "states": [states[len(states) // 2]], "index_offset": 0,
                 "dump_view": str(view_file), "spin_per_frame": 0.0,
                 "out_fmt": str(OUT / "frames" / f".{tag}.probe%d.png")}
        _wait([_launch(probe, f"{tag}-view")])
        job["view"] = json.loads(view_file.read_text())
        for junk in (OUT / "frames").glob(f".{tag}.probe*.png"):
            junk.unlink()

    n_proc = max(1, min(n_proc, len(states)))
    size = (len(states) + n_proc - 1) // n_proc
    procs = []
    for c in range(n_proc):
        lo = c * size
        chunk = states[lo:lo + size]
        if not chunk:
            continue
        procs.append(_launch({**job, "states": chunk, "index_offset": lo},
                             f"{tag}-c{c}"))
    _wait(procs)
    for _, t, jf in procs:
        jf.unlink(missing_ok=True)
    print(f"  {tag}: {len(states)} frames rendered on {len(procs)} processes "
          f"x {threads} threads")


def colour_spans(types: np.ndarray) -> list[dict]:
    """每帧的 topo 段区间：[{"4": [[lo,hi],...], "5": [...]}, ...]，bead 序号 0-based。

    颜色不能走 PDB 的 element 列 —— topo 段一移动，各 MODEL 的原子组成就不一致，
    PyMOL 会把对象当 discrete 载入（实测 601 帧 26 次重定位 -> 1050 个原子
    而不是 1000）。所以几何写死、颜色逐帧现发，区间在这里算好。
    """
    out = []
    for ty in np.asarray(types):
        spans: dict[str, list[list[int]]] = {}
        for t in (4, 5):
            idx = np.flatnonzero(ty == t)
            if idx.size == 0:
                continue
            # 连续段切分。topo 段在环上可能跨过 0/N-1 的接缝，那时就是两段，
            # 分别上色即可，不需要特殊处理。
            brk = np.flatnonzero(np.diff(idx) > 1)
            starts = np.concatenate([[0], brk + 1])
            ends = np.concatenate([brk, [idx.size - 1]])
            spans[str(t)] = [[int(idx[s]), int(idx[e])] for s, e in zip(starts, ends)]
        out.append(spans)
    return out


# ---------------------------------------------------------------------------
# 三段
# ---------------------------------------------------------------------------

def clip_A(size, spin, n_proc, threads) -> str:
    """压缩。半径逐帧收缩，所以 radii 要按 compress.json 的 ramp 重算。"""
    run = OUT / "A-compress"
    tr = datafile.read_dump(run / datafile.COMPRESS_TRAJ_FILE)
    cj = json.loads((run / "compress.json").read_text())

    pdb = OUT / "frames" / "A.pdb"
    info = write_multistate_pdb(tr.coords, tr.types, pdb)
    print(f"A: {info['n_frames']} frames, max bond {info['max_bond']:.2f} sigma")

    # r(t) = r0 + (r1-r0)*clamp(t/Nc)。r0 与 margin 是 driver 显式记进 compress.json 的
    # （r0 = r_start + 1.0 那个 +1.0 原先只写在代码里，自己重写一遍会静默错开）。
    r0, r1, Nc = cj["r0"], cj["r_target"], cj["ramp_steps"]
    radii = [r0 + (r1 - r0) * min(1.0, s / Nc) for s in tr.steps]

    frames = OUT / "frames" / "A"
    frames.mkdir(parents=True, exist_ok=True)
    run_pymol({
        "pdb": str(pdb), "radii": radii, "size": list(size),
        "colors": colour_spans(tr.types), "n_states": info["n_frames"],
        "spin_per_frame": spin, "view_state": 1, "zoom_buffer": 3,
        "out_fmt": str(frames / "f%04d.png"),
    }, "A", n_proc=n_proc, threads=threads)
    return "A"


def clip_B(size, spin, half_window, n_proc, threads, focus_span=22.0,
           focus_half=30) -> str:
    """一次穿越的特写。只保留事件涉及的两段链，笼子不画。"""
    run = OUT / "B-passage"
    ev = json.loads((run / "chosen_event.json").read_text())
    tr = datafile.read_run_trajectory(run)

    centre = ev["centre_step"]
    stride = int(tr.steps[1] - tr.steps[0])
    lo, hi = centre - half_window * stride, centre + half_window * stride
    sel = np.where((tr.steps >= lo) & (tr.steps <= hi))[0]
    print(f"B: event at step {centre} (beads {ev['i']}/{ev['j']}), "
          f"window {lo}-{hi} -> {len(sel)} frames")

    pdb = OUT / "frames" / "B.pdb"
    info = write_multistate_pdb(tr.coords[sel], tr.types[sel], pdb)
    print(f"   max bond {info['max_bond']:.2f} sigma")

    frames = OUT / "frames" / "B"
    frames.mkdir(parents=True, exist_ok=True)

    # ⚠️ 事件的坐标是**原始**坐标系里的，而 PDB 被平移过（按首帧质心居中）。
    # 不减掉同一个偏移，相机就对到空处 —— 画面只是"焦点不对"，不会报错。
    shift = np.asarray(info["shift"])

    # look-at 点取**实际显示的那些 bead** 的质心，不是穿越点。
    # 用穿越点的话构图会明显偏向一侧：两段链各 ±38 个 bead 会甩到很远，
    # 而穿越点只是其中一处。取质心让画面填满。
    n_beads = tr.coords.shape[1]
    reach = focus_half + 8
    shown = sorted({(c + k) % n_beads
                    for c in (ev["i"], ev["j"]) for k in range(-reach, reach + 1)})
    ev_frame = int(np.argmin(np.abs(tr.steps[sel] - centre)))
    pts = tr.coords[sel][ev_frame][shown] - shift
    centre_xyz = pts.mean(axis=0).tolist()
    # 视野半宽按实际显示范围定，不写死：链每次的伸展程度不一样。
    span = float(np.abs(pts - pts.mean(axis=0)).max()) * 1.15

    # 相机放在两段切向的叉积方向：两股链一横一竖摆在画面里，穿越动作正对观众。
    # 特写**不转镜头**（spin=0）：镜头一转，观众分不清是链在动还是相机在动，
    # 而这一段唯一要看的就是链自己的相对运动。
    run_pymol({
        "pdb": str(pdb), "radius": None, "size": list(size),
        "colors": colour_spans(tr.types[sel]), "n_states": len(sel),
        "spin_per_frame": 0.0,
        "out_fmt": str(frames / "f%04d.png"),
        "focus": {
            "i": ev["i"], "j": ev["j"], "half": focus_half, "fade": 8,
            "span": span if focus_span <= 0 else focus_span,
            "centre": centre_xyz,
            "camera_dir": ev["camera_dir"],
            "seg_i_tangent": ev["seg_i_tangent"],
        },
    }, "B", n_proc=n_proc, threads=threads)
    return "B"


def clip_C(size, spin, n_proc, threads) -> list[str]:
    """密度三宫格。⚠️ 三格共用同一个相机 view，否则密度差异被自动缩放抹掉。"""
    panels = [("C-phi000", None), ("C-phi015", 20.27), ("C-phi030", 16.09)]

    # 视野取最松那格的尺度：所有格子都装得下，且挤的那两格看起来就该更小。
    view_file = OUT / "frames" / "C.view.json"
    tags = []
    for idx, (tag, radius) in enumerate(panels):
        run = OUT / tag
        tr = datafile.read_run_trajectory(run)
        pdb = OUT / "frames" / f"{tag}.pdb"
        info = write_multistate_pdb(tr.coords, tr.types, pdb)
        print(f"{tag}: {info['n_frames']} frames, max bond {info['max_bond']:.2f}")

        frames = OUT / "frames" / tag
        frames.mkdir(parents=True, exist_ok=True)
        job = {
            "pdb": str(pdb), "radius": radius, "size": list(size),
            "colors": colour_spans(tr.types), "n_states": info["n_frames"],
            "spin_per_frame": spin, "view_state": 1, "zoom_buffer": 3,
            "out_fmt": str(frames / "f%04d.png"),
        }
        if idx == 0:
            job["dump_view"] = str(view_file)          # 第一格定视野
        else:
            job["view"] = json.loads(view_file.read_text())   # 其余格照抄
        run_pymol(job, tag, n_proc=n_proc, threads=threads)
        tags.append(tag)
    return tags


# ---------------------------------------------------------------------------

C_PANELS = (
    # (tag, 面板标题, 副标题, run 目录名)
    ("C-phi000", "φ = 0", "no cage", "C-phi000"),
    ("C-phi015", "φ = 0.015", "R = 20.27 σ", "C-phi015"),
    ("C-phi030", "φ = 0.030", "R = 16.09 σ", "C-phi030"),
)


def _common_crop(dirs: list[Path], *, sample: int = 24, pad: int = 12):
    """三格共用的裁剪框：所有面板、所有采样帧里非白像素的并集。

    🔴 **必须三格共用一个框**。各自按自己的内容裁的话，最松那格和最挤那格会被
    缩放到差不多大，密度差异 —— 这一段唯一要传达的东西 —— 就被抹掉了。
    共用框只是去掉四周的死白，格与格之间的相对尺度分毫不动。
    """
    from PIL import Image, ImageChops

    box = None
    for d in dirs:
        files = sorted(d.glob("f*.png"))
        if not files:
            continue
        for f in files[:: max(1, len(files) // sample)]:
            with Image.open(f) as im:
                im = im.convert("RGB")
                bg = Image.new("RGB", im.size, (255, 255, 255))
                bb = ImageChops.difference(im, bg).getbbox()
            if bb is None:
                continue
            box = bb if box is None else (min(box[0], bb[0]), min(box[1], bb[1]),
                                          max(box[2], bb[2]), max(box[3], bb[3]))
    if box is None:
        raise RuntimeError("all sampled frames are blank")
    with Image.open(sorted(dirs[0].glob("f*.png"))[0]) as im:
        W, H = im.size
    return (max(0, box[0] - pad), max(0, box[1] - pad),
            min(W, box[2] + pad), min(H, box[3] + pad))


def _font(size: int):
    from PIL import ImageFont

    for p in ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
              "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"):
        if Path(p).exists():
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()


def compose_C(out_dir: Path) -> Path:
    """把 C 的三格拼成一张，加面板标题与实时穿越计数。

    计数**不是**从画面数出来的，而是读各 run 的 `passage_log.tsv` 按步数累加 ——
    那是 driver 进程内 10 步一次检测的结果，比轨迹（500 步一帧）细 50 倍。
    换句话说计数器会跳过一些屏幕上看不到的事件，这是对的：事件本来就比取样密。
    """
    from PIL import Image, ImageDraw

    dirs = [OUT / "frames" / t for t, *_ in C_PANELS]
    n = min(len(list(d.glob("f*.png"))) for d in dirs)
    crop = _common_crop(dirs)
    cw, ch = crop[2] - crop[0], crop[3] - crop[1]
    head, foot = 74, 44

    # 每格的事件步数序列 + 该格轨迹的步数网格
    events, steps = [], None
    for _, _, _, run in C_PANELS:
        log = datafile.read_run_passage_log(OUT / run)
        events.append(np.sort(np.asarray([r["step_curr"] for r in log], dtype=np.int64))
                      if len(log) else np.empty(0, dtype=np.int64))
        tr_steps = datafile.read_run_trajectory(OUT / run).steps
        steps = tr_steps if steps is None else steps
    print(f"C: merging {n} frames, crop {cw}x{ch}, "
          f"events {[len(e) for e in events]}")

    f_title, f_sub, f_num, f_foot = _font(30), _font(20), _font(26), _font(20)
    out_dir.mkdir(parents=True, exist_ok=True)
    for k in range(n):
        canvas = Image.new("RGB", (cw * 3, ch + head + foot), "white")
        d = ImageDraw.Draw(canvas)
        step = int(steps[k]) if k < len(steps) else 0
        for p, (tag, title, sub, _) in enumerate(C_PANELS):
            with Image.open(dirs[p] / f"f{k:04d}.png") as im:
                canvas.paste(im.convert("RGB").crop(crop), (p * cw, head))
            x = p * cw + cw // 2
            d.text((x, 16), title, fill=(20, 20, 20), font=f_title, anchor="mt")
            d.text((x, 50), sub, fill=(110, 110, 110), font=f_sub, anchor="mt")
            cnt = int(np.searchsorted(events[p], step, side="right"))
            d.text((x, ch + head + 10), f"passages: {cnt}",
                   fill=(200, 90, 0) if cnt else (140, 140, 140),
                   font=f_num, anchor="mt")
            if p:
                d.line([(p * cw, head), (p * cw, ch + head)], fill=(225, 225, 225))
        d.text((10, ch + head + 14), f"step {step:,}", fill=(140, 140, 140), font=f_foot)
        canvas.save(out_dir / f"f{k:04d}.png")
        if k % 100 == 0:
            print(f"  composed {k + 1}/{n}", flush=True)
    print(f"  composed {n} frames -> {paths.rel(out_dir)}")
    return out_dir


def ffmpeg_bin() -> str | None:
    """ffmpeg 的位置。装在 md_analysis 环境里（2026-08-14 由用户批准的
    `mamba install -c conda-forge ffmpeg`），所以跟 ANALYSIS_PY 同一个 bin 目录；
    找不到就退回 PATH，再找不到返回 None 由调用方降级出 GIF。"""
    import shutil

    cand = Path(sys.executable).parent / "ffmpeg"
    if cand.exists():
        return str(cand)
    return shutil.which("ffmpeg")


def make_mp4(frames_dir: Path, out: Path, *, fps: int, crf: int = 18) -> None:
    """PNG 序列 -> H.264 MP4。

    比 GIF 小一个数量级，而且没有 256 色调色板 —— 半透明笼子的色带问题直接消失。

    两个必须注意的地方：

    1. **尺寸必须是偶数。** libx264 的 yuv420p 要求宽高都能被 2 整除，
       否则报 `width not divisible by 2` 直接失败。合成出来的画布是
       2019x673 这种奇数，所以挂一个 `pad` 滤镜补到偶数（补白，不缩放，
       不动任何像素的相对位置）。
    2. **`-pix_fmt yuv420p` 不能省。** 不写的话 libx264 会挑 yuv444p，
       体积更小画质更好，但 QuickTime / PowerPoint / 微信都放不了。
    """
    out.parent.mkdir(parents=True, exist_ok=True)
    exe = ffmpeg_bin()
    if exe is None:
        raise RuntimeError("ffmpeg not found; install it or use --gif")
    cmd = [exe, "-y", "-loglevel", "error",
           "-framerate", str(fps), "-i", str(frames_dir / "f%04d.png"),
           "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2:0:0:white",
           "-c:v", "libx264", "-preset", "slow", "-crf", str(crf),
           "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(out)]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
    if p.returncode != 0:
        raise RuntimeError(f"ffmpeg failed:\n{p.stderr[-2000:]}")
    print(f"  {paths.rel(out)}  {out.stat().st_size / 1e6:.1f} MB")


def make_gif(frames_dir: Path, out: Path, *, fps: int, scale: int) -> None:
    """PNG 序列 -> GIF，用 PIL 逐帧缩放后再合成。

    ⚠️ **不用 ImageMagick 的 `convert`。** 实测 401 张 900x700 直接喂给它会撞上
    policy.xml 的 cache 上限（`cache resources exhausted`），而那个文件在
    /etc 下、没有 sudo 改不了。`-limit memory` 不管用，它限的是另一个池子。
    PIL 逐帧开、逐帧缩、只保留缩小后的副本，401 帧 540x420 约 90 MB 常驻。
    """
    from PIL import Image

    out.parent.mkdir(parents=True, exist_ok=True)
    files = sorted(frames_dir.glob("f*.png"))
    if not files:
        raise RuntimeError(f"no frames in {frames_dir}")

    imgs = []
    for f in files:
        with Image.open(f) as im:
            im = im.convert("RGB")
            if scale != 100:
                w, h = im.size
                im = im.resize((w * scale // 100, h * scale // 100), Image.LANCZOS)
            # 逐帧自适应调色板。半透明笼子在 256 色下会有色带，
            # 但 GIF 就这个上限；要无损得走 PNG 序列或将来的 MP4。
            imgs.append(im.convert("P", palette=Image.ADAPTIVE, colors=256))

    imgs[0].save(out, save_all=True, append_images=imgs[1:],
                 duration=max(20, round(1000 / fps)), loop=0, optimize=True)
    print(f"  {paths.rel(out)}  {len(imgs)} frames  {out.stat().st_size / 1e6:.1f} MB")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clip", default="ABC", help="A / B / C 的任意组合")
    ap.add_argument("--size", type=int, nargs=2, default=[900, 700],
                    help="渲染分辨率（PNG 主素材，默认 900x700）")
    ap.add_argument("--spin", type=float, default=0.15,
                    help="每帧绕竖直轴转多少度（默认 0.15）")
    ap.add_argument("--half-window", type=int, default=200,
                    help="B 段事件前后各取多少帧（默认 200）")
    ap.add_argument("--procs", type=int, default=8,
                    help="并发的 PyMOL 进程数（默认 8）。13 人共享的机器，别开满")
    ap.add_argument("--threads", type=int, default=4,
                    help="每个 PyMOL 进程的 ray 线程数（默认 4）。"
                         "procs x threads 是总占用，别超过 32 个物理核")
    ap.add_argument("--focus-span", type=float, default=22.0,
                    help="B 段特写的视野半宽，sigma（默认 22）。太小画面会被切掉")
    ap.add_argument("--focus-half", type=int, default=30,
                    help="B 段特写保留事件 bead 沿链两侧各多少个（默认 30）")
    ap.add_argument("--merge-c", action="store_true",
                    help="把 C 的三格拼成一张（加标题与实时穿越计数）")
    ap.add_argument("--mp4", action="store_true",
                    help="出 MP4（H.264）。比 GIF 小一个数量级且无调色板色带")
    ap.add_argument("--crf", type=int, default=18,
                    help="H.264 质量，越小越好越大（默认 18，视觉近无损）")
    ap.add_argument("--gif", action="store_true", help="渲染完顺便出 GIF")
    ap.add_argument("--gif-only", action="store_true",
                    help="只从已有 PNG 出片，不重渲（等价于 --from-frames --gif）")
    ap.add_argument("--from-frames", action="store_true",
                    help="复用 outfile/frames/ 里已有的 PNG，不重新渲染")
    ap.add_argument("--fps", type=int, default=25)
    ap.add_argument("--gif-scale", type=int, default=60, help="GIF 相对 PNG 的百分比")
    args = ap.parse_args()

    made: list[str] = []
    # ⚠️ 只出片（不重渲）必须显式判断。`--gif-only` 这个名字先前把"复用已有帧"
    # 和"出 GIF"绑在了一起，于是 `--mp4` 单独用会掉进重渲分支，白跑一遍 PyMOL。
    # 现在 --gif-only / --from-frames 都只表示"别重渲"，出什么格式由 --gif/--mp4 定。
    reuse = args.gif_only or args.from_frames
    if not reuse:
        for letter in args.clip.upper():
            if letter == "A":
                made.append(clip_A(args.size, args.spin, args.procs, args.threads))
            elif letter == "B":
                made.append(clip_B(args.size, args.spin, args.half_window, args.procs,
                                   args.threads, args.focus_span, args.focus_half))
            elif letter == "C":
                made += clip_C(args.size, args.spin, args.procs, args.threads)
            else:
                ap.error(f"unknown clip {letter!r}")
    else:
        made = [d.name for d in (OUT / "frames").iterdir() if d.is_dir()]

    if args.merge_c:
        compose_C(OUT / "frames" / "C-merged")
        if "C-merged" not in made:
            made.append("C-merged")

    if args.mp4:
        print("\nbuilding MP4s:")
        for tag in made:
            fd = OUT / "frames" / tag
            if any(fd.glob("f*.png")):
                make_mp4(fd, OUT / "clips" / f"{tag}.mp4",
                         fps=args.fps, crf=args.crf)

    if args.gif or args.gif_only:
        print("\nbuilding GIFs:")
        for tag in made:
            fd = OUT / "frames" / tag
            if any(fd.glob("f*.png")):
                make_gif(fd, OUT / "clips" / f"{tag}.gif",
                         fps=args.fps, scale=args.gif_scale)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
