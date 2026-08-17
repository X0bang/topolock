#!/usr/bin/env python3
"""Render a clear PyMOL movie of one explicit binder bridging DNA segments.

The statistical trajectories use a sparse dump cadence.  The default input is
therefore the independent dense visualisation continuation made by
``script/run_video_trajectory.py``.  This script:

1. scans every protein and every 200-frame window;
2. selects a sustained multi-segment contact event;
3. assigns *fixed contour identities* to the contacted DNA regions;
4. writes local and whole-chain PDB frames in a fixed camera basis;
5. asks headless PyMOL to ray-trace the frames; and
6. encodes an English-only 1920x1080 H.264 movie.

The movie is a representative visualisation, not a statistical estimator.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib.font_manager as font_manager
import numpy as np
from PIL import Image, ImageDraw, ImageFont


SCRIPT = Path(__file__).resolve()
LINE_DIR = SCRIPT.parents[1]
STAGE_DIR = SCRIPT.parents[2]
PROJECT_ROOT = SCRIPT.parents[3]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

from topolock import datafile as df  # noqa: E402


BOX_LENGTH = 160.0
CONTACT_CUTOFF = 1.8
CONTOUR_GAP = 8
N_FIXED_SEGMENTS = 4
SEGMENT_HALF_WIDTH = 10
LOCAL_RADIUS = 8.5
CAMERA_X_HALF = 9.0
CAMERA_Y_HALF = CAMERA_X_HALF * 9.0 / 16.0


def _read_protein_trajectory(run_dir: Path) -> df.Trajectory:
    """Read and branch-aware concatenate ``traj_prot*.lammpstrj`` parts."""
    files = df.run_parts(run_dir, "traj_prot.lammpstrj")
    if not files:
        raise FileNotFoundError(f"{run_dir}: no protein trajectory")
    blocks: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    for path in files:
        tr = df.read_dump(path)
        start = int(tr.steps[0])
        blocks = [(s[s < start], t[s < start], c[s < start]) for s, t, c in blocks]
        blocks.append((tr.steps, tr.types, tr.coords))
    return df.Trajectory(*(np.concatenate(parts) for parts in zip(*blocks)))


def _contact_segments(indices: np.ndarray, n_beads: int,
                      gap: int = CONTOUR_GAP) -> list[np.ndarray]:
    indices = np.unique(indices.astype(int))
    if not len(indices):
        return []
    groups = list(np.split(indices, np.flatnonzero(np.diff(indices) > gap) + 1))
    if len(groups) > 1 and groups[0][0] + n_beads - groups[-1][-1] <= gap:
        groups = [np.r_[groups[-1], groups[0]], *groups[1:-1]]
    return groups


def _protein_images(dna: np.ndarray, proteins: np.ndarray) -> np.ndarray:
    """Map each protein to the image nearest the current unwrapped DNA centre."""
    centre = dna.mean(axis=0)
    return centre + (proteins - centre + BOX_LENGTH / 2) % BOX_LENGTH - BOX_LENGTH / 2


def _all_contacts(dna_frames: np.ndarray, protein_frames: np.ndarray
                  ) -> tuple[np.ndarray, np.ndarray, list[list[set[int]]]]:
    n_frames, n_beads = dna_frames.shape[:2]
    n_prot = protein_frames.shape[1]
    n_segments = np.zeros((n_prot, n_frames), dtype=np.int16)
    n_contacts = np.zeros_like(n_segments)
    sets: list[list[set[int]]] = [[set() for _ in range(n_frames)]
                                         for _ in range(n_prot)]
    for fi, (dna, proteins_raw) in enumerate(zip(dna_frames, protein_frames)):
        proteins = _protein_images(dna, proteins_raw)
        distances = np.linalg.norm(proteins[:, None, :] - dna[None, :, :], axis=2)
        for pi in range(n_prot):
            ids = np.flatnonzero(distances[pi] < CONTACT_CUTOFF)
            sets[pi][fi] = set(ids.tolist())
            n_contacts[pi, fi] = len(ids)
            n_segments[pi, fi] = len(_contact_segments(ids, n_beads))
    return n_segments, n_contacts, sets


def _jaccard(a: set[int], b: set[int]) -> float:
    union = a | b
    return len(a & b) / len(union) if union else 1.0


def _select_event(n_segments: np.ndarray, n_contacts: np.ndarray,
                  contact_sets: list[list[set[int]]], window: int
                  ) -> tuple[int, int, int, dict]:
    """Select a sustained bridge window, prioritising continuity over density."""
    n_prot, n_frames = n_segments.shape
    if window > n_frames:
        raise ValueError(f"window={window} exceeds available frames={n_frames}")
    best = None
    for pi in range(n_prot):
        adjacent = np.asarray([
            _jaccard(contact_sets[pi][i], contact_sets[pi][i + 1])
            for i in range(n_frames - 1)
        ])
        for start in range(n_frames - window + 1):
            stop = start + window
            score = (
                float(np.mean(n_segments[pi, start:stop] >= 2)),
                float(np.median(adjacent[start:stop - 1])),
                float(np.mean(np.minimum(n_segments[pi, start:stop], 6))),
                float(np.mean(n_contacts[pi, start:stop])),
            )
            if best is None or score > best[0]:
                best = (score, pi, start, stop)
    assert best is not None
    score, pi, start, stop = best
    adjacent = [
        _jaccard(contact_sets[pi][i], contact_sets[pi][i + 1])
        for i in range(start, stop - 1)
    ]
    stats = {
        "multi_segment_fraction": score[0],
        "adjacent_contact_jaccard_median": float(np.median(adjacent)),
        "segment_count_min_median_max": [
            int(np.min(n_segments[pi, start:stop])),
            float(np.median(n_segments[pi, start:stop])),
            int(np.max(n_segments[pi, start:stop])),
        ],
        "contact_count_min_median_max": [
            int(np.min(n_contacts[pi, start:stop])),
            float(np.median(n_contacts[pi, start:stop])),
            int(np.max(n_contacts[pi, start:stop])),
        ],
    }
    return pi, start, stop, stats


def _circular_distance(i: int, j: int, n: int) -> int:
    d = abs(i - j)
    return min(d, n - d)


def _fixed_anchors(contact_sets: list[set[int]], n_beads: int,
                   n_want: int = N_FIXED_SEGMENTS) -> list[int]:
    frequency = np.zeros(n_beads, dtype=float)
    for ids in contact_sets:
        if ids:
            frequency[list(ids)] += 1
    # Smooth along the circular contour so one physical strand gets one anchor.
    smooth = sum(np.roll(frequency, shift) for shift in range(-6, 7))
    anchors: list[int] = []
    for candidate in np.argsort(smooth)[::-1]:
        if smooth[candidate] <= 0:
            break
        if all(_circular_distance(int(candidate), a, n_beads) > 2 * SEGMENT_HALF_WIDTH
               for a in anchors):
            anchors.append(int(candidate))
        if len(anchors) == n_want:
            break
    return anchors


def _segment_membership(anchors: list[int], n_beads: int) -> np.ndarray:
    membership = np.full(n_beads, -1, dtype=int)
    for bead in range(n_beads):
        distances = [_circular_distance(bead, anchor, n_beads) for anchor in anchors]
        if distances and min(distances) <= SEGMENT_HALF_WIDTH:
            membership[bead] = int(np.argmin(distances))
    return membership


def _unwrap_track(track: np.ndarray) -> np.ndarray:
    result = np.empty_like(track)
    result[0] = track[0]
    for i in range(1, len(track)):
        delta = (track[i] - track[i - 1] + BOX_LENGTH / 2) % BOX_LENGTH - BOX_LENGTH / 2
        result[i] = result[i - 1] + delta
    return result


def _smooth_track(track: np.ndarray, radius: int = 4) -> np.ndarray:
    padded = np.pad(track, ((radius, radius), (0, 0)), mode="edge")
    kernel = np.ones(2 * radius + 1) / (2 * radius + 1)
    return np.stack([np.convolve(padded[:, d], kernel, mode="valid")
                     for d in range(3)], axis=1)


def _camera_basis(dna: np.ndarray, binder: np.ndarray, anchors: list[int]) -> np.ndarray:
    points = dna[np.asarray(anchors)] - binder
    covariance = np.cov(points.T)
    values, vectors = np.linalg.eigh(covariance)
    order = np.argsort(values)[::-1]
    x = vectors[:, order[0]]
    y = vectors[:, order[1]]
    z = np.cross(x, y)
    # Deterministic signs prevent camera flips when the event window changes slightly.
    if x[np.argmax(np.abs(x))] < 0:
        x = -x
    if z[np.argmax(np.abs(z))] < 0:
        z = -z
    y = np.cross(z, x)
    return np.stack([x / np.linalg.norm(x), y / np.linalg.norm(y),
                     z / np.linalg.norm(z)])


def _atom_line(record: str, serial: int, name: str, resn: str, chain: str,
               resi: int, xyz: np.ndarray, element: str = "C") -> str:
    x, y, z = xyz
    return (f"{record:<6s}{serial:5d} {name:<4s} {resn:>3s} {chain:1s}"
            f"{resi:4d}    {x:8.3f}{y:8.3f}{z:8.3f}"
            f"  1.00  0.00          {element:>2s}\n")


def _write_local_pdb(path: Path, dna: np.ndarray, proteins: np.ndarray, pi: int,
                     follow: np.ndarray, basis: np.ndarray, membership: np.ndarray,
                     anchors: list[int]) -> tuple[list[int], np.ndarray]:
    local_dna = (dna - follow) @ basis.T
    local_prot = (proteins - follow) @ basis.T
    tracked = local_prot[pi]
    radial = np.linalg.norm(local_dna[:, :2] - tracked[:2], axis=1)
    keep = radial < LOCAL_RADIUS
    keep |= membership >= 0

    distances = np.linalg.norm(dna - proteins[pi], axis=1)
    contact_targets: list[int] = []
    for si in range(len(anchors)):
        ids = np.flatnonzero(membership == si)
        target = int(ids[np.argmin(distances[ids])])
        contact_targets.append(target if distances[target] < CONTACT_CUTOFF else -1)

    lines: list[str] = []
    serial_of: dict[int, int] = {}
    serial = 1
    chain_letters = "ABCDEF"
    for bead in np.flatnonzero(keep):
        segment = membership[bead]
        chain = chain_letters[segment] if segment >= 0 else "X"
        contact_slot = next((i for i, b in enumerate(contact_targets) if b == bead), None)
        name = f"Q{contact_slot + 1}" if contact_slot is not None else "D"
        lines.append(_atom_line("ATOM", serial, name, "DNA", chain,
                                int(bead) + 1, local_dna[bead]))
        serial_of[int(bead)] = serial
        serial += 1
    for bead, atom_serial in serial_of.items():
        nxt = (bead + 1) % len(dna)
        if nxt in serial_of:
            lines.append(f"CONECT{atom_serial:5d}{serial_of[nxt]:5d}\n")

    lines.append(_atom_line("HETATM", serial, "CTD", "CTD", "P", 1,
                            tracked, element="O"))
    serial += 1
    for pj, xyz in enumerate(local_prot):
        if pj == pi or np.linalg.norm(xyz[:2] - tracked[:2]) > LOCAL_RADIUS:
            continue
        lines.append(_atom_line("HETATM", serial, "PRO", "PRO", "P", pj + 2,
                                xyz, element="N"))
        serial += 1
    lines.append("END\n")
    path.write_text("".join(lines), encoding="ascii")
    return contact_targets, tracked


def _write_global_pdb(path: Path, dna: np.ndarray, proteins: np.ndarray, pi: int,
                      basis: np.ndarray, scale: float,
                      offset: np.ndarray) -> None:
    centre = dna.mean(axis=0)
    global_dna = ((dna - centre) @ basis.T) * scale + offset
    global_prot = ((proteins - centre) @ basis.T) * scale + offset
    lines: list[str] = []
    for bead, xyz in enumerate(global_dna):
        lines.append(_atom_line("ATOM", bead + 1, "G", "DNA", "G", bead + 1, xyz))
    for bead in range(len(dna)):
        lines.append(f"CONECT{bead + 1:5d}{(bead + 1) % len(dna) + 1:5d}\n")
    serial = len(dna) + 1
    for pj, xyz in enumerate(global_prot):
        name = "SEL" if pj == pi else "PRO"
        resn = "SEL" if pj == pi else "PRO"
        lines.append(_atom_line("HETATM", serial, name, resn, "P", pj + 1,
                                xyz, element="O" if pj == pi else "N"))
        serial += 1
    lines.append("END\n")
    path.write_text("".join(lines), encoding="ascii")


def _font(size: int, *, bold: bool = False) -> ImageFont.FreeTypeFont:
    family = "DejaVu Sans"
    prop = font_manager.FontProperties(family=family,
                                       weight="bold" if bold else "normal")
    return ImageFont.truetype(font_manager.findfont(prop), size)


def _annotate(path: Path, *, step: int, protein_id: int, n_segments: int,
              n_contacts: int, width: int, height: int) -> None:
    image = Image.open(path).convert("RGB")
    draw = ImageDraw.Draw(image, "RGBA")
    dark = (35, 43, 49, 255)
    muted = (83, 94, 103, 255)
    draw.rounded_rectangle((42, 32, 1040, 150), radius=14,
                           fill=(255, 255, 255, 225), outline=(214, 219, 223, 255), width=2)
    draw.text((66, 48), "Explicit CTD-like binder", font=_font(36, bold=True), fill=dark)
    draw.text((66, 96), "simultaneous contacts with contour-separated DNA segments",
              font=_font(24), fill=muted)
    status = (f"particle {protein_id}   |   step {step:,}   |   "
              f"{n_segments} segments, {n_contacts} DNA beads within 1.8σ")
    draw.rounded_rectangle((42, height - 92, 1155, height - 34), radius=12,
                           fill=(255, 255, 255, 225), outline=(214, 219, 223, 255), width=2)
    draw.text((64, height - 79), status, font=_font(22), fill=dark)
    draw.text((width - 420, 46), "whole-chain context", font=_font(21, bold=True), fill=dark)
    # The camera spans 18 sigma horizontally, so this is a true 2-sigma scale bar.
    bar = round(width * 2.0 / (2 * CAMERA_X_HALF))
    x1, x2, y = width - 330, width - 330 + bar, height - 62
    draw.line((x1, y, x2, y), fill=dark, width=6)
    draw.line((x1, y - 8, x1, y + 8), fill=dark, width=4)
    draw.line((x2, y - 8, x2, y + 8), fill=dark, width=4)
    draw.text((x1 + 58, y - 38), "2σ", font=_font(22, bold=True), fill=dark)
    image.save(path, quality=95)


def _run_pymol(job_path: Path) -> None:
    renderer = SCRIPT.with_name("render_ctd_movie_pymol.py")
    clean_env = os.environ.copy()
    clean_env.pop("PYTHONHOME", None)
    clean_env.pop("PYTHONPATH", None)
    clean_env["PATH"] = os.defpath
    system_python = shutil.which("python3", path=os.defpath)
    if system_python is None:
        raise FileNotFoundError("system python3 not found on os.defpath")
    subprocess.run([system_python, str(renderer), str(job_path)],
                   check=True, env=clean_env)


def make_animation(run_dir: Path, out_dir: Path, *, window: int, fps: int,
                   width: int, height: int, preview: bool) -> tuple[Path, ...]:
    dna_all = df.read_run_trajectory(run_dir)
    prot_all = _read_protein_trajectory(run_dir)
    if not np.array_equal(dna_all.steps, prot_all.steps):
        raise ValueError("DNA and protein trajectories are not aligned by timestep")

    mapped_proteins = np.stack([_protein_images(d, p)
                                for d, p in zip(dna_all.coords, prot_all.coords)])
    n_segments, n_contacts, contact_sets = _all_contacts(dna_all.coords, prot_all.coords)
    pi, start, stop, event_stats = _select_event(
        n_segments, n_contacts, contact_sets, window
    )
    protein_id = dna_all.n_atoms + pi + 1
    anchors = _fixed_anchors(contact_sets[pi][start:stop], dna_all.n_atoms)
    membership = _segment_membership(anchors, dna_all.n_atoms)

    tracked = _unwrap_track(mapped_proteins[start:stop, pi])
    # The dense dump grid (200 steps) is continuous enough to follow the same
    # physical particle directly.  Exact following keeps the CTD sphere at the
    # visual origin; the whole-chain inset still shows the unpinned context.
    follow = tracked.copy()
    mapped_proteins = mapped_proteins[start:stop].copy()
    # Keep every protein on the same periodic image branch as the tracked binder.
    for fi in range(1, len(mapped_proteins)):
        delta = mapped_proteins[fi] - mapped_proteins[fi - 1]
        mapped_proteins[fi] = mapped_proteins[fi - 1] + (
            (delta + BOX_LENGTH / 2) % BOX_LENGTH - BOX_LENGTH / 2
        )
    dna_frames = dna_all.coords[start:stop]
    steps = dna_all.steps[start:stop]
    centre_frame = len(steps) // 2
    basis = _camera_basis(dna_frames[centre_frame], tracked[centre_frame], anchors)
    max_extent = max(float(np.quantile(np.linalg.norm((d - d.mean(axis=0)) @ basis.T,
                                                      axis=1), 0.995))
                     for d in dna_frames)
    global_scale = 2.25 / max_extent
    global_offset = np.asarray([6.35, 3.05, -0.5])

    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir = out_dir / "work_explicit_ctd"
    if work_dir.exists():
        shutil.rmtree(work_dir)
    local_dir = work_dir / "pdb_local"
    global_dir = work_dir / "pdb_global"
    frame_dir = work_dir / "frames"
    for directory in (local_dir, global_dir, frame_dir):
        directory.mkdir(parents=True, exist_ok=True)

    frames = []
    tracked_residuals = []
    for fi, (step, dna, proteins) in enumerate(zip(steps, dna_frames, mapped_proteins)):
        local_pdb = local_dir / f"frame_{fi:04d}.pdb"
        global_pdb = global_dir / f"frame_{fi:04d}.pdb"
        targets, tracked_local = _write_local_pdb(
            local_pdb, dna, proteins, pi, follow[fi], basis, membership, anchors
        )
        _write_global_pdb(global_pdb, dna, proteins, pi, basis,
                          global_scale, global_offset)
        tracked_residuals.append(float(np.linalg.norm(tracked_local[:2])))
        frames.append({
            "index": fi,
            "step": int(step),
            "local_pdb": str(local_pdb),
            "global_pdb": str(global_pdb),
            "png": str(frame_dir / f"frame_{fi:04d}.png"),
            "ctd_xyz": tracked_local.tolist(),
            "contact_slots": [i + 1 for i, target in enumerate(targets) if target >= 0],
            "n_segments": int(n_segments[pi, start + fi]),
            "n_contacts": int(n_contacts[pi, start + fi]),
        })

    render_frames = [frames[centre_frame]] if preview else frames
    job = {
        "frames": render_frames,
        "width": 960 if preview else width,
        "height": 540 if preview else height,
        "x_half": CAMERA_X_HALF,
        "y_half": CAMERA_Y_HALF,
        "preview": preview,
    }
    job_path = work_dir / ("render_preview.json" if preview else "render_full.json")
    job_path.write_text(json.dumps(job, indent=2) + "\n", encoding="utf-8")
    _run_pymol(job_path)

    stem = "explicit_ctd_M30_eps3.5_rep02"
    if preview:
        preview_path = out_dir / f"{stem}_preview.png"
        shutil.copy2(Path(render_frames[0]["png"]), preview_path)
        return (preview_path,)

    for frame in frames:
        _annotate(Path(frame["png"]), step=frame["step"], protein_id=protein_id,
                  n_segments=frame["n_segments"], n_contacts=frame["n_contacts"],
                  width=width, height=height)

    ffmpeg = Path(sys.executable).parent / "ffmpeg"
    ffprobe = Path(sys.executable).parent / "ffprobe"
    if not ffmpeg.is_file() or not ffprobe.is_file():
        raise FileNotFoundError("ffmpeg/ffprobe must be next to ANALYSIS_PY")
    mp4_path = out_dir / f"{stem}.mp4"
    gif_path = out_dir / f"{stem}.gif"
    poster_path = out_dir / f"{stem}_poster.png"
    manifest_path = out_dir / f"{stem}.json"
    subprocess.run([
        str(ffmpeg), "-y", "-loglevel", "error", "-framerate", str(fps),
        "-i", str(frame_dir / "frame_%04d.png"), "-c:v", "libx264",
        "-preset", "slow", "-crf", "17", "-pix_fmt", "yuv420p",
        "-movflags", "+faststart", str(mp4_path),
    ], check=True)
    palette = (f"fps={fps},scale=960:-2:flags=lanczos,split[s0][s1];"
               "[s0]palettegen=max_colors=128:stats_mode=diff[p];"
               "[s1][p]paletteuse=dither=sierra2_4a")
    subprocess.run([str(ffmpeg), "-y", "-loglevel", "error", "-i", str(mp4_path),
                    "-vf", palette, str(gif_path)], check=True)
    poster_index = int(np.argmax(n_segments[pi, start:stop]))
    shutil.copy2(Path(frames[poster_index]["png"]), poster_path)

    probe = subprocess.run([
        str(ffprobe), "-v", "error", "-count_frames", "-select_streams", "v:0",
        "-show_entries", "stream=width,height,r_frame_rate,pix_fmt,nb_read_frames",
        "-of", "json", str(mp4_path),
    ], check=True, text=True, capture_output=True)
    stream = json.loads(probe.stdout)["streams"][0]
    if int(stream["nb_read_frames"]) != len(frames):
        raise RuntimeError("encoded frame count differs from source frame count")

    manifest = {
        "model": "explicit isotropic protein beads; Brackley 2013 form",
        "source_run": str(run_dir.relative_to(STAGE_DIR)),
        "source_dump_every_steps": int(np.median(np.diff(dna_all.steps))),
        "protein_id": protein_id,
        "protein_index_zero_based": pi,
        "contact_cutoff_sigma": CONTACT_CUTOFF,
        "fixed_contour_anchor_beads_zero_based": anchors,
        "fixed_contour_half_width_beads": SEGMENT_HALF_WIDTH,
        "step_start": int(steps[0]),
        "step_stop": int(steps[-1]),
        "n_frames": len(frames),
        "fps": fps,
        "event_selection": event_stats,
        "camera": {
            "fixed_basis_rows": basis.tolist(),
            "smooth_follow_radius_frames": 0,
            "tracked_binder_residual_xy_max_sigma": max(tracked_residuals),
            "orthographic_x_span_sigma": 2 * CAMERA_X_HALF,
        },
        "encoding": stream,
        "qa": {
            "continuous_multisegment_contact_at_least_1p5_s":
                event_stats["multi_segment_fraction"] == 1.0 and len(frames) / fps >= 1.5,
            "adjacent_contact_jaccard_at_least_0p6":
                event_stats["adjacent_contact_jaccard_median"] >= 0.6,
            "fixed_segment_colours": True,
            "all_contact_lines_require_r_lt_1p8_sigma": True,
            "tracked_binder_frame_displacement_at_most_0p5_sigma":
                max(tracked_residuals) <= 0.5,
            "resolution_1920x1080": int(stream["width"]) == 1920
                                      and int(stream["height"]) == 1080,
            "pixel_format_yuv420p": stream["pix_fmt"] == "yuv420p",
        },
        "scientific_caption": (
            "Representative explicit binder simultaneously contacting multiple "
            "contour-separated DNA segments. Contact lines are drawn only for "
            "instantaneous distances r < 1.8 sigma."
        ),
        "limitations": (
            "One representative replica is shown. The movie demonstrates the "
            "implemented interaction and a sustained contact geometry; it is not "
            "an estimator of attraction strength or population frequency."
        ),
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return mp4_path, gif_path, poster_path, manifest_path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch", default="V-movie")
    ap.add_argument("--tag", default="M30_eps3.5_rep02_dense")
    ap.add_argument("--window", type=int, default=200)
    ap.add_argument("--fps", type=int, default=20)
    ap.add_argument("--width", type=int, default=1920)
    ap.add_argument("--height", type=int, default=1080)
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--out-dir", type=Path, default=STAGE_DIR / "outfile" / "video")
    args = ap.parse_args()
    run_dir = LINE_DIR / "outfile" / args.batch / args.tag
    if not run_dir.is_dir():
        raise FileNotFoundError(run_dir)
    outputs = make_animation(run_dir, args.out_dir, window=args.window, fps=args.fps,
                             width=args.width, height=args.height, preview=args.preview)
    for output in outputs:
        print(output)


if __name__ == "__main__":
    main()
