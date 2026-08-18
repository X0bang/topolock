#!/usr/bin/env python3
"""Render one real explicit-particle DNA capture event in two views.

Outputs share the same source frames and particle identity:

* ``explicit_ctd_capture_closeup.mp4`` follows the selected particle and shows
  only the two contour-separated DNA fragments involved in the capture.
* ``explicit_ctd_capture_overview.mp4`` keeps a fixed whole-chain camera and
  shows where that local event occurs in the complete ring.

The event is selected from the dense continuation produced by
``script/run_video_trajectory.py``.  No frame is reversed and no coordinate is
interpolated or moved for illustration.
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
ANALYSIS_DIR = SCRIPT.parent
LINE_DIR = SCRIPT.parents[1]
STAGE_DIR = SCRIPT.parents[2]
PROJECT_ROOT = SCRIPT.parents[3]
sys.path.insert(0, str(ANALYSIS_DIR))
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

import make_ctd_animation as base  # noqa: E402
from topolock import datafile as df  # noqa: E402


CONTACT_CUTOFF = 1.8
SEGMENT_HALF_WIDTH = 12
PRE_FRAMES = 50
POST_FRAMES = 100
FPS = 20
WIDTH = 1920
HEIGHT = 1080


def _select_capture(n_segments: np.ndarray, n_contacts: np.ndarray
                    ) -> tuple[int, int, dict]:
    """Find a 1-segment -> sustained >=2-segment capture transition."""
    n_prot, n_frames = n_segments.shape
    best = None
    for pi in range(n_prot):
        for event in range(PRE_FRAMES, n_frames - POST_FRAMES):
            pre = n_segments[pi, event - PRE_FRAMES:event]
            post = n_segments[pi, event:event + POST_FRAMES]
            score = (
                float(np.mean(pre <= 1)),
                float(np.mean(post >= 2)),
                -abs(float(np.median(pre)) - 1.0),
                float(np.mean(post)),
                float(np.mean(n_contacts[pi, event:event + POST_FRAMES])
                      - np.mean(n_contacts[pi, event - PRE_FRAMES:event])),
            )
            if score[0] < 0.8 or score[1] < 0.7:
                continue
            if best is None or score > best[0]:
                best = (score, pi, event)
    if best is None:
        raise RuntimeError("no real 1-to-multisegment capture event found")
    score, pi, event = best
    return pi, event, {
        "pre_fraction_at_most_one_segment": score[0],
        "post_fraction_at_least_two_segments": score[1],
        "pre_segment_median": float(np.median(
            n_segments[pi, event - PRE_FRAMES:event])),
        "post_segment_median": float(np.median(
            n_segments[pi, event:event + POST_FRAMES])),
        "post_segment_max": int(np.max(
            n_segments[pi, event:event + POST_FRAMES])),
    }


def _membership(anchors: list[int], n_beads: int) -> np.ndarray:
    membership = np.full(n_beads, -1, dtype=int)
    for bead in range(n_beads):
        distance = [base._circular_distance(bead, anchor, n_beads)
                    for anchor in anchors]
        if min(distance) <= SEGMENT_HALF_WIDTH:
            membership[bead] = int(np.argmin(distance))
    return membership


def _local_basis(dna: np.ndarray, binder: np.ndarray,
                 anchors: list[int], n_beads: int) -> np.ndarray:
    spans = [np.asarray([(anchor + delta) % n_beads
                         for delta in range(-SEGMENT_HALF_WIDTH,
                                            SEGMENT_HALF_WIDTH + 1)])
             for anchor in anchors]
    centres = [dna[ids].mean(axis=0) for ids in spans]
    x = centres[1] - centres[0]
    x /= np.linalg.norm(x)
    tangent = dna[(anchors[0] + 5) % n_beads] - dna[(anchors[0] - 5) % n_beads]
    y = tangent - x * np.dot(tangent, x)
    if np.linalg.norm(y) < 1e-8:
        trial = np.asarray([0.0, 0.0, 1.0])
        y = trial - x * np.dot(trial, x)
    y /= np.linalg.norm(y)
    z = np.cross(x, y)
    z /= np.linalg.norm(z)
    if z[np.argmax(np.abs(z))] < 0:
        z = -z
        y = -y
    return np.stack([x, y, z])


def _overview_basis(dna: np.ndarray) -> np.ndarray:
    centred = dna - dna.mean(axis=0)
    values, vectors = np.linalg.eigh(np.cov(centred.T))
    order = np.argsort(values)[::-1]
    x, y = vectors[:, order[0]], vectors[:, order[1]]
    if x[np.argmax(np.abs(x))] < 0:
        x = -x
    z = np.cross(x, y)
    if z[np.argmax(np.abs(z))] < 0:
        z = -z
    y = np.cross(z, x)
    return np.stack([x / np.linalg.norm(x), y / np.linalg.norm(y),
                     z / np.linalg.norm(z)])


def _write_pdb(path: Path, dna: np.ndarray, proteins: np.ndarray, pi: int,
               centre: np.ndarray, basis: np.ndarray, membership: np.ndarray,
               *, overview: bool) -> tuple[np.ndarray, int, list[float]]:
    dna_view = (dna - centre) @ basis.T
    prot_view = (proteins - centre) @ basis.T
    distances = np.linalg.norm(dna - proteins[pi], axis=1)
    keep = np.ones(len(dna), dtype=bool) if overview else membership >= 0
    bound = []
    for segment in range(2):
        ids = np.flatnonzero(membership == segment)
        bound.append(float(np.min(distances[ids])))

    lines: list[str] = []
    serial_of: dict[int, int] = {}
    serial = 1
    for bead in np.flatnonzero(keep):
        segment = membership[bead]
        chain = "AB"[segment] if segment >= 0 else "X"
        name = "Q" if segment >= 0 and distances[bead] < CONTACT_CUTOFF else "D"
        lines.append(base._atom_line("ATOM", serial, name, "DNA", chain,
                                     int(bead) + 1, dna_view[bead]))
        serial_of[int(bead)] = serial
        serial += 1
    for bead, atom_serial in serial_of.items():
        nxt = (bead + 1) % len(dna)
        if nxt in serial_of:
            lines.append(f"CONECT{atom_serial:5d}{serial_of[nxt]:5d}\n")

    lines.append(base._atom_line("HETATM", serial, "CTD", "CTD", "P", 1,
                                 prot_view[pi], element="O"))
    serial += 1
    if overview:
        for pj, xyz in enumerate(prot_view):
            if pj == pi:
                continue
            lines.append(base._atom_line("HETATM", serial, "PRO", "PRO", "P",
                                         pj + 2, xyz, element="N"))
            serial += 1
    lines.append("END\n")
    path.write_text("".join(lines), encoding="ascii")
    return prot_view[pi], sum(distance < CONTACT_CUTOFF for distance in bound), bound


def _font(size: int, *, bold: bool = False) -> ImageFont.FreeTypeFont:
    prop = font_manager.FontProperties(family="DejaVu Sans",
                                       weight="bold" if bold else "normal")
    return ImageFont.truetype(font_manager.findfont(prop), size)


def _annotate(path: Path, frame: dict, *, mode: str, x_half: float) -> None:
    image = Image.open(path).convert("RGB")
    draw = ImageDraw.Draw(image, "RGBA")
    dark = (35, 43, 49, 255)
    muted = (83, 94, 103, 255)
    # No title.  This compact key explains only the visual encodings needed to
    # read the capture mechanism.
    box_width = 630 if mode == "closeup" else 690
    draw.rounded_rectangle((38, 34, box_width, 242), radius=14,
                           fill=(255, 255, 255, 228), outline=(214, 219, 223, 255), width=2)
    draw.ellipse((62, 55, 94, 87), fill=(237, 107, 31, 255),
                 outline=(184, 75, 13, 255), width=2)
    draw.text((112, 56), "tracked explicit particle", font=_font(22, bold=True), fill=dark)
    draw.ellipse((62, 99, 94, 131), fill=(255, 205, 151, 72),
                 outline=(231, 158, 79, 255), width=3)
    draw.text((112, 99), "attraction range  r < 1.8σ", font=_font(22), fill=dark)
    draw.line((62, 158, 96, 158), fill=(46, 126, 184, 255), width=9)
    draw.line((62, 172, 96, 172), fill=(42, 160, 112, 255), width=9)
    draw.text((112, 147), "two contour-separated DNA segments", font=_font(22), fill=dark)
    for x, colour in zip((68, 82, 96), ((46, 126, 184, 255),
                                        (42, 160, 112, 255),
                                        (46, 126, 184, 255))):
        draw.ellipse((x - 7, 202, x + 7, 216), fill=colour)
    draw.text((112, 192), "enlarged beads are inside the attraction range",
              font=_font(21), fill=dark)

    phase = frame["phase"]
    status = (f"{phase}   |   step {frame['step']:,}   |   "
              f"bound segments {frame['n_bound']}/2   |   "
              f"segment separation {frame['segment_separation']:.1f}σ")
    draw.rounded_rectangle((42, HEIGHT - 92, 1510, HEIGHT - 34), radius=12,
                           fill=(255, 255, 255, 228), outline=(214, 219, 223, 255), width=2)
    draw.text((64, HEIGHT - 79), status, font=_font(21, bold=True), fill=dark)

    scale_sigma = 2 if mode == "closeup" else 10
    bar = round(WIDTH * scale_sigma / (2 * x_half))
    x1, x2, y = WIDTH - 330, WIDTH - 330 + bar, HEIGHT - 62
    draw.line((x1, y, x2, y), fill=dark, width=6)
    draw.line((x1, y - 8, x1, y + 8), fill=dark, width=4)
    draw.line((x2, y - 8, x2, y + 8), fill=dark, width=4)
    draw.text((x1 + max(12, bar // 2 - 22), y - 40), f"{scale_sigma}σ",
              font=_font(22, bold=True), fill=dark)
    image.save(path, quality=95)


def _run_renderer(job_path: Path) -> None:
    renderer = SCRIPT.with_name("render_ctd_capture_pymol.py")
    env = os.environ.copy()
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    env["PATH"] = os.defpath
    python = shutil.which("python3", path=os.defpath)
    if python is None:
        raise FileNotFoundError("system python3 not found on os.defpath")
    subprocess.run([python, str(renderer), str(job_path)], check=True, env=env)


def _encode(frame_dir: Path, output: Path, fps: int) -> dict:
    ffmpeg = Path(sys.executable).parent / "ffmpeg"
    ffprobe = Path(sys.executable).parent / "ffprobe"
    subprocess.run([
        str(ffmpeg), "-y", "-loglevel", "error", "-framerate", str(fps),
        "-i", str(frame_dir / "frame_%04d.png"), "-c:v", "libx264",
        "-preset", "slow", "-crf", "17", "-pix_fmt", "yuv420p",
        "-movflags", "+faststart", str(output),
    ], check=True)
    probe = subprocess.run([
        str(ffprobe), "-v", "error", "-count_frames", "-select_streams", "v:0",
        "-show_entries", "stream=width,height,r_frame_rate,pix_fmt,nb_read_frames",
        "-of", "json", str(output),
    ], check=True, text=True, capture_output=True)
    return json.loads(probe.stdout)["streams"][0]


def make_movies(run_dir: Path, out_dir: Path, *, preview: bool) -> tuple[Path, ...]:
    dna_all = df.read_run_trajectory(run_dir)
    prot_all = base._read_protein_trajectory(run_dir)
    if not np.array_equal(dna_all.steps, prot_all.steps):
        raise ValueError("DNA and protein trajectories are not aligned")
    mapped = np.stack([base._protein_images(d, p)
                       for d, p in zip(dna_all.coords, prot_all.coords)])
    n_segments, n_contacts, contact_sets = base._all_contacts(dna_all.coords,
                                                               prot_all.coords)
    pi, event, selection = _select_capture(n_segments, n_contacts)
    start, stop = event - PRE_FRAMES, event + POST_FRAMES
    protein_id = dna_all.n_atoms + pi + 1
    anchors = base._fixed_anchors(contact_sets[pi][event:stop], dna_all.n_atoms,
                                  n_want=2)
    membership = _membership(anchors, dna_all.n_atoms)
    dna_frames = dna_all.coords[start:stop]
    prot_frames = mapped[start:stop]
    steps = dna_all.steps[start:stop]
    local_basis = _local_basis(dna_frames[0], prot_frames[0, pi], anchors,
                               dna_all.n_atoms)
    overview_basis = _overview_basis(dna_frames[len(dna_frames) // 2])

    # Determine fixed camera spans from the actual event geometry.
    local_points = []
    overview_points = []
    for dna, proteins in zip(dna_frames, prot_frames):
        local_points.append((dna[membership >= 0] - proteins[pi]) @ local_basis.T)
        overview_points.append((dna - dna.mean(axis=0)) @ overview_basis.T)
    local_all = np.concatenate(local_points)
    overview_all = np.concatenate(overview_points)
    # PyMOL's orthoscopic zoom leaves generous depth padding.  These empirical
    # factors fill the frame while retaining the entire capture centre; remote
    # fragment tips may approach an edge, which is preferable to making the
    # mechanism unreadably small.
    local_extent = 1.08 * max(np.max(np.abs(local_all[:, 0])),
                              np.max(np.abs(local_all[:, 1])) * 16 / 9)
    overview_extent = 1.08 * max(np.quantile(np.abs(overview_all[:, 0]), 0.999),
                                 np.quantile(np.abs(overview_all[:, 1]), 0.999) * 16 / 9)
    local_x_half = max(7.5, 0.48 * local_extent)
    overview_x_half = 0.65 * overview_extent

    out_dir.mkdir(parents=True, exist_ok=True)
    work = out_dir / "work_explicit_ctd_capture"
    if work.exists():
        shutil.rmtree(work)
    records: dict[str, list[dict]] = {"closeup": [], "overview": []}
    segment_separations = []
    second_min_distances = []

    ids_by_segment = [np.flatnonzero(membership == si) for si in range(2)]
    for mode in records:
        (work / mode / "pdb").mkdir(parents=True, exist_ok=True)
        (work / mode / "frames").mkdir(parents=True, exist_ok=True)

    for fi, (step, dna, proteins) in enumerate(zip(steps, dna_frames, prot_frames)):
        centres = [dna[ids].mean(axis=0) for ids in ids_by_segment]
        separation = float(np.linalg.norm(centres[0] - centres[1]))
        segment_separations.append(separation)
        for mode, basis, x_half in (
            ("closeup", local_basis, local_x_half),
            ("overview", overview_basis, overview_x_half),
        ):
            overview = mode == "overview"
            centre = dna.mean(axis=0) if overview else proteins[pi]
            pdb_path = work / mode / "pdb" / f"frame_{fi:04d}.pdb"
            ctd_xyz, n_bound, minimums = _write_pdb(
                pdb_path, dna, proteins, pi, centre, basis, membership,
                overview=overview,
            )
            if mode == "closeup":
                second_min_distances.append(minimums[1])
            source_index = start + fi
            if source_index < event:
                phase = "before capture: segments separated"
            elif source_index < event + 10:
                phase = "capture: second segment enters the attraction range"
            else:
                phase = "after capture: two segments held together"
            records[mode].append({
                "index": fi,
                "step": int(step),
                "pdb": str(pdb_path),
                "png": str(work / mode / "frames" / f"frame_{fi:04d}.png"),
                "ctd_xyz": ctd_xyz.tolist(),
                "n_bound": int(n_bound),
                "segment_separation": separation,
                "phase": phase,
                "x_half": x_half,
                "y_half": x_half * 9 / 16,
            })

    if preview:
        preview_outputs = []
        for mode in records:
            chosen = [records[mode][0], records[mode][PRE_FRAMES + 20]]
            for j, record in enumerate(chosen):
                record = dict(record)
                record["png"] = str(work / mode / f"preview_{j}.png")
                job = {"mode": mode, "frames": [record], "width": 960, "height": 540}
                job_path = work / mode / f"preview_{j}.json"
                job_path.write_text(json.dumps(job, indent=2) + "\n")
                _run_renderer(job_path)
                output = out_dir / f"explicit_ctd_capture_{mode}_preview_{j}.png"
                shutil.copy2(record["png"], output)
                preview_outputs.append(output)
        return tuple(preview_outputs)

    encodings = {}
    outputs = []
    for mode, frames in records.items():
        job = {"mode": mode, "frames": frames, "width": WIDTH, "height": HEIGHT}
        job_path = work / mode / "render.json"
        job_path.write_text(json.dumps(job, indent=2) + "\n")
        _run_renderer(job_path)
        for frame in frames:
            _annotate(Path(frame["png"]), frame, mode=mode, x_half=frame["x_half"])
        mp4 = out_dir / f"explicit_ctd_capture_{mode}.mp4"
        encodings[mode] = _encode(work / mode / "frames", mp4, FPS)
        poster = out_dir / f"explicit_ctd_capture_{mode}_poster.png"
        shutil.copy2(Path(frames[PRE_FRAMES + 20]["png"]), poster)
        outputs.extend((mp4, poster))

    manifest = {
        "source_run": str(run_dir.relative_to(STAGE_DIR)),
        "source_dump_every_steps": int(np.median(np.diff(dna_all.steps))),
        "particle_id": protein_id,
        "particle_index_zero_based": pi,
        "event_step": int(dna_all.steps[event]),
        "window_step_start": int(steps[0]),
        "window_step_stop": int(steps[-1]),
        "n_source_frames": len(steps),
        "fps": FPS,
        "fixed_contour_anchor_beads_zero_based": anchors,
        "fixed_contour_half_width_beads": SEGMENT_HALF_WIDTH,
        "selection": selection,
        "geometry": {
            "segment_centre_separation_start_sigma": segment_separations[0],
            "segment_centre_separation_end_sigma": segment_separations[-1],
            "second_segment_min_distance_start_sigma": second_min_distances[0],
            "second_segment_min_distance_at_capture_sigma": second_min_distances[PRE_FRAMES],
            "second_segment_min_distance_end_sigma": second_min_distances[-1],
        },
        "encodings": encodings,
        "qa": {
            "real_forward_time_only": bool(np.all(np.diff(steps) > 0)),
            "pre_window_at_most_one_segment_fraction_ge_0p8":
                selection["pre_fraction_at_most_one_segment"] >= 0.8,
            "post_window_two_segments_fraction_ge_0p7":
                selection["post_fraction_at_least_two_segments"] >= 0.7,
            "second_segment_crosses_cutoff":
                second_min_distances[0] > CONTACT_CUTOFF
                and second_min_distances[PRE_FRAMES] < CONTACT_CUTOFF,
            "same_frames_in_both_views": True,
            "closeup_and_overview_1920x1080_yuv420p": all(
                int(v["width"]) == WIDTH and int(v["height"]) == HEIGHT
                and v["pix_fmt"] == "yuv420p" for v in encodings.values()
            ),
        },
        "scientific_note": (
            "The blue and green fragments are two regions of the same DNA ring. "
            "The event begins with one region bound and the second spatially "
            "separated; the second then enters r<1.8 sigma and remains co-bound."
        ),
    }
    manifest_path = out_dir / "explicit_ctd_capture.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    outputs.append(manifest_path)
    return tuple(outputs)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch", default="V-movie")
    ap.add_argument("--tag", default="M30_eps3.5_rep02_dense")
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--out-dir", type=Path, default=STAGE_DIR / "outfile" / "video")
    args = ap.parse_args()
    run_dir = LINE_DIR / "outfile" / args.batch / args.tag
    outputs = make_movies(run_dir, args.out_dir, preview=args.preview)
    for output in outputs:
        print(output)


if __name__ == "__main__":
    main()
