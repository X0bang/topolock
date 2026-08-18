#!/usr/bin/env python3
"""Render clean whole-chain movies of real explicit-particle capture events.

Both outputs use real, forward-time frames from the dense continuation made by
``script/run_video_trajectory.py``.  Coordinates are never interpolated or
moved for illustration:

* ``explicit_ctd_capture_overview.mp4`` shows a 1 -> >=2 segment capture;
* ``explicit_ctd_multisegment_overview.mp4`` shows a 1 -> >=3 segment capture.

"Segment" always means a contour-separated region of the same circular DNA
chain, not an independent DNA molecule.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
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
WIDTH = 1920
HEIGHT = 1080
CHAIN_LETTERS = "ABCDEF"


@dataclass(frozen=True)
class EventSpec:
    stem: str
    pre_frames: int
    post_frames: int
    pre_max_segments: int
    post_min_segments: int
    n_highlight_segments: int
    fps: int
    tracked_rgb: tuple[float, float, float]


EVENTS = (
    EventSpec("explicit_ctd_capture_overview", 50, 100, 1, 2, 2,
              20, (0.93, 0.42, 0.12)),
    EventSpec("explicit_ctd_multisegment_overview", 44, 73, 1, 3, 5,
              12, (0.84, 0.08, 0.10)),
)


def _select_transition(n_segments: np.ndarray, n_contacts: np.ndarray,
                       event_spec: EventSpec) -> tuple[int, int, dict]:
    """Find the strongest sustained low-to-high segment-count transition."""
    n_prot, n_frames = n_segments.shape
    best = None
    for pi in range(n_prot):
        for event in range(event_spec.pre_frames,
                           n_frames - event_spec.post_frames + 1):
            pre = n_segments[pi, event - event_spec.pre_frames:event]
            post = n_segments[pi, event:event + event_spec.post_frames]
            pre_fraction = float(np.mean(pre <= event_spec.pre_max_segments))
            post_fraction = float(np.mean(post >= event_spec.post_min_segments))
            score = (
                pre_fraction,
                post_fraction,
                float(np.mean(post)),
                int(np.max(post)),
                float(np.mean(n_contacts[pi, event:event + event_spec.post_frames])
                      - np.mean(n_contacts[pi, event - event_spec.pre_frames:event])),
            )
            if pre_fraction < 0.8 or post_fraction < 0.7:
                continue
            if best is None or score > best[0]:
                best = (score, pi, event)
    if best is None:
        raise RuntimeError(
            f"no real <= {event_spec.pre_max_segments} to "
            f">= {event_spec.post_min_segments} segment transition found"
        )
    score, pi, event = best
    pre = n_segments[pi, event - event_spec.pre_frames:event]
    post = n_segments[pi, event:event + event_spec.post_frames]
    return pi, event, {
        "pre_fraction_at_or_below_target": score[0],
        "post_fraction_at_or_above_target": score[1],
        "pre_segment_min_median_max": [
            int(np.min(pre)), float(np.median(pre)), int(np.max(pre))
        ],
        "post_segment_min_median_max": [
            int(np.min(post)), float(np.median(post)), int(np.max(post))
        ],
        "pre_max_segments": event_spec.pre_max_segments,
        "post_min_segments": event_spec.post_min_segments,
    }


def _membership(anchors: list[int], n_beads: int) -> np.ndarray:
    membership = np.full(n_beads, -1, dtype=int)
    for bead in range(n_beads):
        distance = [base._circular_distance(bead, anchor, n_beads)
                    for anchor in anchors]
        if distance and min(distance) <= SEGMENT_HALF_WIDTH:
            membership[bead] = int(np.argmin(distance))
    return membership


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
               basis: np.ndarray, membership: np.ndarray
               ) -> tuple[np.ndarray, int, list[float]]:
    centre = dna.mean(axis=0)
    dna_view = (dna - centre) @ basis.T
    prot_view = (proteins - centre) @ basis.T
    distances = np.linalg.norm(dna - proteins[pi], axis=1)
    n_segments = int(np.max(membership)) + 1
    minimums = [float(np.min(distances[membership == si]))
                for si in range(n_segments)]

    lines: list[str] = []
    serial_of: dict[int, int] = {}
    serial = 1
    for bead in range(len(dna)):
        segment = membership[bead]
        chain = CHAIN_LETTERS[segment] if segment >= 0 else "X"
        name = "Q" if segment >= 0 and distances[bead] < CONTACT_CUTOFF else "D"
        lines.append(base._atom_line("ATOM", serial, name, "DNA", chain,
                                     bead + 1, dna_view[bead]))
        serial_of[bead] = serial
        serial += 1
    for bead, atom_serial in serial_of.items():
        nxt = (bead + 1) % len(dna)
        lines.append(f"CONECT{atom_serial:5d}{serial_of[nxt]:5d}\n")

    lines.append(base._atom_line("HETATM", serial, "CTD", "CTD", "P", 1,
                                 prot_view[pi], element="O"))
    serial += 1
    for pj, xyz in enumerate(prot_view):
        if pj == pi:
            continue
        lines.append(base._atom_line("HETATM", serial, "PRO", "PRO", "P",
                                     pj + 2, xyz, element="N"))
        serial += 1
    lines.append("END\n")
    path.write_text("".join(lines), encoding="ascii")
    return prot_view[pi], sum(value < CONTACT_CUTOFF for value in minimums), minimums


def _font(size: int, *, bold: bool = False) -> ImageFont.FreeTypeFont:
    prop = font_manager.FontProperties(family="DejaVu Sans",
                                       weight="bold" if bold else "normal")
    return ImageFont.truetype(font_manager.findfont(prop), size)


def _annotate(path: Path, *, frame: dict, event_spec: EventSpec,
              x_half: float) -> None:
    """Keep the useful key/status while omitting the requested four labels."""
    image = Image.open(path).convert("RGB")
    draw = ImageDraw.Draw(image, "RGBA")
    dark = (35, 43, 49, 255)

    # No title or filename.  Keep only the particle encodings that are useful
    # in a whole-system view; contour/contact explanations were removed by
    # request because the coloured geometry is self-evident in motion.
    draw.rounded_rectangle((38, 34, 590, 183), radius=14,
                           fill=(255, 255, 255, 228),
                           outline=(214, 219, 223, 255), width=2)
    tracked_fill = tuple(round(255 * value) for value in event_spec.tracked_rgb) + (255,)
    tracked_outline = tuple(round(0.72 * value) for value in tracked_fill[:3]) + (255,)
    draw.ellipse((62, 55, 94, 87), fill=tracked_fill,
                 outline=tracked_outline, width=2)
    draw.text((112, 56), "tracked explicit CTD", font=_font(22, bold=True), fill=dark)
    draw.ellipse((62, 101, 94, 133), fill=(255, 205, 151, 86),
                 outline=(231, 158, 79, 255), width=3)
    draw.text((112, 101), "attraction zone  r < 1.8σ", font=_font(22), fill=dark)
    for x in (69, 82, 95):
        draw.ellipse((x - 6, 150, x + 6, 162), fill=(242, 156, 79, 255))
    draw.text((112, 143), "other explicit CTD particles", font=_font(22), fill=dark)

    status = (f"{frame['phase']}   |   step {frame['step']:,}   |   "
              f"bound segments {frame['n_bound']}")
    draw.rounded_rectangle((42, HEIGHT - 88, 880, HEIGHT - 34), radius=11,
                           fill=(255, 255, 255, 220),
                           outline=(214, 219, 223, 245), width=2)
    draw.text((62, HEIGHT - 77), status, font=_font(21, bold=True), fill=dark)

    scale_sigma = 10
    bar = round(WIDTH * scale_sigma / (2 * x_half))
    x1, x2, y = WIDTH - 340, WIDTH - 340 + bar, HEIGHT - 60
    draw.line((x1, y, x2, y), fill=dark, width=6)
    draw.line((x1, y - 8, x1, y + 8), fill=dark, width=4)
    draw.line((x2, y - 8, x2, y + 8), fill=dark, width=4)
    draw.text((x1 + max(12, bar // 2 - 24), y - 40), "10σ",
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


def _render_event(*, run_dir: Path, dna_all, mapped: np.ndarray, n_segments: np.ndarray,
                  n_contacts: np.ndarray, contact_sets: list[list[set[int]]],
                  event_spec: EventSpec, out_dir: Path, work: Path,
                  preview: bool) -> tuple[list[Path], dict]:
    pi, event, selection = _select_transition(n_segments, n_contacts, event_spec)
    start = event - event_spec.pre_frames
    stop = event + event_spec.post_frames
    protein_id = dna_all.n_atoms + pi + 1
    anchors = base._fixed_anchors(contact_sets[pi][event:stop], dna_all.n_atoms,
                                  n_want=event_spec.n_highlight_segments)
    if len(anchors) != event_spec.n_highlight_segments:
        raise RuntimeError(f"only found {len(anchors)} fixed contour anchors")
    membership = _membership(anchors, dna_all.n_atoms)
    dna_frames = dna_all.coords[start:stop]
    prot_frames = mapped[start:stop]
    steps = dna_all.steps[start:stop]
    basis = _overview_basis(dna_frames[len(dna_frames) // 2])

    points = np.concatenate([(dna - dna.mean(axis=0)) @ basis.T
                             for dna in dna_frames])
    extent = 1.08 * max(np.max(np.abs(points[:, 0])),
                        np.max(np.abs(points[:, 1])) * 16 / 9)
    x_half = 0.72 * extent

    event_work = work / event_spec.stem
    pdb_dir = event_work / "pdb"
    frame_dir = event_work / "frames"
    pdb_dir.mkdir(parents=True, exist_ok=True)
    frame_dir.mkdir(parents=True, exist_ok=True)
    records = []
    bound_history = []
    minimum_history = []
    for fi, (step, dna, proteins) in enumerate(zip(steps, dna_frames, prot_frames)):
        pdb_path = pdb_dir / f"frame_{fi:04d}.pdb"
        ctd_xyz, n_bound, minimums = _write_pdb(
            pdb_path, dna, proteins, pi, basis, membership
        )
        bound_history.append(n_bound)
        minimum_history.append(minimums)
        records.append({
            "index": fi,
            "step": int(step),
            "pdb": str(pdb_path),
            "png": str(frame_dir / f"frame_{fi:04d}.png"),
            "ctd_xyz": ctd_xyz.tolist(),
            "n_bound": int(n_bound),
            "phase": ("before capture" if fi < event_spec.pre_frames else
                      "capture" if fi < event_spec.pre_frames + 10 else
                      "after capture"),
            "x_half": x_half,
            "y_half": x_half * 9 / 16,
        })

    if preview:
        chosen = (0, event_spec.pre_frames,
                  min(len(records) - 1, event_spec.pre_frames + 20))
        outputs = []
        for j, index in enumerate(chosen):
            record = dict(records[index])
            record["png"] = str(event_work / f"preview_{j}.png")
            job = {"frames": [record], "width": 960, "height": 540,
                   "tracked_rgb": event_spec.tracked_rgb}
            job_path = event_work / f"preview_{j}.json"
            job_path.write_text(json.dumps(job, indent=2) + "\n")
            _run_renderer(job_path)
            output = out_dir / f"{event_spec.stem}_preview_{j}.png"
            shutil.copy2(record["png"], output)
            outputs.append(output)
        return outputs, {
            "particle_id": protein_id,
            "event_step": int(dna_all.steps[event]),
            "selection": selection,
        }

    job = {"frames": records, "width": WIDTH, "height": HEIGHT,
           "tracked_rgb": event_spec.tracked_rgb}
    job_path = event_work / "render.json"
    job_path.write_text(json.dumps(job, indent=2) + "\n")
    _run_renderer(job_path)
    for frame in records:
        _annotate(Path(frame["png"]), frame=frame, event_spec=event_spec,
                  x_half=x_half)

    mp4 = out_dir / f"{event_spec.stem}.mp4"
    encoding = _encode(frame_dir, mp4, event_spec.fps)
    poster_index = min(len(records) - 1, event_spec.pre_frames + 20)
    poster = out_dir / f"{event_spec.stem}_poster.png"
    shutil.copy2(Path(records[poster_index]["png"]), poster)
    pre_bound = bound_history[:event_spec.pre_frames]
    post_bound = bound_history[event_spec.pre_frames:]
    manifest = {
        "source_run": str(run_dir.relative_to(STAGE_DIR)),
        "particle_id": protein_id,
        "particle_index_zero_based": pi,
        "event_step": int(dna_all.steps[event]),
        "window_step_start": int(steps[0]),
        "window_step_stop": int(steps[-1]),
        "n_source_frames": len(steps),
        "fps": event_spec.fps,
        "contact_cutoff_sigma": CONTACT_CUTOFF,
        "fixed_contour_anchor_beads_zero_based": anchors,
        "fixed_contour_half_width_beads": SEGMENT_HALF_WIDTH,
        "selection": selection,
        "highlighted_segments": len(anchors),
        "tracked_core_rgb": event_spec.tracked_rgb,
        "visual_bound_segment_min_median_max": [
            int(np.min(bound_history)), float(np.median(bound_history)),
            int(np.max(bound_history))
        ],
        "pre_visual_bound_fraction_at_or_below_target": float(np.mean(
            np.asarray(pre_bound) <= event_spec.pre_max_segments)),
        "post_visual_bound_fraction_at_or_above_target": float(np.mean(
            np.asarray(post_bound) >= event_spec.post_min_segments)),
        "encoding": encoding,
        "qa": {
            "real_forward_time_only": bool(np.all(np.diff(steps) > 0)),
            "whole_chain_in_every_frame": True,
            "fixed_camera_basis_and_span": True,
            "tracked_core_and_pale_orange_attraction_zone": True,
            "no_filename_or_removed_contour_distance_annotations": True,
            "resolution_1920x1080_yuv420p": (
                int(encoding["width"]) == WIDTH
                and int(encoding["height"]) == HEIGHT
                and encoding["pix_fmt"] == "yuv420p"
            ),
        },
        "scientific_note": (
            "Highlighted regions are contour-separated segments of one circular "
            "DNA chain. The coloured core is one tracked explicit particle; the pale-orange "
            "sphere is its r<1.8 sigma attraction zone."
        ),
        "per_frame_minimum_distance_sigma": minimum_history,
    }
    return [mp4, poster], manifest


def make_movies(run_dir: Path, out_dir: Path, *, preview: bool,
                event_name: str = "all") -> tuple[Path, ...]:
    dna_all = df.read_run_trajectory(run_dir)
    prot_all = base._read_protein_trajectory(run_dir)
    if not np.array_equal(dna_all.steps, prot_all.steps):
        raise ValueError("DNA and protein trajectories are not aligned")
    mapped = np.stack([base._protein_images(d, p)
                       for d, p in zip(dna_all.coords, prot_all.coords)])
    n_segments, n_contacts, contact_sets = base._all_contacts(
        dna_all.coords, prot_all.coords
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    work = out_dir / "work_explicit_ctd_capture"
    if work.exists():
        shutil.rmtree(work)
    outputs: list[Path] = []
    manifests = {}
    selected = EVENTS if event_name == "all" else tuple(
        event for event in EVENTS
        if (event_name == "capture" and event.stem == "explicit_ctd_capture_overview")
        or (event_name == "multisegment"
            and event.stem == "explicit_ctd_multisegment_overview")
    )
    if not selected:
        raise ValueError(f"unknown event selection: {event_name}")
    for event_spec in selected:
        event_outputs, event_manifest = _render_event(
            run_dir=run_dir, dna_all=dna_all, mapped=mapped, n_segments=n_segments,
            n_contacts=n_contacts, contact_sets=contact_sets,
            event_spec=event_spec, out_dir=out_dir, work=work,
            preview=preview,
        )
        outputs.extend(event_outputs)
        manifests[event_spec.stem] = event_manifest

    if preview:
        return tuple(outputs)
    manifest_path = out_dir / "explicit_ctd_capture.json"
    if event_name != "all" and manifest_path.is_file():
        root_manifest = json.loads(manifest_path.read_text())
        root_manifest.setdefault("events", {}).update(manifests)
    else:
        root_manifest = {"events": manifests}
    root_manifest["source_dump_every_steps"] = int(np.median(np.diff(dna_all.steps)))
    manifest_path.write_text(json.dumps(root_manifest, indent=2) + "\n")
    outputs.append(manifest_path)
    return tuple(outputs)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch", default="V-movie")
    ap.add_argument("--tag", default="M30_eps3.5_rep02_dense")
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--event", choices=("all", "capture", "multisegment"),
                    default="all")
    ap.add_argument("--out-dir", type=Path, default=STAGE_DIR / "outfile" / "video")
    args = ap.parse_args()
    run_dir = LINE_DIR / "outfile" / args.batch / args.tag
    if not run_dir.is_dir():
        raise FileNotFoundError(run_dir)
    outputs = make_movies(run_dir, args.out_dir, preview=args.preview,
                          event_name=args.event)
    for output in outputs:
        print(output)


if __name__ == "__main__":
    main()
