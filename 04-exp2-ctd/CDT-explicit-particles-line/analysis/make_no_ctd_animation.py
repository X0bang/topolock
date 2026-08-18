#!/usr/bin/env python3
"""Render a whole-ring movie for the explicit-particle line's no-CTD control.

The script scans the existing ``ctrl_M0_eps3.5_rep*`` trajectories, keeps only
complete runs, and ranks their final 120-frame windows by Rg stability and by
proximity to the control ensemble's median Rg.  It then renders the selected
window in real forward time with one fixed camera basis and one fixed span.
Coordinates are translated to each frame's DNA centre of mass for camera
stabilisation, but are never interpolated, duplicated, or otherwise altered.
No new MD is run.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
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


WIDTH = 1920
HEIGHT = 1080
FPS = 12
WINDOW_FRAMES = 120
EXPECTED_BEADS = 1000
# PyMOL's orthographic ``zoom`` retains an internal ~17% pad.  A coordinate
# occupancy of 0.91 therefore gives a measured raster occupancy of ~0.75.
TARGET_UNION_OCCUPANCY = 0.91


@dataclass(frozen=True)
class Candidate:
    run_dir: Path
    trajectory: df.Trajectory
    start: int
    stop: int
    rg: np.ndarray
    mean: float
    std: float
    relative_drift: float
    complete: bool


def _radius_of_gyration(coords: np.ndarray) -> np.ndarray:
    centred = coords - coords.mean(axis=1, keepdims=True)
    return np.sqrt(np.mean(np.sum(centred * centred, axis=2), axis=1))


def _relative_linear_drift(values: np.ndarray) -> float:
    x = np.arange(len(values), dtype=float)
    fit = np.polyfit(x, values, 1)
    first, last = np.polyval(fit, [0, len(values) - 1])
    return float((last - first) / np.mean(values))


def _load_candidates(batch_dir: Path, window_frames: int) -> list[Candidate]:
    loaded: list[tuple[Path, df.Trajectory]] = []
    for run_dir in sorted(batch_dir.glob("ctrl_M0_eps3.5_rep*")):
        trajectory = df.read_run_trajectory(run_dir)
        if trajectory.n_atoms != EXPECTED_BEADS:
            raise RuntimeError(
                f"{run_dir.name}: expected {EXPECTED_BEADS} DNA beads and no CTD "
                f"particles, found {trajectory.n_atoms} atoms"
            )
        if len(trajectory.steps) < window_frames:
            continue
        if np.any(np.diff(trajectory.steps) <= 0):
            raise RuntimeError(f"{run_dir.name}: trajectory steps are not increasing")
        loaded.append((run_dir, trajectory))
    if not loaded:
        raise RuntimeError(f"no usable control trajectories under {batch_dir}")

    max_frames = max(len(trajectory.steps) for _, trajectory in loaded)
    max_last_step = max(int(trajectory.steps[-1]) for _, trajectory in loaded)
    candidates: list[Candidate] = []
    for run_dir, trajectory in loaded:
        start = len(trajectory.steps) - window_frames
        stop = len(trajectory.steps)
        rg = _radius_of_gyration(trajectory.coords[start:stop])
        candidates.append(Candidate(
            run_dir=run_dir,
            trajectory=trajectory,
            start=start,
            stop=stop,
            rg=rg,
            mean=float(np.mean(rg)),
            std=float(np.std(rg, ddof=1)),
            relative_drift=_relative_linear_drift(rg),
            complete=(len(trajectory.steps) == max_frames
                      and int(trajectory.steps[-1]) == max_last_step),
        ))
    return candidates


def _select_candidate(candidates: list[Candidate]) -> tuple[Candidate, list[dict]]:
    complete = [candidate for candidate in candidates if candidate.complete]
    if not complete:
        raise RuntimeError("no complete control trajectory")
    ensemble_median = float(np.median([candidate.mean for candidate in complete]))

    def score(candidate: Candidate) -> tuple[float, float, str]:
        coefficient_of_variation = candidate.std / candidate.mean
        median_distance = abs(candidate.mean - ensemble_median) / ensemble_median
        stability = coefficient_of_variation + abs(candidate.relative_drift)
        return stability + 0.25 * median_distance, median_distance, candidate.run_dir.name

    selected = min(complete, key=score)
    table = []
    for candidate in sorted(complete, key=score):
        table.append({
            "replica": candidate.run_dir.name,
            "n_frames_total": len(candidate.trajectory.steps),
            "late_window_rg_mean_sigma": candidate.mean,
            "late_window_rg_sd_sigma": candidate.std,
            "late_window_relative_linear_drift": candidate.relative_drift,
            "distance_from_ensemble_median_fraction":
                abs(candidate.mean - ensemble_median) / ensemble_median,
            "selection_score": score(candidate)[0],
        })
    return selected, table


def _camera_basis(coords: np.ndarray) -> np.ndarray:
    """Return a deterministic PCA basis computed once over the whole window."""
    centred = coords - coords.mean(axis=1, keepdims=True)
    covariance = np.cov(centred.reshape(-1, 3).T)
    values, vectors = np.linalg.eigh(covariance)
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


def _camera_span(coords: np.ndarray, basis: np.ndarray) -> tuple[float, float]:
    centred = coords - coords.mean(axis=1, keepdims=True)
    projected = centred @ basis.T
    x_extent = float(np.max(np.abs(projected[:, :, 0])))
    y_extent = float(np.max(np.abs(projected[:, :, 1])))
    # PyMOL is zoomed from the vertical bounds only (see renderer), so these
    # values map directly to horizontal/vertical viewport half-spans.  The
    # union of all 120 real frames therefore occupies about 75% in the raster
    # after PyMOL's internal pad, leaving room for the legend and status bar.
    x_half = max(x_extent, y_extent * WIDTH / HEIGHT) / TARGET_UNION_OCCUPANCY
    return x_half, x_half * HEIGHT / WIDTH


def _atom_line(serial: int, resi: int, xyz: np.ndarray) -> str:
    x, y, z = xyz
    return (f"ATOM  {serial:5d} D    DNA X{resi:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n")


def _write_pdb(path: Path, coords: np.ndarray, basis: np.ndarray) -> None:
    view = (coords - coords.mean(axis=0)) @ basis.T
    lines = [_atom_line(index + 1, index + 1, xyz)
             for index, xyz in enumerate(view)]
    for index in range(len(view)):
        lines.append(f"CONECT{index + 1:5d}{(index + 1) % len(view) + 1:5d}\n")
    lines.append("END\n")
    path.write_text("".join(lines), encoding="ascii")


def _font(size: int, *, bold: bool = False) -> ImageFont.FreeTypeFont:
    prop = font_manager.FontProperties(family="DejaVu Sans",
                                       weight="bold" if bold else "normal")
    return ImageFont.truetype(font_manager.findfont(prop), size)


def _annotate(path: Path, *, step: int, rg: float, x_half: float) -> None:
    image = Image.open(path).convert("RGB")
    draw = ImageDraw.Draw(image, "RGBA")
    dark = (35, 43, 49, 255)

    draw.rounded_rectangle((38, 34, 575, 137), radius=14,
                           fill=(255, 255, 255, 228),
                           outline=(214, 219, 223, 255), width=2)
    draw.line((65, 68, 102, 68), fill=(165, 174, 179, 255), width=7)
    draw.text((120, 54), "1000-bead DNA ring", font=_font(22, bold=True), fill=dark)
    draw.ellipse((65, 94, 93, 122), fill=(255, 255, 255, 255),
                 outline=(208, 76, 68, 255), width=3)
    draw.line((68, 118, 90, 97), fill=(208, 76, 68, 255), width=4)
    draw.text((120, 91), "no explicit CTD particles", font=_font(22), fill=dark)

    status = f"control   |   step {step:,}   |   Rg {rg:.1f}σ"
    draw.rounded_rectangle((42, HEIGHT - 88, 660, HEIGHT - 34), radius=11,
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
    renderer = SCRIPT.with_name("render_no_ctd_pymol.py")
    env = os.environ.copy()
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    env["PATH"] = os.defpath
    python = shutil.which("python3", path=os.defpath)
    if python is None:
        raise FileNotFoundError("system python3 not found on os.defpath")
    subprocess.run([python, str(renderer), str(job_path)], check=True, env=env)


def _executables() -> tuple[Path, Path]:
    ffmpeg = Path(sys.executable).parent / "ffmpeg"
    ffprobe = Path(sys.executable).parent / "ffprobe"
    if not ffmpeg.exists() or not ffprobe.exists():
        raise FileNotFoundError("ffmpeg/ffprobe not found beside analysis Python")
    return ffmpeg, ffprobe


def _encode(frame_dir: Path, output: Path, fps: int) -> dict:
    ffmpeg, ffprobe = _executables()
    subprocess.run([
        str(ffmpeg), "-y", "-loglevel", "error", "-framerate", str(fps),
        "-i", str(frame_dir / "frame_%04d.png"), "-c:v", "libx264",
        "-preset", "slow", "-crf", "17", "-pix_fmt", "yuv420p",
        "-movflags", "+faststart", str(output),
    ], check=True)
    probe = subprocess.run([
        str(ffprobe), "-v", "error", "-count_frames", "-select_streams", "v:0",
        "-show_entries",
        "stream=codec_name,width,height,r_frame_rate,pix_fmt,nb_read_frames,duration",
        "-of", "json", str(output),
    ], check=True, text=True, capture_output=True)
    stream = json.loads(probe.stdout)["streams"][0]
    decoded = subprocess.run([
        str(ffmpeg), "-v", "error", "-i", str(output), "-f", "null", "-",
    ], text=True, capture_output=True)
    if decoded.returncode != 0 or decoded.stderr.strip():
        raise RuntimeError(f"full decode failed: {decoded.stderr.strip()}")
    if int(stream["nb_read_frames"]) != len(list(frame_dir.glob("frame_*.png"))):
        raise RuntimeError("ffprobe frame count does not match rendered frames")
    stream["full_decode_returncode"] = decoded.returncode
    stream["full_decode_stderr"] = decoded.stderr.strip()
    return stream


def _relative(path: Path) -> str:
    return str(path.resolve().relative_to(PROJECT_ROOT))


def make_movie(*, preview: bool = False) -> dict:
    batch_dir = LINE_DIR / "outfile" / "B-transition"
    output_dir = STAGE_DIR / "outfile" / "video"
    output_dir.mkdir(parents=True, exist_ok=True)
    candidates = _load_candidates(batch_dir, WINDOW_FRAMES)
    selected, ranking = _select_candidate(candidates)

    coords = selected.trajectory.coords[selected.start:selected.stop]
    steps = selected.trajectory.steps[selected.start:selected.stop]
    basis = _camera_basis(coords)
    x_half, y_half = _camera_span(coords, basis)
    width, height = (960, 540) if preview else (WIDTH, HEIGHT)

    with tempfile.TemporaryDirectory(prefix="topolock_no_ctd_") as temporary:
        work = Path(temporary)
        frame_dir = work / "frames"
        pdb_dir = work / "pdb"
        frame_dir.mkdir()
        pdb_dir.mkdir()
        frames = []
        if preview:
            projected = (coords - coords.mean(axis=1, keepdims=True)) @ basis.T
            occupancy = np.maximum(
                np.max(np.abs(projected[:, :, 0]), axis=1) / x_half,
                np.max(np.abs(projected[:, :, 1]), axis=1) / y_half,
            )
            # Preview the frame that demonstrates the fixed camera's maximum
            # window-union occupancy; the production movie still uses all 120.
            source_indices = [int(np.argmax(occupancy))]
        else:
            source_indices = list(range(len(coords)))
        for output_index, source_index in enumerate(source_indices):
            coord = coords[source_index]
            step = steps[source_index]
            rg = selected.rg[source_index]
            pdb = pdb_dir / f"frame_{output_index:04d}.pdb"
            png = frame_dir / f"frame_{output_index:04d}.png"
            _write_pdb(pdb, coord, basis)
            frames.append({"pdb": str(pdb), "png": str(png),
                           "step": int(step), "rg_sigma": float(rg),
                           "x_half": x_half, "y_half": y_half})

        job = {"width": width, "height": height, "frames": frames}
        job_path = work / "render_job.json"
        job_path.write_text(json.dumps(job, indent=2), encoding="utf-8")
        _run_renderer(job_path)

        if preview:
            preview_path = Path(tempfile.gettempdir()) / "topolock_no_ctd_preview.png"
            shutil.copy2(frame_dir / "frame_0000.png", preview_path)
            print(preview_path)
            return {"preview": str(preview_path)}

        for frame, record in zip(frames, sorted(frame_dir.glob("frame_*.png"))):
            _annotate(record, step=frame["step"], rg=frame["rg_sigma"],
                      x_half=x_half)

        video_path = output_dir / "explicit_no_ctd_overview.mp4"
        poster_path = output_dir / "explicit_no_ctd_overview.png"
        manifest_path = output_dir / "explicit_no_ctd_overview.json"
        qa = _encode(frame_dir, video_path, FPS)
        shutil.copy2(frame_dir / f"frame_{len(frames) // 2:04d}.png", poster_path)

        source_files = df.run_parts(selected.run_dir, "traj.lammpstrj")
        manifest = {
            "description": "No-CTD control: complete 1000-bead DNA ring overview",
            "source_batch": _relative(batch_dir),
            "selected_replica": selected.run_dir.name,
            "source_trajectory_files": [_relative(path) for path in source_files],
            "selection": {
                "rule": ("complete trajectories only; final 120-frame window; minimise "
                         "Rg coefficient of variation + absolute relative linear drift + "
                         "0.25 x distance from the control-ensemble median Rg"),
                "candidate_ranking": ranking,
            },
            "window": {
                "frame_start_index": selected.start,
                "frame_stop_index_exclusive": selected.stop,
                "n_frames": len(frames),
                "step_start": int(steps[0]),
                "step_end": int(steps[-1]),
                "step_stride": int(np.median(np.diff(steps))),
                "fps": FPS,
                "duration_seconds": len(frames) / FPS,
                "real_forward_frames": True,
                "interpolation": False,
                "frame_duplication": False,
            },
            "system": {
                "dna_beads": int(selected.trajectory.n_atoms),
                "explicit_ctd_particles": 0,
                "atom_count_in_every_rendered_frame": EXPECTED_BEADS,
            },
            "rg_sigma": {
                "mean": selected.mean,
                "sd": selected.std,
                "min": float(np.min(selected.rg)),
                "max": float(np.max(selected.rg)),
                "relative_linear_drift": selected.relative_drift,
            },
            "camera": {
                "projection": "orthographic",
                "basis_fixed_for_all_frames": True,
                "span_fixed_for_all_frames": True,
                "basis_rows": basis.tolist(),
                "x_half_sigma": x_half,
                "y_half_sigma": y_half,
                "target_window_union_occupancy_fraction": TARGET_UNION_OCCUPANCY,
                "per_frame_translation": "DNA centre of mass to origin",
            },
            "outputs": {
                "video": _relative(video_path),
                "poster": _relative(poster_path),
                "manifest": _relative(manifest_path),
            },
            "qa": qa,
        }
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n",
                                 encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true",
                        help="render a temporary 960x540 middle-frame preview only")
    args = parser.parse_args()
    manifest = make_movie(preview=args.preview)
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
