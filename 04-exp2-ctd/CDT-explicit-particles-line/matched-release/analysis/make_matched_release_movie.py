#!/usr/bin/env python3
"""Create a fixed-scale, three-panel movie of the N_prot=30 matched release."""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib.font_manager as font_manager
import numpy as np
from PIL import Image, ImageDraw, ImageFont


SCRIPT = Path(__file__).resolve()
MATCH_DIR = SCRIPT.parents[1]
LINE_DIR = SCRIPT.parents[2]
STAGE_DIR = SCRIPT.parents[3]
PROJECT_ROOT = SCRIPT.parents[4]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

from topolock import datafile as df  # noqa: E402


BRANCHES = ("retain", "binding_off", "remove")
LABELS = {
    "retain": "retain   |   attraction ON",
    "binding_off": "binding-off   |   WCA only",
    "remove": "remove   |   0 particles",
}
WIDTH, HEIGHT, FPS = 1920, 1080, 10
PANEL_SIZE, PANEL_TOP = WIDTH // 3, 170
FRAME_STRIDE = 10


def _match_out() -> Path:
    override = os.environ.get("TOPOLOCK_OUT") or os.environ.get("TOPOLOCK_RUNS")
    if not override:
        return MATCH_DIR / "outfile"
    return (Path(override).expanduser().resolve() / STAGE_DIR.name / LINE_DIR.name /
            MATCH_DIR.name)


def _read_named(run_dir: Path, base: str) -> df.Trajectory:
    parts = df.run_parts(run_dir, base)
    blocks = []
    for path in parts:
        trajectory = df.read_dump(path)
        start = int(trajectory.steps[0])
        blocks = [(s[s < start], t[s < start], c[s < start]) for s, t, c in blocks]
        blocks.append((trajectory.steps, trajectory.types, trajectory.coords))
    if not blocks:
        raise FileNotFoundError(f"{run_dir}: no {base}")
    return df.Trajectory(*(np.concatenate(items) for items in zip(*blocks)))


def _box_lengths(run_dir: Path) -> np.ndarray:
    """Read the periodic box from the first DNA dump part."""
    path = df.run_parts(run_dir, df.TRAJ_FILE)[0]
    with path.open(encoding="utf-8") as handle:
        while True:
            line = handle.readline()
            if not line:
                raise ValueError(f"{path}: missing BOX BOUNDS")
            if line.startswith("ITEM: BOX BOUNDS"):
                bounds = [tuple(map(float, handle.readline().split()[:2])) for _ in range(3)]
                return np.array([hi - lo for lo, hi in bounds], dtype=float)


def _basis(initial: np.ndarray) -> np.ndarray:
    centred = initial - initial.mean(axis=0)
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


def _project(coords: np.ndarray, basis: np.ndarray) -> np.ndarray:
    return (coords - coords.mean(axis=1, keepdims=True)) @ basis.T


def _atom(serial: int, atom: str, resn: str, chain: str, resi: int,
          xyz: np.ndarray, element: str) -> str:
    x, y, z = xyz
    return (f"ATOM  {serial:5d} {atom:<4s} {resn:>3s} {chain}{resi:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}\n")


def _write_pdb(path: Path, dna: np.ndarray, proteins: np.ndarray | None,
               *, retain_halos: bool) -> None:
    lines = []
    serial = 1
    for index, xyz in enumerate(dna):
        lines.append(_atom(serial, "D", "DNA", "D", index + 1, xyz, "C"))
        serial += 1
    for index in range(len(dna)):
        lines.append(f"CONECT{index + 1:5d}{(index + 1) % len(dna) + 1:5d}\n")
    if proteins is not None:
        for index, xyz in enumerate(proteins):
            lines.append(_atom(serial, "P", "PRT", "P", index + 1, xyz, "O"))
            serial += 1
        if retain_halos:
            for index, xyz in enumerate(proteins):
                lines.append(_atom(serial, "H", "HAL", "H", index + 1, xyz, "O"))
                serial += 1
    lines.append("END\n")
    path.write_text("".join(lines), encoding="ascii")


def _font(size: int, *, bold: bool = False) -> ImageFont.FreeTypeFont:
    prop = font_manager.FontProperties(family="DejaVu Sans",
                                       weight="bold" if bold else "normal")
    return ImageFont.truetype(font_manager.findfont(prop), size)


def _compose(path: Path, panels: dict[str, Path]) -> None:
    image = Image.new("RGB", (WIDTH, HEIGHT), "white")
    for index, branch in enumerate(BRANCHES):
        panel = Image.open(panels[branch]).convert("RGB")
        image.paste(panel, (index * PANEL_SIZE, PANEL_TOP))
    image.save(path, quality=95)


def _annotate(path: Path, *, step: int, start_step: int, metrics: dict,
              panel_half: float) -> None:
    image = Image.open(path).convert("RGB")
    draw = ImageDraw.Draw(image, "RGBA")
    dark = (35, 43, 49, 255)
    panel_width = WIDTH // 3
    for boundary in (panel_width, 2 * panel_width):
        draw.line((boundary, 25, boundary, HEIGHT - 25), fill=(215, 220, 223, 230), width=2)
    for index, branch in enumerate(BRANCHES):
        left = index * panel_width
        draw.rounded_rectangle((left + 28, 26, left + panel_width - 28, 84), radius=12,
                               fill=(255, 255, 255, 225),
                               outline=(208, 214, 218, 245), width=2)
        draw.text((left + 48, 40), LABELS[branch], font=_font(23, bold=True), fill=dark)
        item = metrics[(branch, step)]
        status = (f"elapsed {step - start_step:,}   |   Rg {item['rg_sigma']:.1f}σ"
                  f"   |   contacts {item['contacts']}")
        draw.rounded_rectangle((left + 28, HEIGHT - 82, left + panel_width - 28,
                                HEIGHT - 26), radius=11, fill=(255, 255, 255, 225),
                               outline=(208, 214, 218, 245), width=2)
        draw.text((left + 46, HEIGHT - 70), status, font=_font(18, bold=True), fill=dark)
    scale_pixels = round(PANEL_SIZE * 10.0 / (2.0 * panel_half))
    x2, y = WIDTH - 44, HEIGHT - 112
    x1 = x2 - scale_pixels
    draw.line((x1, y, x2, y), fill=dark, width=5)
    draw.line((x1, y - 7, x1, y + 7), fill=dark, width=3)
    draw.line((x2, y - 7, x2, y + 7), fill=dark, width=3)
    draw.text((x1 + max(4, scale_pixels // 2 - 20), y - 36), "10σ",
              font=_font(19, bold=True), fill=dark)
    image.save(path, quality=95)


def _renderer(job_path: Path) -> None:
    renderer = SCRIPT.with_name("render_matched_release_pymol.py")
    env = os.environ.copy()
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    env["PATH"] = os.defpath
    python = shutil.which("python3", path=os.defpath)
    if python is None:
        raise FileNotFoundError("system python3 not found")
    subprocess.run([python, str(renderer), str(job_path)], check=True, env=env)


def _media_tools() -> tuple[Path, Path]:
    ffmpeg = Path(sys.executable).parent / "ffmpeg"
    ffprobe = Path(sys.executable).parent / "ffprobe"
    if not ffmpeg.exists() or not ffprobe.exists():
        raise FileNotFoundError("ffmpeg/ffprobe not found beside analysis Python")
    return ffmpeg, ffprobe


def make_movie(batch: str) -> dict:
    batch_dir = _match_out() / batch
    dna = {branch: df.read_run_trajectory(batch_dir / branch) for branch in BRANCHES}
    proteins = {
        branch: _read_named(batch_dir / branch, "traj_prot.lammpstrj")
        for branch in ("retain", "binding_off")
    }
    steps = dna["retain"].steps
    for branch in BRANCHES:
        if not np.array_equal(dna[branch].steps, steps):
            raise ValueError(f"{branch}: mismatched DNA time grid")
    indices = np.arange(0, len(steps), FRAME_STRIDE)
    if indices[-1] != len(steps) - 1:
        indices = np.append(indices, len(steps) - 1)
    basis = _basis(dna["retain"].coords[0])
    projected_dna = {
        branch: _project(dna[branch].coords[indices], basis) for branch in BRANCHES
    }
    projected_protein = {}
    for branch in ("retain", "binding_off"):
        centre = dna[branch].coords[indices].mean(axis=1, keepdims=True)
        delta = proteins[branch].coords[indices] - centre
        box = _box_lengths(batch_dir / branch)
        delta -= np.round(delta / box[None, None, :]) * box[None, None, :]
        projected_protein[branch] = delta @ basis.T

    x_extent = max(float(np.max(np.abs(coords[:, :, 0])))
                   for coords in projected_dna.values())
    y_extent = max(float(np.max(np.abs(coords[:, :, 1])))
                   for coords in projected_dna.values())
    panel_half = 1.08 * max(x_extent, y_extent)

    metrics = {}
    with (batch_dir / "matched_release.tsv").open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            metrics[(row["branch"], int(row["step"]))] = {
                "rg_sigma": float(row["rg_sigma"]),
                "contacts": int(row["contacts"]),
            }

    output_dir = STAGE_DIR / "outfile" / "video"
    output_dir.mkdir(parents=True, exist_ok=True)
    video = output_dir / "matched_release_N30_overview.mp4"
    poster = output_dir / "matched_release_N30_overview_poster.png"
    manifest_path = output_dir / "matched_release_N30_overview.json"

    with tempfile.TemporaryDirectory(prefix="topolock_matched_release_") as temporary:
        work = Path(temporary)
        frame_dir, panel_dir, pdb_dir = work / "frames", work / "panels", work / "pdb"
        frame_dir.mkdir()
        panel_dir.mkdir()
        pdb_dir.mkdir()
        frames = []
        for output_index, source_index in enumerate(indices):
            pdbs = {}
            panels = {}
            for branch in BRANCHES:
                shifted_protein = None
                if branch != "remove":
                    shifted_protein = projected_protein[branch][output_index].copy()
                pdb = pdb_dir / f"{branch}_{output_index:04d}.pdb"
                _write_pdb(pdb, projected_dna[branch][output_index], shifted_protein,
                           retain_halos=branch == "retain")
                pdbs[branch] = str(pdb)
                panels[branch] = str(panel_dir / f"{branch}_{output_index:04d}.png")
            frames.append({
                "pdbs": pdbs,
                "panels": panels,
                "png": str(frame_dir / f"frame_{output_index:04d}.png"),
                "step": int(steps[source_index]),
                "source_index": int(source_index),
            })
        job = {"width": PANEL_SIZE, "height": PANEL_SIZE, "panel_half": panel_half,
               "frames": frames}
        job_path = work / "render_job.json"
        job_path.write_text(json.dumps(job, indent=2), encoding="utf-8")
        _renderer(job_path)
        for frame in frames:
            _compose(Path(frame["png"]), {
                branch: Path(frame["panels"][branch]) for branch in BRANCHES
            })
            _annotate(Path(frame["png"]), step=frame["step"],
                      start_step=int(steps[0]), metrics=metrics,
                      panel_half=panel_half)

        ffmpeg, ffprobe = _media_tools()
        subprocess.run([
            str(ffmpeg), "-y", "-loglevel", "error", "-framerate", str(FPS),
            "-i", str(frame_dir / "frame_%04d.png"), "-c:v", "libx264",
            "-preset", "slow", "-crf", "17", "-pix_fmt", "yuv420p",
            "-movflags", "+faststart", str(video),
        ], check=True)
        shutil.copy2(frame_dir / f"frame_{len(frames) // 2:04d}.png", poster)
        probe = subprocess.run([
            str(ffprobe), "-v", "error", "-count_frames", "-select_streams", "v:0",
            "-show_entries", "stream=codec_name,width,height,pix_fmt,r_frame_rate,"
            "nb_read_frames,duration", "-of", "json", str(video),
        ], check=True, text=True, capture_output=True)
        qa = json.loads(probe.stdout)["streams"][0]
        decode = subprocess.run([
            str(ffmpeg), "-v", "error", "-i", str(video), "-f", "null", "-",
        ], text=True, capture_output=True)
        if decode.returncode or decode.stderr.strip():
            raise RuntimeError(f"full decode failed: {decode.stderr.strip()}")
        if int(qa["nb_read_frames"]) != len(frames):
            raise RuntimeError("encoded frame count mismatch")

    manifest = {
        "description": "N_prot=30 matched release, fixed-scale three-panel overview",
        "batch": batch,
        "branches": list(BRANCHES),
        "source_frames_total": len(steps),
        "rendered_source_indices": indices.tolist(),
        "rendered_steps": [int(steps[index]) for index in indices],
        "real_source_frames": True,
        "interpolation": False,
        "frame_duplication": False,
        "fps": FPS,
        "duration_seconds": len(indices) / FPS,
        "camera": {"basis_fixed": True, "span_fixed": True,
                   "basis_rows": basis.tolist(), "panel_half_sigma": panel_half,
                   "periodic_protein_images": "nearest to per-frame DNA centre"},
        "visual_encoding": {
            "DNA": "grey",
            "explicit_CTD_cores": "red",
            "attraction_range": "light orange, retain panel only",
        },
        "outputs": {"video": video.name, "poster": poster.name},
        "qa": {**qa, "full_decode_returncode": decode.returncode},
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", default="MR30-rep04")
    args = parser.parse_args()
    print(json.dumps(make_movie(args.batch), indent=2))


if __name__ == "__main__":
    main()
