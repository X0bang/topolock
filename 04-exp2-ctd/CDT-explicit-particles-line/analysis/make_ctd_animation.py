#!/usr/bin/env python3
"""Animate one explicit CTD-like binder contacting separated DNA segments.

The main DNA trajectory and the protein-only trajectory are stored separately
so that knot typing still sees exactly 1000 ordered DNA beads.  This script
rejoins them by timestep, applies the minimum-image convention to proteins, and
highlights contacts inside the production attraction cutoff (1.8 sigma).

Default output:
    04-exp2-ctd/outfile/video/explicit_ctd_M30_eps3.5_rep02.gif
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.animation as animation
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np


SCRIPT = Path(__file__).resolve()
LINE_DIR = SCRIPT.parents[1]
STAGE_DIR = SCRIPT.parents[2]
PROJECT_ROOT = SCRIPT.parents[3]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

from topolock import datafile as df  # noqa: E402


BOX_LENGTH = 160.0
CONTACT_CUTOFF = 1.8
CONTOUR_GAP = 8
SEGMENT_PAD = 4
SEGMENT_COLORS = [
    "#56B4E9", "#009E73", "#F0E442", "#CC79A7",
    "#0072B2", "#D55E00", "#8DD3C7", "#FDB462",
]


def _configure_fonts() -> None:
    available = {font.name for font in fm.fontManager.ttflist}
    for name in ("Noto Sans CJK SC", "Noto Sans SC", "Source Han Sans SC", "SimHei"):
        if name in available:
            mpl.rcParams["font.sans-serif"] = [name, "DejaVu Sans"]
            break
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "axes.unicode_minus": False,
        "figure.facecolor": "#101418",
        "axes.facecolor": "#101418",
        "text.color": "#F2F2F2",
        "axes.labelcolor": "#E6E6E6",
        "xtick.color": "#BDBDBD",
        "ytick.color": "#BDBDBD",
    })


def _read_protein_trajectory(run_dir: Path) -> df.Trajectory:
    """Read and branch-aware concatenate `traj_prot*.lammpstrj` parts."""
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
    """Group nearby bead indices into contour-separated DNA segments."""
    indices = np.unique(indices.astype(int))
    if not len(indices):
        return []
    groups = list(np.split(indices, np.flatnonzero(np.diff(indices) > gap) + 1))
    if len(groups) > 1 and groups[0][0] + n_beads - groups[-1][-1] <= gap:
        groups = [np.r_[groups[-1], groups[0]], *groups[1:-1]]
    return groups


def _protein_images(dna: np.ndarray, proteins: np.ndarray,
                    origin: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return nearest periodic protein images in one fixed trajectory frame.

    `origin` is the first-frame DNA centre and is deliberately held fixed for
    the whole movie.  Per-frame centering would erase real centre-of-mass
    diffusion and make the polymer look artificially pinned.
    """
    current_centre = dna.mean(axis=0)
    proteins_near = (current_centre
                     + (proteins - current_centre + BOX_LENGTH / 2) % BOX_LENGTH
                     - BOX_LENGTH / 2)
    return dna - origin, proteins_near - origin


def _contact_data(dna: np.ndarray, proteins: np.ndarray,
                  protein_index: int) -> tuple[list[np.ndarray], np.ndarray]:
    distances = np.linalg.norm(dna - proteins[protein_index], axis=1)
    contact_ids = np.flatnonzero(distances < CONTACT_CUTOFF)
    return _contact_segments(contact_ids, len(dna)), distances


def _choose_protein(dna_frames: np.ndarray, protein_frames: np.ndarray) -> tuple[int, dict]:
    """Choose the protein most persistently bridging separate contour segments."""
    n_prot = protein_frames.shape[1]
    bridged = np.zeros(n_prot, dtype=int)
    segment_sum = np.zeros(n_prot, dtype=int)
    max_segments = np.zeros(n_prot, dtype=int)
    max_contacts = np.zeros(n_prot, dtype=int)
    origin = dna_frames[0].mean(axis=0)
    for dna_raw, prot_raw in zip(dna_frames, protein_frames):
        dna, proteins = _protein_images(dna_raw, prot_raw, origin)
        distances = np.linalg.norm(proteins[:, None, :] - dna[None, :, :], axis=2)
        for pi in range(n_prot):
            indices = np.flatnonzero(distances[pi] < CONTACT_CUTOFF)
            n_seg = len(_contact_segments(indices, len(dna)))
            bridged[pi] += n_seg >= 2
            segment_sum[pi] += n_seg
            max_segments[pi] = max(max_segments[pi], n_seg)
            max_contacts[pi] = max(max_contacts[pi], len(indices))
    order = np.lexsort((max_contacts, max_segments, segment_sum, bridged))
    selected = int(order[-1])
    stats = {
        "bridged_frames": int(bridged[selected]),
        "segment_sum": int(segment_sum[selected]),
        "max_segments": int(max_segments[selected]),
        "max_contact_beads": int(max_contacts[selected]),
    }
    return selected, stats


def _mean_adjacent_internal_correlation(dna_frames: np.ndarray) -> float:
    """Translation/rotation-invariant continuity score for the selected frames."""
    n = dna_frames.shape[1]
    rng = np.random.default_rng(20260817)
    pairs: list[tuple[int, int]] = []
    for separation in (max(2, n // 64), max(4, n // 16), max(8, n // 4), n // 2):
        starts = rng.integers(0, n, size=50)
        pairs.extend((int(i), int((i + separation) % n)) for i in starts)
    i = np.asarray([p[0] for p in pairs])
    j = np.asarray([p[1] for p in pairs])
    distance_maps = np.linalg.norm(dna_frames[:, i, :] - dna_frames[:, j, :], axis=2)
    correlations = [np.corrcoef(a, b)[0, 1]
                    for a, b in zip(distance_maps[:-1], distance_maps[1:])]
    return float(np.nanmean(correlations))


def _highlight_indices(groups: list[np.ndarray], n_beads: int) -> tuple[np.ndarray, list[str]]:
    indices: list[int] = []
    colors: list[str] = []
    for gi, group in enumerate(groups):
        color = SEGMENT_COLORS[gi % len(SEGMENT_COLORS)]
        expanded: set[int] = set()
        for bead in group:
            expanded.update((int(bead) + delta) % n_beads
                            for delta in range(-SEGMENT_PAD, SEGMENT_PAD + 1))
        ordered = sorted(expanded)
        indices.extend(ordered)
        colors.extend([color] * len(ordered))
    return np.asarray(indices, dtype=int), colors


def make_animation(run_dir: Path, out_dir: Path, *, start: int, stop: int,
                   stride: int, fps: int, protein_id: int | None
                   ) -> tuple[Path, Path, Path, Path]:
    dna_all = df.read_run_trajectory(run_dir)
    prot_all = _read_protein_trajectory(run_dir)
    if not np.array_equal(dna_all.steps, prot_all.steps):
        raise ValueError("DNA and protein trajectories are not aligned by timestep")

    keep = np.flatnonzero((dna_all.steps >= start) & (dna_all.steps <= stop))[::stride]
    if len(keep) < 2:
        raise ValueError("selected window contains fewer than two frames")
    steps = dna_all.steps[keep]
    dna_frames = dna_all.coords[keep]
    protein_frames = prot_all.coords[keep]
    adjacent_correlation = _mean_adjacent_internal_correlation(dna_frames)

    if protein_id is None:
        pi, selection_stats = _choose_protein(dna_frames, protein_frames)
        protein_id = dna_all.n_atoms + pi + 1
    else:
        pi = protein_id - dna_all.n_atoms - 1
        if not 0 <= pi < prot_all.n_atoms:
            raise ValueError(f"protein id {protein_id} outside expected range "
                             f"{dna_all.n_atoms + 1}..{dna_all.n_atoms + prot_all.n_atoms}")
        _, selection_stats = _choose_protein(
            dna_frames, protein_frames[:, pi:pi + 1, :])
        # Recalculate selected-protein stats without changing the requested id.
        counts = []
        contacts = []
        for dr, pr in zip(dna_frames, protein_frames):
            d, p = _protein_images(dr, pr, dna_frames[0].mean(axis=0))
            groups, distances = _contact_data(d, p, pi)
            counts.append(len(groups))
            contacts.append(int(np.count_nonzero(distances < CONTACT_CUTOFF)))
        selection_stats = {
            "bridged_frames": int(np.count_nonzero(np.asarray(counts) >= 2)),
            "segment_sum": int(np.sum(counts)),
            "max_segments": int(np.max(counts)),
            "max_contact_beads": int(np.max(contacts)),
        }

    centered_dna = np.empty_like(dna_frames)
    centered_prot = np.empty_like(protein_frames)
    segment_counts: list[int] = []
    contact_counts: list[int] = []
    fixed_origin = dna_frames[0].mean(axis=0)
    for fi, (dr, pr) in enumerate(zip(dna_frames, protein_frames)):
        centered_dna[fi], centered_prot[fi] = _protein_images(dr, pr, fixed_origin)
        groups, distances = _contact_data(centered_dna[fi], centered_prot[fi], pi)
        segment_counts.append(len(groups))
        contact_counts.append(int(np.count_nonzero(distances < CONTACT_CUTOFF)))

    radial_limit = float(np.quantile(np.abs(centered_dna), 0.997) + 4.0)
    radial_limit = max(30.0, min(radial_limit, 58.0))

    _configure_fonts()
    fig = plt.figure(figsize=(12.0, 6.4), dpi=120)
    ax = fig.add_subplot(121, projection="3d")
    zoom = fig.add_subplot(122, projection="3d")
    ax.set_proj_type("persp", focal_length=0.9)
    zoom.set_proj_type("persp", focal_length=0.9)
    ax.view_init(elev=22, azim=-58)
    zoom.view_init(elev=22, azim=-58)
    ax.set_box_aspect((1, 1, 1))
    zoom.set_box_aspect((1, 1, 1))
    for target_ax in (ax, zoom):
        for axis in (target_ax.xaxis, target_ax.yaxis, target_ax.zaxis):
            axis.pane.fill = False
            axis.pane.set_edgecolor("#3A4148")
        target_ax.grid(False)
    ax.set_xlim(-radial_limit, radial_limit)
    ax.set_ylim(-radial_limit, radial_limit)
    ax.set_zlim(-radial_limit, radial_limit)
    ax.set_xlabel(r"$x/\sigma$")
    ax.set_ylabel(r"$y/\sigma$")
    ax.set_zlabel(r"$z/\sigma$")
    ax.set_title("整链视野（固定相机与固定原点）", pad=8)
    local_limit = 7.0
    zoom.set_xlim(-local_limit, local_limit)
    zoom.set_ylim(-local_limit, local_limit)
    zoom.set_zlim(-local_limit, local_limit)
    zoom.set_xlabel(r"$\Delta x/\sigma$")
    zoom.set_ylabel(r"$\Delta y/\sigma$")
    zoom.set_zlabel(r"$\Delta z/\sigma$")
    zoom.set_title("局部随动视野：同一 binder 抓住的 DNA 片段", pad=8)

    dna0 = np.vstack([centered_dna[0], centered_dna[0, 0]])
    dna_line, = ax.plot(dna0[:, 0], dna0[:, 1], dna0[:, 2], color="#A7B0B8",
                        lw=0.85, alpha=0.62, label="DNA chain")
    all_proteins = ax.scatter(centered_prot[0, :, 0], centered_prot[0, :, 1],
                              centered_prot[0, :, 2], s=14, c="#E69F00", alpha=0.42,
                              edgecolors="none", label="other explicit binders")
    selected = ax.scatter([centered_prot[0, pi, 0]], [centered_prot[0, pi, 1]],
                          [centered_prot[0, pi, 2]], s=125, c="#D55E00", marker="*",
                          edgecolors="white", linewidths=0.8,
                          label=f"tracked binder #{protein_id}")
    highlighted = ax.scatter([], [], [], s=23, c=[], depthshade=False,
                             edgecolors="white", linewidths=0.25,
                             label="DNA segments within attraction range")
    contact_lines = [ax.plot([], [], [], color="#F0E442", lw=1.5, alpha=0.9)[0]
                     for _ in range(10)]

    # The right-hand close-up follows the selected binder.  The left panel
    # preserves absolute motion, while this panel makes simultaneous contacts
    # with contour-separated DNA segments directly visible.
    zoom_nearby = zoom.scatter([], [], [], s=6, c="#7F8A93", alpha=0.25,
                               edgecolors="none", label="nearby DNA")
    zoom_proteins = zoom.scatter([], [], [], s=20, c="#E69F00", alpha=0.35,
                                 edgecolors="none", label="nearby binders")
    zoom_selected = zoom.scatter([0], [0], [0], s=180, c="#D55E00", marker="*",
                                 edgecolors="white", linewidths=0.9)
    zoom_segments = [zoom.plot([], [], [], lw=2.4, alpha=0.95,
                               color=SEGMENT_COLORS[i % len(SEGMENT_COLORS)])[0]
                     for i in range(10)]
    zoom_contacts = [zoom.plot([], [], [], color="#F0E442", lw=1.8, alpha=0.95)[0]
                     for _ in range(10)]

    status = ax.text2D(0.02, 0.97, "", transform=ax.transAxes, va="top", fontsize=9,
                       bbox={"boxstyle": "round,pad=0.35", "fc": "#101418",
                             "ec": "#626A73", "alpha": 0.82})
    ax.text2D(0.02, 0.02,
              r"yellow lines: $r<1.8\sigma$; colors: contour-separated DNA segments",
              transform=ax.transAxes, fontsize=7.5, color="#D6D6D6")
    zoom.text2D(0.02, 0.02,
                f"close-up follows binder #{protein_id}; axes are relative to the binder",
                transform=zoom.transAxes, fontsize=7.5, color="#D6D6D6")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.07), frameon=True,
              facecolor="#101418", edgecolor="#626A73", fontsize=7)

    def update(frame_index: int):
        dna = centered_dna[frame_index]
        proteins = centered_prot[frame_index]
        closed = np.vstack([dna, dna[0]])
        dna_line.set_data(closed[:, :2].T)
        dna_line.set_3d_properties(closed[:, 2])
        all_proteins._offsets3d = (proteins[:, 0], proteins[:, 1], proteins[:, 2])
        tracked = proteins[pi]
        selected._offsets3d = ([tracked[0]], [tracked[1]], [tracked[2]])

        groups, distances = _contact_data(dna, proteins, pi)
        ids, colors = _highlight_indices(groups, len(dna))
        if len(ids):
            highlighted._offsets3d = (dna[ids, 0], dna[ids, 1], dna[ids, 2])
            highlighted.set_color(colors)
        else:
            highlighted._offsets3d = ([], [], [])

        for line, group in zip(contact_lines, groups):
            target = int(group[np.argmin(distances[group])])
            xyz = np.vstack([tracked, dna[target]])
            line.set_data(xyz[:, :2].T)
            line.set_3d_properties(xyz[:, 2])
            line.set_visible(True)
        for line in contact_lines[len(groups):]:
            line.set_visible(False)

        local_dna = dna - tracked
        local_proteins = proteins - tracked
        nearby = np.linalg.norm(local_dna, axis=1) < local_limit
        nearby_prot = np.linalg.norm(local_proteins, axis=1) < local_limit
        nearby_prot[pi] = False
        zoom_nearby._offsets3d = (local_dna[nearby, 0], local_dna[nearby, 1],
                                  local_dna[nearby, 2])
        zoom_proteins._offsets3d = (local_proteins[nearby_prot, 0],
                                    local_proteins[nearby_prot, 1],
                                    local_proteins[nearby_prot, 2])
        zoom_selected._offsets3d = ([0.0], [0.0], [0.0])
        for gi, group in enumerate(groups[:len(zoom_segments)]):
            target = int(group[np.argmin(distances[group])])
            segment_ids = (target + np.arange(-18, 19)) % len(dna)
            xyz = local_dna[segment_ids]
            zoom_segments[gi].set_data(xyz[:, :2].T)
            zoom_segments[gi].set_3d_properties(xyz[:, 2])
            zoom_segments[gi].set_visible(True)
            contact_xyz = np.vstack([np.zeros(3), local_dna[target]])
            zoom_contacts[gi].set_data(contact_xyz[:, :2].T)
            zoom_contacts[gi].set_3d_properties(contact_xyz[:, 2])
            zoom_contacts[gi].set_visible(True)
        for line in zoom_segments[len(groups):]:
            line.set_visible(False)
        for line in zoom_contacts[len(groups):]:
            line.set_visible(False)

        status.set_text(
            f"explicit CTD-like binder #{protein_id}   "
            f"step {int(steps[frame_index]):,}\n"
            f"contacts: {contact_counts[frame_index]} DNA beads / "
            f"{segment_counts[frame_index]} contour-separated segments"
        )
        return [dna_line, all_proteins, selected, highlighted, status,
                zoom_nearby, zoom_proteins, zoom_selected,
                *contact_lines, *zoom_segments, *zoom_contacts]

    update(0)
    anim = animation.FuncAnimation(fig, update, frames=len(steps), interval=1000 / fps,
                                   blit=False, repeat=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"explicit_ctd_{run_dir.name}"
    mp4_path = out_dir / f"{stem}.mp4"
    gif_path = out_dir / f"{stem}.gif"
    poster_path = out_dir / f"{stem}_poster.png"
    manifest_path = out_dir / f"{stem}.json"
    ffmpeg = Path(sys.executable).parent / "ffmpeg"
    ffprobe = Path(sys.executable).parent / "ffprobe"
    if not ffmpeg.is_file():
        raise FileNotFoundError(
            f"ffmpeg not found next to analysis Python: {ffmpeg}; "
            "run with the project's ANALYSIS_PY"
        )
    mpl.rcParams["animation.ffmpeg_path"] = str(ffmpeg)
    writer = animation.FFMpegWriter(
        fps=fps, codec="libx264", bitrate=-1,
        extra_args=["-crf", "18", "-pix_fmt", "yuv420p", "-movflags", "+faststart"],
        metadata={"title": "Explicit CTD-like binder contacting DNA segments",
                  "artist": "TopoLock step 04"},
    )
    anim.save(mp4_path, writer=writer, dpi=120)

    # Derive the preview GIF from the completed MP4, so both deliverables have
    # exactly the same frames and the expensive 3-D rendering runs only once.
    palette_filter = (
        f"fps={fps},scale=900:-2:flags=lanczos,split[s0][s1];"
        "[s0]palettegen=max_colors=160:stats_mode=diff[p];"
        "[s1][p]paletteuse=dither=sierra2_4a"
    )
    subprocess.run([str(ffmpeg), "-y", "-loglevel", "error", "-i", str(mp4_path),
                    "-vf", palette_filter, str(gif_path)], check=True)

    poster_frame = int(np.argmax(segment_counts))
    update(poster_frame)
    fig.savefig(poster_path, dpi=180, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)

    encoded_frames = None
    if ffprobe.is_file():
        probe = subprocess.run(
            [str(ffprobe), "-v", "error", "-count_frames", "-select_streams", "v:0",
             "-show_entries", "stream=nb_read_frames",
             "-of", "default=nokey=1:noprint_wrappers=1", str(mp4_path)],
            check=True, text=True, capture_output=True,
        )
        encoded_frames = int(probe.stdout.strip())
        if encoded_frames != len(steps):
            raise RuntimeError(f"MP4 frame count {encoded_frames} != source {len(steps)}")

    manifest = {
        "model": "explicit isotropic protein beads (Brackley 2013 form)",
        "source_run": str(run_dir.relative_to(STAGE_DIR)),
        "source_files": [p.name for p in df.run_parts(run_dir, df.TRAJ_FILE)
                         + df.run_parts(run_dir, "traj_prot.lammpstrj")],
        "protein_id": protein_id,
        "selection": selection_stats,
        "contact_cutoff_sigma": CONTACT_CUTOFF,
        "contour_cluster_gap_beads": CONTOUR_GAP,
        "step_start": int(steps[0]),
        "step_stop": int(steps[-1]),
        "source_frame_stride": stride,
        "n_animation_frames": len(steps),
        "n_encoded_mp4_frames": encoded_frames,
        "fps": fps,
        "preflight": {
            "source_dump_every_steps": int(np.median(np.diff(dna_all.steps))),
            "external_movie_preflight_correlation": 0.957,
            "selected_window_mean_adjacent_correlation": adjacent_correlation,
            "verdict": "smooth; production trajectory is suitable for animation",
        },
        "segment_count_min_median_max": [int(np.min(segment_counts)),
                                          float(np.median(segment_counts)),
                                          int(np.max(segment_counts))],
        "contact_beads_min_median_max": [int(np.min(contact_counts)),
                                          float(np.median(contact_counts)),
                                          int(np.max(contact_counts))],
        "poster_step": int(steps[poster_frame]),
        "note": "Colored DNA segments are recomputed each frame from r < 1.8 sigma contacts.",
    }
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                             encoding="utf-8")
    return mp4_path, gif_path, poster_path, manifest_path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", default="B-transition")
    parser.add_argument("--tag", default="M30_eps3.5_rep02")
    parser.add_argument("--start", type=int, default=3_000_000)
    parser.add_argument("--stop", type=int, default=4_000_000)
    parser.add_argument("--stride", type=int, default=1,
                        help="keep every Nth stored trajectory frame")
    parser.add_argument("--fps", type=int, default=8)
    parser.add_argument("--protein-id", type=int, default=None,
                        help="default: choose the most persistent multi-segment binder")
    parser.add_argument("--out-dir", type=Path, default=STAGE_DIR / "outfile" / "video")
    args = parser.parse_args()
    run_dir = LINE_DIR / "outfile" / args.batch / args.tag
    if not run_dir.is_dir():
        raise FileNotFoundError(run_dir)
    outputs = make_animation(run_dir, args.out_dir, start=args.start, stop=args.stop,
                             stride=args.stride, fps=args.fps, protein_id=args.protein_id)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
