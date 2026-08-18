#!/usr/bin/env python3
"""Headless PyMOL renderer for clean whole-chain CTD capture movies."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pymol
from pymol import cmd


SEGMENT_COLOURS = {
    "A": [0.18, 0.49, 0.72],
    "B": [0.18, 0.63, 0.45],
    "C": [0.58, 0.40, 0.74],
    "D": [0.30, 0.69, 0.77],
    "E": [0.80, 0.40, 0.52],
    "F": [0.55, 0.58, 0.22],
}


def _configure() -> None:
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("connect_mode", 1)
    cmd.set("auto_zoom", 0)
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("ambient", 0.48)
    cmd.set("direct", 0.70)
    cmd.set("specular", 0.18)
    cmd.set("shininess", 18)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 0)
    cmd.set("ray_opaque_background", 1)
    cmd.set_color("dna_context", [0.68, 0.71, 0.73])
    cmd.set_color("ctd_tracked", [0.93, 0.42, 0.12])
    cmd.set_color("ctd_shell", [1.00, 0.80, 0.60])
    cmd.set_color("other_protein", [0.95, 0.61, 0.31])
    for chain, rgb in SEGMENT_COLOURS.items():
        cmd.set_color(f"segment_{chain}", rgb)


def _fixed_view(x_half: float, y_half: float) -> tuple[float, ...]:
    cmd.set_view((1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
                  0.0, 0.0, -30.0, 0.0, 0.0, 0.0, 18.0, 42.0, 20.0))
    for pos in ((-x_half, -y_half, 0), (-x_half, y_half, 0),
                (x_half, -y_half, 0), (x_half, y_half, 0)):
        cmd.pseudoatom("bounds", pos=pos)
    cmd.hide("everything", "bounds")
    cmd.zoom("bounds", buffer=0.0)
    view = cmd.get_view()
    cmd.delete("bounds")
    return view


def _style(frame: dict) -> None:
    cmd.load(frame["pdb"], "system", quiet=1)
    cmd.hide("everything", "all")
    dna = "system and resn DNA"
    cmd.show("sticks", dna)
    cmd.color("dna_context", f"{dna} and chain X")
    cmd.set("stick_radius", 0.10, f"{dna} and chain X")
    cmd.set("stick_transparency", 0.46, f"{dna} and chain X")
    for chain in SEGMENT_COLOURS:
        selection = f"{dna} and chain {chain}"
        cmd.color(f"segment_{chain}", selection)
        cmd.set("stick_radius", 0.21, selection)

    contacts = f"{dna} and name Q"
    cmd.show("spheres", contacts)
    cmd.alter(contacts, "vdw=0.40")
    cmd.rebuild(contacts)

    cmd.show("spheres", "system and resn CTD")
    # The physical cutoff is the pale 1.8-sigma shell.  The smaller orange core
    # keeps both visual layers readable in a whole-chain view.
    cmd.alter("system and resn CTD", "vdw=1.00")
    cmd.rebuild("system and resn CTD")
    cmd.color("ctd_tracked", "system and resn CTD")
    cmd.pseudoatom("shell", pos=frame["ctd_xyz"], vdw=1.8)
    cmd.show("spheres", "shell")
    cmd.color("ctd_shell", "shell")
    cmd.set("sphere_transparency", 0.70, "shell")

    cmd.show("spheres", "system and resn PRO")
    # Keep every explicit particle visible in the whole-system view.  Context
    # particles are slightly smaller than the tracked one; only the tracked
    # particle carries the pale-orange attraction shell.
    cmd.alter("system and resn PRO", "vdw=0.62")
    cmd.rebuild("system and resn PRO")
    cmd.color("other_protein", "system and resn PRO")
    cmd.set("sphere_transparency", 0.12, "system and resn PRO")


def main(job_path: Path) -> None:
    job = json.loads(job_path.read_text())
    pymol.finish_launching(["pymol", "-cq"])
    cmd.set("max_threads", 4)
    _configure()
    first = job["frames"][0]
    view = _fixed_view(float(first["x_half"]), float(first["y_half"]))
    for count, frame in enumerate(job["frames"], start=1):
        cmd.delete("all")
        _configure()
        cmd.set_color("ctd_tracked", job["tracked_rgb"])
        _style(frame)
        cmd.set_view(view)
        cmd.ray(int(job["width"]), int(job["height"]))
        cmd.png(frame["png"], dpi=150)
        if count == 1 or count % 20 == 0 or count == len(job["frames"]):
            print(f"rendered {count}/{len(job['frames'])}", flush=True)
    cmd.quit()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"usage: {Path(sys.argv[0]).name} JOB.json")
    main(Path(sys.argv[1]).resolve())
