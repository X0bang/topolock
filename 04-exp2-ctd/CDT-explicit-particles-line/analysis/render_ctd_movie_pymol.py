#!/usr/bin/env python3
"""Headless PyMOL renderer used by ``make_ctd_animation.py``.

Run with the system Python after removing conda's PYTHONHOME/PYTHONPATH.  The
analysis wrapper does this automatically; this file deliberately imports no
project module so the system PyMOL installation stays isolated.
"""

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
    "D": [0.90, 0.48, 0.20],
    "E": [0.30, 0.69, 0.77],
    "F": [0.80, 0.40, 0.52],
}


def _configure_scene() -> None:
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
    cmd.set("opaque_background", 1)
    cmd.set("dash_gap", 0.14)
    cmd.set("dash_length", 0.14)
    cmd.set("dash_radius", 0.045)
    cmd.set_color("dna_context", [0.66, 0.69, 0.72])
    cmd.set_color("ctd_orange", [0.93, 0.42, 0.12])
    cmd.set_color("ctd_shell", [1.00, 0.72, 0.42])
    cmd.set_color("other_protein", [0.75, 0.63, 0.53])
    cmd.set_color("contact_dash", [0.52, 0.39, 0.69])
    cmd.set_color("global_dna", [0.52, 0.56, 0.59])
    for chain, rgb in SEGMENT_COLOURS.items():
        cmd.set_color(f"segment_{chain}", rgb)


def _set_fixed_view(x_half: float, y_half: float) -> tuple[float, ...]:
    # The coordinates have already been rotated into camera axes.  Seed PyMOL
    # with the identity rotation before zooming, otherwise orienting only two
    # diagonal corner atoms leaves an arbitrary roll around that diagonal.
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


def _style_frame(frame: dict) -> None:
    cmd.load(frame["local_pdb"], "local", quiet=1)
    cmd.load(frame["global_pdb"], "global", quiet=1)

    cmd.hide("everything", "all")
    cmd.show("sticks", "local and resn DNA")
    cmd.set("stick_radius", 0.125, "local and resn DNA")
    cmd.color("dna_context", "local and resn DNA and chain X")
    cmd.set("stick_transparency", 0.76, "local and resn DNA and chain X")
    for chain in SEGMENT_COLOURS:
        cmd.color(f"segment_{chain}", f"local and resn DNA and chain {chain}")
        cmd.set("stick_radius", 0.17, f"local and resn DNA and chain {chain}")
        cmd.set("stick_transparency", 0.12, f"local and resn DNA and chain {chain}")

    cmd.show("spheres", "local and resn CTD")
    cmd.alter("local and resn CTD", "vdw=0.88")
    cmd.rebuild("local and resn CTD")
    cmd.color("ctd_orange", "local and resn CTD")
    cmd.show("spheres", "local and resn PRO")
    cmd.alter("local and resn PRO", "vdw=0.28")
    cmd.rebuild("local and resn PRO")
    cmd.color("other_protein", "local and resn PRO")
    cmd.set("sphere_transparency", 0.58, "local and resn PRO")

    cmd.pseudoatom("shell", pos=frame["ctd_xyz"], vdw=1.8)
    cmd.show("spheres", "shell")
    cmd.color("ctd_shell", "shell")
    cmd.set("sphere_transparency", 0.82, "shell")

    for slot in frame["contact_slots"]:
        selection = f"local and resn DNA and name Q{slot}"
        cmd.show("spheres", selection)
        cmd.alter(selection, "vdw=0.23")
        cmd.rebuild(selection)
        name = f"contact_{slot}"
        cmd.distance(name, "local and resn CTD", selection, quiet=1)
        cmd.hide("labels", name)
        cmd.color("contact_dash", name)

    cmd.show("sticks", "global and resn DNA")
    cmd.set("stick_radius", 0.032, "global and resn DNA")
    cmd.color("global_dna", "global and resn DNA")
    cmd.show("spheres", "global and resn PRO")
    cmd.alter("global and resn PRO", "vdw=0.075")
    cmd.rebuild("global and resn PRO")
    cmd.color("other_protein", "global and resn PRO")
    cmd.set("sphere_transparency", 0.42, "global and resn PRO")
    cmd.show("spheres", "global and resn SEL")
    cmd.alter("global and resn SEL", "vdw=0.16")
    cmd.rebuild("global and resn SEL")
    cmd.color("ctd_orange", "global and resn SEL")


def main(job_path: Path) -> None:
    job = json.loads(job_path.read_text(encoding="utf-8"))
    pymol.finish_launching(["pymol", "-cq"])
    cmd.set("max_threads", 4)
    _configure_scene()
    view = _set_fixed_view(float(job["x_half"]), float(job["y_half"]))
    width, height = int(job["width"]), int(job["height"])

    for count, frame in enumerate(job["frames"], start=1):
        cmd.delete("all")
        _configure_scene()
        _style_frame(frame)
        cmd.set_view(view)
        cmd.ray(width, height)
        cmd.png(frame["png"], dpi=150)
        if count == 1 or count % 20 == 0 or count == len(job["frames"]):
            print(f"rendered {count}/{len(job['frames'])}", flush=True)
    cmd.quit()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"usage: {Path(sys.argv[0]).name} JOB.json")
    main(Path(sys.argv[1]).resolve())
