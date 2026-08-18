#!/usr/bin/env python3
"""Headless PyMOL renderer for the no-explicit-CTD whole-ring control."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pymol
from pymol import cmd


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
    cmd.set_color("dna_control", [0.65, 0.68, 0.70])


def _fixed_view(x_half: float, y_half: float) -> tuple[float, ...]:
    cmd.set_view((1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
                  0.0, 0.0, -30.0, 0.0, 0.0, 0.0, 18.0, 42.0, 20.0))
    # Zooming PyMOL on all four rectangle corners makes it fit their bounding
    # sphere and wastes almost half of a 16:9 viewport.  The two vertical
    # extrema establish the exact vertical span; x_half = 16/9*y_half then
    # establishes the corresponding horizontal span without that extra pad.
    for position in ((0, -y_half, 0), (0, y_half, 0)):
        cmd.pseudoatom("bounds", pos=position)
    cmd.hide("everything", "bounds")
    cmd.zoom("bounds", buffer=0.0)
    view = cmd.get_view()
    cmd.delete("bounds")
    return view


def _style(pdb: str) -> None:
    cmd.load(pdb, "system", quiet=1)
    cmd.hide("everything", "all")
    dna = "system and resn DNA"
    cmd.show("sticks", dna)
    cmd.color("dna_control", dna)
    cmd.set("stick_radius", 0.20, dna)
    cmd.set("stick_transparency", 0.04, dna)


def main(job_path: Path) -> None:
    job = json.loads(job_path.read_text(encoding="utf-8"))
    pymol.finish_launching(["pymol", "-cq"])
    cmd.set("max_threads", 4)
    _configure()
    first = job["frames"][0]
    view = _fixed_view(float(first["x_half"]), float(first["y_half"]))
    for count, frame in enumerate(job["frames"], start=1):
        cmd.delete("all")
        _configure()
        _style(frame["pdb"])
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
