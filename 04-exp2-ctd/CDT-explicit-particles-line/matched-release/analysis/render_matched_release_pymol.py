#!/usr/bin/env python3
"""Headless PyMOL renderer for the three-panel matched-release movie."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pymol
from pymol import cmd


DNA_COLOR = [0.64, 0.67, 0.69]
CTD_RED = [0.88, 0.06, 0.08]
HALO_ORANGE = [0.96, 0.58, 0.24]


def _configure() -> None:
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("auto_zoom", 0)
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("ambient", 0.50)
    cmd.set("direct", 0.68)
    cmd.set("specular", 0.16)
    cmd.set("shininess", 16)
    cmd.set("antialias", 2)
    cmd.set("ray_opaque_background", 1)
    cmd.set_color("release_dna", DNA_COLOR)
    cmd.set_color("release_ctd", CTD_RED)
    cmd.set_color("release_halo", HALO_ORANGE)


def _fixed_view(panel_half: float) -> tuple[float, ...]:
    cmd.set_view((1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
                  0.0, 0.0, -30.0, 0.0, 0.0, 0.0, 18.0, 42.0, 20.0))
    for x, y in ((-panel_half, -panel_half), (panel_half, panel_half)):
        cmd.pseudoatom("bounds", pos=(x, y, 0.0))
    cmd.hide("everything", "bounds")
    cmd.zoom("bounds", buffer=0.0)
    view = cmd.get_view()
    cmd.delete("bounds")
    return view


def _style(path: str, name: str) -> None:
    cmd.load(path, name, quiet=1)
    dna = f"{name} and resn DNA"
    core = f"{name} and resn PRT"
    halo = f"{name} and resn HAL"
    cmd.hide("everything", name)
    cmd.show("sticks", dna)
    cmd.color("release_dna", dna)
    cmd.set("stick_radius", 0.18, dna)
    cmd.set("stick_transparency", 0.04, dna)
    if cmd.count_atoms(core):
        cmd.show("spheres", core)
        cmd.color("release_ctd", core)
        cmd.set("sphere_scale", 0.46, core)
    if cmd.count_atoms(halo):
        cmd.show("spheres", halo)
        cmd.color("release_halo", halo)
        cmd.set("sphere_scale", 1.8, halo)
        cmd.set("sphere_transparency", 0.78, halo)


def main(job_path: Path) -> None:
    job = json.loads(job_path.read_text(encoding="utf-8"))
    pymol.finish_launching(["pymol", "-cq"])
    cmd.set("max_threads", 4)
    _configure()
    view = _fixed_view(float(job["panel_half"]))
    total = len(job["frames"]) * 3
    done = 0
    for frame in job["frames"]:
        for branch, pdb in frame["pdbs"].items():
            cmd.delete("all")
            _configure()
            _style(pdb, branch)
            cmd.set_view(view)
            cmd.ray(int(job["width"]), int(job["height"]))
            cmd.png(frame["panels"][branch], dpi=150)
            done += 1
            if done == 1 or done % 75 == 0 or done == total:
                print(f"rendered {done}/{total} panels", flush=True)
    cmd.quit()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"usage: {Path(sys.argv[0]).name} JOB.json")
    main(Path(sys.argv[1]).resolve())
