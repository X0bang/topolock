#!/usr/bin/env python3
"""Headless PyMOL renderer for the close-up and whole-chain capture movies."""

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
    cmd.set_color("dna_blue", [0.18, 0.49, 0.72])
    cmd.set_color("dna_green", [0.18, 0.63, 0.45])
    cmd.set_color("dna_context", [0.68, 0.71, 0.73])
    cmd.set_color("ctd_orange", [0.93, 0.42, 0.12])
    cmd.set_color("ctd_shell", [1.00, 0.72, 0.42])
    cmd.set_color("other_protein", [0.75, 0.63, 0.53])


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


def _style(frame: dict, mode: str) -> None:
    cmd.load(frame["pdb"], "system", quiet=1)
    cmd.hide("everything", "all")
    dna = "system and resn DNA"
    cmd.show("sticks", dna)
    cmd.color("dna_context", f"{dna} and chain X")
    cmd.color("dna_blue", f"{dna} and chain A")
    cmd.color("dna_green", f"{dna} and chain B")
    if mode == "closeup":
        cmd.set("stick_radius", 0.19, dna)
    else:
        cmd.set("stick_radius", 0.10, f"{dna} and chain X")
        cmd.set("stick_radius", 0.22, f"{dna} and (chain A or chain B)")
        cmd.set("stick_transparency", 0.40, f"{dna} and chain X")

    contacts = f"{dna} and name Q"
    cmd.show("spheres", contacts)
    cmd.alter(contacts, f"vdw={0.31 if mode == 'closeup' else 0.43}")
    cmd.rebuild(contacts)

    cmd.show("spheres", "system and resn CTD")
    cmd.alter("system and resn CTD", f"vdw={0.98 if mode == 'closeup' else 1.75}")
    cmd.rebuild("system and resn CTD")
    cmd.color("ctd_orange", "system and resn CTD")
    cmd.pseudoatom("shell", pos=frame["ctd_xyz"], vdw=1.8)
    cmd.show("spheres", "shell")
    cmd.color("ctd_shell", "shell")
    cmd.set("sphere_transparency", 0.84, "shell")

    if mode == "overview":
        cmd.show("spheres", "system and resn PRO")
        cmd.alter("system and resn PRO", "vdw=0.40")
        cmd.rebuild("system and resn PRO")
        cmd.color("other_protein", "system and resn PRO")
        cmd.set("sphere_transparency", 0.45, "system and resn PRO")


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
        _style(frame, job["mode"])
        cmd.set_view(view)
        cmd.ray(int(job["width"]), int(job["height"]))
        cmd.png(frame["png"], dpi=150)
        if count == 1 or count % 20 == 0 or count == len(job["frames"]):
            print(f"{job['mode']}: rendered {count}/{len(job['frames'])}", flush=True)
    cmd.quit()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"usage: {Path(sys.argv[0]).name} JOB.json")
    main(Path(sys.argv[1]).resolve())
