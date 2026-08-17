#!/usr/bin/env python3
"""Extend one equilibrated explicit-particle replica for a dense movie trajectory.

The production scans deliberately dump every 10,000 steps; that is sufficient
for statistics but too sparse to show one binder continuously acquiring DNA
contacts.  This utility copies a *checkpoint + restart* pair into an independent
visualisation run and resumes it for a short interval with a denser dump grid.
No production output is modified.

Default source and output are the replica used in the step-04 report::

    B-transition/M30_eps3.5_rep02
      -> V-movie/M30_eps3.5_rep02_dense

Run with the project's LAMMPS Python (from any working directory)::

    source tools/common.sh
    "$LAMMPS_PY" 04-exp2-ctd/CDT-explicit-particles-line/script/\
run_video_trajectory.py
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from dataclasses import replace
from pathlib import Path


SCRIPT = Path(__file__).resolve()
LINE_DIR = SCRIPT.parents[1]
PROJECT_ROOT = SCRIPT.parents[3]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

from topolock.driver import RunSpec, run_simulation  # noqa: E402


PATH_FIELDS = {"data_file", "setup_include", "ff_include"}


def _load_spec(path: Path) -> RunSpec:
    raw = json.loads(path.read_text(encoding="utf-8"))
    raw.pop("_env", None)
    for name in PATH_FIELDS:
        value = Path(raw[name])
        raw[name] = value if value.is_absolute() else PROJECT_ROOT / value
    return RunSpec(**raw)


def prepare_resume(source: Path, target: Path, *, overwrite: bool) -> dict:
    """Copy a checkpoint pair and reset only its output-part counter.

    `part=-1` makes the resumed visualisation write ordinary
    `traj.lammpstrj` / `traj_prot.lammpstrj`, while all physical state (atom
    coordinates, velocities, types, topo segment and RNG state) remains exactly
    that of the source checkpoint.
    """
    checkpoint_path = source / "checkpoint.json"
    if not checkpoint_path.is_file():
        raise FileNotFoundError(f"source checkpoint missing: {checkpoint_path}")
    checkpoint = json.loads(checkpoint_path.read_text(encoding="utf-8"))
    restart = source / checkpoint["restart_file"]
    if not restart.is_file():
        raise FileNotFoundError(f"source restart missing: {restart}")

    if target.exists() and any(target.iterdir()):
        if not overwrite:
            raise FileExistsError(
                f"target is not empty: {target}; use --overwrite to rebuild it"
            )
        for child in target.iterdir():
            if child.is_dir():
                shutil.rmtree(child)
            else:
                child.unlink()
    target.mkdir(parents=True, exist_ok=True)

    copied_restart = target / restart.name
    shutil.copy2(restart, copied_restart)
    checkpoint["part"] = -1
    (target / "checkpoint.json").write_text(
        json.dumps(checkpoint, indent=2) + "\n", encoding="utf-8"
    )
    return checkpoint


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source-batch", default="B-transition")
    ap.add_argument("--source-tag", default="M30_eps3.5_rep02")
    ap.add_argument("--target-batch", default="V-movie")
    ap.add_argument("--target-tag", default="M30_eps3.5_rep02_dense")
    ap.add_argument("--extra-steps", type=int, default=200_000)
    ap.add_argument("--dump-every", type=int, default=200)
    ap.add_argument("--checkpoint-every", type=int, default=200_000)
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    if args.extra_steps <= 0 or args.dump_every <= 0:
        raise ValueError("extra-steps and dump-every must be positive")
    if args.extra_steps % 1000:
        raise ValueError("extra-steps must be a multiple of driver chunk=1000")
    if 1000 % args.dump_every:
        raise ValueError("dump-every must divide driver chunk=1000")

    source = LINE_DIR / "outfile" / args.source_batch / args.source_tag
    target = LINE_DIR / "outfile" / args.target_batch / args.target_tag
    checkpoint = prepare_resume(source, target, overwrite=args.overwrite)
    source_spec = _load_spec(source / "spec.json")
    start = int(checkpoint["step"])
    spec = replace(
        source_spec,
        tag=args.target_tag,
        n_equil=0,
        n_prod=start + args.extra_steps,
        dump_every=args.dump_every,
        prot_eps_prep=0.0,
        prot_prep_steps=0,
    )

    provenance = {
        "purpose": "high-time-resolution explicit-particle movie trajectory",
        "source_run": str(source.relative_to(PROJECT_ROOT)),
        "source_checkpoint_step": start,
        "target_run": str(target.relative_to(PROJECT_ROOT)),
        "extra_steps": args.extra_steps,
        "dump_every": args.dump_every,
        "checkpoint_every": args.checkpoint_every,
        "physical_change_from_source": "none; only the dump cadence and stop step differ",
    }
    (target / "movie_source.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8"
    )

    print(json.dumps(provenance, indent=2), flush=True)
    run_simulation(
        spec, target, verbose=True, resume=True,
        checkpoint_every=args.checkpoint_every,
    )


if __name__ == "__main__":
    main()
