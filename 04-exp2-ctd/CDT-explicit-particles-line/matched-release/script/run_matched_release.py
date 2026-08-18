#!/usr/bin/env python3
"""Dispatch the N_prot=30 retain/binding-off/remove matched-release experiment.

The source checkpoint is copied into three independent target directories.  The
source production run is never modified.  Run from any working directory with
the project's LAMMPS Python::

    source tools/common.sh
    "$LAMMPS_PY" 04-exp2-ctd/CDT-explicit-particles-line/matched-release/\
script/run_matched_release.py --dry-run
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from dataclasses import fields as dataclass_fields, replace
from pathlib import Path


SCRIPT = Path(__file__).resolve()
MATCH_DIR = SCRIPT.parents[1]
LINE_DIR = SCRIPT.parents[2]
STAGE_DIR = SCRIPT.parents[3]
PROJECT_ROOT = SCRIPT.parents[4]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

import yaml  # noqa: E402

from topolock.driver import RunSpec, run_simulation  # noqa: E402


BRANCHES = ("retain", "binding_off", "remove")
PATH_FIELDS = {"data_file", "setup_include", "ff_include"}


def _external_roots() -> tuple[Path, Path]:
    override = os.environ.get("TOPOLOCK_OUT") or os.environ.get("TOPOLOCK_RUNS")
    if not override:
        return LINE_DIR / "outfile", MATCH_DIR / "outfile"
    line_root = Path(override).expanduser().resolve() / STAGE_DIR.name / LINE_DIR.name
    return line_root, line_root / MATCH_DIR.name


def _load_config(path: Path) -> dict:
    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(cfg, dict) or set(cfg) != {"source", "release", "analysis"}:
        raise ValueError("config must contain exactly source, release, and analysis")
    source, release = cfg["source"], cfg["release"]
    required_source = {
        "batch", "tag", "checkpoint_step", "expected_n_prot", "expected_eps"
    }
    required_release = {
        "batch", "branches", "seed", "extra_steps", "dump_every",
        "checkpoint_every", "jobs",
    }
    if set(source) != required_source:
        raise ValueError(f"source keys must be {sorted(required_source)}")
    if set(release) != required_release:
        raise ValueError(f"release keys must be {sorted(required_release)}")
    branches = tuple(release["branches"])
    if not branches or len(branches) != len(set(branches)):
        raise ValueError("release.branches must be a non-empty unique list")
    unknown = set(branches) - set(BRANCHES)
    if unknown:
        raise ValueError(f"unknown branches: {sorted(unknown)}")
    for key in ("checkpoint_step", "expected_n_prot"):
        if not isinstance(source[key], int) or source[key] <= 0:
            raise ValueError(f"source.{key} must be a positive integer")
    for key in ("seed", "extra_steps", "dump_every", "checkpoint_every", "jobs"):
        if not isinstance(release[key], int) or release[key] <= 0:
            raise ValueError(f"release.{key} must be a positive integer")
    if release["extra_steps"] % 1000:
        raise ValueError("release.extra_steps must be a multiple of driver chunk=1000")
    if release["dump_every"] % 1000 and 1000 % release["dump_every"]:
        raise ValueError("release.dump_every must be commensurate with driver chunk=1000")
    return cfg


def _load_spec(path: Path) -> RunSpec:
    raw = json.loads(path.read_text(encoding="utf-8"))
    raw.pop("_env", None)
    allowed = {field.name for field in dataclass_fields(RunSpec)}
    unknown = set(raw) - allowed
    if unknown:
        raise ValueError(f"source spec has unknown RunSpec fields: {sorted(unknown)}")
    for name in PATH_FIELDS:
        value = Path(raw[name])
        raw[name] = value if value.is_absolute() else PROJECT_ROOT / value
    return RunSpec(**raw)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _git_commit() -> str:
    result = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=PROJECT_ROOT,
        text=True, capture_output=True, check=True,
    )
    return result.stdout.strip()


def _source(cfg: dict) -> tuple[Path, dict, Path, RunSpec]:
    line_out, _ = _external_roots()
    source = line_out / cfg["source"]["batch"] / cfg["source"]["tag"]
    checkpoint_path = source / "checkpoint.json"
    spec_path = source / "spec.json"
    if not checkpoint_path.is_file() or not spec_path.is_file():
        raise FileNotFoundError(f"source checkpoint/spec missing under {source}")
    checkpoint = json.loads(checkpoint_path.read_text(encoding="utf-8"))
    restart = source / checkpoint["restart_file"]
    if not restart.is_file():
        raise FileNotFoundError(f"source restart missing: {restart}")
    spec = _load_spec(spec_path)
    expected = cfg["source"]
    if checkpoint["step"] != expected["checkpoint_step"]:
        raise ValueError(
            f"source checkpoint step {checkpoint['step']} != expected "
            f"{expected['checkpoint_step']}"
        )
    if spec.prot_n != expected["expected_n_prot"]:
        raise ValueError(f"source prot_n={spec.prot_n}, expected {expected['expected_n_prot']}")
    if abs(spec.prot_eps - float(expected["expected_eps"])) > 1e-12:
        raise ValueError(f"source prot_eps={spec.prot_eps}, expected {expected['expected_eps']}")
    return source, checkpoint, restart, spec


def _target(batch: str, branch: str) -> Path:
    _, match_out = _external_roots()
    return match_out / batch / branch


def _prepare_target(source: Path, checkpoint: dict, restart: Path,
                    target: Path, *, branch: str, overwrite: bool) -> None:
    if target.exists() and any(target.iterdir()):
        if overwrite:
            shutil.rmtree(target)
        elif (target / "checkpoint.json").is_file() and (target / "release_source.json").is_file():
            provenance = json.loads((target / "release_source.json").read_text(encoding="utf-8"))
            if provenance["source_restart_sha256"] != _sha256(restart):
                raise ValueError(f"{target}: source restart checksum changed")
            return
        else:
            raise FileExistsError(f"target is non-empty but not resumable: {target}")
    target.mkdir(parents=True, exist_ok=True)
    copied = target / restart.name
    shutil.copy2(restart, copied)
    target_checkpoint = dict(checkpoint)
    target_checkpoint["part"] = -1
    target_checkpoint["restart_file"] = copied.name
    (target / "checkpoint.json").write_text(
        json.dumps(target_checkpoint, indent=2) + "\n", encoding="utf-8"
    )
    provenance = {
        "purpose": "N_prot=30 matched release",
        "branch": branch,
        "source_run": str(source.relative_to(PROJECT_ROOT)),
        "source_checkpoint_step": int(checkpoint["step"]),
        "source_restart": str(restart.relative_to(PROJECT_ROOT)),
        "source_restart_sha256": _sha256(restart),
        "git_commit_at_prepare": _git_commit(),
    }
    (target / "release_source.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8"
    )


def _build_spec(source_spec: RunSpec, checkpoint: dict, cfg: dict, branch: str,
                *, extra_steps: int, dump_every: int) -> RunSpec:
    release = cfg["release"]
    return replace(
        source_spec,
        tag=f"MR30_rep04_{branch}",
        seed=int(release["seed"]),
        topo_enabled=False,
        topo_placement="static",
        topo_rate=0.0,
        n_equil=0,
        n_prod=int(checkpoint["step"]) + extra_steps,
        dump_every=dump_every,
        passage_every=None,
        passage_frames_max=0,
        prot_eps_prep=0.0,
        prot_prep_steps=0,
        resume_harden_topo=True,
        prot_release_mode=branch,
    )


def _run_worker(cfg: dict, config_path: Path, batch: str, branch: str,
                *, extra_steps: int, dump_every: int, checkpoint_every: int,
                overwrite: bool) -> int:
    source, checkpoint, restart, source_spec = _source(cfg)
    target = _target(batch, branch)
    _prepare_target(source, checkpoint, restart, target, branch=branch,
                    overwrite=overwrite)
    spec = _build_spec(source_spec, checkpoint, cfg, branch,
                       extra_steps=extra_steps, dump_every=dump_every)
    (target / "release_config.json").write_text(
        json.dumps({
            "config": str(config_path.relative_to(PROJECT_ROOT)),
            "config_sha256": _sha256(config_path),
            "branch": branch,
            "extra_steps": extra_steps,
            "dump_every": dump_every,
            "checkpoint_every": checkpoint_every,
        }, indent=2) + "\n", encoding="utf-8"
    )
    run_simulation(
        spec, target, verbose=True, resume=True,
        checkpoint_every=checkpoint_every,
    )
    return 0


def main() -> int:
    default_config = MATCH_DIR / "infile" / "matched_release.yaml"
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", type=Path, nargs="?", default=default_config)
    parser.add_argument("--batch", default=None)
    parser.add_argument("--branches", default=None, help="comma separated subset")
    parser.add_argument("--extra-steps", type=int, default=None)
    parser.add_argument("--dump-every", type=int, default=None)
    parser.add_argument("--checkpoint-every", type=int, default=None)
    parser.add_argument("--jobs", type=int, default=None)
    parser.add_argument("--smoke", action="store_true",
                        help="2,000 steps, dump every 1,000, separate smoke batch")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--worker", choices=BRANCHES, default=None)
    args = parser.parse_args()

    config_path = args.config.resolve()
    cfg = _load_config(config_path)
    release = cfg["release"]
    branches = tuple(release["branches"])
    if args.branches:
        branches = tuple(part.strip() for part in args.branches.split(",") if part.strip())
        if not branches or set(branches) - set(release["branches"]):
            raise ValueError("--branches must be a non-empty subset of config branches")

    smoke = args.smoke
    batch = args.batch or (f"{release['batch']}-smoke" if smoke else release["batch"])
    extra_steps = args.extra_steps if args.extra_steps is not None else (
        2_000 if smoke else int(release["extra_steps"])
    )
    dump_every = args.dump_every if args.dump_every is not None else (
        1_000 if smoke else int(release["dump_every"])
    )
    checkpoint_every = (
        args.checkpoint_every if args.checkpoint_every is not None else
        (2_000 if smoke else int(release["checkpoint_every"]))
    )
    jobs = args.jobs if args.jobs is not None else int(release["jobs"])
    if extra_steps <= 0 or extra_steps % 1000:
        raise ValueError("extra-steps must be a positive multiple of 1000")
    if dump_every <= 0 or (dump_every % 1000 and 1000 % dump_every):
        raise ValueError("dump-every must be positive and commensurate with chunk=1000")
    if checkpoint_every <= 0 or checkpoint_every % 1000:
        raise ValueError("checkpoint-every must be a positive multiple of 1000")

    source, checkpoint, restart, source_spec = _source(cfg)
    final_step = int(checkpoint["step"]) + extra_steps
    print(f"source   {source.relative_to(PROJECT_ROOT)}", flush=True)
    print(f"restart  {restart.name}  sha256={_sha256(restart)[:16]}...", flush=True)
    print(f"batch    {batch}  branches={','.join(branches)}  jobs={jobs}", flush=True)
    print(f"window   {checkpoint['step']:,} -> {final_step:,}  "
          f"dump={dump_every:,}  checkpoint={checkpoint_every:,}", flush=True)
    for branch in branches:
        target = _target(batch, branch)
        spec = _build_spec(source_spec, checkpoint, cfg, branch,
                           extra_steps=extra_steps, dump_every=dump_every)
        live = 0 if branch == "remove" else spec.prot_n
        print(f"  {branch:<12} live_proteins={live:<2} -> {target}", flush=True)
    if args.dry_run:
        return 0

    if args.worker:
        return _run_worker(
            cfg, config_path, batch, args.worker,
            extra_steps=extra_steps, dump_every=dump_every,
            checkpoint_every=checkpoint_every, overwrite=args.overwrite,
        )

    _, match_out = _external_roots()
    batch_root = match_out / batch
    batch_root.mkdir(parents=True, exist_ok=True)
    started = time.time()
    running: list[tuple[str, subprocess.Popen, object]] = []
    records = []
    pending = list(branches)
    while pending or running:
        while pending and len(running) < jobs:
            branch = pending.pop(0)
            log_handle = (batch_root / f"worker.{branch}.log").open("w", encoding="utf-8")
            command = [
                sys.executable, str(SCRIPT), str(config_path), "--batch", batch,
                "--branches", ",".join(branches), "--extra-steps", str(extra_steps),
                "--dump-every", str(dump_every), "--checkpoint-every",
                str(checkpoint_every), "--jobs", str(jobs), "--worker", branch,
            ]
            if smoke:
                command.append("--smoke")
            if args.overwrite:
                command.append("--overwrite")
            process = subprocess.Popen(
                command, cwd=PROJECT_ROOT, stdout=log_handle,
                stderr=subprocess.STDOUT, text=True,
            )
            running.append((branch, process, log_handle))
        time.sleep(0.2)
        keep = []
        for branch, process, log_handle in running:
            code = process.poll()
            if code is None:
                keep.append((branch, process, log_handle))
                continue
            log_handle.close()
            records.append({"branch": branch, "returncode": code})
            print(f"  finished {branch}: rc={code}", flush=True)
        running = keep

    manifest = {
        "experiment": "N_prot=30 matched release",
        "batch": batch,
        "source_run": str(source.relative_to(PROJECT_ROOT)),
        "source_restart_sha256": _sha256(restart),
        "source_step": int(checkpoint["step"]),
        "final_step": final_step,
        "extra_steps": extra_steps,
        "dump_every": dump_every,
        "checkpoint_every": checkpoint_every,
        "jobs": jobs,
        "wall_seconds": round(time.time() - started, 3),
        "runs": sorted(records, key=lambda item: item["branch"]),
    }
    (batch_root / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    failed = [record for record in records if record["returncode"]]
    print(f"completed {len(records) - len(failed)}/{len(records)} branches in "
          f"{manifest['wall_seconds']:.1f}s", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
