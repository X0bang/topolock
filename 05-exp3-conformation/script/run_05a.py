#!/usr/bin/env python3
"""Run step 05a static controlled-geometry batches.

The physical integrator and symmetric strand-passage implementation remain in
``topolock.driver``.  This stage adds only immutable per-run geometry overlays,
batch provenance, locking, and checkpoint hash sidecars.
"""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import threading
import time
from dataclasses import asdict, fields
from pathlib import Path
from typing import Any

import numpy as np


HERE = Path(__file__).resolve()
STAGE_DIR = HERE.parents[1]
PROJECT_ROOT = HERE.parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "lib"))
sys.path.insert(0, str(HERE.parent))

from topolock import paths  # noqa: E402
from topolock.driver import CHECKPOINT_FILE, RunSpec, run_simulation  # noqa: E402

import config as cfgmod  # noqa: E402
import geometry as geomod  # noqa: E402


STAGE = cfgmod.STAGE
PLAN_CONTRACT = "topolock.05a.run_plan/v1"
MANIFEST_CONTRACT = "topolock.05a.batch_manifest/v1"


def _atomic_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _atomic_json(path: Path, value: object) -> None:
    _atomic_text(path, json.dumps(value, indent=2, ensure_ascii=False) + "\n")


def _sha256(path: Path, chunk: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(chunk)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def _safe_tag(value: str) -> str:
    if not value or value in {".", ".."} or "/" in value or "\\" in value:
        raise ValueError(f"unsafe tag/batch component: {value!r}")
    return value


def _source_paths() -> list[Path]:
    return [
        HERE,
        HERE.parent / "config.py",
        HERE.parent / "geometry.py",
        PROJECT_ROOT / "lib" / "topolock" / "driver.py",
        PROJECT_ROOT / "lib" / "topolock" / "datafile.py",
        PROJECT_ROOT / "lib" / "topolock" / "passage.py",
        PROJECT_ROOT / "lib" / "topolock" / "topo_segment.py",
        PROJECT_ROOT / "lib" / "topolock" / "build_ring.py",
    ]


def _snapshot_sources(run_dir: Path) -> dict[str, Any]:
    snapshot_root = run_dir / "source_snapshot"
    if snapshot_root.exists():
        raise FileExistsError(f"source snapshot already exists: {snapshot_root}")
    files: dict[str, Any] = {}
    for source in _source_paths():
        relative = source.relative_to(PROJECT_ROOT)
        destination = snapshot_root / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, destination)
        files[relative.as_posix()] = {
            "size": destination.stat().st_size,
            "sha256": _sha256(destination),
        }
    manifest = {
        "contract": "topolock.05a.source_snapshot/v1",
        "files": files,
    }
    _atomic_json(run_dir / "source_snapshot_manifest.json", manifest)
    return manifest


def _resource_snapshot() -> dict[str, Any]:
    commands = {
        "nvidia_smi": ["nvidia-smi"],
        "memory": ["free", "-g"],
        "disk": ["df", "-h", str(STAGE_DIR)],
        "load": ["uptime"],
    }
    out: dict[str, Any] = {
        "captured_at_unix": time.time(),
        "cpu_count_logical": os.cpu_count(),
        "loadavg": list(os.getloadavg()),
    }
    for name, command in commands.items():
        result = subprocess.run(command, text=True, capture_output=True, check=False)
        out[name] = {
            "command": command,
            "returncode": result.returncode,
            "stdout": result.stdout.strip(),
            "stderr": result.stderr.strip(),
        }
    return out


def _available_memory_gb() -> float:
    for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
        if line.startswith("MemAvailable:"):
            return float(line.split()[1]) / 1024.0 / 1024.0
    return 1.0


def _effective_jobs(requested: int | None) -> tuple[int, dict[str, float]]:
    configured = int(os.environ.get("TOPOLOCK_MAX_JOBS", "24"))
    requested = min(8, configured) if requested is None else requested
    if requested < 1:
        raise ValueError("--jobs must be positive")
    load1 = os.getloadavg()[0]
    memory_gb = _available_memory_gb()
    load_cap = max(1, int(32 - load1))
    memory_cap = max(1, int(memory_gb / 0.25))
    jobs = min(requested, configured, 24, load_cap, memory_cap)
    return jobs, {
        "requested": requested,
        "configured_cap": configured,
        "hard_cap": 24,
        "load_cap": load_cap,
        "memory_cap": memory_cap,
        "load1": load1,
        "available_memory_gb": memory_gb,
    }


def _run_rows(
    cfg: dict[str, Any],
    *,
    families: set[str] | None,
    no_controls: bool,
    no_sensitivity: bool,
    only_sensitivity: bool = False,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    primary_every = int(cfg["passage"]["every"])
    if not only_sensitivity:
        for family in cfg["families"]:
            if families is not None and family not in families:
                continue
            for replica in range(int(cfg["replicas"])):
                rows.append(
                    {
                        "tag": f"on_{family}_rep{replica:02d}",
                        "family": family,
                        "block_id": replica,
                        "seed": int(cfg["seed_base"]) + replica,
                        "topo_enabled": True,
                        "passage_every": primary_every,
                        "role": "primary",
                    }
                )
    if not no_controls and not only_sensitivity:
        for family in cfg["control"]["topo_off_families"]:
            if families is not None and family not in families:
                continue
            for replica in range(int(cfg["control"]["replicas"])):
                rows.append(
                    {
                        "tag": f"off_{family}_rep{replica:02d}",
                        "family": family,
                        "block_id": replica,
                        "seed": int(cfg["seed_base"]) + replica,
                        "topo_enabled": False,
                        "passage_every": primary_every,
                        "role": "topo_off_control",
                    }
                )
    if not no_sensitivity:
        for family in cfg["cadence_sensitivity"]["families"]:
            if families is not None and family not in families:
                continue
            for replica in range(int(cfg["cadence_sensitivity"]["replicas"])):
                cadence = int(cfg["cadence_sensitivity"]["every"])
                rows.append(
                    {
                        "tag": f"cad{cadence}_on_{family}_rep{replica:02d}",
                        "family": family,
                        "block_id": replica,
                        # Use the matching primary seed. Passage detection is
                        # observational and does not enter the forces; common
                        # random numbers isolate cadence aliasing from replica
                        # variance.
                        "seed": int(cfg["seed_base"]) + replica,
                        "topo_enabled": True,
                        "passage_every": cadence,
                        "role": "cadence_sensitivity",
                    }
                )
    for row in rows:
        _safe_tag(row["tag"])
    return rows


def _spec_scalars(cfg: dict[str, Any], row: dict[str, Any]) -> dict[str, Any]:
    return {
        "stage": STAGE,
        "tag": row["tag"],
        "n_beads": int(cfg["chain"]["n_beads"]),
        "seed": int(row["seed"]),
        "topo_enabled": bool(row["topo_enabled"]),
        "topo_seg_len": int(cfg["topo"]["segment_length"]),
        "topo_placement": "static",
        "topo_window": "behind",
        "topo_soft_A": float(cfg["topo"]["soft_A_kbt"]),
        "topo_soft_mem": float(cfg["topo"]["soft_memory_kbt"]),
        "topo_rate": 0.0,
        "temperature": 1.0,
        "t_damp": 1.0,
        "timestep": float(cfg["schedule"]["timestep_tau"]),
        "n_equil": int(cfg["schedule"]["n_equil"]),
        "n_prod": int(cfg["schedule"]["n_prod"]),
        "chunk": int(cfg["schedule"]["chunk"]),
        "dump_every": int(cfg["schedule"]["dump_every"]),
        "sphere_radius": float(cfg["confinement"]["sphere_radius_sigma"]),
        "compress_steps": int(cfg["confinement"]["compress_steps"]),
        "passage_every": int(row["passage_every"]),
        "passage_min_sep": int(cfg["passage"]["min_sep_beads"]),
        "passage_frames_max": int(cfg["passage"]["frames_max"]),
    }


def _make_spec(run_dir: Path, plan: dict[str, Any]) -> RunSpec:
    valid_fields = {field.name for field in fields(RunSpec)}
    scalars = plan["run_spec"]
    unknown = set(scalars) - valid_fields
    if unknown:
        raise ValueError(f"run plan has unknown RunSpec fields: {sorted(unknown)}")
    return RunSpec(
        data_file=run_dir / "init.data",
        setup_include=run_dir / "setup_geometry.lam",
        ff_include=run_dir / "geometry_restraints.lam",
        **scalars,
    )


def _verify_resolved(run_dir: Path) -> dict[str, Any]:
    resolved = json.loads((run_dir / "config.resolved.json").read_text(encoding="utf-8"))
    expected = resolved.get("config_hash")
    payload = dict(resolved)
    payload.pop("config_hash", None)
    if cfgmod.sha256_json(payload) != expected:
        raise ValueError(f"{run_dir}: config.resolved.json hash mismatch")
    return resolved


def _prepare_run(run_dir: Path, cfg: dict[str, Any], row: dict[str, Any]) -> dict[str, Any]:
    if run_dir.exists() and any(run_dir.iterdir()):
        raise FileExistsError(f"refusing fresh run in non-empty directory: {run_dir}")
    run_dir.mkdir(parents=True, exist_ok=True)
    resolved = cfgmod.resolved_run_config(cfg, **row)
    _atomic_json(run_dir / "config.resolved.json", resolved)
    geometry = geomod.prepare_geometry(
        run_dir,
        cfg,
        family=row["family"],
        seed=int(row["seed"]),
        config_hash=resolved["config_hash"],
    )
    source_snapshot = _snapshot_sources(run_dir)
    plan: dict[str, Any] = {
        "contract": PLAN_CONTRACT,
        **row,
        "config_hash": resolved["config_hash"],
        "geometry_hash": geometry["geometry_hash"],
        "source_snapshot_hash": cfgmod.sha256_json(source_snapshot),
        "checkpoint_every": int(cfg["schedule"]["checkpoint_every"]),
        "run_spec": _spec_scalars(cfg, row),
    }
    plan["run_plan_hash"] = cfgmod.sha256_json(plan)
    _atomic_json(run_dir / "run_plan.json", plan)
    return plan


def _verify_run(run_dir: Path) -> dict[str, Any]:
    plan = json.loads((run_dir / "run_plan.json").read_text(encoding="utf-8"))
    if plan.get("contract") != PLAN_CONTRACT:
        raise ValueError(f"{run_dir}: incompatible run plan contract")
    expected = plan.get("run_plan_hash")
    payload = dict(plan)
    payload.pop("run_plan_hash", None)
    if cfgmod.sha256_json(payload) != expected:
        raise ValueError(f"{run_dir}: run_plan.json hash mismatch")
    resolved = _verify_resolved(run_dir)
    if resolved["config_hash"] != plan["config_hash"]:
        raise ValueError(f"{run_dir}: plan/resolved config hash mismatch")
    geometry = geomod.verify_geometry(run_dir, plan["config_hash"])
    if geometry["geometry_hash"] != plan["geometry_hash"]:
        raise ValueError(f"{run_dir}: plan/geometry hash mismatch")
    source_manifest = json.loads(
        (run_dir / "source_snapshot_manifest.json").read_text(encoding="utf-8")
    )
    if cfgmod.sha256_json(source_manifest) != plan.get("source_snapshot_hash"):
        raise ValueError(f"{run_dir}: source snapshot manifest hash mismatch")
    if source_manifest.get("contract") != "topolock.05a.source_snapshot/v1":
        raise ValueError(f"{run_dir}: source snapshot contract mismatch")
    for relative, expected_artifact in source_manifest.get("files", {}).items():
        source = run_dir / "source_snapshot" / relative
        if not source.is_file():
            raise ValueError(f"{run_dir}: source snapshot file missing: {relative}")
        if source.stat().st_size != expected_artifact.get("size"):
            raise ValueError(f"{run_dir}: source snapshot size mismatch: {relative}")
        if _sha256(source) != expected_artifact.get("sha256"):
            raise ValueError(f"{run_dir}: source snapshot SHA256 mismatch: {relative}")
    return plan


def _checkpoint_record(run_dir: Path) -> dict[str, Any] | None:
    ck_path = run_dir / CHECKPOINT_FILE
    if not ck_path.exists():
        return None
    checkpoint = json.loads(ck_path.read_text(encoding="utf-8"))
    restart = run_dir / checkpoint["restart_file"]
    if not restart.exists():
        return None
    return {
        "contract": "topolock.05a.checkpoint_artifact/v1",
        "step": int(checkpoint["step"]),
        "part": int(checkpoint["part"]),
        "checkpoint_sha256": _sha256(ck_path),
        "restart_file": restart.name,
        "restart_size": restart.stat().st_size,
        "restart_sha256": _sha256(restart),
        "recorded_at_unix": time.time(),
    }


def _write_checkpoint_record(run_dir: Path) -> dict[str, Any] | None:
    record = _checkpoint_record(run_dir)
    if record is not None:
        _atomic_json(run_dir / "checkpoint_artifact.json", record)
    return record


def _verify_checkpoint_record(run_dir: Path) -> None:
    ck = run_dir / CHECKPOINT_FILE
    if not ck.exists():
        return
    sidecar = run_dir / "checkpoint_artifact.json"
    if not sidecar.exists():
        raise ValueError(
            f"{run_dir}: checkpoint exists without checkpoint_artifact.json; "
            "resume refuses an unhashed restart"
        )
    saved = json.loads(sidecar.read_text(encoding="utf-8"))
    current = _checkpoint_record(run_dir)
    for key in (
        "step",
        "part",
        "checkpoint_sha256",
        "restart_file",
        "restart_size",
        "restart_sha256",
    ):
        if current is None or saved.get(key) != current.get(key):
            raise ValueError(f"{run_dir}: checkpoint sidecar mismatch in {key}")


class _CheckpointWatcher:
    def __init__(self, run_dir: Path) -> None:
        self.run_dir = run_dir
        self.stop_event = threading.Event()
        self.thread = threading.Thread(target=self._run, name="checkpoint-hasher", daemon=True)
        self.error: Exception | None = None
        self.last_step: int | None = None

    def start(self) -> None:
        self.thread.start()

    def _run(self) -> None:
        # Restart files are small for Level 1. A 0.1 s poll keeps the hash
        # sidecar close to the atomic checkpoint JSON even under abrupt job
        # pre-emption, while hashing only once per new step.
        while not self.stop_event.wait(0.1):
            try:
                record = _checkpoint_record(self.run_dir)
                if record is not None and record["step"] != self.last_step:
                    _atomic_json(self.run_dir / "checkpoint_artifact.json", record)
                    self.last_step = int(record["step"])
            except (OSError, ValueError, json.JSONDecodeError) as exc:
                # A restart can be observed between write_restart and checkpoint.json
                # replacement. Retry; only a persistent final error is fatal.
                self.error = exc

    def close(self) -> None:
        self.stop_event.set()
        self.thread.join(timeout=10)
        record = _write_checkpoint_record(self.run_dir)
        if record is not None:
            self.last_step = int(record["step"])


def _git_snapshot() -> dict[str, Any]:
    def run(*args: str) -> str | None:
        result = subprocess.run(
            ["git", *args], cwd=PROJECT_ROOT, text=True, capture_output=True, check=False
        )
        return result.stdout.strip() if result.returncode == 0 else None

    return {
        "commit": run("rev-parse", "HEAD"),
        "dirty_status": run("status", "--short"),
    }


def _write_provenance(run_dir: Path, plan: dict[str, Any], wall_s: float) -> None:
    artifacts = {}
    artifact_names = {
        "config.resolved.json",
        "run_plan.json",
        "geometry.json",
        "init.data",
        "setup_geometry.lam",
        "geometry_restraints.lam",
        "spec.json",
        CHECKPOINT_FILE,
        "checkpoint_artifact.json",
        "source_snapshot_manifest.json",
    }
    for pattern in (
        "traj*.lammpstrj",
        "topo_log*.tsv",
        "passage_log*.tsv",
        "passage_summary*.json",
        "log*.lammps",
        "restart.*.lmp",
    ):
        artifact_names.update(path.name for path in run_dir.glob(pattern))
    artifact_names.update(
        path.relative_to(run_dir).as_posix()
        for path in (run_dir / "source_snapshot").rglob("*")
        if path.is_file()
    )
    for name in sorted(artifact_names):
        path = run_dir / name
        if path.exists():
            artifacts[name] = {"size": path.stat().st_size, "sha256": _sha256(path)}
    source_manifest = json.loads(
        (run_dir / "source_snapshot_manifest.json").read_text(encoding="utf-8")
    )
    _atomic_json(
        run_dir / "provenance.json",
        {
            "contract": "topolock.05a.provenance/v1",
            "tag": plan["tag"],
            "config_hash": plan["config_hash"],
            "geometry_hash": plan["geometry_hash"],
            "wall_s": round(wall_s, 3),
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "git": _git_snapshot(),
            "sources": source_manifest,
            "artifacts": artifacts,
        },
    )


def _worker(run_dir: Path, *, resume: bool) -> int:
    run_dir = run_dir.resolve()
    lock_path = run_dir / ".run.lock"
    with lock_path.open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"duplicate worker refused by lock: {run_dir}") from exc
        plan = _verify_run(run_dir)
        if resume:
            _verify_checkpoint_record(run_dir)
        elif (run_dir / "spec.json").exists():
            raise FileExistsError(f"fresh worker refuses existing simulation: {run_dir}")
        spec = _make_spec(run_dir, plan)
        watcher = _CheckpointWatcher(run_dir)
        watcher.start()
        started = time.time()
        old_cwd = Path.cwd()
        os.chdir(STAGE_DIR)
        try:
            run_simulation(
                spec,
                run_dir,
                verbose=True,
                resume=resume,
                checkpoint_every=int(plan["checkpoint_every"]),
            )
        finally:
            os.chdir(old_cwd)
            watcher.close()
        _write_provenance(run_dir, plan, time.time() - started)
    return 0


def _next_log(run_dir: Path) -> Path:
    used = []
    for path in run_dir.glob("worker.part*.log"):
        try:
            used.append(int(path.stem.replace("worker.part", "")))
        except ValueError:
            pass
    return run_dir / f"worker.part{max(used, default=-1) + 1}.log"


def _write_manifest(path: Path, manifest: dict[str, Any]) -> None:
    manifest["updated_at_unix"] = time.time()
    _atomic_json(path, manifest)


def _dispatch(
    out_root: Path,
    rows: list[dict[str, Any]],
    *,
    jobs: int,
    resume: bool,
    config_path: Path,
    resource_snapshot: dict[str, Any],
    job_policy: dict[str, float],
) -> int:
    manifest_path = out_root / "manifest.json"
    records: dict[str, dict[str, Any]] = {}
    if resume and manifest_path.exists():
        previous = json.loads(manifest_path.read_text(encoding="utf-8"))
        records = {record["tag"]: record for record in previous.get("runs", [])}
    for row in rows:
        record = records.setdefault(row["tag"], dict(row))
        record.update({"status": "pending", "returncode": None})
    manifest: dict[str, Any] = {
        "contract": MANIFEST_CONTRACT,
        "stage": STAGE,
        "batch": out_root.name,
        "archived_config": "config.yaml",
        "archived_config_sha256": _sha256(config_path),
        "resume": resume,
        "jobs": jobs,
        "job_policy": job_policy,
        "resource_snapshot": resource_snapshot,
        "runs": list(records.values()),
    }
    _write_manifest(manifest_path, manifest)

    queue = list(rows)
    running: dict[str, tuple[subprocess.Popen, Any, float, Path]] = {}
    any_failed = False
    while queue or running:
        while queue and len(running) < jobs:
            row = queue.pop(0)
            run_dir = out_root / row["tag"]
            plan = _verify_run(run_dir)
            checkpoint = run_dir / CHECKPOINT_FILE
            if resume and checkpoint.exists():
                _verify_checkpoint_record(run_dir)
                step = int(json.loads(checkpoint.read_text(encoding="utf-8"))["step"])
                if step >= int(plan["run_spec"]["n_prod"]):
                    records[row["tag"]].update(
                        {"status": "skipped_complete", "resumed_from_step": step}
                    )
                    _write_manifest(manifest_path, manifest)
                    continue
                records[row["tag"]]["resumed_from_step"] = step
            log_path = _next_log(run_dir)
            log_handle = log_path.open("w", encoding="utf-8")
            command = [
                sys.executable,
                str(HERE),
                "--worker-dir",
                str(run_dir),
            ]
            if resume:
                command.append("--resume")
            proc = subprocess.Popen(
                command,
                cwd=STAGE_DIR,
                stdout=log_handle,
                stderr=subprocess.STDOUT,
            )
            running[row["tag"]] = (proc, log_handle, time.time(), log_path)
            records[row["tag"]].update(
                {"status": "running", "pid": proc.pid, "worker_log": log_path.name}
            )
            print(f"start {row['tag']} pid={proc.pid} log={log_path.name}", flush=True)
            _write_manifest(manifest_path, manifest)
        time.sleep(2.0)
        for tag in list(running):
            proc, log_handle, started, log_path = running[tag]
            if proc.poll() is None:
                continue
            log_handle.close()
            returncode = int(proc.returncode)
            records[tag].update(
                {
                    "status": "done" if returncode == 0 else "failed",
                    "returncode": returncode,
                    "wall_s": round(time.time() - started, 3),
                    "pid": None,
                }
            )
            any_failed |= returncode != 0
            print(f"{'done' if returncode == 0 else 'FAILED'} {tag} rc={returncode}", flush=True)
            del running[tag]
            _write_manifest(manifest_path, manifest)
    manifest["status"] = "failed" if any_failed else "complete"
    _write_manifest(manifest_path, manifest)
    return 1 if any_failed else 0


def _parse_families(text: str | None) -> set[str] | None:
    if text is None:
        return None
    selected = {part.strip() for part in text.split(",") if part.strip()}
    unknown = selected - set(cfgmod.FAMILIES)
    if unknown:
        raise ValueError(f"unknown families: {sorted(unknown)}")
    if not selected:
        raise ValueError("--families selected nothing")
    return selected


def main() -> int:
    default_config = STAGE_DIR / "infile" / "05a_pilot.yaml"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", nargs="?", type=Path, default=default_config)
    parser.add_argument("--batch")
    parser.add_argument("--jobs", type=int)
    parser.add_argument("--families", help="comma-separated subset")
    parser.add_argument("--replicas", type=int)
    parser.add_argument("--n-prod", type=int)
    parser.add_argument("--dump-every", type=int)
    parser.add_argument("--no-controls", action="store_true")
    parser.add_argument("--no-sensitivity", action="store_true")
    parser.add_argument("--only-sensitivity", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--worker-dir", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()

    if args.worker_dir is not None:
        return _worker(args.worker_dir, resume=args.resume)
    if args.resume and not args.batch:
        parser.error("--resume requires --batch")
    families = _parse_families(args.families)
    if args.resume:
        out_root = paths.batch_dir(STAGE, _safe_tag(args.batch))
        archived = out_root / "config.yaml"
        if not archived.exists():
            raise FileNotFoundError(f"resume batch has no archived config: {archived}")
        cfg = cfgmod.load_config(archived)
        config_path = archived
        if any(v is not None for v in (args.replicas, args.n_prod, args.dump_every)):
            raise ValueError("resume adopts archived resolved config; parameter overrides are forbidden")
    else:
        cfg = cfgmod.with_overrides(
            cfgmod.load_config(args.config),
            n_prod=args.n_prod,
            replicas=args.replicas,
            dump_every=args.dump_every,
        )
        config_path = args.config.resolve()

    rows = _run_rows(
        cfg,
        families=families,
        no_controls=args.no_controls,
        no_sensitivity=args.no_sensitivity,
        only_sensitivity=args.only_sensitivity,
    )
    if args.validate_only:
        print(
            json.dumps(
                {"valid": True, "config": str(config_path), "runs": len(rows)}, indent=2
            )
        )
        return 0
    jobs, job_policy = _effective_jobs(args.jobs)
    estimate_s = sum(int(cfg["schedule"]["n_prod"]) + int(cfg["schedule"]["n_equil"])
                     + int(cfg["confinement"]["compress_steps"]) for _ in rows) / 800.0 / jobs
    if args.dry_run:
        print(
            json.dumps(
                {
                    "contract": "topolock.05a.dry_run/v1",
                    "config": str(config_path),
                    "config_hash": cfgmod.sha256_json(cfg),
                    "jobs": jobs,
                    "job_policy": job_policy,
                    "estimated_wall_s": round(estimate_s, 1),
                    "runs": rows,
                },
                indent=2,
            )
        )
        return 0

    batch = args.batch or time.strftime("05a-%Y%m%d-%H%M%S")
    out_root = paths.batch_dir(STAGE, _safe_tag(batch))
    if not args.resume:
        if out_root.exists() and any(out_root.iterdir()):
            raise FileExistsError(f"refusing to overwrite non-empty batch: {out_root}")
        out_root.mkdir(parents=True, exist_ok=True)
    lock_path = out_root / ".dispatch.lock"
    with lock_path.open("a+") as dispatch_lock:
        try:
            fcntl.flock(dispatch_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"duplicate batch dispatcher refused: {out_root}") from exc
        if args.resume:
            for row in rows:
                _verify_run(out_root / row["tag"])
        else:
            unexpected = [path for path in out_root.iterdir() if path != lock_path]
            if unexpected:
                raise FileExistsError(
                    f"refusing to overwrite non-empty batch after lock: {out_root}"
                )
            archived = out_root / "config.yaml"
            shutil.copyfile(config_path, archived)
            # Overrides must be archived as the actual resolved YAML, not only CLI text.
            if any(v is not None for v in (args.replicas, args.n_prod, args.dump_every)):
                import yaml

                _atomic_text(archived, yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True))
            config_path = archived
            for row in rows:
                _prepare_run(out_root / row["tag"], cfg, row)

        snapshot = _resource_snapshot()
        print(
            f"dispatch {len(rows)} runs with jobs={jobs}; load1={job_policy['load1']:.2f}, "
            f"available_memory={job_policy['available_memory_gb']:.1f} GiB",
            flush=True,
        )
        return _dispatch(
            out_root,
            rows,
            jobs=jobs,
            resume=args.resume,
            config_path=config_path,
            resource_snapshot=snapshot,
            job_policy=job_policy,
        )


if __name__ == "__main__":
    raise SystemExit(main())
