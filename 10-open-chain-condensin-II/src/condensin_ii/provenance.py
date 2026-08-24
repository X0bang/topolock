"""Portable provenance, atomic writes, and artifact manifests."""

from __future__ import annotations

from dataclasses import asdict, is_dataclass
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
from typing import Any, Iterable, Mapping


def canonical_json(data: Any) -> str:
    """Return deterministic compact JSON for hashing and metadata."""

    if is_dataclass(data):
        data = asdict(data)
    return json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def config_sha256(config: Any) -> str:
    return sha256_bytes(canonical_json(config).encode("utf-8"))


def atomic_write_text(path: str | Path, text: str, *, mode: int = 0o644) -> Path:
    """Write UTF-8 text transactionally and fsync both file and parent directory."""

    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.tmp-{os.getpid()}")
    try:
        with temporary.open("x", encoding="utf-8") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.chmod(temporary, mode)
        os.replace(temporary, destination)
        directory_fd = os.open(destination.parent, os.O_RDONLY)
        try:
            os.fsync(directory_fd)
        finally:
            os.close(directory_fd)
    finally:
        if temporary.exists():
            temporary.unlink()
    return destination


def write_json(path: str | Path, data: Mapping[str, Any]) -> Path:
    return atomic_write_text(path, json.dumps(data, indent=2, sort_keys=True) + "\n")


def create_run_directory(path: str | Path) -> Path:
    """Create an empty run directory and refuse all implicit overwrite/resume."""

    destination = Path(path)
    if destination.exists():
        if any(destination.iterdir()):
            raise FileExistsError(f"refusing to overwrite non-empty run directory: {destination}")
    else:
        destination.mkdir(parents=True)
    return destination


def _git(command: Iterable[str], cwd: Path) -> str:
    result = subprocess.run(
        ["git", *command],
        cwd=cwd,
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.strip()


def git_provenance(path: str | Path) -> dict[str, Any]:
    """Collect commit and dirty-state provenance without assuming repository depth."""

    cwd = Path(path).resolve()
    try:
        root = Path(_git(("rev-parse", "--show-toplevel"), cwd))
        commit = _git(("rev-parse", "HEAD"), cwd)
        status = _git(("status", "--porcelain=v1", "--untracked-files=all"), cwd)
    except (subprocess.CalledProcessError, FileNotFoundError):
        return {"available": False}
    return {
        "available": True,
        "commit": commit,
        "dirty": bool(status),
        "status_sha256": sha256_bytes(status.encode("utf-8")),
        "repository_basename": root.name,
    }


def installed_versions() -> dict[str, str | None]:
    packages = ("openmm", "polychrom", "numpy", "scipy", "h5py", "pandas", "PyYAML")
    versions: dict[str, str | None] = {}
    for package in packages:
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = None
    return versions


def installed_polychrom_source() -> dict[str, Any]:
    """Return the installed polychrom PEP 610 source and exact git revision.

    ``polychrom.__version__`` alone cannot distinguish two installations made
    from different commits.  A VCS ``direct_url.json`` is therefore part of
    the reproducibility record and ``exact_commit`` is deliberately strict:
    the requested revision and the resolved commit must be the same full SHA.
    """

    try:
        distribution = importlib.metadata.distribution("polychrom")
    except importlib.metadata.PackageNotFoundError:
        return {
            "available": False,
            "commit_id": None,
            "requested_revision": None,
            "exact_commit": False,
            "direct_url": None,
        }
    raw = distribution.read_text("direct_url.json")
    if raw is None:
        return {
            "available": True,
            "commit_id": None,
            "requested_revision": None,
            "exact_commit": False,
            "direct_url": None,
        }
    try:
        direct_url = json.loads(raw)
    except json.JSONDecodeError:
        return {
            "available": True,
            "commit_id": None,
            "requested_revision": None,
            "exact_commit": False,
            "direct_url": {"parse_error": "invalid direct_url.json"},
        }
    vcs_info = direct_url.get("vcs_info", {})
    commit_id = vcs_info.get("commit_id")
    requested_revision = vcs_info.get("requested_revision")
    full_sha = isinstance(commit_id, str) and re.fullmatch(
        r"[0-9a-fA-F]{40,64}", commit_id
    )
    exact_commit = bool(
        full_sha
        and isinstance(requested_revision, str)
        and requested_revision.lower() == commit_id.lower()
    )
    return {
        "available": True,
        "commit_id": commit_id,
        "requested_revision": requested_revision,
        "exact_commit": exact_commit,
        "direct_url": direct_url,
    }


def environment_spec_hashes(project_root: str | Path) -> dict[str, dict[str, Any]]:
    """Hash the two project environment specifications without storing paths."""

    root = Path(project_root)
    records: dict[str, dict[str, Any]] = {}
    for name in ("environment.yml", "environment.lock.yml"):
        path = root / name
        if path.is_file():
            records[name] = {
                "available": True,
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        else:
            records[name] = {"available": False, "bytes": None, "sha256": None}
    return records


def source_tree_manifest(project_root: str | Path) -> dict[str, Any]:
    """Hash the executable project source needed to reproduce a run."""

    root = Path(project_root)
    source_root = root / "src"
    candidates = list(source_root.rglob("*.py")) if source_root.is_dir() else []
    candidates.extend(
        root / name
        for name in ("pyproject.toml", "environment.yml", "environment.lock.yml")
    )
    files: dict[str, dict[str, Any]] = {}
    for path in sorted(candidate for candidate in candidates if candidate.is_file()):
        relative = path.relative_to(root).as_posix()
        files[relative] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    tree_hash = sha256_bytes(canonical_json(files).encode("utf-8"))
    return {
        "schema_version": 1,
        "file_count": len(files),
        "tree_sha256": tree_hash,
        "files": files,
    }


def snapshot_source_tree(
    project_root: str | Path,
    destination: str | Path,
) -> dict[str, Any]:
    """Copy a small self-contained source snapshot into an immutable run."""

    root = Path(project_root)
    target = Path(destination)
    if target.exists():
        raise FileExistsError(f"refusing to overwrite source snapshot: {target}")
    manifest = source_tree_manifest(root)
    for relative in manifest["files"]:
        source = root / relative
        atomic_write_text(target / relative, source.read_text(encoding="utf-8"))
    write_json(target / "source_manifest.json", manifest)
    return manifest


def runtime_metadata(project_root: str | Path) -> dict[str, Any]:
    """Collect stable environment facts while avoiding machine-specific paths."""

    return {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": installed_versions(),
        "polychrom_source": installed_polychrom_source(),
        "environment_specs": environment_spec_hashes(project_root),
        "source_tree": {
            key: value
            for key, value in source_tree_manifest(project_root).items()
            if key != "files"
        },
        "git": git_provenance(project_root),
    }


def artifact_manifest(
    root: str | Path,
    *,
    exclude_names: Iterable[str] = ("manifest.json",),
) -> dict[str, Any]:
    """Hash every regular artifact below ``root`` using relative POSIX paths."""

    base = Path(root)
    excluded = set(exclude_names)
    files: dict[str, dict[str, Any]] = {}
    for path in sorted(item for item in base.rglob("*") if item.is_file()):
        relative = path.relative_to(base).as_posix()
        if path.name in excluded:
            continue
        files[relative] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    return {"schema_version": 1, "files": files}
