#!/usr/bin/env python3
"""Read-only multi-replica gate for fixed-bond canonical shape samples."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any

import h5py
import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from condensin_ii.config import load_config  # noqa: E402
from condensin_ii.convergence import (  # noqa: E402
    ConvergenceError,
    detect_equilibration,
    diagnose_chains,
    polymer_observable_series,
)
from condensin_ii.equilibrium_runner import load_shape_sampler_final  # noqa: E402
from condensin_ii.polymer import model_from_config  # noqa: E402
from condensin_ii.provenance import canonical_json  # noqa: E402


REQUIRED_ARTIFACTS = (
    "shape_samples.h5",
    "config.yaml",
    "sampler_protocol.json",
    "analysis_summary.json",
    "metadata.json",
    "summary.json",
)
ANALYSIS_CODE_FILES = (
    Path(__file__),
    PROJECT_ROOT / "src/condensin_ii/config.py",
    PROJECT_ROOT / "src/condensin_ii/convergence.py",
    PROJECT_ROOT / "src/condensin_ii/equilibrium_runner.py",
    PROJECT_ROOT / "src/condensin_ii/polymer.py",
    PROJECT_ROOT / "src/condensin_ii/provenance.py",
)


class ShapeAuditError(ValueError):
    """Raised for mutable, corrupt, or scientifically incompatible runs."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ShapeAuditError(f"cannot read valid JSON from {path.name}: {exc}") from exc
    if not isinstance(value, dict):
        raise ShapeAuditError(f"{path.name} must contain a JSON object")
    return value


def _verify_manifest(run: Path) -> None:
    manifest_path = run / "manifest.json"
    if not manifest_path.is_file():
        raise ShapeAuditError(f"run {run.name!r} has no final manifest.json")
    files = _load_json(manifest_path).get("files")
    if not isinstance(files, dict):
        raise ShapeAuditError("manifest files record is missing")
    for relative in REQUIRED_ARTIFACTS:
        record = files.get(relative)
        path = run / relative
        if not isinstance(record, dict) or not path.is_file():
            raise ShapeAuditError(f"manifest does not cover required artifact: {relative}")
        if path.stat().st_size != record.get("bytes") or _sha256(path) != record.get("sha256"):
            raise ShapeAuditError(f"artifact differs from final manifest: {relative}")


def _definition(run: Path) -> tuple[str, str, int, int, dict[str, Any]]:
    config = load_config(run / "config.yaml")
    model = model_from_config(config)
    definition = {
        "model": asdict(model),
        "condition": asdict(config.condition),
        "geometry": asdict(config.geometry),
    }
    model_hash = hashlib.sha256(canonical_json(definition).encode()).hexdigest()
    protocol = _load_json(run / "sampler_protocol.json")
    proposal = {key: value for key, value in protocol.items() if key != "seed"}
    proposal_hash = hashlib.sha256(canonical_json(proposal).encode()).hexdigest()
    return (
        model_hash,
        proposal_hash,
        int(protocol["seed"]),
        config.seeds.initialization_seed,
        protocol,
    )


def _read_run(run: Path, replica_index: int) -> dict[str, Any]:
    _verify_manifest(run)
    summary = _load_json(run / "summary.json")
    if summary.get("status") != "shape_sampler_complete":
        raise ShapeAuditError(f"run {run.name!r} is not shape_sampler_complete")
    model_hash, proposal_hash, seed, initialization_seed, protocol = _definition(run)
    config = load_config(run / "config.yaml")
    _, exact_state = load_shape_sampler_final(run, expected_config=config)
    with h5py.File(run / "shape_samples.h5", "r") as handle:
        if handle.attrs.get("format") != "condensin_ii.fixed_bond_shape_samples":
            raise ShapeAuditError("unexpected shape-sample HDF5 format")
        positions = np.asarray(handle["positions_nm"][:], dtype=np.float64)
        moves = np.asarray(handle["move"][:], dtype=np.int64)
    if len(positions) < 8 or len(moves) != len(positions) or np.any(np.diff(moves) <= 0):
        raise ShapeAuditError("shape samples require at least eight increasing draws")
    observables = polymer_observable_series(positions)
    selections: dict[str, dict[str, Any]] = {}
    for name, values in observables.items():
        try:
            selected = detect_equilibration(
                values,
                minimum_retained=max(4, len(values) // 4),
            )
            selections[name] = asdict(selected)
        except ConvergenceError as exc:
            selections[name] = {"error": str(exc)}
    return {
        "replica_id": f"replica_{replica_index:03d}",
        "run_name": run.name,
        "source_manifest_sha256": _sha256(run / "manifest.json"),
        "model_definition_sha256": model_hash,
        "proposal_sha256": proposal_hash,
        "sampler_seed": seed,
        "initialization_seed": initialization_seed,
        "protocol": protocol,
        "sampler_implementation_id": exact_state["sampler_implementation_id"],
        "legacy_implicit_implementation_id": exact_state[
            "legacy_implicit_implementation_id"
        ],
        "sample_count": len(positions),
        "first_move": int(moves[0]),
        "last_move": int(moves[-1]),
        "acceptance_fraction": float(summary["acceptance_fraction"]),
        "energy_tracking": {
            "bending_error_kj_per_mol": exact_state[
                "bending_energy_tracking_error_kj_per_mol"
            ],
            "wca_error_kj_per_mol": exact_state[
                "wca_energy_tracking_error_kj_per_mol"
            ],
        },
        "observables": observables,
        "equilibration_selections": selections,
    }


def audit_shape_sampler_runs(run_dirs: list[str | Path]) -> dict[str, Any]:
    """Evaluate a four-chain convergence gate without changing any run."""

    if not run_dirs:
        raise ShapeAuditError("at least one run directory is required")
    resolved = [Path(path).resolve() for path in run_dirs]
    if len(set(resolved)) != len(resolved):
        raise ShapeAuditError("duplicate run directories are not allowed")
    replicas = [_read_run(path, index) for index, path in enumerate(resolved)]
    reasons: list[str] = []
    if len(replicas) < 4:
        reasons.append("at least four independent replicas are required")
    if len({item["model_definition_sha256"] for item in replicas}) != 1:
        raise ShapeAuditError("replicas have different fixed-bond ensemble definitions")
    if len({item["proposal_sha256"] for item in replicas}) != 1:
        raise ShapeAuditError("replicas have different proposal settings")
    if len({item["sampler_implementation_id"] for item in replicas}) != 1:
        raise ShapeAuditError("replicas have different sampler implementations")
    if len({item["sampler_seed"] for item in replicas}) != len(replicas):
        reasons.append("sampler seeds are not unique")
    if len({item["initialization_seed"] for item in replicas}) != len(replicas):
        reasons.append("initializer seeds are not unique")
    for item in replicas:
        acceptance = item["acceptance_fraction"]
        if not 0.15 <= acceptance <= 0.85:
            reasons.append(f"{item['replica_id']} acceptance is outside [0.15, 0.85]")
        if max(item["energy_tracking"].values()) > 1e-6:
            reasons.append(f"{item['replica_id']} cumulative energy tracking drift exceeds 1e-6")

    observable_names = tuple(replicas[0]["observables"])
    diagnostics: dict[str, Any] = {}
    post_burn_in_summary: dict[str, Any] = {}
    common_start_by_observable = {name: 0 for name in observable_names}
    for item in replicas:
        for name in observable_names:
            selection = item["equilibration_selections"][name]
            if "start_index" not in selection:
                reasons.append(f"{item['replica_id']} {name} burn-in selection failed")
            else:
                common_start_by_observable[name] = max(
                    common_start_by_observable[name], int(selection["start_index"])
                )
    if not reasons or all("burn-in selection failed" not in reason for reason in reasons):
        for name in observable_names:
            common_start = common_start_by_observable[name]
            retained = min(item["sample_count"] - common_start for item in replicas)
            if retained < 8:
                reasons.append(f"{name} common post-burn-in window has fewer than eight draws")
            else:
                chains = np.asarray(
                    [
                        item["observables"][name][common_start : common_start + retained]
                        for item in replicas
                    ]
                )
                post_burn_in_summary[name] = {
                    "chain_means": [float(value) for value in np.mean(chains, axis=1)],
                    "pooled_mean": float(np.mean(chains)),
                    "pooled_standard_deviation": float(np.std(chains, ddof=1)),
                    "common_draws_per_chain": int(retained),
                }
                try:
                    result = diagnose_chains(chains)
                    diagnostics[name] = asdict(result)
                    if not result.passed:
                        reasons.append(
                            f"{name} fails Rhat/ESS gate: Rhat={result.rhat:.4g}, "
                            f"bulk_ESS={result.bulk_ess:.4g}, tail_ESS={result.tail_ess:.4g}"
                        )
                except ConvergenceError as exc:
                    diagnostics[name] = {"error": str(exc)}
                    reasons.append(f"{name} diagnostics failed: {exc}")
    unique_reasons = list(dict.fromkeys(reasons))
    serializable_replicas = [
        {key: value for key, value in item.items() if key != "observables"}
        for item in replicas
    ]
    return {
        "schema_version": 1,
        "kind": "fixed_bond_shape_sampler_multichain_audit",
        "read_only": True,
        "analysis_script_sha256": _sha256(Path(__file__)),
        "analysis_code_files_sha256": {
            str(path.resolve().relative_to(PROJECT_ROOT)): _sha256(path)
            for path in ANALYSIS_CODE_FILES
        },
        "replica_count": len(replicas),
        "replicas": serializable_replicas,
        "common_burn_in_draws": max(common_start_by_observable.values()),
        "burn_in_draws_by_observable": common_start_by_observable,
        "diagnostics": diagnostics,
        "post_burn_in_summary": post_burn_in_summary,
        "criteria": {
            "minimum_replicas": 4,
            "acceptance_fraction_range": [0.15, 0.85],
            "maximum_energy_tracking_error_kj_per_mol": 1e-6,
            "maximum_rhat": 1.01,
            "minimum_bulk_ess": 400,
            "minimum_tail_ess": 400,
        },
        "status": "pass" if not unique_reasons else "insufficient",
        "reasons": unique_reasons,
        "full_fene_equilibrium_claim": False,
        "langevin_burn_in_required": True,
        "coupled_readiness": False,
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dirs", nargs="+")
    parser.add_argument("--out", type=Path)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        report = audit_shape_sampler_runs(args.run_dirs)
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.out is not None:
            with args.out.open("x", encoding="utf-8") as handle:
                handle.write(text)
        sys.stdout.write(text)
    except (ShapeAuditError, FileExistsError, OSError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
