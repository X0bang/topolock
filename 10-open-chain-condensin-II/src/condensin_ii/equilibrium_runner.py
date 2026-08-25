"""Immutable, checkpointed execution of the fixed-bond shape sampler."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import io
import json
import math
from pathlib import Path
import time
from typing import Any

import h5py
import numpy as np

from .checkpoint import atomic_write_bytes
from .config import dump_config, load_config
from .convergence import detect_equilibration, polymer_observable_series
from .equilibrium import (
    CrankshaftState,
    bending_energy_kj_per_mol,
    run_fixed_end_crankshaft,
    wca_energy_kj_per_mol,
)
from .initializer import initialize_self_avoiding_wlc
from .polymer import model_from_config
from .provenance import (
    artifact_manifest,
    atomic_write_text,
    config_sha256,
    create_run_directory,
    runtime_metadata,
    sha256_file,
    snapshot_source_tree,
    write_json,
)


PROJECT_ROOT = Path(__file__).resolve().parents[2]
SAMPLER_CHECKPOINT_SCHEMA_VERSION = 1
SAMPLER_IMPLEMENTATION_ID = "fixed_end_uniform_span_crankshaft_v1"


@dataclass(frozen=True)
class ShapeSamplerProtocol:
    """Proposal settings whose hash must remain fixed across exact resume."""

    seed: int
    sample_every_moves: int = 100
    maximum_angle_radians: float = 0.5
    minimum_span_beads: int = 2
    maximum_span_beads: int | None = None
    pair_chunk_size: int = 128

    def validate(self, n_beads: int) -> None:
        if not isinstance(self.seed, int) or isinstance(self.seed, bool) or self.seed < 0:
            raise ValueError("sampler seed must be a non-negative integer")
        for name in ("sample_every_moves", "minimum_span_beads", "pair_chunk_size"):
            value = getattr(self, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        maximum = self.maximum_span_beads or n_beads - 1
        if (
            self.minimum_span_beads < 2
            or not isinstance(maximum, int)
            or isinstance(maximum, bool)
            or maximum < self.minimum_span_beads
            or maximum >= n_beads
        ):
            raise ValueError("span bounds must satisfy 2 <= min <= max < N")
        if (
            not isinstance(self.maximum_angle_radians, (int, float))
            or isinstance(self.maximum_angle_radians, bool)
            or not math.isfinite(self.maximum_angle_radians)
            or not 0.0 < self.maximum_angle_radians <= math.pi
        ):
            raise ValueError("maximum_angle_radians must lie in (0, pi]")


@dataclass(frozen=True)
class _LoadedSamplerCheckpoint:
    run_directory: Path
    state: CrankshaftState
    samples_nm: np.ndarray
    sample_move: np.ndarray
    sample_bending: np.ndarray
    sample_wca: np.ndarray
    initialization_metadata: dict[str, Any]
    accumulated_wall_seconds: float
    manifest_sha256: str


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def _npz_bytes(**arrays: np.ndarray) -> bytes:
    buffer = io.BytesIO()
    np.savez_compressed(buffer, **arrays)
    return buffer.getvalue()


def _sampler_hash(protocol: ShapeSamplerProtocol) -> str:
    return config_sha256(asdict(protocol))


def shape_ensemble_sha256(config) -> str:
    """Hash only Hamiltonian fields sampled by the fixed-bond shape chain."""

    model = model_from_config(config)
    definition = {
        "model": asdict(model),
        "condition": asdict(config.condition),
        "geometry": asdict(config.geometry),
    }
    return config_sha256(definition)


def _save_checkpoint(
    directory: Path,
    *,
    state: CrankshaftState,
    samples_nm: np.ndarray,
    sample_move: np.ndarray,
    sample_bending: np.ndarray,
    sample_wca: np.ndarray,
    initialization_metadata: dict[str, Any],
    accumulated_wall_seconds: float,
    simulation_config_sha256: str,
    protocol_sha256: str,
    source_run_name: str,
) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    suffix = f"m{state.attempted_moves:012d}"
    arrays_name = f"shape-{suffix}.npz"
    state_name = f"state-{suffix}.json"
    arrays_data = _npz_bytes(
        positions_nm=np.asarray(state.positions_nm, dtype=np.float64),
        samples_nm=np.asarray(samples_nm, dtype=np.float64),
        sample_move=np.asarray(sample_move, dtype=np.int64),
        sample_bending=np.asarray(sample_bending, dtype=np.float64),
        sample_wca=np.asarray(sample_wca, dtype=np.float64),
    )
    state_data = {
        "schema_version": SAMPLER_CHECKPOINT_SCHEMA_VERSION,
        "sampler_implementation_id": SAMPLER_IMPLEMENTATION_ID,
        "simulation_config_sha256": simulation_config_sha256,
        "protocol_sha256": protocol_sha256,
        "attempted_moves": state.attempted_moves,
        "accepted_moves": state.accepted_moves,
        "bending_energy_kj_per_mol": state.bending_energy_kj_per_mol,
        "wca_energy_kj_per_mol": state.wca_energy_kj_per_mol,
        "rng_state": _jsonable(dict(state.rng_state)),
        "initialization_metadata": initialization_metadata,
        "accumulated_wall_seconds": accumulated_wall_seconds,
    }
    atomic_write_bytes(directory / arrays_name, arrays_data)
    atomic_write_text(
        directory / state_name,
        json.dumps(state_data, indent=2, sort_keys=True) + "\n",
    )
    generation = {
        "schema_version": SAMPLER_CHECKPOINT_SCHEMA_VERSION,
        "kind": "fixed_bond_shape_sampler_checkpoint",
        "sampler_implementation_id": SAMPLER_IMPLEMENTATION_ID,
        "completed_moves": state.attempted_moves,
        "source_run_name": source_run_name,
        "simulation_config_sha256": simulation_config_sha256,
        "protocol_sha256": protocol_sha256,
        "artifacts": {
            "arrays": {
                "filename": arrays_name,
                "bytes": len(arrays_data),
                "sha256": sha256_file(directory / arrays_name),
                "exact": True,
            },
            "state": {
                "filename": state_name,
                "bytes": (directory / state_name).stat().st_size,
                "sha256": sha256_file(directory / state_name),
                "exact": True,
                "includes_rng": True,
            },
        },
    }
    manifest_name = f"manifest-{suffix}.json"
    write_json(directory / manifest_name, generation)
    latest = {
        **generation,
        "generation_manifest": manifest_name,
        "generation_manifest_sha256": sha256_file(directory / manifest_name),
    }
    write_json(directory / "latest.json", latest)
    return directory / manifest_name


def _checkpoint_root(path: str | Path) -> tuple[Path, Path]:
    supplied = Path(path).resolve()
    directory = supplied if supplied.name == "checkpoint" else supplied / "checkpoint"
    if not (directory / "latest.json").is_file():
        raise ValueError(f"sampler checkpoint latest.json is missing: {directory}")
    return supplied if supplied.name != "checkpoint" else supplied.parent, directory


def _load_checkpoint(
    path: str | Path,
    *,
    expected_config_sha256: str | None,
    expected_protocol_sha256: str,
) -> _LoadedSamplerCheckpoint:
    run_directory, directory = _checkpoint_root(path)
    latest = json.loads((directory / "latest.json").read_text(encoding="utf-8"))
    manifest_path = directory / latest["generation_manifest"]
    if sha256_file(manifest_path) != latest["generation_manifest_sha256"]:
        raise ValueError("sampler checkpoint generation manifest hash mismatch")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    pointer_fields = {"generation_manifest", "generation_manifest_sha256"}
    if manifest != {
        key: value for key, value in latest.items() if key not in pointer_fields
    }:
        raise ValueError("sampler latest pointer disagrees with generation manifest")
    implementation_id = manifest.get("sampler_implementation_id")
    if implementation_id not in {None, SAMPLER_IMPLEMENTATION_ID}:
        raise ValueError("sampler checkpoint implementation ID mismatch")
    if (
        expected_config_sha256 is not None
        and manifest.get("simulation_config_sha256") != expected_config_sha256
    ):
        raise ValueError("sampler checkpoint simulation config hash mismatch")
    if manifest.get("protocol_sha256") != expected_protocol_sha256:
        raise ValueError("sampler checkpoint protocol hash mismatch")
    loaded: dict[str, bytes] = {}
    for name in ("arrays", "state"):
        record = manifest["artifacts"][name]
        artifact = directory / record["filename"]
        data = artifact.read_bytes()
        if len(data) != record["bytes"] or sha256_file(artifact) != record["sha256"]:
            raise ValueError(f"sampler checkpoint {name} artifact hash mismatch")
        loaded[name] = data
    state_data = json.loads(loaded["state"].decode("utf-8"))
    state_implementation_id = state_data.get("sampler_implementation_id")
    if state_implementation_id != implementation_id:
        raise ValueError("sampler checkpoint state implementation ID mismatch")
    with np.load(io.BytesIO(loaded["arrays"]), allow_pickle=False) as archive:
        positions = np.asarray(archive["positions_nm"], dtype=np.float64)
        samples = np.asarray(archive["samples_nm"], dtype=np.float64)
        moves = np.asarray(archive["sample_move"], dtype=np.int64)
        bending = np.asarray(archive["sample_bending"], dtype=np.float64)
        wca = np.asarray(archive["sample_wca"], dtype=np.float64)
    state = CrankshaftState(
        positions_nm=positions,
        rng_state=state_data["rng_state"],
        attempted_moves=int(state_data["attempted_moves"]),
        accepted_moves=int(state_data["accepted_moves"]),
        bending_energy_kj_per_mol=float(state_data["bending_energy_kj_per_mol"]),
        wca_energy_kj_per_mol=float(state_data["wca_energy_kj_per_mol"]),
    )
    if state.attempted_moves != manifest["completed_moves"]:
        raise ValueError("sampler checkpoint move count mismatch")
    return _LoadedSamplerCheckpoint(
        run_directory=run_directory,
        state=state,
        samples_nm=samples,
        sample_move=moves,
        sample_bending=bending,
        sample_wca=wca,
        initialization_metadata=dict(state_data["initialization_metadata"]),
        accumulated_wall_seconds=float(state_data["accumulated_wall_seconds"]),
        manifest_sha256=sha256_file(manifest_path),
    )


def load_shape_sampler_final(
    run_path: str | Path,
    *,
    expected_config=None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Load a manifest-complete final shape through its exact checkpoint."""

    run = Path(run_path).resolve()
    manifest_path = run / "manifest.json"
    if not manifest_path.is_file():
        raise ValueError("shape sampler run has no final manifest.json")
    final_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = final_manifest.get("files", {})
    for relative in ("config.yaml", "summary.json", "checkpoint/latest.json"):
        record = files.get(relative)
        artifact = run / relative
        if (
            not isinstance(record, dict)
            or not artifact.is_file()
            or artifact.stat().st_size != record.get("bytes")
            or sha256_file(artifact) != record.get("sha256")
        ):
            raise ValueError(f"shape sampler final manifest mismatch for {relative}")
    latest = json.loads((run / "checkpoint/latest.json").read_text(encoding="utf-8"))
    loaded = _load_checkpoint(
        run,
        expected_config_sha256=None,
        expected_protocol_sha256=latest["protocol_sha256"],
    )
    source_config = load_config(run / "config.yaml")
    if (
        expected_config is not None
        and shape_ensemble_sha256(source_config)
        != shape_ensemble_sha256(expected_config)
    ):
        raise ValueError("shape sampler ensemble definition is incompatible with target config")
    summary = _load_json_object(run / "summary.json")
    if summary.get("completed_moves") != loaded.state.attempted_moves:
        raise ValueError("shape sampler summary disagrees with exact checkpoint")
    model = model_from_config(source_config)
    recomputed_bending = bending_energy_kj_per_mol(loaded.state.positions_nm, model)
    recomputed_wca = wca_energy_kj_per_mol(loaded.state.positions_nm, model)
    return loaded.state.positions_nm.copy(), {
        "source_run_name": run.name,
        "source_manifest_sha256": sha256_file(manifest_path),
        "checkpoint_manifest_sha256": loaded.manifest_sha256,
        "source_simulation_config_sha256": latest["simulation_config_sha256"],
        "shape_ensemble_sha256": shape_ensemble_sha256(source_config),
        "protocol_sha256": latest["protocol_sha256"],
        "sampler_implementation_id": latest.get(
            "sampler_implementation_id", SAMPLER_IMPLEMENTATION_ID
        ),
        "legacy_implicit_implementation_id": (
            "sampler_implementation_id" not in latest
        ),
        "completed_moves": loaded.state.attempted_moves,
        "accepted_moves": loaded.state.accepted_moves,
        "acceptance_fraction": loaded.state.acceptance_fraction,
        "tracked_bending_energy_kj_per_mol": loaded.state.bending_energy_kj_per_mol,
        "tracked_wca_energy_kj_per_mol": loaded.state.wca_energy_kj_per_mol,
        "recomputed_bending_energy_kj_per_mol": recomputed_bending,
        "recomputed_wca_energy_kj_per_mol": recomputed_wca,
        "bending_energy_tracking_error_kj_per_mol": abs(
            recomputed_bending - loaded.state.bending_energy_kj_per_mol
        ),
        "wca_energy_tracking_error_kj_per_mol": abs(
            recomputed_wca - loaded.state.wca_energy_kj_per_mol
        ),
        "exact_float64_state": True,
    }


def _load_json_object(path: Path) -> dict[str, Any]:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{path.name} must contain a JSON object")
    return value


def _write_samples(
    path: Path,
    *,
    samples_nm: np.ndarray,
    sample_move: np.ndarray,
    sample_bending: np.ndarray,
    sample_wca: np.ndarray,
    config_hash: str,
    protocol_hash: str,
) -> None:
    with h5py.File(path, "x") as handle:
        handle.attrs["format"] = "condensin_ii.fixed_bond_shape_samples"
        handle.attrs["schema_version"] = np.uint16(1)
        handle.attrs["simulation_config_sha256"] = config_hash
        handle.attrs["protocol_sha256"] = protocol_hash
        coordinates = handle.create_dataset(
            "positions_nm",
            data=np.asarray(samples_nm, dtype="<f4"),
            compression="gzip",
            shuffle=True,
        )
        coordinates.attrs["unit"] = "nanometer"
        moves = handle.create_dataset("move", data=np.asarray(sample_move, dtype="<i8"))
        moves.attrs["unit"] = "metropolis_attempt"
        bending = handle.create_dataset(
            "bending_energy_kj_per_mol", data=np.asarray(sample_bending, dtype="<f8")
        )
        bending.attrs["unit"] = "kilojoule_per_mole"
        wca = handle.create_dataset(
            "wca_energy_kj_per_mol", data=np.asarray(sample_wca, dtype="<f8")
        )
        wca.attrs["unit"] = "kilojoule_per_mole"


def run_shape_sampler(
    config_path: str | Path,
    output_dir: str | Path,
    *,
    target_moves: int,
    checkpoint_every_moves: int,
    protocol: ShapeSamplerProtocol,
    resume_from: str | Path | None = None,
) -> dict[str, Any]:
    """Run or exactly resume a fixed-bond canonical shape-sampling job."""

    if not isinstance(target_moves, int) or isinstance(target_moves, bool) or target_moves < 1:
        raise ValueError("target_moves must be a positive integer")
    if (
        not isinstance(checkpoint_every_moves, int)
        or isinstance(checkpoint_every_moves, bool)
        or checkpoint_every_moves < 1
    ):
        raise ValueError("checkpoint_every_moves must be a positive integer")
    source = Path(config_path)
    config = load_config(source)
    if config.motor.enabled or config.slip_link.enabled or config.geometry.plane_enabled:
        raise ValueError("shape sampler requires motor/slip-link/plane disabled")
    if config.polymer.initialization_method != "self_avoiding_wlc":
        raise ValueError("shape sampler requires initialization_method=self_avoiding_wlc")
    model = model_from_config(config)
    protocol.validate(model.n_beads)
    config_hash = config_sha256(config)
    protocol_hash = _sampler_hash(protocol)
    loaded = None
    if resume_from is None:
        initialized = initialize_self_avoiding_wlc(
            model,
            endpoint_separation_nm=config.geometry.endpoint_separation_nm,
            seed=config.seeds.initialization_seed,
            max_attempts=config.polymer.initialization_max_attempts,
        )
        positions = initialized.positions_nm
        state = None
        samples = np.empty((0, model.n_beads, 3), dtype=np.float64)
        moves = np.empty(0, dtype=np.int64)
        sample_bending = np.empty(0, dtype=np.float64)
        sample_wca = np.empty(0, dtype=np.float64)
        initialization_metadata = {
            "method": "self_avoiding_discrete_wlc_fabrik",
            "seed": config.seeds.initialization_seed,
            "attempts": initialized.attempts,
            "equilibrium_claim": False,
        }
        start_moves = 0
        accumulated_wall = 0.0
        parent_name = None
        parent_manifest_sha = None
    else:
        loaded = _load_checkpoint(
            resume_from,
            expected_config_sha256=config_hash,
            expected_protocol_sha256=protocol_hash,
        )
        requested = Path(output_dir).resolve()
        if requested == loaded.run_directory or requested.is_relative_to(loaded.run_directory):
            raise ValueError("resume output must be outside the immutable parent run")
        positions = loaded.state.positions_nm
        state = loaded.state
        samples = loaded.samples_nm
        moves = loaded.sample_move
        sample_bending = loaded.sample_bending
        sample_wca = loaded.sample_wca
        initialization_metadata = loaded.initialization_metadata
        start_moves = state.attempted_moves
        accumulated_wall = loaded.accumulated_wall_seconds
        parent_name = loaded.run_directory.name
        parent_manifest_sha = loaded.manifest_sha256
    if target_moves < start_moves:
        raise ValueError("target_moves cannot precede checkpoint completed moves")

    destination = create_run_directory(output_dir)
    snapshot_source_tree(PROJECT_ROOT, destination / "source_snapshot")
    canonical_config = dump_config(config, destination / "config.yaml")
    write_json(destination / "sampler_protocol.json", asdict(protocol))
    wall_start = time.perf_counter()
    while start_moves < target_moves:
        count = min(checkpoint_every_moves, target_moves - start_moves)
        result = run_fixed_end_crankshaft(
            positions,
            model,
            n_moves=count,
            seed=protocol.seed if state is None else None,
            state=state,
            maximum_angle_radians=protocol.maximum_angle_radians,
            minimum_span_beads=protocol.minimum_span_beads,
            maximum_span_beads=protocol.maximum_span_beads,
            sample_every_moves=protocol.sample_every_moves,
            pair_chunk_size=protocol.pair_chunk_size,
        )
        state = result.state
        positions = state.positions_nm
        samples = np.concatenate((samples, result.samples_nm), axis=0)
        moves = np.concatenate((moves, result.sample_move))
        sample_bending = np.concatenate(
            (sample_bending, result.sample_bending_energy_kj_per_mol)
        )
        sample_wca = np.concatenate((sample_wca, result.sample_wca_energy_kj_per_mol))
        del result
        start_moves = state.attempted_moves
        _save_checkpoint(
            destination / "checkpoint",
            state=state,
            samples_nm=samples,
            sample_move=moves,
            sample_bending=sample_bending,
            sample_wca=sample_wca,
            initialization_metadata=initialization_metadata,
            accumulated_wall_seconds=accumulated_wall + time.perf_counter() - wall_start,
            simulation_config_sha256=config_hash,
            protocol_sha256=protocol_hash,
            source_run_name=destination.name,
        )
    assert state is not None
    if target_moves == start_moves and not (destination / "checkpoint/latest.json").is_file():
        _save_checkpoint(
            destination / "checkpoint",
            state=state,
            samples_nm=samples,
            sample_move=moves,
            sample_bending=sample_bending,
            sample_wca=sample_wca,
            initialization_metadata=initialization_metadata,
            accumulated_wall_seconds=accumulated_wall + time.perf_counter() - wall_start,
            simulation_config_sha256=config_hash,
            protocol_sha256=protocol_hash,
            source_run_name=destination.name,
        )
    wall_seconds = accumulated_wall + time.perf_counter() - wall_start
    _write_samples(
        destination / "shape_samples.h5",
        samples_nm=samples,
        sample_move=moves,
        sample_bending=sample_bending,
        sample_wca=sample_wca,
        config_hash=config_hash,
        protocol_hash=protocol_hash,
    )
    observables = polymer_observable_series(samples)
    convergence: dict[str, Any] = {}
    for name, values in observables.items():
        try:
            selection = detect_equilibration(
                values,
                minimum_retained=min(max(4, len(values) // 4), len(values)),
            )
            convergence[name] = {"status": "computed", **asdict(selection)}
        except ValueError as exc:
            convergence[name] = {"status": "insufficient_data", "error": str(exc)}
    analysis = {
        "schema_version": 1,
        "kind": "fixed_bond_shape_sampler_analysis",
        "fixed_bond_canonical_scope": "bending_plus_wca_shape_degrees_of_freedom",
        "full_fene_equilibrium_claim": False,
        "sample_count": len(samples),
        "acceptance_fraction": state.acceptance_fraction,
        "single_chain_equilibration": convergence,
        "multi_chain_gate_evaluated": False,
        "langevin_burn_in_required": True,
    }
    write_json(destination / "analysis_summary.json", analysis)
    metadata = runtime_metadata(PROJECT_ROOT)
    metadata.update(
        {
            "schema_version": 1,
            "kind": "fixed_bond_shape_sampler",
            "simulation_config_sha256": config_hash,
            "source_config_sha256": sha256_file(source),
            "canonical_config_sha256": sha256_file(canonical_config),
            "protocol": asdict(protocol),
            "protocol_sha256": protocol_hash,
            "sampler_implementation_id": SAMPLER_IMPLEMENTATION_ID,
            "target_moves": target_moves,
            "completed_moves": state.attempted_moves,
            "accepted_moves": state.accepted_moves,
            "wall_seconds": wall_seconds,
            "moves_per_second": (state.attempted_moves / wall_seconds),
            "initialization": initialization_metadata,
            "restart_lineage": {
                "resumed": loaded is not None,
                "resume_semantics": "exact_numpy_rng_and_float64_state" if loaded else None,
                "parent_run_name": parent_name,
                "parent_checkpoint_manifest_sha256": parent_manifest_sha,
            },
            "scientific_scope": {
                "canonical": "fixed-bond bending+WCA shape ensemble",
                "not_yet_sampled": "FENE radial bond fluctuations",
                "required_next_stage": "accelerated Langevin burn-in and multi-chain audit",
            },
        }
    )
    write_json(destination / "metadata.json", metadata)
    summary = {
        "schema_version": 1,
        "status": "shape_sampler_complete",
        "output_directory": destination.name,
        "completed_moves": state.attempted_moves,
        "accepted_moves": state.accepted_moves,
        "acceptance_fraction": state.acceptance_fraction,
        "sample_count": len(samples),
        "sampler_implementation_id": SAMPLER_IMPLEMENTATION_ID,
        "multi_chain_gate_evaluated": False,
        "full_fene_equilibrium_claim": False,
        "resumed": loaded is not None,
    }
    write_json(destination / "summary.json", summary)
    write_json(destination / "manifest.json", artifact_manifest(destination))
    return summary
