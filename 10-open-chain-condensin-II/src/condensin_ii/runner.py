"""Bounded Phase-1 polymer calibration pilot and resource dry-run."""

from __future__ import annotations

from dataclasses import asdict, is_dataclass
import json
import math
from pathlib import Path
import time
from typing import Any

import numpy as np
from polychrom import hdf5_format

from .checkpoint import (
    Phase1Progress,
    load_phase1_checkpoint,
    restore_phase1_exact,
    save_phase1_checkpoint,
)
from .calibration import (
    CalibrationError,
    bond_length_statistics,
    end_to_end_autocorrelation,
    estimate_tau_r,
    fit_persistence_length,
    internal_mode_autocorrelation,
    radius_of_gyration_autocorrelation,
    tangent_correlation,
)
from .config import SimulationConfig, dump_config, load_config
from .crossing import CrossingDiagnostics, CrossingEvent, detect_crossings
from .hdf5io import PolymerTrajectory, write_polymer_trajectory
from .initializer import initialize_self_avoiding_wlc
from .equilibrium_runner import load_shape_sampler_final
from .polymer import (
    create_polychrom_simulation,
    derived_velocity_seed,
    geometry_from_config,
    model_from_config,
    u_shaped_chain,
)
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


def _initialize_positions(
    config: SimulationConfig,
    model,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Build the explicitly configured, auditable starting conformation."""

    if config.polymer.initialization_method == "u_shape":
        return (
            u_shaped_chain(
                model,
                endpoint_separation_nm=config.geometry.endpoint_separation_nm,
            ),
            {
                "method": "deterministic_u_shaped_chain",
                "initialization_seed_consumed": False,
            },
        )
    result = initialize_self_avoiding_wlc(
        model,
        endpoint_separation_nm=config.geometry.endpoint_separation_nm,
        seed=config.seeds.initialization_seed,
        max_attempts=config.polymer.initialization_max_attempts,
    )
    return (
        result.positions_nm,
        {
            "method": "self_avoiding_discrete_wlc_fabrik",
            "initialization_seed_consumed": True,
            "attempts": result.attempts,
            "endpoint_error_nm": result.endpoint_error_nm,
            "maximum_bond_error_nm": result.maximum_bond_error_nm,
            "minimum_nonadjacent_distance_nm": (
                result.minimum_nonadjacent_distance_nm
            ),
            "mean_adjacent_tangent_dot": result.mean_adjacent_tangent_dot,
            "theoretical_adjacent_tangent_dot": (
                result.theoretical_adjacent_tangent_dot
            ),
            "equilibrium_claim": False,
            "note": (
                "Equilibrium-like proposal only; production-Hamiltonian "
                "pre-equilibration and convergence checks remain mandatory."
            ),
        },
    )


def _saved_frame_count(total_blocks: int, save_every_blocks: int) -> int:
    regular = total_blocks // save_every_blocks
    trailing = int(total_blocks % save_every_blocks != 0)
    return 1 + regular + trailing


def calibration_dry_run(config: SimulationConfig) -> dict[str, Any]:
    """Validate a Phase-1 config and estimate work without creating a Context."""

    config.validate()
    if config.motor.enabled or config.slip_link.enabled:
        raise ValueError("Phase-1 calibration requires motor and slip_link disabled")
    frames = _saved_frame_count(
        config.dynamics.total_blocks, config.dynamics.save_every_blocks
    )
    return {
        "schema_version": 1,
        "kind": "phase1_calibration_dry_run",
        "n_beads": config.polymer.n_beads,
        "total_blocks": config.dynamics.total_blocks,
        "md_steps_per_block": config.dynamics.md_steps_per_block,
        "total_md_steps": (
            config.dynamics.total_blocks * config.dynamics.md_steps_per_block
        ),
        "saved_frames_including_initial": frames,
        "estimated_project_trajectory_bytes_uncompressed": (
            frames * config.polymer.n_beads * 3 * np.dtype("<f4").itemsize
            + frames * np.dtype("<i8").itemsize
        ),
        "crossing_intervals": config.dynamics.total_blocks,
        "requested_platform": config.platform.name,
        "geometry_id": config.geometry.geometry_id,
        "initialization_method": config.polymer.initialization_method,
        "production_gate_evaluated": False,
        "production_gate_note": (
            "A pilot/dry-run cannot establish the >=300 tau_R no-crossing gate."
        ),
    }


def _platform_name(config: SimulationConfig) -> str:
    if config.platform.name == "auto":
        return "CPU"
    names = {
        "reference": "Reference",
        "cpu": "CPU",
        "cuda": "CUDA",
    }
    try:
        return names[config.platform.name]
    except KeyError as exc:
        raise ValueError(
            "Phase-1 runner currently supports reference, cpu, cuda, or auto"
        ) from exc


def _jsonable(value: Any) -> Any:
    if is_dataclass(value):
        return _jsonable(asdict(value))
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)
    return value


def _attempt(operation) -> dict[str, Any]:
    try:
        return {"status": "computed", "value": _jsonable(operation())}
    except CalibrationError as exc:
        return {
            "status": "insufficient_pilot_data",
            "error_type": type(exc).__name__,
            "error": str(exc),
        }


def _analysis_summary(
    positions_nm: np.ndarray,
    md_block: np.ndarray,
    crossing_count: int,
) -> dict[str, Any]:
    bond = _attempt(lambda: bond_length_statistics(positions_nm))
    tangent = _attempt(
        lambda: tangent_correlation(
            positions_nm,
            max_separation_beads=min(20, positions_nm.shape[1] - 2),
        )
    )

    def persistence():
        if tangent["status"] != "computed":
            raise CalibrationError("tangent correlation was not available")
        correlation = tangent_correlation(
            positions_nm,
            max_separation_beads=min(20, positions_nm.shape[1] - 2),
        )
        statistics = bond_length_statistics(positions_nm)
        return fit_persistence_length(
            correlation, mean_bond_length_nm=statistics.mean_nm
        )

    internal_autocorrelations = {
        f"Q{mode}": _attempt(
            lambda mode=mode: internal_mode_autocorrelation(
                positions_nm, md_block, mode_number=mode
            )
        )
        for mode in (1, 2, 3)
    }
    radius_autocorrelation = _attempt(
        lambda: radius_of_gyration_autocorrelation(positions_nm, md_block)
    )
    end_to_end_diagnostic = _attempt(
        lambda: end_to_end_autocorrelation(positions_nm, md_block)
    )

    def mode_relaxation(mode: int):
        if internal_autocorrelations[f"Q{mode}"]["status"] != "computed":
            raise CalibrationError(f"internal-mode Q{mode} autocorrelation was not available")
        return estimate_tau_r(
            internal_mode_autocorrelation(
                positions_nm, md_block, mode_number=mode
            )
        )

    def radius_relaxation():
        if radius_autocorrelation["status"] != "computed":
            raise CalibrationError("radius-of-gyration autocorrelation was not available")
        return estimate_tau_r(radius_of_gyration_autocorrelation(positions_nm, md_block))

    relaxation_fits = {
        **{f"Q{mode}": _attempt(lambda mode=mode: mode_relaxation(mode)) for mode in (1, 2, 3)},
        "radius_of_gyration": _attempt(radius_relaxation),
    }

    return {
        "schema_version": 1,
        "bond_length": bond,
        "tangent_correlation": tangent,
        "persistence_length_fit": _attempt(persistence),
        "internal_mode_autocorrelations": internal_autocorrelations,
        "radius_of_gyration_autocorrelation": radius_autocorrelation,
        "end_to_end_autocorrelation_diagnostic_only": end_to_end_diagnostic,
        "relaxation_time_fits": relaxation_fits,
        "relaxation_time_fit": relaxation_fits["Q1"],
        "relaxation_exposure_selection": {
            "status": "requires_cross_observable_and_window_convergence",
            "selected_tau_blocks": None,
            "candidate_observables": ["Q1", "Q2", "Q3", "radius_of_gyration"],
            "end_to_end_excluded": True,
        },
        "crossing_count": crossing_count,
        "production_gate_evaluated": False,
        "production_gate_passed": None,
        "production_gate_note": (
            "This bounded pilot does not evaluate or claim the >=300 tau_R "
            "no-crossing production gate."
        ),
    }


def _write_crossings(
    path: Path,
    events: list[CrossingEvent],
    diagnostics: list[tuple[int, CrossingDiagnostics]],
) -> None:
    event_by_interval: dict[int, int] = {}
    for event in events:
        event_by_interval[event.interval_index] = (
            event_by_interval.get(event.interval_index, 0) + 1
        )
    lines = [
        "interval_index\tcrossing_count\tcandidate_pairs\tminimum_distance_nm\t"
        "max_bead_displacement_nm\tmax_bond_length_nm"
    ]
    for interval, diagnostic in diagnostics:
        lines.append(
            "\t".join(
                (
                    str(interval),
                    str(event_by_interval.get(interval, 0)),
                    str(diagnostic.candidate_pairs),
                    f"{diagnostic.minimum_distance_nm:.17g}",
                    f"{diagnostic.max_bead_displacement_nm:.17g}",
                    f"{diagnostic.max_bond_length_nm:.17g}",
                )
            )
        )
    atomic_write_text(path, "\n".join(lines) + "\n")


def _write_crossing_events(path: Path, events: list[CrossingEvent]) -> None:
    lines = ["interval_index\tsegment_i\tsegment_j\tfraction\tsign"]
    lines.extend(
        "\t".join(
            (
                str(event.interval_index),
                str(event.segment_i),
                str(event.segment_j),
                f"{event.fraction:.17g}",
                str(event.sign),
            )
        )
        for event in events
    )
    atomic_write_text(path, "\n".join(lines) + "\n")


def _environment_text(metadata: dict[str, Any]) -> str:
    lines = [f"python={metadata['python']}", f"platform={metadata['platform']}"]
    lines.extend(
        f"{name}={version}"
        for name, version in sorted(metadata["packages"].items())
    )
    return "\n".join(lines) + "\n"


def run_calibration_pilot(
    config_path: str | Path,
    output_dir: str | Path,
    *,
    max_blocks: int | None = None,
    resume_from: str | Path | None = None,
    initial_shape_run: str | Path | None = None,
) -> dict[str, Any]:
    """Run a bounded motor-off calibration and write non-overwriting artifacts.

    ``max_blocks`` is an explicit smoke-test bound.  Neither a truncated run nor
    the full pilot is allowed to claim the production no-crossing gate.
    """

    source = Path(config_path)
    config = load_config(source)
    config.validate()
    if config.motor.enabled or config.slip_link.enabled:
        raise ValueError("Phase-1 calibration requires motor and slip_link disabled")
    if max_blocks is not None:
        if (
            not isinstance(max_blocks, int)
            or isinstance(max_blocks, bool)
            or not 1 <= max_blocks <= config.dynamics.total_blocks
        ):
            raise ValueError("max_blocks must lie in [1, dynamics.total_blocks]")
    blocks = max_blocks or config.dynamics.total_blocks
    config_hash = config_sha256(config)
    model = model_from_config(config)
    geometry = geometry_from_config(config)

    if resume_from is not None and initial_shape_run is not None:
        raise ValueError("resume_from and initial_shape_run are mutually exclusive")
    loaded_checkpoint = None
    if resume_from is None:
        if initial_shape_run is None:
            initial, initialization_metadata = _initialize_positions(config, model)
        else:
            initial, shape_metadata = load_shape_sampler_final(
                initial_shape_run,
                expected_config=config,
            )
            initialization_metadata = {
                "method": "fixed_bond_canonical_shape_checkpoint",
                "initialization_seed_consumed": False,
                "shape_sampler": shape_metadata,
                "equilibrium_claim": False,
                "note": (
                    "Shape degrees are sampled under fixed bonds; this Langevin "
                    "stage restores FENE radial fluctuations and must pass drift gates."
                ),
            }
        start_block = 0
        part_index = 0
        accumulated_wall_before = 0.0
        saved_positions = [np.asarray(initial, dtype=np.float64)]
        saved_blocks = [0]
        events: list[CrossingEvent] = []
        diagnostics: list[tuple[int, CrossingDiagnostics]] = []
        previous = np.asarray(initial, dtype=np.float64)
        parent_manifest_sha = None
        parent_run_name = None
    else:
        loaded_checkpoint = load_phase1_checkpoint(
            resume_from, expected_config_sha256=config_hash
        )
        parent_run = loaded_checkpoint.directory.resolve().parent
        requested_destination = Path(output_dir).resolve()
        if requested_destination == parent_run or requested_destination.is_relative_to(
            parent_run
        ):
            raise ValueError(
                "resume output directory must be outside the immutable parent run"
            )
        progress = loaded_checkpoint.progress
        if progress.crossing_events:
            raise ValueError(
                "cannot resume a fail-closed checkpoint that contains a crossing"
            )
        start_block = progress.completed_block
        if blocks < start_block:
            raise ValueError(
                "resume target max_blocks cannot precede checkpoint completed_block"
            )
        part_index = progress.part_index + 1
        accumulated_wall_before = progress.accumulated_wall_seconds
        initialization_metadata = dict(progress.initialization_metadata)
        saved_positions = [
            np.asarray(frame, dtype=np.float64).copy()
            for frame in progress.saved_positions_nm
        ]
        saved_blocks = [int(value) for value in progress.saved_md_blocks]
        events = list(progress.crossing_events)
        diagnostics = list(progress.crossing_diagnostics)
        previous = np.asarray(progress.previous_positions_nm, dtype=np.float64).copy()
        # Force construction includes endpoint tether reference positions.  Rebuild
        # the identical System from the original frame, then restore the binary
        # Context; using the checkpoint frame here would silently change the
        # Hamiltonian even though Context state restoration itself succeeded.
        initial = np.asarray(progress.saved_positions_nm[0], dtype=np.float64).copy()
        parent_manifest_sha = sha256_file(loaded_checkpoint.manifest_path)
        parent_run_name = loaded_checkpoint.manifest.source_run_name

    # For resume, verify exact OpenMM/Platform compatibility before creating the
    # new immutable output directory.  A rejected checkpoint therefore leaves
    # neither the parent nor a misleading child run behind.
    simulation = create_polychrom_simulation(
        model,
        initial,
        geometry=geometry,
        platform_name=_platform_name(config),
        device_index=config.platform.device_index or 0,
        precision=config.platform.precision,
        collision_rate_per_picosecond=(
            config.dynamics.collision_rate_per_picosecond
        ),
        timestep_femtoseconds=config.dynamics.timestep_femtoseconds,
        integrator_seed=config.seeds.integrator_seed,
        reporters=(),
    )
    if loaded_checkpoint is not None:
        if not simulation.forces_applied:
            simulation._apply_forces()
            simulation.forces_applied = True
        restore_phase1_exact(simulation.context, loaded_checkpoint)
        simulation.block = start_block
        simulation.step = start_block * config.dynamics.md_steps_per_block

    destination = create_run_directory(output_dir)
    snapshot_source_tree(PROJECT_ROOT, destination / "source_snapshot")
    canonical_config = dump_config(config, destination / "config.yaml")
    raw_folder = destination / "polychrom_blocks"
    reporter = hdf5_format.HDF5Reporter(
        str(raw_folder), max_data_length=max(blocks - start_block + 1, 2)
    )
    simulation.reporters = [reporter]
    part_saved_positions = [previous.copy()]
    part_saved_blocks = [start_block]
    wall_start = time.perf_counter()
    completed_block = start_block
    terminated_on_crossing = False
    for block in range(start_block + 1, blocks + 1):
        save = block % config.dynamics.save_every_blocks == 0 or block == blocks
        result = simulation.do_block(config.dynamics.md_steps_per_block, save=save)
        current = np.asarray(result["pos"], dtype=np.float64)
        interval_events, interval_diagnostics = detect_crossings(
            previous,
            current,
            interval_index=block - 1,
            cell_size_nm=max(config.polymer.excluded_diameter_nm, 1e-6),
        )
        events.extend(interval_events)
        diagnostics.append((block - 1, interval_diagnostics))
        completed_block = block
        if save:
            saved_positions.append(current.copy())
            saved_blocks.append(block)
            part_saved_positions.append(current.copy())
            part_saved_blocks.append(block)
        previous = current
        if interval_events:
            # A failure frame is always retained even when it lies between the
            # configured trajectory-save blocks.  Commit exact Context/RNG and
            # CCD continuity before stopping, so the failure is auditable but
            # can never be resumed into a scientifically contaminated run.
            if not save:
                saved_positions.append(current.copy())
                saved_blocks.append(block)
                part_saved_positions.append(current.copy())
                part_saved_blocks.append(block)
            elapsed = accumulated_wall_before + (time.perf_counter() - wall_start)
            save_phase1_checkpoint(
                destination / "checkpoint",
                context=simulation.context,
                progress=Phase1Progress(
                    completed_block=block,
                    previous_positions_nm=previous,
                    saved_positions_nm=np.asarray(saved_positions, dtype=np.float64),
                    saved_md_blocks=np.asarray(saved_blocks, dtype=np.int64),
                    crossing_events=tuple(events),
                    crossing_diagnostics=tuple(diagnostics),
                    initialization_metadata=initialization_metadata,
                    accumulated_wall_seconds=elapsed,
                    part_index=part_index,
                ),
                config_sha256=config_hash,
                source_run_name=destination.name,
            )
            terminated_on_crossing = True
            break
        if (
            block % config.output.checkpoint_every_blocks == 0
            or block == blocks
        ):
            elapsed = accumulated_wall_before + (time.perf_counter() - wall_start)
            save_phase1_checkpoint(
                destination / "checkpoint",
                context=simulation.context,
                progress=Phase1Progress(
                    completed_block=block,
                    previous_positions_nm=previous,
                    saved_positions_nm=np.asarray(saved_positions, dtype=np.float64),
                    saved_md_blocks=np.asarray(saved_blocks, dtype=np.int64),
                    crossing_events=tuple(events),
                    crossing_diagnostics=tuple(diagnostics),
                    initialization_metadata=initialization_metadata,
                    accumulated_wall_seconds=elapsed,
                    part_index=part_index,
                ),
                config_sha256=config_hash,
                source_run_name=destination.name,
            )
    if loaded_checkpoint is not None and start_block == blocks:
        # A finalize-only child is still a first-class immutable run and must
        # itself remain resumable.  Re-commit the restored Context together
        # with the inherited project-owned progress at the new part index.
        elapsed = accumulated_wall_before + (time.perf_counter() - wall_start)
        save_phase1_checkpoint(
            destination / "checkpoint",
            context=simulation.context,
            progress=Phase1Progress(
                completed_block=blocks,
                previous_positions_nm=previous,
                saved_positions_nm=np.asarray(saved_positions, dtype=np.float64),
                saved_md_blocks=np.asarray(saved_blocks, dtype=np.int64),
                crossing_events=tuple(events),
                crossing_diagnostics=tuple(diagnostics),
                initialization_metadata=initialization_metadata,
                accumulated_wall_seconds=elapsed,
                part_index=part_index,
            ),
            config_sha256=config_hash,
            source_run_name=destination.name,
        )
    reporter.dump_data()
    current_wall_seconds = time.perf_counter() - wall_start
    wall_seconds = accumulated_wall_before + current_wall_seconds

    positions = np.asarray(saved_positions, dtype=np.float64)
    md_block = np.asarray(saved_blocks, dtype=np.int64)
    write_polymer_trajectory(
        destination / "polymer_trajectory.h5",
        PolymerTrajectory(positions, md_block, config_hash),
    )
    if loaded_checkpoint is not None:
        part_filename = f"polymer_trajectory.part{part_index:03d}.h5"
        write_polymer_trajectory(
            destination / part_filename,
            PolymerTrajectory(
                np.asarray(part_saved_positions, dtype=np.float64),
                np.asarray(part_saved_blocks, dtype=np.int64),
                config_hash,
            ),
        )
    else:
        part_filename = "polymer_trajectory.h5"
    write_json(
        destination / "trajectory_parts.json",
        {
            "schema_version": 1,
            "config_sha256": config_hash,
            "part_index": part_index,
            "materialized_combined_trajectory": "polymer_trajectory.h5",
            "current_part": part_filename,
            "current_part_start_block": start_block,
            "current_part_end_block": completed_block,
            "parent_checkpoint_manifest_sha256": parent_manifest_sha,
            "parent_run_name": parent_run_name,
            "contract": (
                "The combined trajectory is newly materialized in this immutable "
                "run; a resumed run also stores its checkpoint-boundary/suffix part."
            ),
        },
    )
    _write_crossings(destination / "crossing_diagnostics.tsv", events, diagnostics)
    _write_crossing_events(destination / "crossing_events.tsv", events)
    analysis = _analysis_summary(positions, md_block, len(events))
    maximum_bond_length = max(item.max_bond_length_nm for _, item in diagnostics)
    bond_limit = model.maximum_bond_length_nm
    bond_limit_violations = sum(
        item.max_bond_length_nm >= bond_limit for _, item in diagnostics
    )
    analysis.update(
        {
            "maximum_observed_bond_length_nm": maximum_bond_length,
            "configured_maximum_bond_length_nm": bond_limit,
            "bond_limit_violation_intervals": bond_limit_violations,
        }
    )
    write_json(destination / "analysis_summary.json", analysis)

    metadata = runtime_metadata(PROJECT_ROOT)
    actual_platform = simulation.context.getPlatform()
    platform_properties = {
        name: actual_platform.getPropertyValue(simulation.context, name)
        for name in actual_platform.getPropertyNames()
    }
    metadata.update(
        {
            "schema_version": 1,
            "config_schema_version": config.schema_version,
            "kind": "phase1_calibration_pilot",
            "config_sha256": config_hash,
            "source_config_sha256": sha256_file(source),
            "canonical_config_sha256": sha256_file(canonical_config),
            "requested_blocks": blocks,
            "completed_blocks": completed_block,
            "configured_blocks": config.dynamics.total_blocks,
            "completed_md_steps": (
                completed_block * config.dynamics.md_steps_per_block
            ),
            "saved_frames_including_initial": len(positions),
            "seeds": asdict(config.seeds),
            "derived_velocity_seed": derived_velocity_seed(
                config.seeds.integrator_seed
            ),
            "condition": asdict(config.condition),
            "initialization": initialization_metadata,
            "units": {
                "length": "nanometer",
                "energy": "kilojoule_per_mole",
                "time_step": "femtosecond",
                "collision_rate": "per_picosecond",
            },
            "time_mapping": {
                "status": "dimensionless_only",
                "physical_seconds_per_block": None,
                "reason": "polymer relaxation calibration has not passed",
            },
            "restart_lineage": {
                "resumed": loaded_checkpoint is not None,
                "resume_semantics": (
                    "exact_binary_context" if loaded_checkpoint is not None else None
                ),
                "integrator_rng_continuity": loaded_checkpoint is not None,
                "parent_run_name": parent_run_name,
                "parent_checkpoint_manifest_sha256": parent_manifest_sha,
                "parent_completed_block": start_block if loaded_checkpoint else None,
                "part_index": part_index,
                "portable_state_available_but_not_used": loaded_checkpoint is not None,
                "exactness_limitation": (
                    "Exact only for compatible OpenMM version, Platform properties, "
                    "and hardware; portable XML does not preserve stochastic RNG."
                ),
            },
            "wall_seconds": wall_seconds,
            "current_part_wall_seconds": current_wall_seconds,
            "throughput_md_steps_per_second": (
                completed_block * config.dynamics.md_steps_per_block / wall_seconds
            ),
            "throughput_bead_steps_per_second": (
                completed_block * config.dynamics.md_steps_per_block * model.n_beads
                / wall_seconds
            ),
            "requested_platform": config.platform.name,
            "actual_platform": actual_platform.getName(),
            "platform_properties": platform_properties,
            "production_gate_evaluated": False,
            "fail_closed": {
                "enabled": True,
                "terminated_on_crossing": terminated_on_crossing,
                "resume_allowed": not terminated_on_crossing,
            },
        }
    )
    write_json(destination / "metadata.json", metadata)
    atomic_write_text(destination / "environment.txt", _environment_text(metadata))
    summary = {
        "schema_version": 1,
        "status": (
            "failed_crossing"
            if terminated_on_crossing
            else (
                "resumed_pilot_complete"
                if loaded_checkpoint is not None
                else "pilot_complete"
            )
        ),
        "output_directory": destination.name,
        "n_beads": model.n_beads,
        "blocks": completed_block,
        "requested_blocks": blocks,
        "saved_frames_including_initial": len(positions),
        "crossing_count": len(events),
        "bond_limit_violation_intervals": bond_limit_violations,
        "production_gate_evaluated": False,
        "production_gate_passed": None,
        "resumed": loaded_checkpoint is not None,
        "completed_from_block": start_block,
        "part_index": part_index,
        "fail_closed": True,
    }
    if terminated_on_crossing:
        write_json(
            destination / "termination.json",
            {
                "schema_version": 1,
                "status": "failed_crossing",
                "completed_block": completed_block,
                "requested_blocks": blocks,
                "crossing_events": [_jsonable(event) for event in interval_events],
                "resume_allowed": False,
            },
        )
    write_json(destination / "summary.json", summary)
    write_json(destination / "manifest.json", artifact_manifest(destination))
    del simulation
    return summary
