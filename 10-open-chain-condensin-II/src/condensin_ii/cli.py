"""Command-line entry points for Phase 0–2."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import shutil
from typing import Sequence

import numpy as np

from .config import dump_config, load_config
from .collision_runner import build_collision_matrix_specs, run_collision_matrix
from .coupled import coupled_dry_run_from_path
from .equilibrium_runner import ShapeSamplerProtocol, run_shape_sampler
from .hdf5io import LEFTrajectory, write_lef_trajectory
from .motor import MotorConfig, events_to_jsonl, events_to_tsv, precompute
from .phase0 import run_phase0_smoke
from .provenance import (
    artifact_manifest,
    atomic_write_text,
    config_sha256,
    create_run_directory,
    runtime_metadata,
    snapshot_source_tree,
    write_json,
)
from .runner import calibration_dry_run, run_calibration_pilot


PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _motor_generate(config_path: Path, output_override: Path | None) -> int:
    config = load_config(config_path)
    if not config.motor.enabled:
        raise ValueError("motor-generate requires motor.enabled=true")
    runtime_config = MotorConfig(
        n_beads=config.polymer.n_beads,
        initial_left=config.motor.initial_left_bead,
        initial_right=config.motor.initial_right_bead,
        mode=config.motor.mode,
        total_step_beads=config.motor_step_beads,
        endpoint_guard_beads=config.polymer.endpoint_guard_beads,
        unbind_after_updates=config.motor.unbind_after_updates,
        two_sided_fraction=(
            config.motor.two_sided_fraction
            if config.motor.two_sided_fraction is not None
            else 0.5
        ),
        seed=config.seeds.motor_seed,
    )
    trajectory = precompute(runtime_config, max_events=config.motor.max_updates)
    destination = output_override or (
        PROJECT_ROOT / config.output.directory / config.output.run_name
    )
    run_dir = create_run_directory(destination)
    snapshot_source_tree(PROJECT_ROOT, run_dir / "source_snapshot")
    shutil.copyfile(config_path, run_dir / "config.input.yaml")
    dump_config(config, run_dir / "config.resolved.yaml")
    sha = config_sha256(asdict(config))

    atomic_write_text(run_dir / "motor_config.json", runtime_config.to_json())
    atomic_write_text(run_dir / "motor_state.json", trajectory.final_state.to_json())
    atomic_write_text(run_dir / "motor_events.jsonl", events_to_jsonl(trajectory.events))
    atomic_write_text(run_dir / "motor_events.tsv", events_to_tsv(trajectory.events))
    states = trajectory.states
    blocks_per_update = config.dynamics.blocks_per_motor_update
    write_lef_trajectory(
        run_dir / "lef_trajectory.h5",
        LEFTrajectory(
            anchors_bead=np.array([(state.left, state.right) for state in states]),
            bound=np.array([state.bound for state in states], dtype=bool),
            update_id=np.array([state.update_id for state in states]),
            md_block=np.arange(len(states), dtype=np.int64) * blocks_per_update,
            config_sha256=sha,
        ),
    )
    metadata = runtime_metadata(PROJECT_ROOT)
    metadata.update(
        {
            "schema_version": 1,
            "config_schema_version": config.schema_version,
            "config_sha256": sha,
            "motor_config_sha256": runtime_config.sha256,
            "selected_mode": trajectory.initial_state.selected_mode.value,
            "configured_motor_mode": config.motor.mode,
            "two_sided_fraction": config.motor.two_sided_fraction,
            "condition": asdict(config.condition),
            "events": len(trajectory.events),
            "terminal": trajectory.final_state.terminal,
            "seeds": asdict(config.seeds),
            "initialization": {
                "method": "pure_motor_precomputation",
                "initialization_seed_consumed": False,
                "motor_seed_consumed": True,
            },
            "units": {
                "anchor": "zero_based_bead_index",
                "motor_step": "bead",
                "md_block": "simulation_block",
            },
            "time_mapping": {
                "status": "dimensionless_only",
                "physical_seconds_per_block": None,
            },
        }
    )
    write_json(run_dir / "metadata.json", metadata)
    write_json(run_dir / "manifest.json", artifact_manifest(run_dir))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="condensin-ii")
    subparsers = parser.add_subparsers(dest="command", required=True)

    phase0 = subparsers.add_parser("phase0-smoke", help="verify installation and APIs")
    phase0.add_argument("--out", type=Path, required=True)
    phase0.add_argument(
        "--platforms",
        nargs="+",
        choices=("Reference", "CPU", "CUDA"),
        default=("Reference", "CPU", "CUDA"),
    )

    motor = subparsers.add_parser("motor-generate", help="precompute a 1D motor trajectory")
    motor.add_argument("--config", type=Path, required=True)
    motor.add_argument("--out", type=Path)

    calibration = subparsers.add_parser(
        "calibrate-polymer",
        help="plan or run the bounded motor-off Phase-1 calibration pilot",
    )
    calibration.add_argument("--config", type=Path, required=True)
    calibration.add_argument("--out", type=Path)
    calibration.add_argument("--max-blocks", type=int)
    calibration.add_argument(
        "--resume-from",
        type=Path,
        help="exact-resume from a verified prior run/checkpoint into a new --out",
    )
    calibration.add_argument("--dry-run", action="store_true")
    calibration.add_argument(
        "--initial-shape-run",
        type=Path,
        help="start from a manifest-complete fixed-bond sampler checkpoint",
    )

    coupled = subparsers.add_parser(
        "coupled-dry-run",
        help="precompute the Phase-3 motor/resource plan without starting MD",
    )
    coupled.add_argument("--config", type=Path, required=True)

    collision = subparsers.add_parser(
        "collision-stress",
        help="run the targeted two-segment numerical uncrossability matrix",
    )
    collision.add_argument("--out", type=Path, required=True)
    collision.add_argument(
        "--platform",
        choices=("Reference", "CPU", "CUDA"),
        default="CPU",
    )
    collision.add_argument("--device-index", type=int, default=0)
    collision.add_argument("--precision", choices=("single", "mixed", "double"), default="mixed")
    collision.add_argument("--workers", type=int, default=8)
    collision.add_argument("--replicates-per-cell", type=int, default=20)
    collision.add_argument("--seed-base", type=int, default=71_000)

    sampler = subparsers.add_parser(
        "sample-equilibrium",
        help="run the fixed-end canonical shape sampler before Langevin burn-in",
    )
    sampler.add_argument("--config", type=Path, required=True)
    sampler.add_argument("--out", type=Path, required=True)
    sampler.add_argument("--moves", type=int, required=True)
    sampler.add_argument("--seed", type=int, required=True)
    sampler.add_argument("--sample-every", type=int, default=100)
    sampler.add_argument("--checkpoint-every", type=int, default=10_000)
    sampler.add_argument("--maximum-angle", type=float, default=0.5)
    sampler.add_argument("--minimum-span", type=int, default=2)
    sampler.add_argument("--maximum-span", type=int)
    sampler.add_argument("--resume-from", type=Path)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    arguments = build_parser().parse_args(argv)
    if arguments.command == "phase0-smoke":
        summary = run_phase0_smoke(arguments.out, platforms=arguments.platforms)
        return 0 if summary["phase0_gate"]["status"] == "pass" else 1
    if arguments.command == "motor-generate":
        return _motor_generate(arguments.config, arguments.out)
    if arguments.command == "calibrate-polymer":
        config = load_config(arguments.config)
        if arguments.dry_run:
            if arguments.resume_from is not None:
                raise ValueError("--dry-run and --resume-from are mutually exclusive")
            print(json.dumps(calibration_dry_run(config), indent=2, sort_keys=True))
            return 0
        if arguments.resume_from is not None and arguments.out is None:
            raise ValueError("--resume-from requires an explicit new --out directory")
        destination = arguments.out or (
            PROJECT_ROOT / config.output.directory / config.output.run_name
        )
        summary = run_calibration_pilot(
            arguments.config,
            destination,
            max_blocks=arguments.max_blocks,
            resume_from=arguments.resume_from,
            initial_shape_run=arguments.initial_shape_run,
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 1 if summary["status"] == "failed_crossing" else 0
    if arguments.command == "coupled-dry-run":
        print(
            json.dumps(
                coupled_dry_run_from_path(arguments.config),
                indent=2,
                sort_keys=True,
            )
        )
        return 0
    if arguments.command == "collision-stress":
        report = run_collision_matrix(
            arguments.out,
            specs=build_collision_matrix_specs(
                replicates_per_cell=arguments.replicates_per_cell,
                seed_base=arguments.seed_base,
            ),
            platform_name=arguments.platform,
            device_index=arguments.device_index,
            precision=arguments.precision,
            workers=arguments.workers,
        )
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0 if report["status"] == "pass" else 1
    if arguments.command == "sample-equilibrium":
        summary = run_shape_sampler(
            arguments.config,
            arguments.out,
            target_moves=arguments.moves,
            checkpoint_every_moves=arguments.checkpoint_every,
            protocol=ShapeSamplerProtocol(
                seed=arguments.seed,
                sample_every_moves=arguments.sample_every,
                maximum_angle_radians=arguments.maximum_angle,
                minimum_span_beads=arguments.minimum_span,
                maximum_span_beads=arguments.maximum_span,
            ),
            resume_from=arguments.resume_from,
        )
        print(json.dumps(summary, indent=2, sort_keys=True))
        return 0
    raise AssertionError(f"unhandled command: {arguments.command}")
