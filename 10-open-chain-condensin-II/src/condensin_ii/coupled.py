"""Read-only resource planning for a coupled motor/polymer pilot.

This module intentionally imports neither OpenMM nor polychrom.  A dry run
validates the shared configuration and precomputes only the deterministic 1D
motor trajectory; it never creates an OpenMM ``Context`` or advances MD.
"""

from __future__ import annotations

from dataclasses import asdict
import math
from pathlib import Path
from typing import Any

from .config import SimulationConfig, load_config
from .motor import EventType, MotorConfig, precompute
from .provenance import config_sha256


MOLAR_GAS_CONSTANT_KJ_PER_MOL_K = 0.00831446261815324
IMMEDIATE_ACTIVATION_MAX_ENERGY_KBT = 5.0


def _motor_config(config: SimulationConfig) -> MotorConfig:
    """Translate the versioned YAML schema into the pure motor schema."""

    return MotorConfig(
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


def _u_shape_position_nm(config: SimulationConfig, bead_index: int) -> tuple[float, ...]:
    """Evaluate the same positive-z U curve used by ``polymer.u_shaped_chain``."""

    radius = config.geometry.endpoint_separation_nm / 2.0
    total = (config.polymer.n_beads - 1) * config.polymer.bond_length_nm
    arc = math.pi * radius
    if arc >= total:
        raise ValueError("endpoint separation leaves no contour for the two U arms")
    arm = (total - arc) / 2.0
    distance = bead_index * config.polymer.bond_length_nm
    if distance <= arm:
        return (-radius, 0.0, distance)
    if distance <= arm + arc:
        angle = math.pi - (distance - arm) / radius
        return (
            radius * math.cos(angle),
            0.0,
            arm + radius * math.sin(angle),
        )
    return (radius, 0.0, total - distance)


def _slip_link_activation_report(config: SimulationConfig) -> dict[str, Any]:
    left = _u_shape_position_nm(config, config.motor.initial_left_bead)
    right = _u_shape_position_nm(config, config.motor.initial_right_bead)
    distance_nm = math.dist(left, right)
    extension_nm = distance_nm - config.slip_link.equilibrium_length_nm
    harmonic_energy = (
        0.5 * config.slip_link.stiffness_kj_per_mol_nm2 * extension_nm**2
    )
    thermal_energy = (
        MOLAR_GAS_CONSTANT_KJ_PER_MOL_K * config.dynamics.temperature_kelvin
    )
    energy_kbt = harmonic_energy / thermal_energy
    within_capture_radius = distance_nm <= config.slip_link.capture_radius_nm
    high_strain = energy_kbt > IMMEDIATE_ACTIVATION_MAX_ENERGY_KBT
    applicable = config.condition.bridge_present
    safe_immediately = (
        within_capture_radius and not high_strain if applicable else None
    )
    return {
        "applicable": applicable,
        "initialization_geometry": "u_shape_endpoints_z0_midpoint_positive_z",
        "initial_anchor_beads": [
            config.motor.initial_left_bead,
            config.motor.initial_right_bead,
        ],
        "initial_anchor_distance_nm": distance_nm,
        "equilibrium_length_nm": config.slip_link.equilibrium_length_nm,
        "initial_extension_nm": extension_nm,
        "initial_harmonic_energy_kj_per_mol": harmonic_energy,
        "temperature_kelvin": config.dynamics.temperature_kelvin,
        "initial_harmonic_energy_kbt": energy_kbt,
        "high_strain_threshold_kbt": IMMEDIATE_ACTIVATION_MAX_ENERGY_KBT,
        "high_initial_strain": high_strain if applicable else None,
        "capture_radius_nm": config.slip_link.capture_radius_nm,
        "initially_within_capture_radius": (
            within_capture_radius if applicable else None
        ),
        "safe_to_activate_immediately": safe_immediately,
        "pre_equilibration_blocks": config.slip_link.pre_equilibration_blocks,
        "activation_ramp_blocks": config.slip_link.activation_ramp_blocks,
        "required_protocol": (
            "pre_equilibrate_without_slip_link_then_require_capture_then_ramp_stiffness"
            if applicable
            else "not_applicable_no_bridge"
        ),
        "capture_must_be_rechecked_after_pre_equilibration": applicable,
    }


def coupled_dry_run(config: SimulationConfig) -> dict[str, Any]:
    """Return a deterministic Phase-3 plan without initializing a device.

    The trajectory-size estimate is deliberately a lower bound: it counts only
    raw float32 Cartesian coordinates and excludes HDF5 metadata, compression
    buffers, observables, checkpoints, and motor-event tables.  Wall time and
    VRAM are left to a short device benchmark instead of being guessed.
    """

    config.validate()
    total_scheduled_update_slots = (
        config.dynamics.total_blocks // config.dynamics.blocks_per_motor_update
    )
    activation_report = _slip_link_activation_report(config)
    activation_protocol_blocks = (
        config.slip_link.pre_equilibration_blocks
        + config.slip_link.activation_ramp_blocks
        if config.condition.bridge_present
        else 0
    )
    post_protocol_blocks = config.dynamics.total_blocks - activation_protocol_blocks
    post_protocol_update_slots = (
        post_protocol_blocks // config.dynamics.blocks_per_motor_update
    )
    if config.condition.active_extrusion:
        update_budget = min(post_protocol_update_slots, config.motor.max_updates)
        runtime_motor = _motor_config(config)
        trajectory = precompute(runtime_motor, max_events=update_budget)
        successful_steps = sum(
            event.event_type is EventType.STEP for event in trajectory.events
        )
        motor_updates = post_protocol_update_slots
        precomputed_events = len(trajectory.events)
        selected_motor_mode = trajectory.initial_state.selected_mode.value
        terminal_motor_status = trajectory.final_state.status.value
        unique_candidate_bonds = len(trajectory.unique_anchor_pairs)
    else:
        update_budget = 0
        successful_steps = 0
        motor_updates = 0
        precomputed_events = 0
        selected_motor_mode = config.condition.motor_activity
        terminal_motor_status = (
            "not_loaded"
            if not config.condition.bridge_present
            else config.condition.motor_activity
        )
        unique_candidate_bonds = int(config.condition.bridge_present)

    saved_frames = 1 + config.dynamics.total_blocks // config.dynamics.save_every_blocks
    coordinate_bytes = saved_frames * config.polymer.n_beads * 3 * 4
    requested_platform: dict[str, Any] = {
        "name": config.platform.name,
        "precision": config.platform.precision,
        "device_index": config.platform.device_index,
    }

    return {
        "schema_version": 1,
        "phase": 3,
        "stage_directory": "04-coupled-pilot",
        "mode": "dry_run",
        "config_sha256": config_sha256(asdict(config)),
        "condition": {
            "condition_id": config.condition.condition_id,
            "scientific_role": config.condition.scientific_role,
            "motor_activity": config.condition.motor_activity,
            "bridge_present": config.condition.bridge_present,
            "active_extrusion": config.condition.active_extrusion,
        },
        "n_beads": config.polymer.n_beads,
        "total_blocks": config.dynamics.total_blocks,
        "md_steps_per_block": config.dynamics.md_steps_per_block,
        "total_md_steps": (
            config.dynamics.total_blocks * config.dynamics.md_steps_per_block
        ),
        "scheduled_motor_update_slots": total_scheduled_update_slots,
        "activation_protocol_blocks": activation_protocol_blocks,
        "post_protocol_blocks": post_protocol_blocks,
        "post_protocol_motor_update_slots": post_protocol_update_slots,
        "motor_updates": motor_updates,
        "motor_update_budget": update_budget,
        "precomputed_motor_events": precomputed_events,
        "precomputed_step_events": successful_steps,
        "selected_motor_mode": selected_motor_mode,
        "terminal_motor_status": terminal_motor_status,
        "unique_candidate_bonds": unique_candidate_bonds,
        "saved_frames": saved_frames,
        "trajectory_bytes_lower_bound": coordinate_bytes,
        "trajectory_lower_bound_assumption": (
            "float32 xyz only; excludes HDF5 overhead, metadata, checkpoints, "
            "observables, and motor tables"
        ),
        "requested_platform": requested_platform,
        "geometry_forces": {
            "internal_curtain_body_force_pn": list(config.geometry.body_force_pn),
            "endpoint_constant_force_pn": config.geometry.endpoint_constant_force_pn,
            "endpoint_force_application": "equal_and_opposite_along_x",
        },
        "slip_link_activation": activation_report,
        "pilot_ready_for_activation": (
            activation_report["safe_to_activate_immediately"] is not False
        ),
        "benchmark_required": True,
        "creates_openmm_context": False,
        "runs_md": False,
    }


def coupled_dry_run_from_path(path: str | Path) -> dict[str, Any]:
    """Load a YAML configuration and return :func:`coupled_dry_run`."""

    return coupled_dry_run(load_config(path))
