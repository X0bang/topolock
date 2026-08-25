"""Exact-resume equivalence probe for energy-limited multi-cycle coupling."""

from __future__ import annotations

from dataclasses import asdict
import logging
from pathlib import Path
from typing import Literal, Sequence

import numpy as np
import openmm
from openmm import unit

from .bridge_cycle import BondPair, expand_step_event
from .bridge_response import BridgeCandidate, MOLAR_GAS_CONSTANT_KJ_PER_MOL_K
from .checkpoint import load_checkpoint, restore_exact, save_checkpoint, sha256_file
from .config import SimulationConfig
from .coupled import _motor_config
from .crossing import detect_crossings
from .motor import MotorEvent, MotorState, events_to_jsonl, precompute
from .polymer import create_polychrom_simulation, geometry_from_config, model_from_config
from .provenance import config_sha256, sha256_bytes


def _candidate_force(
    pairs: Sequence[BondPair], candidate: BridgeCandidate
) -> openmm.CustomBondForce:
    force = openmm.CustomBondForce("0.5*k*(r-r0)^2")
    force.setName("energy_limited_multicycle_slip_link")
    force.addPerBondParameter("k")
    force.addPerBondParameter("r0")
    for pair in pairs:
        force.addBond(*pair, (0.0, candidate.equilibrium_length_nm))
    return force


def _all_pairs(initial: BondPair, events: Sequence[MotorEvent]) -> tuple[BondPair, ...]:
    ordered = [initial]
    for event in events:
        ordered.extend(expand_step_event(event))
    if len(set(ordered)) != len(ordered):
        raise ValueError("multi-cycle candidate pairs must be unique")
    return tuple(ordered)


class _ProtocolEngine:
    def __init__(
        self,
        positions_nm: np.ndarray,
        config: SimulationConfig,
        candidate: BridgeCandidate,
        pairs: tuple[BondPair, ...],
        *,
        integrator_seed: int,
        platform_name: Literal["Reference", "CPU", "CUDA"],
        device_index: int,
        precision: Literal["single", "mixed", "double"],
    ) -> None:
        self.config = config
        self.candidate = candidate
        self.model = model_from_config(config)
        self.pairs = pairs
        self.pair_to_index = {pair: index for index, pair in enumerate(pairs)}
        self.force = _candidate_force(pairs, candidate)
        prior_disable = logging.root.manager.disable
        logging.disable(logging.INFO)
        self.simulation = create_polychrom_simulation(
            self.model,
            positions_nm,
            geometry=geometry_from_config(config),
            extra_forces=(self.force,),
            platform_name=platform_name,
            device_index=device_index,
            precision=precision,
            collision_rate_per_picosecond=candidate.collision_rate_per_picosecond,
            timestep_femtoseconds=candidate.timestep_femtoseconds,
            integrator_seed=integrator_seed,
            reporters=(),
        )
        logging.disable(prior_disable)
        self.previous = np.asarray(positions_nm, dtype=np.float64).copy()
        self.active_pair: BondPair | None = None
        self.completed_blocks = 0
        self.crossings = 0
        self.maximum_bond_length_nm = 0.0
        self.stage_positive_work_kbt: list[float] = []

    def _distance(self, pair: BondPair) -> float:
        return float(np.linalg.norm(self.previous[pair[1]] - self.previous[pair[0]]))

    def _set_k(self, pair: BondPair, value: float) -> tuple[float, float]:
        index = self.pair_to_index[pair]
        left, right, parameters = self.force.getBondParameters(index)
        prior = float(parameters[0])
        work = 0.5 * (value - prior) * (
            self._distance(pair) - self.candidate.equilibrium_length_nm
        ) ** 2
        self.force.setBondParameters(
            index,
            left,
            right,
            (value, self.candidate.equilibrium_length_nm),
        )
        return work, max(work, 0.0)

    def _advance(self, changes: Sequence[tuple[BondPair, float]]) -> float:
        positive = 0.0
        for pair, value in changes:
            _, inserted = self._set_k(pair, value)
            positive += inserted
        self.force.updateParametersInContext(self.simulation.context)
        prior_disable = logging.root.manager.disable
        logging.disable(logging.INFO)
        current = np.asarray(
            self.simulation.do_block(
                self.candidate.md_steps_per_block, save=False
            )["pos"],
            dtype=np.float64,
        )
        logging.disable(prior_disable)
        events, diagnostics = detect_crossings(
            self.previous,
            current,
            interval_index=self.completed_blocks,
            cell_size_nm=self.model.excluded_diameter_nm,
        )
        self.completed_blocks += 1
        self.crossings += len(events)
        self.maximum_bond_length_nm = max(
            self.maximum_bond_length_nm, diagnostics.max_bond_length_nm
        )
        self.previous = current
        if events:
            raise RuntimeError("fail-closed crossing detected during coupled protocol")
        if diagnostics.max_bond_length_nm >= self.model.maximum_bond_length_nm:
            raise RuntimeError("bond-extension gate failed during coupled protocol")
        return positive

    def activate_initial(self, pair: BondPair) -> None:
        for _ in range(self.candidate.pre_equilibration_blocks):
            self._advance(())
        if self._distance(pair) > self.candidate.capture_radius_nm:
            raise RuntimeError("initial slip-link capture recheck failed")
        positive = 0.0
        for block in range(1, self.candidate.activation_ramp_blocks + 1):
            positive += self._advance(
                (
                    (
                        pair,
                        self.candidate.stiffness_kj_per_mol_nm2
                        * block
                        / self.candidate.activation_ramp_blocks,
                    ),
                )
            )
        self._commit_stage_work(positive)
        self.active_pair = pair

    def crossfade(self, new_pair: BondPair) -> None:
        if self.active_pair is None:
            raise RuntimeError("cannot crossfade an inactive slip-link")
        old_pair = self.active_pair
        positive = 0.0
        for block in range(1, self.candidate.crossfade_ramp_blocks + 1):
            fraction = block / self.candidate.crossfade_ramp_blocks
            positive += self._advance(
                (
                    (
                        old_pair,
                        self.candidate.stiffness_kj_per_mol_nm2 * (1.0 - fraction),
                    ),
                    (
                        new_pair,
                        self.candidate.stiffness_kj_per_mol_nm2 * fraction,
                    ),
                )
            )
        self.active_pair = new_pair
        for _ in range(self.candidate.hold_blocks):
            positive += self._advance(
                ((new_pair, self.candidate.stiffness_kj_per_mol_nm2),)
            )
        self._commit_stage_work(positive)

    def _commit_stage_work(self, work_kj_per_mol: float) -> None:
        thermal = (
            MOLAR_GAS_CONSTANT_KJ_PER_MOL_K
            * self.config.dynamics.temperature_kelvin
        )
        work_kbt = work_kj_per_mol / thermal
        self.stage_positive_work_kbt.append(work_kbt)
        if work_kbt > self.candidate.work_budget_kbt:
            raise RuntimeError("positive parameter-work gate failed")

    def execute_event(self, event: MotorEvent) -> None:
        for pair in expand_step_event(event):
            self.crossfade(pair)
        if self.active_pair != (event.new_left, event.new_right):
            raise RuntimeError("3D active pair diverged from committed motor event")

    def synchronize_force_object(self, active_pair: BondPair) -> None:
        """Restore Python-side Force parameters before loading a Context checkpoint."""

        for pair, index in self.pair_to_index.items():
            left, right, _ = self.force.getBondParameters(index)
            value = (
                self.candidate.stiffness_kj_per_mol_nm2
                if pair == active_pair
                else 0.0
            )
            self.force.setBondParameters(
                index,
                left,
                right,
                (value, self.candidate.equilibrium_length_nm),
            )
        self.active_pair = active_pair

    def positions(self) -> np.ndarray:
        state = self.simulation.context.getState(positions=True)
        return np.asarray(
            state.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
            dtype=np.float64,
        )


def run_exact_resume_equivalence(
    positions_nm: np.ndarray,
    config: SimulationConfig,
    candidate: BridgeCandidate,
    checkpoint_dir: str | Path,
    *,
    total_cycles: int = 2,
    split_after_cycles: int = 1,
    platform_name: Literal["Reference", "CPU", "CUDA"] = "CPU",
    device_index: int = 0,
    precision: Literal["single", "mixed", "double"] = "mixed",
) -> dict[str, object]:
    """Compare uninterrupted continuation with exact binary resume."""

    if not 1 <= split_after_cycles < total_cycles:
        raise ValueError("split_after_cycles must lie in [1, total_cycles)")
    candidate.validate()
    config.validate()
    motor_config = _motor_config(config)
    trajectory = precompute(motor_config, max_events=total_cycles)
    if len(trajectory.events) != total_cycles:
        raise ValueError("motor terminated before requested checkpoint probe cycles")
    initial_pair = (
        trajectory.initial_state.left,
        trajectory.initial_state.right,
    )
    pairs = _all_pairs(initial_pair, trajectory.events)
    trajectory_text = events_to_jsonl(trajectory.events)
    trajectory_sha = sha256_bytes(trajectory_text.encode("utf-8"))
    protocol_hash = config_sha256(
        {
            "simulation_config": asdict(config),
            "candidate": asdict(candidate),
            "pairs": pairs,
            "total_cycles": total_cycles,
        }
    )
    main = _ProtocolEngine(
        positions_nm,
        config,
        candidate,
        pairs,
        integrator_seed=config.seeds.integrator_seed,
        platform_name=platform_name,
        device_index=device_index,
        precision=precision,
    )
    main.activate_initial(initial_pair)
    for event in trajectory.events[:split_after_cycles]:
        main.execute_event(event)
    split_state: MotorState = trajectory.states[split_after_cycles]
    manifest = save_checkpoint(
        checkpoint_dir,
        context=main.simulation.context,
        motor_state=split_state,
        config_sha256=protocol_hash,
        trajectory_sha256=trajectory_sha,
        last_committed_event_id=split_after_cycles - 1,
        motor_config=motor_config,
    )
    checkpoint_manifest_sha = sha256_file(Path(checkpoint_dir) / "latest.json")

    resumed = _ProtocolEngine(
        positions_nm,
        config,
        candidate,
        pairs,
        integrator_seed=config.seeds.integrator_seed,
        platform_name=platform_name,
        device_index=device_index,
        precision=precision,
    )
    resumed.synchronize_force_object((split_state.left, split_state.right))
    loaded = load_checkpoint(
        checkpoint_dir,
        expected_config_sha256=protocol_hash,
        expected_trajectory_sha256=trajectory_sha,
        expected_next_update_id=split_after_cycles,
        expected_last_committed_event_id=split_after_cycles - 1,
        motor_config=motor_config,
    )
    restore_exact(resumed.simulation.context, loaded)
    resumed.previous = resumed.positions()
    resumed.completed_blocks = main.completed_blocks
    resumed.simulation.block = main.completed_blocks
    resumed.simulation.step = (
        main.completed_blocks * candidate.md_steps_per_block
    )

    suffix_events = trajectory.events[split_after_cycles:]
    main_suffix_work_start = len(main.stage_positive_work_kbt)
    for event in suffix_events:
        main.execute_event(event)
        resumed.execute_event(event)
    main_positions = main.positions()
    resumed_positions = resumed.positions()
    max_abs = float(np.max(np.abs(main_positions - resumed_positions)))
    exact = bool(np.array_equal(main_positions, resumed_positions))
    result = {
        "schema_version": 1,
        "kind": "phase3_multicycle_exact_checkpoint_equivalence",
        "platform": main.simulation.context.getPlatform().getName(),
        "total_cycles": total_cycles,
        "split_after_cycles": split_after_cycles,
        "final_motor_state": trajectory.final_state.to_dict(),
        "checkpoint_manifest_sha256": checkpoint_manifest_sha,
        "checkpoint_binary_sha256": manifest.artifacts["binary"].sha256,
        "integrator_rng_restored_from_binary_checkpoint": True,
        "ccd_previous_frame_reconstructed_from_exact_checkpoint": True,
        "main_completed_blocks": main.completed_blocks,
        "resumed_completed_blocks": resumed.completed_blocks,
        "main_crossings": main.crossings,
        "resumed_suffix_crossings": resumed.crossings,
        "main_maximum_bond_length_nm": main.maximum_bond_length_nm,
        "resumed_suffix_maximum_bond_length_nm": resumed.maximum_bond_length_nm,
        "main_suffix_positive_work_kbt": main.stage_positive_work_kbt[
            main_suffix_work_start:
        ],
        "resumed_suffix_positive_work_kbt": resumed.stage_positive_work_kbt,
        "final_positions_array_equal": exact,
        "maximum_absolute_position_difference_nm": max_abs,
        "passed": (
            exact
            and main.crossings == 0
            and resumed.crossings == 0
            and main.completed_blocks == resumed.completed_blocks
            and main.stage_positive_work_kbt[main_suffix_work_start:]
            == resumed.stage_positive_work_kbt
        ),
        "coupled_readiness": False,
    }
    del main
    del resumed
    return result
