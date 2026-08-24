from __future__ import annotations

from dataclasses import replace
import json
import unittest

from condensin_ii.motor import (
    EventType,
    MotorConfig,
    MotorMode,
    MotorState,
    MotorStatus,
    RemainderSide,
    advance,
    events_from_jsonl,
    events_from_tsv,
    events_to_jsonl,
    events_to_tsv,
    initial_state,
    precompute,
    verify_event_chain,
)


def config_for(mode: MotorMode | str, **overrides: object) -> MotorConfig:
    values: dict[str, object] = {
        "n_beads": 21,
        "initial_left": 9,
        "initial_right": 11,
        "mode": mode,
        "total_step_beads": 2,
        "endpoint_guard_beads": 1,
        "seed": 7,
    }
    values.update(overrides)
    return MotorConfig(**values)


class ExactSequenceTests(unittest.TestCase):
    def test_one_sided_left_exact_sequence(self) -> None:
        trajectory = precompute(config_for(MotorMode.ONE_SIDED_LEFT), max_events=3)
        self.assertEqual(trajectory.anchor_pairs, ((9, 11), (7, 11), (5, 11), (3, 11)))
        self.assertEqual([event.left_intake for event in trajectory.events], [2, 2, 2])
        self.assertEqual([event.right_intake for event in trajectory.events], [0, 0, 0])

    def test_one_sided_right_exact_sequence(self) -> None:
        trajectory = precompute(config_for(MotorMode.ONE_SIDED_RIGHT), max_events=3)
        self.assertEqual(trajectory.anchor_pairs, ((9, 11), (9, 13), (9, 15), (9, 17)))
        self.assertEqual([event.right_intake for event in trajectory.events], [2, 2, 2])

    def test_two_sided_even_sequence(self) -> None:
        trajectory = precompute(config_for(MotorMode.TWO_SIDED, total_step_beads=4), max_events=2)
        self.assertEqual(trajectory.anchor_pairs, ((9, 11), (7, 13), (5, 15)))
        self.assertEqual(
            [(event.left_intake, event.right_intake) for event in trajectory.events],
            [(2, 2), (2, 2)],
        )

    def test_two_sided_odd_remainder_alternates(self) -> None:
        trajectory = precompute(config_for(MotorMode.TWO_SIDED, total_step_beads=3), max_events=4)
        self.assertEqual(trajectory.anchor_pairs, ((9, 11), (7, 12), (6, 14), (4, 15), (3, 17)))
        self.assertEqual(
            [(event.left_intake, event.right_intake) for event in trajectory.events],
            [(2, 1), (1, 2), (2, 1), (1, 2)],
        )
        self.assertEqual(trajectory.final_state.remainder_side, RemainderSide.LEFT)

    def test_loop_length_is_monotonic_without_backsteps(self) -> None:
        for mode in (
            MotorMode.ONE_SIDED_LEFT,
            MotorMode.ONE_SIDED_RIGHT,
            MotorMode.TWO_SIDED,
        ):
            trajectory = precompute(config_for(mode, total_step_beads=3))
            lengths = [state.loop_length for state in trajectory.states]
            self.assertEqual(lengths, sorted(lengths))


class EndpointAndUnbindTests(unittest.TestCase):
    def test_exact_step_to_guard_is_allowed_then_motor_stops(self) -> None:
        config = config_for(
            MotorMode.ONE_SIDED_LEFT,
            initial_left=5,
            initial_right=11,
            total_step_beads=2,
            endpoint_guard_beads=1,
        )
        trajectory = precompute(config)
        self.assertEqual(trajectory.anchor_pairs, ((5, 11), (3, 11), (1, 11), (1, 11)))
        self.assertEqual(trajectory.events[-1].event_type, EventType.ENDPOINT_STOP)
        self.assertEqual(trajectory.final_state.status, MotorStatus.ENDPOINT_STOPPED)
        self.assertTrue(trajectory.final_state.bound)

    def test_two_sided_endpoint_step_is_all_or_nothing(self) -> None:
        config = config_for(
            MotorMode.TWO_SIDED,
            initial_left=2,
            initial_right=15,
            total_step_beads=3,
            endpoint_guard_beads=1,
        )
        trajectory = precompute(config)
        self.assertEqual(trajectory.anchor_pairs, ((2, 15), (2, 15)))
        self.assertEqual(trajectory.events[0].total_intake, 0)
        self.assertEqual(trajectory.events[0].event_type, EventType.ENDPOINT_STOP)

    def test_scheduled_unbind_after_exact_number_of_steps(self) -> None:
        config = config_for(MotorMode.ONE_SIDED_RIGHT, unbind_after_updates=2)
        trajectory = precompute(config)
        self.assertEqual(
            [event.event_type for event in trajectory.events],
            [EventType.STEP, EventType.STEP, EventType.UNBIND],
        )
        self.assertEqual(trajectory.final_state.age_updates, 2)
        self.assertFalse(trajectory.final_state.bound)
        self.assertEqual(trajectory.final_state.status, MotorStatus.UNBOUND)

    def test_zero_update_residence_unbinds_before_motion(self) -> None:
        trajectory = precompute(config_for(MotorMode.TWO_SIDED, unbind_after_updates=0))
        self.assertEqual(len(trajectory.events), 1)
        self.assertEqual(trajectory.events[0].event_type, EventType.UNBIND)
        self.assertEqual(trajectory.final_state.loop_length, 2)

    def test_terminal_advance_is_idempotent(self) -> None:
        trajectory = precompute(config_for(MotorMode.ONE_SIDED_LEFT))
        transition = advance(config_for(MotorMode.ONE_SIDED_LEFT), trajectory.final_state)
        self.assertIs(transition.state, trajectory.final_state)
        self.assertIsNone(transition.event)


class ReplayAndSerializationTests(unittest.TestCase):
    def test_config_and_state_json_are_canonical(self) -> None:
        config = config_for(MotorMode.TWO_SIDED, total_step_beads=3)
        state = precompute(config, max_events=1).final_state
        self.assertEqual(MotorConfig.from_json(config.to_json()), config)
        restored = MotorState.from_json(state.to_json(), config=config)
        self.assertEqual(restored, state)
        self.assertEqual(restored.to_json(), state.to_json())
        self.assertEqual(list(json.loads(state.to_json())), sorted(json.loads(state.to_json())))

    def test_odd_remainder_resume_matches_uninterrupted_run(self) -> None:
        config = config_for(MotorMode.TWO_SIDED, total_step_beads=3)
        full = precompute(config)
        prefix = precompute(config, max_events=3)
        checkpoint = MotorState.from_json(prefix.final_state.to_json(), config=config)
        suffix = precompute(config, state=checkpoint)

        combined_events = prefix.events + suffix.events
        self.assertEqual(combined_events, full.events)
        self.assertEqual(prefix.final_state.remainder_side, RemainderSide.RIGHT)
        self.assertEqual(suffix.final_state, full.final_state)
        self.assertEqual(events_to_jsonl(combined_events), events_to_jsonl(full.events))
        self.assertEqual(events_to_tsv(combined_events), events_to_tsv(full.events))

    def test_every_resume_cut_matches_full_log(self) -> None:
        config = config_for(MotorMode.ONE_SIDED_RIGHT, total_step_beads=3)
        full = precompute(config)
        for cut in range(len(full.events) + 1):
            prefix = precompute(config, max_events=cut)
            suffix = precompute(config, state=prefix.final_state)
            self.assertEqual(prefix.events + suffix.events, full.events)

    def test_jsonl_and_tsv_round_trip(self) -> None:
        events = precompute(config_for(MotorMode.TWO_SIDED, total_step_beads=3)).events
        self.assertEqual(events_from_jsonl(events_to_jsonl(events)), events)
        self.assertEqual(events_from_tsv(events_to_tsv(events)), events)

    def test_verify_event_chain_detects_tampering(self) -> None:
        config = config_for(MotorMode.ONE_SIDED_LEFT)
        start = initial_state(config)
        trajectory = precompute(config)
        self.assertEqual(
            verify_event_chain(config, start, trajectory.events),
            trajectory.final_state,
        )
        altered = list(trajectory.events)
        altered[0] = replace(altered[0], new_left=altered[0].new_left - 1)
        with self.assertRaisesRegex(ValueError, "diverges"):
            verify_event_chain(config, start, altered)

    def test_state_rejects_different_config_hash(self) -> None:
        config = config_for(MotorMode.TWO_SIDED)
        state = initial_state(config)
        other = config_for(MotorMode.TWO_SIDED, seed=8)
        with self.assertRaisesRegex(ValueError, "does not belong"):
            MotorState.from_json(state.to_json(), config=other)


class MixedModeTests(unittest.TestCase):
    def test_fixed_seed_replays_selected_mode_and_log(self) -> None:
        config = config_for(MotorMode.MIXED, total_step_beads=3, seed=12345)
        first = precompute(config)
        second = precompute(config)
        self.assertEqual(first.initial_state, second.initial_state)
        self.assertEqual(events_to_jsonl(first.events), events_to_jsonl(second.events))
        self.assertNotEqual(first.initial_state.selected_mode, MotorMode.MIXED)

    def test_fraction_extremes_select_expected_modes(self) -> None:
        two_sided = config_for(MotorMode.MIXED, two_sided_fraction=1.0)
        self.assertEqual(initial_state(two_sided).selected_mode, MotorMode.TWO_SIDED)

        left = config_for(
            MotorMode.MIXED,
            two_sided_fraction=0.0,
            one_sided_left_fraction=1.0,
        )
        self.assertEqual(initial_state(left).selected_mode, MotorMode.ONE_SIDED_LEFT)

        right = config_for(
            MotorMode.MIXED,
            two_sided_fraction=0.0,
            one_sided_left_fraction=0.0,
        )
        self.assertEqual(initial_state(right).selected_mode, MotorMode.ONE_SIDED_RIGHT)


class ValidationTests(unittest.TestCase):
    def test_invalid_configs_are_rejected(self) -> None:
        invalid_overrides = (
            {"n_beads": 1},
            {"n_beads": 21.0},
            {"initial_left": 11},
            {"initial_right": 9},
            {"initial_left": 9.0},
            {"total_step_beads": 0},
            {"endpoint_guard_beads": -1},
            {"endpoint_guard_beads": 10},
            {"unbind_after_updates": -1},
            {"two_sided_fraction": 1.1},
            {"one_sided_left_fraction": -0.1},
            {"seed": -1},
            {"endpoint_policy": "partial_step"},
        )
        for overrides in invalid_overrides:
            with self.subTest(overrides=overrides), self.assertRaises(ValueError):
                config_for(MotorMode.TWO_SIDED, **overrides)

    def test_invalid_state_is_rejected_before_advance(self) -> None:
        config = config_for(MotorMode.TWO_SIDED)
        state = initial_state(config)
        with self.assertRaisesRegex(ValueError, "ordering"):
            advance(config, replace(state, left=state.right))

    def test_precompute_rejects_bad_event_limit(self) -> None:
        with self.assertRaises(ValueError):
            precompute(config_for(MotorMode.TWO_SIDED), max_events=-1)


if __name__ == "__main__":
    unittest.main()
