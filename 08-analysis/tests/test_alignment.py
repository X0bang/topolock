from __future__ import annotations

import copy
import unittest

from helpers import load_features
from topolock_integration.alignment import (
    ResumeSegment, align_ctd_events_to_frames, align_motor_events_to_frames,
    validate_resume_chain,
)
from topolock_integration.errors import AlignmentError
from topolock_integration.integration import _validate_real_ctd_alignment


DIGEST_A = "a" * 64
DIGEST_B = "b" * 64
DIGEST_C = "c" * 64
FIXTURE_CONFIG = load_features()[0]["config_sha256"]


def segment(name: str, parent: str | None, start: int, end: int) -> ResumeSegment:
    return ResumeSegment(
        name, parent, DIGEST_A, start, end, 2, DIGEST_B, DIGEST_B,
        DIGEST_C, DIGEST_B,
        DIGEST_C if parent else None, DIGEST_B if parent else None,
    )


def state_event(event_id: int, block: int, state: dict) -> dict:
    return {
        "event_id": event_id, "event_effective_md_block": block,
        "config_sha256": FIXTURE_CONFIG, "run_id": "synthetic-e2e",
        "state_after": copy.deepcopy(state),
    }


def ctd_event(event_id: int, block: int, transition: str, state: dict) -> dict:
    event = state_event(event_id, block, state)
    event["transition"] = transition
    return event


def ctd_off() -> dict:
    return {
        "mode": "off", "line_id": "off", "bridge_count": 0,
        "capture_fraction": 0.0, "residence_blocks": 0.0,
    }


def explicit_ctd(residence: float, *, capture: float = 0.4, n_prot: int = 20) -> dict:
    return {
        "mode": "explicit_particles", "line_id": "explicit-particles",
        "bridge_count": 2, "capture_fraction": capture,
        "residence_blocks": residence, "n_prot": n_prot,
    }


class AlignmentTests(unittest.TestCase):
    def test_motor_events_align_at_explicit_boundaries(self):
        features = load_features()
        events = [state_event(index, feature["md_block"], feature["motor_state"]) for index, feature in enumerate(features[1:])]
        aligned = align_motor_events_to_frames(features, events, initial_motor_state=features[0]["motor_state"])
        self.assertEqual([item["latest_motor_event_id"] for item in aligned], [None, 0, 1, 2])

    def test_ctd_bind_continuation_reset_unbind_and_same_block_order(self):
        features = load_features()
        states = [
            ctd_off(), explicit_ctd(1, capture=0.4),
            explicit_ctd(1, capture=0.7), ctd_off(),
        ]
        for feature, state in zip(features, states, strict=True):
            feature["ctd_state"] = state
        events = [
            ctd_event(0, 1, "bind", explicit_ctd(0, capture=0.3)),
            ctd_event(1, 3, "continuation", explicit_ctd(2, capture=0.5)),
            ctd_event(2, 3, "reset", explicit_ctd(0, capture=0.6)),
            ctd_event(3, 5, "unbind", ctd_off()),
        ]
        aligned = align_ctd_events_to_frames(features, events, initial_ctd_state=ctd_off())
        self.assertEqual([item["latest_ctd_event_id"] for item in aligned], [None, 0, 2, 3])

    def test_ctd_without_event_advances_residence_by_block_delta(self):
        features = load_features()[:3]
        for feature, residence, capture in zip(features, (0.5, 2.5, 4.5), (0.2, 0.4, 0.6), strict=True):
            feature["ctd_state"] = explicit_ctd(residence, capture=capture)
        aligned = align_ctd_events_to_frames(
            features, [], initial_ctd_state=explicit_ctd(0.5, capture=0.2),
        )
        self.assertEqual([item["ctd_state_after"]["residence_blocks"] for item in aligned], [0.5, 2.5, 4.5])

    def test_ctd_midframe_continuation_cannot_jump_residence(self):
        features = load_features()[:2]
        features[0]["ctd_state"] = explicit_ctd(0)
        features[1]["ctd_state"] = explicit_ctd(2)
        events = [ctd_event(0, 1, "continuation", explicit_ctd(100))]
        with self.assertRaisesRegex(AlignmentError, "invalid CTD continuation"):
            align_ctd_events_to_frames(
                features, events, initial_ctd_state=explicit_ctd(0),
            )

    def test_ctd_event_at_feature_boundary_must_match_full_state(self):
        features = load_features()[:2]
        features[0]["ctd_state"] = ctd_off()
        features[1]["ctd_state"] = explicit_ctd(0, capture=0.4)
        event = ctd_event(0, 2, "bind", explicit_ctd(0, capture=0.3))
        with self.assertRaisesRegex(AlignmentError, "disagrees"):
            align_ctd_events_to_frames(
                features, [event], initial_ctd_state=ctd_off(),
            )

    def test_ctd_invalid_transition_preconditions_fail_closed(self):
        features = load_features()[:2]
        cases = (
            ("bind", ctd_off(), explicit_ctd(1), "bind"),
            ("reset", explicit_ctd(0), explicit_ctd(0, n_prot=21), "reset"),
            ("unbind", ctd_off(), ctd_off(), "unbind"),
        )
        for transition, initial, after, message in cases:
            with self.subTest(transition=transition):
                local_features = copy.deepcopy(features)
                local_features[0]["ctd_state"] = copy.deepcopy(initial)
                local_features[1]["ctd_state"] = copy.deepcopy(initial)
                event = ctd_event(0, 1, transition, after)
                with self.assertRaisesRegex(AlignmentError, f"invalid CTD {message}"):
                    align_ctd_events_to_frames(
                        local_features, [event], initial_ctd_state=initial,
                    )

    def test_ctd_event_blocks_cannot_move_backward(self):
        features = load_features()[:3]
        features[0]["ctd_state"] = ctd_off()
        features[1]["ctd_state"] = explicit_ctd(1)
        features[2]["ctd_state"] = explicit_ctd(3)
        events = [
            ctd_event(0, 1, "bind", explicit_ctd(0)),
            ctd_event(1, 0, "reset", explicit_ctd(0)),
        ]
        with self.assertRaisesRegex(AlignmentError, "nondecreasing"):
            align_ctd_events_to_frames(features, events, initial_ctd_state=ctd_off())

    def test_real_ctd_initial_and_event_artifacts_must_be_paired(self):
        provenance = {"artifact_roles": {"ctd_initial_state": "ctd-initial.json"}}
        with self.assertRaisesRegex(ValueError, "requires both"):
            _validate_real_ctd_alignment(load_features(), provenance, ".")

    def test_event_timing_cannot_be_inferred(self):
        features = load_features()
        event = state_event(0, 2, features[1]["motor_state"])
        del event["event_effective_md_block"]
        with self.assertRaises(AlignmentError):
            align_motor_events_to_frames(features, [event], initial_motor_state=features[0]["motor_state"])

    def test_state_mismatch_rejected(self):
        features = load_features()
        event = state_event(0, 2, features[1]["motor_state"])
        event["state_after"]["state"] = "frozen"
        with self.assertRaisesRegex(AlignmentError, "disagrees"):
            align_motor_events_to_frames(features, [event], initial_motor_state=features[0]["motor_state"])

    def test_motor_event_id_gap_rejected(self):
        features = load_features()
        events = [
            state_event(0, 2, features[1]["motor_state"]),
            state_event(2, 4, features[2]["motor_state"]),
        ]
        with self.assertRaisesRegex(AlignmentError, "contiguous"):
            align_motor_events_to_frames(features, events, initial_motor_state=features[0]["motor_state"])

    def test_contiguous_resume_chain_passes(self):
        self.assertEqual(len(validate_resume_chain([segment("s0", None, 0, 4), segment("s1", "s0", 6, 10)])), 2)

    def test_resume_overlap_and_gap_rejected(self):
        with self.assertRaisesRegex(AlignmentError, "overlap"):
            validate_resume_chain([segment("s0", None, 0, 4), segment("s1", "s0", 4, 8)])
        with self.assertRaisesRegex(AlignmentError, "gap"):
            validate_resume_chain([segment("s0", None, 0, 4), segment("s1", "s0", 8, 12)])

    def test_resume_requires_checkpoint_and_rng_state(self):
        resumed = segment("s1", "s0", 6, 10)
        broken = ResumeSegment(
            resumed.segment_id, resumed.parent_segment_id, resumed.config_sha256,
            resumed.start_md_block, resumed.end_md_block, resumed.cadence_blocks,
            resumed.first_frame_sha256, resumed.last_frame_sha256,
            resumed.terminal_checkpoint_sha256, resumed.terminal_rng_state_sha256,
        )
        with self.assertRaisesRegex(AlignmentError, "checkpoint"):
            validate_resume_chain([segment("s0", None, 0, 4), broken])

    def test_resume_parent_must_match_previous_terminal_artifacts(self):
        first = segment("s0", None, 0, 4)
        resumed = segment("s1", "s0", 6, 10)
        forged = ResumeSegment(
            resumed.segment_id, resumed.parent_segment_id, resumed.config_sha256,
            resumed.start_md_block, resumed.end_md_block, resumed.cadence_blocks,
            resumed.first_frame_sha256, resumed.last_frame_sha256,
            resumed.terminal_checkpoint_sha256, resumed.terminal_rng_state_sha256,
            "f" * 64, resumed.parent_rng_state_sha256,
        )
        with self.assertRaisesRegex(AlignmentError, "previous terminal checkpoint"):
            validate_resume_chain([first, forged])


if __name__ == "__main__":
    unittest.main()
