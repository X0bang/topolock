from __future__ import annotations

import copy
import unittest

from helpers import load_features
from topolock_integration.alignment import (
    ResumeSegment, align_ctd_events_to_frames, align_motor_events_to_frames,
    validate_resume_chain,
)
from topolock_integration.errors import AlignmentError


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


class AlignmentTests(unittest.TestCase):
    def test_motor_events_align_at_explicit_boundaries(self):
        features = load_features()
        events = [state_event(index, feature["md_block"], feature["motor_state"]) for index, feature in enumerate(features[1:])]
        aligned = align_motor_events_to_frames(features, events, initial_motor_state=features[0]["motor_state"])
        self.assertEqual([item["latest_motor_event_id"] for item in aligned], [None, 0, 1, 2])

    def test_ctd_events_align_at_explicit_boundaries(self):
        features = load_features()
        events = [state_event(index, feature["md_block"], feature["ctd_state"]) for index, feature in enumerate(features[1:])]
        aligned = align_ctd_events_to_frames(features, events, initial_ctd_state=features[0]["ctd_state"])
        self.assertEqual([item["latest_ctd_event_id"] for item in aligned], [None, 0, 1, 2])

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
