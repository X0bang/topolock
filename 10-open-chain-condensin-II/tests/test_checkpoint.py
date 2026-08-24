from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import openmm
from openmm import unit

from condensin_ii import checkpoint
from condensin_ii.checkpoint import (
    CheckpointManifest,
    atomic_write_bytes,
    load_checkpoint,
    restore_exact,
    restore_portable,
    save_checkpoint,
    sha256_bytes,
)
from condensin_ii.motor import MotorConfig, MotorMode, precompute


RUN_CONFIG_SHA = hashlib.sha256(b"resolved run config v1").hexdigest()
TRAJECTORY_SHA = hashlib.sha256(b"precomputed trajectory v1").hexdigest()


def make_motor(update_count: int = 2):
    config = MotorConfig(
        n_beads=21,
        initial_left=9,
        initial_right=11,
        mode=MotorMode.TWO_SIDED,
        total_step_beads=3,
        endpoint_guard_beads=1,
        seed=42,
    )
    state = precompute(config, max_events=update_count).final_state
    return config, state


def make_context() -> tuple[openmm.System, openmm.VerletIntegrator, openmm.Context]:
    system = openmm.System()
    system.addParticle(12.0)
    force = openmm.CustomExternalForce("0.5*k*(x-x0)^2")
    force.addGlobalParameter("k", 10.0)
    force.addGlobalParameter("x0", 0.0)
    force.addParticle(0, ())
    system.addForce(force)
    integrator = openmm.VerletIntegrator(0.002)
    context = openmm.Context(
        system,
        integrator,
        openmm.Platform.getPlatformByName("Reference"),
    )
    context.setPositions([openmm.Vec3(0.25, 0.0, 0.0)])
    context.setVelocities([openmm.Vec3(0.1, 0.0, 0.0)])
    context.setTime(1.25)
    return system, integrator, context


def position_x(context: openmm.Context) -> float:
    positions = context.getState(positions=True).getPositions(asNumpy=True)
    return float(positions[0, 0].value_in_unit(unit.nanometer))


class AtomicWriteTests(unittest.TestCase):
    def test_atomic_write_replaces_contents_and_leaves_no_tmp_file(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "state.bin"
            atomic_write_bytes(path, b"first")
            atomic_write_bytes(path, b"second")
            self.assertEqual(path.read_bytes(), b"second")
            self.assertEqual(list(path.parent.glob(".state.bin.tmp-*")), [])
            self.assertEqual(os.stat(path).st_mode & 0o777, 0o644)

    def test_failed_replace_keeps_previous_destination(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "state.bin"
            atomic_write_bytes(path, b"committed")
            with mock.patch("condensin_ii.checkpoint.os.replace", side_effect=OSError("injected")):
                with self.assertRaisesRegex(OSError, "injected"):
                    atomic_write_bytes(path, b"uncommitted")
            self.assertEqual(path.read_bytes(), b"committed")
            self.assertEqual(list(path.parent.glob(".state.bin.tmp-*")), [])


class CheckpointRoundTripTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.directory = Path(self.temporary.name) / "checkpoint"
        self.motor_config, self.motor_state = make_motor(2)
        self.system, self.integrator, self.context = make_context()

    def tearDown(self) -> None:
        del self.context
        del self.integrator
        self.temporary.cleanup()

    def save(self):
        return save_checkpoint(
            self.directory,
            context=self.context,
            motor_state=self.motor_state,
            config_sha256=RUN_CONFIG_SHA,
            trajectory_sha256=TRAJECTORY_SHA,
            last_committed_event_id=1,
            motor_config=self.motor_config,
        )

    def load(self, **overrides: object):
        values: dict[str, object] = {
            "expected_config_sha256": RUN_CONFIG_SHA,
            "expected_trajectory_sha256": TRAJECTORY_SHA,
            "expected_next_update_id": 2,
            "expected_last_committed_event_id": 1,
            "motor_config": self.motor_config,
        }
        values.update(overrides)
        return load_checkpoint(self.directory, **values)

    def test_manifest_records_hashes_lineage_and_resume_semantics(self) -> None:
        manifest = self.save()
        parsed = CheckpointManifest.from_json(
            (self.directory / "latest.json").read_text(encoding="utf-8")
        )
        self.assertEqual(parsed, manifest)
        self.assertEqual(manifest.config_sha256, RUN_CONFIG_SHA)
        self.assertEqual(manifest.trajectory_sha256, TRAJECTORY_SHA)
        self.assertEqual(manifest.motor_config_sha256, self.motor_config.sha256)
        self.assertEqual(manifest.next_update_id, 2)
        self.assertEqual(manifest.last_committed_event_id, 1)

        binary = manifest.artifacts["binary"]
        portable = manifest.artifacts["portable"]
        motor = manifest.artifacts["motor"]
        self.assertEqual(
            (
                binary.resume_semantics,
                binary.exact,
                binary.portable,
                binary.includes_integrator_rng,
            ),
            ("exact_resume", True, False, True),
        )
        self.assertEqual(
            (
                portable.resume_semantics,
                portable.exact,
                portable.portable,
                portable.includes_integrator_rng,
            ),
            ("portable_restart", False, True, False),
        )
        self.assertEqual(
            (motor.resume_semantics, motor.exact, motor.portable),
            ("motor_state", True, True),
        )
        self.assertFalse(motor.includes_integrator_rng)
        for artifact in manifest.artifacts.values():
            path = self.directory / artifact.filename
            self.assertEqual(path.stat().st_size, artifact.size_bytes)
            self.assertEqual(checkpoint.sha256_file(path), artifact.sha256)

    def test_load_verifies_all_artifacts_and_motor_state(self) -> None:
        self.save()
        loaded = self.load()
        self.assertEqual(loaded.motor_state, self.motor_state)
        self.assertEqual(
            sha256_bytes(loaded.binary_checkpoint),
            loaded.manifest.artifacts["binary"].sha256,
        )
        self.assertIn("<State", loaded.portable_state_xml)

    def test_exact_binary_restore_recovers_context(self) -> None:
        self.save()
        loaded = self.load()
        self.context.setPositions([openmm.Vec3(1.5, 0.0, 0.0)])
        self.assertAlmostEqual(position_x(self.context), 1.5)
        restore_exact(self.context, loaded)
        self.assertAlmostEqual(position_x(self.context), 0.25)
        self.assertAlmostEqual(self.context.getTime().value_in_unit(unit.picosecond), 1.25)

    def test_portable_xml_restore_recovers_state_but_is_marked_nonexact(self) -> None:
        self.save()
        loaded = self.load()
        self.context.setPositions([openmm.Vec3(1.5, 0.0, 0.0)])
        self.context.setTime(9.0)
        restore_portable(self.context, loaded)
        self.assertAlmostEqual(position_x(self.context), 0.25)
        self.assertAlmostEqual(self.context.getTime().value_in_unit(unit.picosecond), 1.25)
        self.assertFalse(loaded.manifest.artifacts["portable"].exact)
        self.assertFalse(loaded.manifest.artifacts["portable"].includes_integrator_rng)

    def test_mismatched_lineage_fields_are_rejected(self) -> None:
        self.save()
        wrong_sha = hashlib.sha256(b"wrong").hexdigest()
        cases = (
            {"expected_config_sha256": wrong_sha},
            {"expected_trajectory_sha256": wrong_sha},
            {"expected_next_update_id": 3},
            {"expected_last_committed_event_id": 0},
        )
        for overrides in cases:
            with self.subTest(overrides=overrides), self.assertRaisesRegex(ValueError, "mismatch"):
                self.load(**overrides)

    def test_tampered_artifact_is_rejected(self) -> None:
        manifest = self.save()
        motor_path = self.directory / manifest.artifacts["motor"].filename
        motor_path.write_bytes(motor_path.read_bytes() + b"tamper")
        with self.assertRaisesRegex(ValueError, "size mismatch"):
            self.load()

    def test_wrong_motor_config_is_rejected(self) -> None:
        self.save()
        other_config = MotorConfig(
            n_beads=21,
            initial_left=9,
            initial_right=11,
            mode=MotorMode.TWO_SIDED,
            total_step_beads=2,
            endpoint_guard_beads=1,
            seed=42,
        )
        with self.assertRaisesRegex(ValueError, "does not belong"):
            self.load(motor_config=other_config)

    def test_save_rejects_last_event_mismatch_before_writing(self) -> None:
        with self.assertRaisesRegex(ValueError, "last_committed"):
            save_checkpoint(
                self.directory,
                context=self.context,
                motor_state=self.motor_state,
                config_sha256=RUN_CONFIG_SHA,
                trajectory_sha256=TRAJECTORY_SHA,
                last_committed_event_id=0,
                motor_config=self.motor_config,
            )
        self.assertFalse((self.directory / "latest.json").exists())

    def test_interrupted_new_generation_leaves_previous_manifest_loadable(self) -> None:
        first_manifest = self.save()
        previous_latest = (self.directory / "latest.json").read_bytes()
        new_state = precompute(self.motor_config, max_events=3).final_state
        original_atomic_write_text = checkpoint.atomic_write_text

        def fail_manifest(path: str | Path, text: str, *, mode: int = 0o644) -> None:
            if Path(path).name == "latest.json":
                raise OSError("injected before commit marker")
            original_atomic_write_text(path, text, mode=mode)

        with mock.patch(
            "condensin_ii.checkpoint.atomic_write_text",
            side_effect=fail_manifest,
        ):
            with self.assertRaisesRegex(OSError, "commit marker"):
                save_checkpoint(
                    self.directory,
                    context=self.context,
                    motor_state=new_state,
                    config_sha256=RUN_CONFIG_SHA,
                    trajectory_sha256=TRAJECTORY_SHA,
                    last_committed_event_id=2,
                    motor_config=self.motor_config,
                )

        self.assertEqual((self.directory / "latest.json").read_bytes(), previous_latest)
        loaded = self.load()
        self.assertEqual(loaded.manifest, first_manifest)
        self.assertEqual(loaded.motor_state, self.motor_state)

    def test_manifest_tampering_is_rejected(self) -> None:
        self.save()
        manifest_path = self.directory / "latest.json"
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
        data["next_update_id"] = 4
        manifest_path.write_text(json.dumps(data), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "last_committed"):
            self.load()


if __name__ == "__main__":
    unittest.main()
