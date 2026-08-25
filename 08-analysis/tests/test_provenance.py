from __future__ import annotations

import copy
import json
from pathlib import Path
import shutil
import tempfile
import unittest

from helpers import FIXTURES
from topolock_integration.errors import ContractError, ProvenanceError
from topolock_integration.provenance import load_provenance, validate_provenance, verify_artifacts
from topolock_integration.time_mapping import validate_time_mapping_artifact


class ProvenanceTests(unittest.TestCase):
    def test_typed_time_mapping_binds_exact_basis_and_provenance(self):
        basis = {
            "basis_id": "openmm-block", "engine": "openmm", "coordinate": "simulation_block",
            "block_definition": "100 OpenMM steps", "physical_seconds_per_block": 1e-6,
            "mapping_provenance_ref": "mapping-prov",
        }
        artifact = {
            "$schema": "urn:topolock:integration:time-mapping:v1", "provenance_ref": "mapping-prov",
            "status": "nominal_integrator_time", "evaluated": True, "passed": True, "time_basis": basis,
            "calibration_method": "integrator_timestep_times_md_steps_per_block", "derivation": {"kind": "integrator_product", "timestep_seconds": 1e-9, "steps_per_block": 1000}, "standard_error_seconds_per_block": 0.0,
            "cross_engine_rate_allowed": False,
        }
        self.assertEqual(validate_time_mapping_artifact(artifact, expected_provenance_ref="mapping-prov", expected_time_basis=basis)["status"], "nominal_integrator_time")
        artifact["cross_engine_rate_allowed"] = True
        with self.assertRaisesRegex(ContractError, "cannot authorize"):
            validate_time_mapping_artifact(artifact, expected_provenance_ref="mapping-prov", expected_time_basis=basis)
        artifact["cross_engine_rate_allowed"] = False
        artifact["passed"] = False
        with self.assertRaises(ContractError):
            validate_time_mapping_artifact(artifact, expected_provenance_ref="mapping-prov", expected_time_basis=basis)

    def test_self_reported_kinetic_mapping_is_unconditionally_rejected(self):
        basis = {
            "basis_id": "openmm-block", "engine": "openmm", "coordinate": "simulation_block",
            "block_definition": "untrusted kinetic claim", "physical_seconds_per_block": 1.0,
            "mapping_provenance_ref": "mapping-prov",
        }
        artifact = {
            "$schema": "urn:topolock:integration:time-mapping:v1", "provenance_ref": "mapping-prov",
            "status": "kinetically_calibrated", "evaluated": True, "passed": True,
            "time_basis": basis, "calibration_method": "independent_dynamical_anchor",
            "derivation": {
                "kind": "kinetic_anchor", "anchor_observable": "forged", "calibration_artifact_sha256": "0" * 64,
                "independent_replicates": 3, "source_engine": "lammps", "target_engine": "openmm",
            },
            "standard_error_seconds_per_block": 0.1, "cross_engine_rate_allowed": True,
        }
        with self.assertRaisesRegex(ContractError, "role-bound raw anchor"):
            validate_time_mapping_artifact(
                artifact, expected_provenance_ref="mapping-prov", expected_time_basis=basis,
            )

    def test_unknown_component_schema_version_is_rejected(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        provenance["schema_versions"]["feature"] = 999
        with self.assertRaisesRegex(ProvenanceError, "schema version"):
            validate_provenance(provenance)

    def test_bundled_provenance_and_hashes_validate(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        verify_artifacts(FIXTURES, provenance)

    def test_missing_provenance_field_rejected(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        del provenance["seeds"]
        with self.assertRaises(ProvenanceError):
            validate_provenance(provenance)

    def test_schema_namespace_mismatch_rejected(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        provenance["$schema"] = "topolock.integration.provenance/v2"
        with self.assertRaises(ProvenanceError):
            validate_provenance(provenance)

    def test_tampered_artifact_rejected(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in provenance["artifacts"]:
                shutil.copyfile(FIXTURES / name, root / name)
            (root / "source-config.json").write_text("tampered\n", encoding="utf-8")
            with self.assertRaises(ProvenanceError):
                verify_artifacts(root, provenance)

    def test_config_digest_must_match_typed_canonical_config_role(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        provenance["config_sha256"] = "0" * 64
        with self.assertRaisesRegex(ProvenanceError, "canonical_config"):
            validate_provenance(provenance)

    def test_source_tree_digest_must_match_source_manifest(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        provenance["source_tree_sha256"] = "0" * 64
        with self.assertRaisesRegex(ProvenanceError, "source_tree"):
            verify_artifacts(FIXTURES, provenance)

    def test_unsafe_artifact_path_rejected(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        provenance["artifacts"]["../escape"] = {"sha256": "0" * 64, "bytes": 1}
        with self.assertRaisesRegex(ProvenanceError, "safe relative"):
            validate_provenance(provenance)

    def test_symlink_artifact_rejected(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in provenance["artifacts"]:
                shutil.copyfile(FIXTURES / name, root / name)
            real = root / "source-config.real.json"
            (root / "source-config.json").rename(real)
            (root / "source-config.json").symlink_to(real.name)
            with self.assertRaisesRegex(ProvenanceError, "symlink"):
                verify_artifacts(root, provenance)

    def test_resume_lineage_requires_checkpoint_and_rng_digest(self):
        provenance = load_provenance(FIXTURES / "provenance.json")
        provenance["lineage"] = {
            "segment_id": "segment-1", "parent_segment_id": "segment-0",
            "resume_mode": "exact_resume", "parent_checkpoint_sha256": "a" * 64,
            "parent_rng_state_sha256": None, "terminal_checkpoint_sha256": None,
            "terminal_rng_state_sha256": None,
        }
        with self.assertRaisesRegex(ProvenanceError, "parent_rng_state_sha256"):
            validate_provenance(provenance)


if __name__ == "__main__":
    unittest.main()
