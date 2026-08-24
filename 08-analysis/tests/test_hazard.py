from __future__ import annotations

import copy
import unittest

from helpers import cloned_feature, load_model
from topolock_integration.errors import ContractError, DomainError
from topolock_integration.hazard import BoundedLogLinearHazardModel


class HazardTests(unittest.TestCase):
    def setUp(self):
        self.model = BoundedLogLinearHazardModel(load_model())

    def test_uncertainty_and_domain_mask_are_emitted(self):
        estimate = self.model.estimate(cloned_feature())
        self.assertEqual(estimate.domain.status, "in_domain")
        self.assertTrue(all(estimate.domain.mask.values()))
        self.assertLess(estimate.ci95_per_block[0], estimate.nu_pass_per_block)
        self.assertGreater(estimate.ci95_per_block[1], estimate.nu_pass_per_block)
        self.assertLessEqual(estimate.attempt_probability_ci95[1], 1.0)

    def test_feature_standard_error_widens_interval(self):
        low = cloned_feature()
        high = copy.deepcopy(low)
        low["uncertainty"]["standard_error"]["rho"] = 0.0
        high["uncertainty"]["standard_error"]["rho"] = 0.02
        low_width = self.model.estimate(low).ci95_per_block
        high_width = self.model.estimate(high).ci95_per_block
        self.assertGreater(high_width[1] - high_width[0], low_width[1] - low_width[0])

    def test_ood_strict_reject_and_diagnostic_has_no_rate(self):
        record = cloned_feature()
        record["local"]["rho"] = 0.2
        with self.assertRaises(DomainError):
            self.model.estimate(record)
        estimate = self.model.estimate(record, strict_domain=False)
        self.assertEqual(estimate.domain.status, "out_of_domain")
        self.assertFalse(estimate.domain.mask["rho"])
        self.assertIsNone(estimate.nu_pass_per_block)
        self.assertIsNone(estimate.attempt_probability)

    def test_motor_state_does_not_directly_change_hazard(self):
        frozen = cloned_feature()
        active = copy.deepcopy(frozen)
        active["motor_state"] = {"state": "active_one_sided", "bound": True, "update_id": 0}
        self.assertEqual(self.model.estimate(frozen), self.model.estimate(active))

    def test_ctd_on_off_changes_local_hazard_without_topology_rule(self):
        off = cloned_feature()
        on = copy.deepcopy(off)
        on["ctd_state"] = {
            "mode": "explicit_particles", "line_id": "explicit-particles", "bridge_count": 2,
            "capture_fraction": 0.5, "residence_blocks": 5.0, "n_prot": 20,
        }
        self.assertGreater(self.model.estimate(on).nu_pass_per_block, self.model.estimate(off).nu_pass_per_block)

    def test_time_basis_contract_compares_full_mapping(self):
        record = cloned_feature()
        record["time_basis"]["block_definition"] = "same id but different duration semantics"
        with self.assertRaisesRegex(ContractError, "time_basis"):
            self.model.estimate(record)

    def test_operational_definition_digest_is_calibration_bound(self):
        record = cloned_feature()
        record["observable_definition"]["contact_definition"] = "silently changed contact semantics"
        with self.assertRaisesRegex(ContractError, "definitions"):
            self.model.estimate(record)

    def test_real_cross_engine_rate_is_converted_through_physical_time(self):
        artifact = load_model()
        artifact.update({"data_class": "real", "fit_role": "calibration", "model_provenance_ref": "model-prov", "calibration_provenance_ref": "calibration-prov"})
        artifact["time_basis"] = {
            "basis_id": "lammps-calibration-block", "engine": "lammps", "coordinate": "simulation_block",
            "block_definition": "one Level-1 calibrated block", "physical_seconds_per_block": 2.0,
            "mapping_provenance_ref": "lammps-time-map",
        }
        feature = cloned_feature()
        feature["data_class"] = "real"
        feature["partition_role"] = "held_out"
        feature["time_basis"] = {
            "basis_id": "openmm-runtime-block", "engine": "openmm", "coordinate": "simulation_block",
            "block_definition": "one admitted OpenMM block", "physical_seconds_per_block": 1.0,
            "mapping_provenance_ref": "openmm-time-map",
        }
        estimate = BoundedLogLinearHazardModel(artifact).estimate(
            feature,
            time_mapping_standard_errors={"lammps-time-map": 0.0, "openmm-time-map": 0.0},
        )
        self.assertEqual(estimate.model_time_basis_id, "lammps-calibration-block")
        self.assertEqual(estimate.time_basis_id, "openmm-runtime-block")
        self.assertEqual(estimate.time_conversion_factor, 0.5)

    def test_cross_engine_time_predictor_is_converted_to_model_blocks(self):
        artifact = load_model()
        artifact.update({"data_class": "real", "fit_role": "calibration", "model_provenance_ref": "model-prov", "calibration_provenance_ref": "calibration-prov"})
        artifact["time_basis"] = {
            "basis_id": "lammps-model", "engine": "lammps", "coordinate": "simulation_block",
            "block_definition": "two physical seconds", "physical_seconds_per_block": 2.0,
            "mapping_provenance_ref": "lammps-map",
        }
        model = BoundedLogLinearHazardModel(artifact)
        model_basis = cloned_feature()
        model_basis.update({"data_class": "real", "partition_role": "held_out"})
        model_basis["time_basis"] = copy.deepcopy(artifact["time_basis"])
        model_basis["ctd_state"] = {"mode": "explicit_particles", "line_id": "explicit-particles", "bridge_count": 2, "capture_fraction": 0.5, "residence_blocks": 5.0, "n_prot": 20}
        runtime = copy.deepcopy(model_basis)
        runtime["time_basis"] = {
            "basis_id": "openmm-runtime", "engine": "openmm", "coordinate": "simulation_block",
            "block_definition": "one physical second", "physical_seconds_per_block": 1.0,
            "mapping_provenance_ref": "openmm-map",
        }
        runtime["ctd_state"]["residence_blocks"] = 10.0
        model_estimate = model.estimate(model_basis)
        runtime_estimate = model.estimate(
            runtime,
            time_mapping_standard_errors={"lammps-map": 0.0, "openmm-map": 0.0},
        )
        self.assertAlmostEqual(runtime_estimate.nu_pass_per_block, model_estimate.nu_pass_per_block * 0.5, places=14)

    def test_time_mapping_uncertainty_widens_cross_engine_interval(self):
        artifact = load_model()
        artifact.update({"data_class": "real", "fit_role": "calibration", "model_provenance_ref": "model-prov", "calibration_provenance_ref": "calibration-prov"})
        artifact["time_basis"] = {
            "basis_id": "lammps-model", "engine": "lammps", "coordinate": "simulation_block",
            "block_definition": "two physical seconds", "physical_seconds_per_block": 2.0,
            "mapping_provenance_ref": "lammps-map",
        }
        feature = cloned_feature()
        feature.update({"data_class": "real", "partition_role": "held_out"})
        feature["time_basis"] = {
            "basis_id": "openmm-runtime", "engine": "openmm", "coordinate": "simulation_block",
            "block_definition": "one physical second", "physical_seconds_per_block": 1.0,
            "mapping_provenance_ref": "openmm-map",
        }
        model = BoundedLogLinearHazardModel(artifact)
        exact = model.estimate(
            feature, time_mapping_standard_errors={"lammps-map": 0.0, "openmm-map": 0.0},
        )
        uncertain = model.estimate(
            feature, time_mapping_standard_errors={"lammps-map": 0.1, "openmm-map": 0.1},
        )
        self.assertGreater(
            uncertain.ci95_per_block[1] - uncertain.ci95_per_block[0],
            exact.ci95_per_block[1] - exact.ci95_per_block[0],
        )
        self.assertGreater(uncertain.time_mapping_relative_variance, 0.0)
        self.assertEqual(uncertain.time_mapping_uncertainty_refs, ("lammps-map", "openmm-map"))

    def test_real_calibration_stream_binds_observable_semantics(self):
        artifact = load_model()
        artifact.update({"data_class": "real", "fit_role": "calibration", "model_provenance_ref": "model-prov", "calibration_provenance_ref": "calibration-prov"})
        artifact["time_basis"] = {
            "basis_id": "lammps-model", "engine": "lammps", "coordinate": "simulation_block",
            "block_definition": "calibrated block", "physical_seconds_per_block": 2.0,
            "mapping_provenance_ref": "lammps-map",
        }
        feature = cloned_feature()
        feature.update({"data_class": "real", "partition_role": "calibration"})
        feature["time_basis"] = copy.deepcopy(artifact["time_basis"])
        feature["observable_definition"]["contact_definition"] = "silently changed calibration semantics"
        with self.assertRaisesRegex(ContractError, "calibration observable"):
            BoundedLogLinearHazardModel(artifact).validate_calibration_stream([feature])

    def test_model_defensively_copies_nested_artifact(self):
        artifact = load_model()
        model = BoundedLogLinearHazardModel(artifact)
        before = model.estimate(cloned_feature())
        artifact["coefficients"]["rho"] = 999.0
        after = model.estimate(cloned_feature())
        self.assertEqual(before, after)
        with self.assertRaises(TypeError):
            model.artifact["coefficients"]["rho"] = 1.0

    def test_non_psd_covariance_rejected(self):
        artifact = load_model()
        artifact["parameter_covariance"]["intercept"]["rho"] = 1.0
        artifact["parameter_covariance"]["rho"]["intercept"] = 1.0
        with self.assertRaisesRegex(ContractError, "positive semidefinite"):
            BoundedLogLinearHazardModel(artifact)

    def test_forbidden_runtime_predictors_rejected(self):
        for name in ("motor_speed", "v_le", "k_knot", "p_create", "p_remove", "b_topo", "topology_before"):
            artifact = load_model()
            artifact["coefficients"][name] = 1.0
            artifact["domain"][name] = [0.0, 1.0]
            with self.subTest(name=name), self.assertRaises(ContractError):
                BoundedLogLinearHazardModel(artifact)


if __name__ == "__main__":
    unittest.main()
