#!/usr/bin/env python3
"""Compile every JSON Schema and validate bundled records through resolved refs."""

from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any

from jsonschema import Draft202012Validator
from referencing import Registry, Resource

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from topolock_integration.contracts import (  # noqa: E402
    ADMISSION_SCHEMA, CLOSURE_EVIDENCE_SCHEMA, CLOSURE_GATE_SCHEMA, EVENT_TIMING_SCHEMA, FEATURE_SCHEMA, MODEL_SCHEMA,
    PASSAGE_EVENT_SCHEMA, PROVENANCE_SCHEMA, TIME_MAPPING_SCHEMA, TOPOLOGY_SCHEMA,
    validate_feature_record,
)
from topolock_integration.hazard import BoundedLogLinearHazardModel  # noqa: E402
from topolock_integration.integration import PassageExecutionResult, replay_passage_candidates  # noqa: E402
from topolock_integration.provenance import canonical_json, load_provenance, sha256_bytes, verify_artifacts  # noqa: E402
from topolock_integration.topology import OpenChainTopologyGate, UnavailableOpenChainTracker  # noqa: E402


ROOT = SCRIPT_DIR.parent
SCHEMAS = {
    "feature-v1.schema.json": FEATURE_SCHEMA,
    "hazard-model-v1.schema.json": MODEL_SCHEMA,
    "passage-event-v1.schema.json": PASSAGE_EVENT_SCHEMA,
    "provenance-v1.schema.json": PROVENANCE_SCHEMA,
    "topology-state-v1.schema.json": TOPOLOGY_SCHEMA,
    "closure-gate-v1.schema.json": CLOSURE_GATE_SCHEMA,
    "closure-evidence-v1.schema.json": CLOSURE_EVIDENCE_SCHEMA,
    "stage10-admission-v1.schema.json": ADMISSION_SCHEMA,
    "event-timing-v1.schema.json": EVENT_TIMING_SCHEMA,
    "time-mapping-v1.schema.json": TIME_MAPPING_SCHEMA,
    "phase1-raw-diagnostics-v1.schema.json": "urn:topolock:stage10:phase1-raw-diagnostics:v1",
    "phase1-convergence-windows-v1.schema.json": "urn:topolock:stage10:phase1-convergence-windows:v1",
}


class _NoOpExecutor:
    engine_id = "test-explicit-passage/v2"
    implementation_id = "test-explicit-passage/v2"
    source_artifact_sha256 = "68986dddef3a37f276e84ccd3848d4e4038cb1a2055477214eed01c56793e39a"
    provenance_ref = "synthetic-provenance-v1"

    def execute(self, global_state: Any, contour_indices: tuple[int, int], *, operation_id: str) -> PassageExecutionResult:
        state = {"previous": global_state, "contour_indices": list(contour_indices), "operation_id": operation_id}
        receipt = {
            "$schema": "urn:topolock:integration:passage-execution-receipt:v1",
            "operation_id": operation_id, "operation_type": "explicit_strand_passage",
            "contour_indices": list(contour_indices),
            "before_state_sha256": sha256_bytes(canonical_json(global_state).encode("utf-8")),
            "after_state_sha256": sha256_bytes(canonical_json(state).encode("utf-8")),
            "engine": self.engine_id, "executor_implementation_id": self.implementation_id,
            "executor_source_sha256": self.source_artifact_sha256,
            "executor_provenance_ref": self.provenance_ref,
        }
        return PassageExecutionResult(state, receipt)


def _validator(document: dict[str, Any], registry: Registry) -> Draft202012Validator:
    return Draft202012Validator(document, registry=registry)


def _closure_sample() -> dict[str, Any]:
    digest = "a" * 64
    method = {"status": "passed", "evidence_sha256": digest, "implementation": "schema-check", "observation_count": 1, "ambiguous_fraction": 0.0}
    stochastic = {**method, "sample_count": 100, "minimum_samples_per_observation": 100, "within_method_agreement": 1.0, "minimum_within_method_agreement": 0.95}
    evidence = {"evaluated": True, "passed": True, "evidence_sha256": digest}
    return {
        "$schema": CLOSURE_GATE_SCHEMA, "run_id": "schema-check", "config_sha256": digest, "polymer_contract_sha256": digest,
        "chain_id": "schema-chain", "data_class": "synthetic", "provenance_ref": "schema-check",
        "methods": {"direct_bridging": method, "stochastic_infinity": stochastic, "minimally_interfering": method},
        "cross_method": {"agreement_fraction": 1.0, "minimum_agreement": 0.95, "ambiguous_fraction": 0.0, "maximum_ambiguous_fraction": 0.05, "sensitivity_passed": True, "evidence_sha256": digest},
        "localization_method": "bottom_up", "topology_preserving_baseline": evidence, "explicit_passage_execution": evidence,
    }


def _admission_sample() -> dict[str, Any]:
    digest = "b" * 64
    return {
        "$schema": ADMISSION_SCHEMA, "run_id": "schema-check", "config_sha256": digest,
        "source_tree_sha256": digest, "producer_identity": "schema-check-producer",
        "polymer_contract_sha256": digest,
        "phase0": {"evaluated": True, "passed": True, "evidence_artifact": "phase0.json"},
        "phase1": {"evaluated": True, "passed": True, "evidence_artifact": "phase1.json", "phase1_config_sha256": digest, "polymer_physics_sha256": digest, "convergence_passed": True, "no_crossing_exposure_tau_r": 300.0},
        "phase3": {"evaluated": True, "passed": True, "evidence_artifact": "phase3.json", "activation_safety_passed": True, "crossing_gate_passed": True, "bond_limit_gate_passed": True},
        "time_mapping": {"status": "nominal_integrator_time", "nominal_integrator_seconds_per_block": 1e-6, "cross_engine_rate_allowed": False, "evidence_artifact": "time.json"},
    }


def main() -> int:
    documents: dict[str, dict[str, Any]] = {}
    for filename, expected_id in SCHEMAS.items():
        document = json.loads((ROOT / "schema" / filename).read_text(encoding="utf-8"))
        if document.get("$id") != expected_id or document.get("additionalProperties") is not False:
            raise ValueError(f"{filename}: wrong id or fail-open top-level object")
        Draft202012Validator.check_schema(document)
        documents[expected_id] = document
    registry = Registry().with_resources(
        (identifier, Resource.from_contents(document))
        for identifier, document in documents.items()
    )

    fixtures = ROOT / "tests" / "fixtures"
    provenance = load_provenance(fixtures / "provenance.json")
    verify_artifacts(fixtures, provenance)
    model_raw = json.loads((fixtures / "hazard-model.json").read_text(encoding="utf-8"))
    model = BoundedLogLinearHazardModel(model_raw)
    features = [
        validate_feature_record(json.loads(line))
        for line in (fixtures / "features.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    for feature in features:
        _validator(documents[FEATURE_SCHEMA], registry).validate(feature)
    _validator(documents[MODEL_SCHEMA], registry).validate(model_raw)
    _validator(documents[PROVENANCE_SCHEMA], registry).validate(provenance)
    _validator(documents[CLOSURE_GATE_SCHEMA], registry).validate(_closure_sample())
    closure_evidence_sample = {
        "$schema": CLOSURE_EVIDENCE_SCHEMA, "evidence_type": "closure_method",
        "run_id": "schema-check", "config_sha256": "a" * 64,
        "polymer_contract_sha256": "b" * 64, "data_class": "synthetic",
        "chain_id": "schema-chain", "method": "direct_bridging",
        "implementation": "schema-check/v1",
        "observations": [{"observation_id": "obs-0", "state_sha256": "c" * 64, "samples": [{"sample_id": "sample-0", "seed": None, "invariant": {"adet": [1, 1]}, "ambiguous": False}]}],
    }
    closure_validator = _validator(documents[CLOSURE_EVIDENCE_SCHEMA], registry)
    closure_validator.validate(closure_evidence_sample)
    forged_variant = {**closure_evidence_sample, "evaluated": True, "passed": True}
    if closure_validator.is_valid(forged_variant):
        raise ValueError("closure evidence schema accepted irrelevant cross-variant fields")
    _validator(documents[ADMISSION_SCHEMA], registry).validate(_admission_sample())
    _validator(documents[EVENT_TIMING_SCHEMA], registry).validate({
        "$schema": EVENT_TIMING_SCHEMA, "run_id": "schema-check", "config_sha256": "c" * 64,
        "semantics": "event_effective_before_frame_at_same_md_block",
        "records": [{"event_id": 0, "event_effective_md_block": 2}],
    })
    _validator(documents[TIME_MAPPING_SCHEMA], registry).validate({
        "$schema": TIME_MAPPING_SCHEMA, "provenance_ref": "schema-time-map",
        "status": "nominal_integrator_time", "evaluated": True, "passed": True,
        "time_basis": {
            "basis_id": "schema-openmm-block", "engine": "openmm", "coordinate": "simulation_block",
            "block_definition": "schema validation block", "physical_seconds_per_block": 1e-6,
            "mapping_provenance_ref": "schema-time-map",
        },
        "calibration_method": "integrator_timestep_times_md_steps_per_block", "derivation": {"kind": "integrator_product", "timestep_seconds": 1e-9, "steps_per_block": 1000}, "standard_error_seconds_per_block": 0.0,
        "cross_engine_rate_allowed": False,
    })

    gate = OpenChainTopologyGate.unavailable("three_closure_methods", "topology_preserving_baseline", "explicit_passage_execution")
    result = replay_passage_candidates(
        features, model=model, tracker=UnavailableOpenChainTracker(gate), executor=_NoOpExecutor(),
        initial_global_state={}, seed=provenance["seeds"]["passage_seed"],
        provenance_records={provenance["provenance_id"]: provenance}, purpose="synthetic_dry_run",
        provenance_roots={provenance["provenance_id"]: fixtures},
    )
    for event in result.events:
        _validator(documents[PASSAGE_EVENT_SCHEMA], registry).validate(event)
        _validator(documents[TOPOLOGY_SCHEMA], registry).validate(event["topology_before"])
    print(f"schema validation: {len(documents)} schemas, {len(features)} features, {len(result.events)} events, resolved refs OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
