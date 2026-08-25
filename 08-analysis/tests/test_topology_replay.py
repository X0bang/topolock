from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from helpers import FIXTURES, SyntheticExecutor, load_features, load_model
from topolock_integration.contracts import CLOSURE_EVIDENCE_SCHEMA, CLOSURE_GATE_SCHEMA, PROVENANCE_SCHEMA, validate_passage_event
from topolock_integration.errors import ContractError, DomainError, GateError
from topolock_integration.hazard import BoundedLogLinearHazardModel
from topolock_integration.integration import (
    PassageExecutionResult, _counter_draw, replay_passage_candidates,
    verify_passage_event_stream_against_model,
)
from topolock_integration.provenance import canonical_json, load_provenance, sha256_bytes, sha256_file
from topolock_integration.topology import (
    OpenChainTopologyGate, RingReferenceTracker, UnavailableOpenChainTracker,
    ValidatedOpenChainTracker,
)


def ring_observer(state):
    return {"state_id": f"ring-state-{state['count']}", "explicit_event_count": state["count"]}


def closure_artifact(evidence_digests: list[str] | None = None, *, config_sha256: str = "0" * 64, polymer_contract_sha256: str = "1" * 64) -> dict:
    digests = iter(evidence_digests or [character * 64 for character in "abcdef"])
    direct = {"status": "passed", "evidence_sha256": next(digests), "implementation": "direct/v1", "observation_count": 2, "ambiguous_fraction": 0.0}
    stochastic = {"status": "passed", "evidence_sha256": next(digests), "implementation": "stochastic/v1", "observation_count": 2, "ambiguous_fraction": 0.0, "sample_count": 200, "minimum_samples_per_observation": 100, "within_method_agreement": 1.0, "minimum_within_method_agreement": 0.95}
    minimal = {"status": "passed", "evidence_sha256": next(digests), "implementation": "minimal/v1", "observation_count": 2, "ambiguous_fraction": 0.0}
    return {
        "$schema": CLOSURE_GATE_SCHEMA, "run_id": "closure-run", "config_sha256": config_sha256,
        "polymer_contract_sha256": polymer_contract_sha256,
        "chain_id": "closure-chain", "data_class": "synthetic", "provenance_ref": "closure-prov",
        "methods": {"direct_bridging": direct, "stochastic_infinity": stochastic, "minimally_interfering": minimal},
        "cross_method": {"agreement_fraction": 1.0, "minimum_agreement": 0.95, "ambiguous_fraction": 0.0, "maximum_ambiguous_fraction": 0.05, "sensitivity_passed": True, "evidence_sha256": next(digests)},
        "localization_method": "bottom_up",
        "topology_preserving_baseline": {"evaluated": True, "passed": True, "evidence_sha256": next(digests)},
        "explicit_passage_execution": {"evaluated": True, "passed": True, "evidence_sha256": next(digests)},
    }


def closure_bundle(root: Path) -> tuple[dict, dict]:
    root.mkdir()
    (root / "config.json").write_text("{}\n", encoding="utf-8")
    (root / "closure-observer.py").write_text(
        '''"""Synthetic provenance-bound closure observer module."""
import hashlib
import json

OBSERVER_ID = "synthetic-open-chain-observer/v2"
ENGINE_ID = "synthetic-closure-passage/v1"
IMPLEMENTATION_ID = "synthetic-closure-passage/v1"
IMPLEMENTATION_IDS = {
    "direct_bridging": "direct/v1",
    "stochastic_infinity": "stochastic/v1",
    "minimally_interfering": "minimal/v1",
}

def observe(state):
    state_sha256 = hashlib.sha256(json.dumps(state, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")).hexdigest()
    invariant = {"adet": [3, 7]}
    results = {}
    for name, implementation in IMPLEMENTATION_IDS.items():
        count = 100 if name == "stochastic_infinity" else 1
        samples = [{"seed": index if name == "stochastic_infinity" else None, "invariant": dict(invariant), "ambiguous": False} for index in range(count)]
        results[name] = {"implementation": implementation, "samples": samples}
    if state.get("observer_disagree"):
        results["direct_bridging"]["samples"][0]["invariant"] = {"adet": [5, 11]}
    return {"state_sha256": "0" * 64 if state.get("observer_wrong_state") else state_sha256, "closure_results": results}
''',
        encoding="utf-8",
    )
    (root / "polymer-contract.json").write_text(
        json.dumps({"schema_version": 1, "chain_form": "open_chain", "chain_id": "closure-chain"}) + "\n",
        encoding="utf-8",
    )
    config_record = {"sha256": sha256_file(root / "config.json"), "bytes": (root / "config.json").stat().st_size}
    polymer_digest = sha256_file(root / "polymer-contract.json")
    identity = {
        "$schema": CLOSURE_EVIDENCE_SCHEMA, "run_id": "closure-run",
        "config_sha256": config_record["sha256"], "polymer_contract_sha256": polymer_digest,
        "data_class": "synthetic", "chain_id": "closure-chain",
    }
    states = {}
    for index in range(2):
        path = root / f"state-observation-{index}.bin"
        path.write_bytes(f"whole-chain-state-{index}".encode())
        states[f"obs-{index}"] = sha256_file(path)
    invariant = {"adet": [3, 7]}

    def observations(method: str) -> list[dict]:
        result = []
        for observation_id, state_digest in states.items():
            count = 100 if method == "stochastic_infinity" else 1
            result.append({
                "observation_id": observation_id,
                "state_sha256": state_digest,
                "samples": [
                    {
                        "sample_id": f"{observation_id}-sample-{index}",
                        "seed": index if method == "stochastic_infinity" else None,
                        "invariant": invariant,
                        "ambiguous": False,
                    }
                    for index in range(count)
                ],
            })
        return result

    closure_results = {name: invariant for name in ("direct_bridging", "stochastic_infinity", "minimally_interfering")}
    (root / "state-passage-before.bin").write_bytes(b"passage-before-state")
    (root / "state-passage-after.bin").write_bytes(b"passage-after-state")
    passage_before = sha256_file(root / "state-passage-before.bin")
    passage_after = sha256_file(root / "state-passage-after.bin")
    observer_source_sha256 = sha256_file(root / "closure-observer.py")
    receipt = {
        "$schema": "urn:topolock:integration:passage-execution-receipt:v1",
        "operation_id": "passage-0", "operation_type": "explicit_strand_passage",
        "contour_indices": [4, 8], "before_state_sha256": passage_before,
        "after_state_sha256": passage_after,
        "engine": "synthetic-closure-passage/v1",
        "executor_implementation_id": "synthetic-closure-passage/v1",
        "executor_source_sha256": observer_source_sha256,
        "executor_provenance_ref": "closure-prov",
    }
    (root / "passage-receipt.json").write_text(json.dumps(receipt, sort_keys=True) + "\n", encoding="utf-8")
    sensitivity = [
        {
            "perturbation_id": perturbation_id, "observation_id": observation_id,
            "state_sha256": state_digest, "baseline_invariant": invariant,
            "perturbed_invariant": invariant, "passed": True,
        }
        for observation_id, state_digest in states.items()
        for perturbation_id in ("closure_radius", "infinity_direction")
    ]
    baseline = []
    for observation_id, state_digest in states.items():
        after_path = root / f"state-baseline-after-{observation_id}.bin"
        after_path.write_bytes(f"baseline-after-{observation_id}".encode())
        baseline.append({
            "observation_id": observation_id, "before_state_sha256": state_digest,
            "after_state_sha256": sha256_file(after_path),
            "before_closure_results": closure_results, "after_closure_results": closure_results,
            "passage_executed": False,
        })
    evidence_values = [
        {**identity, "evidence_type": "closure_method", "method": "direct_bridging", "implementation": "direct/v1", "observations": observations("direct_bridging")},
        {**identity, "evidence_type": "closure_method", "method": "stochastic_infinity", "implementation": "stochastic/v1", "observations": observations("stochastic_infinity")},
        {**identity, "evidence_type": "closure_method", "method": "minimally_interfering", "implementation": "minimal/v1", "observations": observations("minimally_interfering")},
        {**identity, "evidence_type": "cross_method_sensitivity", "evaluated": True, "passed": True, "perturbations": sensitivity},
        {**identity, "evidence_type": "topology_preserving_baseline", "records": baseline},
        {**identity, "evidence_type": "explicit_passage_execution", "records": [{"operation_id": "passage-0", "event_artifact_sha256": sha256_file(root / "passage-receipt.json"), "before_state_sha256": passage_before, "after_state_sha256": passage_after, "before_closure_results": closure_results, "after_closure_results": {name: {"adet": [1, 1]} for name in closure_results}, "executed": True}]},
    ]
    evidence_paths = []
    for index, value in enumerate(evidence_values):
        path = root / f"evidence-{index}.json"
        path.write_text(json.dumps(value, sort_keys=True) + "\n", encoding="utf-8")
        evidence_paths.append(path)
    artifact = closure_artifact(
        [sha256_file(path) for path in evidence_paths], config_sha256=config_record["sha256"],
        polymer_contract_sha256=polymer_digest,
    )
    (root / "closure-gate.json").write_text(json.dumps(artifact, sort_keys=True, separators=(",", ":")) + "\n", encoding="utf-8")
    source_files = {
        "config.json": config_record,
        "closure-observer.py": {"sha256": sha256_file(root / "closure-observer.py"), "bytes": (root / "closure-observer.py").stat().st_size},
    }
    tree_sha = sha256_bytes(canonical_json(source_files).encode("utf-8"))
    (root / "source-manifest.json").write_text(
        json.dumps({"schema_version": 1, "files": source_files, "tree_sha256": tree_sha}, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    gate_digest = hashlib.sha256((json.dumps(artifact, sort_keys=True, separators=(",", ":")) + "\n").encode()).hexdigest()
    artifacts = {
        "config.json": config_record,
        "closure-observer.py": source_files["closure-observer.py"],
        "polymer-contract.json": {"sha256": polymer_digest, "bytes": (root / "polymer-contract.json").stat().st_size},
        "source-manifest.json": {"sha256": sha256_file(root / "source-manifest.json"), "bytes": (root / "source-manifest.json").stat().st_size},
        "closure-gate.json": {"sha256": gate_digest, "bytes": (root / "closure-gate.json").stat().st_size},
        "passage-receipt.json": {"sha256": sha256_file(root / "passage-receipt.json"), "bytes": (root / "passage-receipt.json").stat().st_size},
    }
    for path in root.glob("state-*.bin"):
        artifacts[path.name] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    for path in evidence_paths:
        artifacts[path.name] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    provenance = {
        "$schema": PROVENANCE_SCHEMA, "provenance_id": "closure-prov", "run_id": "closure-run",
        "data_class": "synthetic", "source_stage": "synthetic-closure-fixture",
        "config_sha256": config_record["sha256"], "source_tree_sha256": tree_sha,
        "schema_versions": {"feature": 1, "hazard_model": 1, "passage_event": 1, "provenance": 1, "topology_state": 1, "closure_gate": 1, "stage10_admission": 1, "event_timing": 1, "closure_evidence": 1, "time_mapping": 1},
        "artifacts": artifacts,
        "artifact_roles": {"canonical_config": "config.json", "source_manifest": "source-manifest.json", "closure_gate": "closure-gate.json", "polymer_contract": "polymer-contract.json", "closure_observer_source": "closure-observer.py", "passage_executor_source": "closure-observer.py"},
        "software": {"closure-test": "1"}, "seeds": {"closure": 1},
        "lineage": {"segment_id": "segment-0", "parent_segment_id": None, "resume_mode": "fresh", "parent_checkpoint_sha256": None, "parent_rng_state_sha256": None, "terminal_checkpoint_sha256": None, "terminal_rng_state_sha256": None},
    }
    return artifact, provenance


def rebind_closure_evidence(root: Path, artifact: dict, provenance: dict, index: int) -> None:
    path = root / f"evidence-{index}.json"
    digest = sha256_file(path)
    if index < 3:
        method = ("direct_bridging", "stochastic_infinity", "minimally_interfering")[index]
        artifact["methods"][method]["evidence_sha256"] = digest
    elif index == 3:
        artifact["cross_method"]["evidence_sha256"] = digest
    elif index == 4:
        artifact["topology_preserving_baseline"]["evidence_sha256"] = digest
    else:
        artifact["explicit_passage_execution"]["evidence_sha256"] = digest
    provenance["artifacts"][path.name] = {"sha256": digest, "bytes": path.stat().st_size}
    gate_path = root / "closure-gate.json"
    gate_path.write_text(json.dumps(artifact, sort_keys=True, separators=(",", ":")) + "\n", encoding="utf-8")
    provenance["artifacts"]["closure-gate.json"] = {"sha256": sha256_file(gate_path), "bytes": gate_path.stat().st_size}


def replay_bundle(root: Path, features: list[dict], *, split_at: int | tuple[int, ...] | None = None):
    """Materialize provenance-covered feature segment(s) for adversarial replay tests."""

    root.mkdir()
    for name in ("source-config.json", "source-manifest.json", "hazard-model.json", "passage-executor-source.py"):
        (root / name).write_bytes((FIXTURES / name).read_bytes())
    source_manifest = json.loads((root / "source-manifest.json").read_text())
    tree_sha = source_manifest["tree_sha256"]

    def artifact(path: str) -> dict:
        return {"sha256": sha256_file(root / path), "bytes": (root / path).stat().st_size}

    if split_at is None:
        segments = [features]
    else:
        cuts = (split_at,) if isinstance(split_at, int) else split_at
        boundaries = (0, *cuts, len(features))
        segments = [features[left:right] for left, right in zip(boundaries, boundaries[1:])]
    for index in range(len(segments)):
        (root / f"checkpoint-{index}.bin").write_bytes(f"terminal checkpoint {index}\n".encode())
        (root / f"rng-state-{index}.json").write_text(json.dumps({"counter": index + 1}) + "\n", encoding="utf-8")
    provenances = {}
    for index, records in enumerate(segments):
        provenance_id = "synthetic-provenance-v1" if index == 0 else f"synthetic-provenance-segment-{index}"
        segment_id = f"segment-{index}"
        for record in records:
            record["provenance_ref"] = provenance_id
            record["segment_id"] = segment_id
        feature_name = f"features-segment-{index}.jsonl"
        (root / feature_name).write_text(
            "".join(json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n" for record in records),
            encoding="utf-8",
        )
        checkpoint_name, rng_name = f"checkpoint-{index}.bin", f"rng-state-{index}.json"
        paths = ["source-config.json", "source-manifest.json", "passage-executor-source.py", feature_name, checkpoint_name, rng_name]
        if index > 0:
            paths.extend((f"checkpoint-{index - 1}.bin", f"rng-state-{index - 1}.json"))
        if index == 0:
            paths.append("hazard-model.json")
        artifacts = {name: artifact(name) for name in paths}
        roles = {
            "canonical_config": "source-config.json", "source_manifest": "source-manifest.json",
            "feature_stream": feature_name, "checkpoint": checkpoint_name, "rng_state": rng_name,
        }
        if index == 0:
            roles["hazard_model"] = "hazard-model.json"
            roles["passage_executor_source"] = "passage-executor-source.py"
            lineage = {
                "segment_id": segment_id, "parent_segment_id": None, "resume_mode": "fresh",
                "parent_checkpoint_sha256": None, "parent_rng_state_sha256": None,
                "terminal_checkpoint_sha256": artifact(checkpoint_name)["sha256"],
                "terminal_rng_state_sha256": artifact(rng_name)["sha256"],
            }
        else:
            parent_checkpoint, parent_rng = f"checkpoint-{index - 1}.bin", f"rng-state-{index - 1}.json"
            roles["parent_checkpoint"] = parent_checkpoint
            roles["parent_rng_state"] = parent_rng
            lineage = {
                "segment_id": segment_id, "parent_segment_id": f"segment-{index - 1}", "resume_mode": "exact_resume",
                "parent_checkpoint_sha256": artifact(parent_checkpoint)["sha256"],
                "parent_rng_state_sha256": artifact(parent_rng)["sha256"],
                "terminal_checkpoint_sha256": artifact(checkpoint_name)["sha256"],
                "terminal_rng_state_sha256": artifact(rng_name)["sha256"],
            }
        provenances[provenance_id] = {
            "$schema": PROVENANCE_SCHEMA, "provenance_id": provenance_id, "run_id": "synthetic-e2e",
            "data_class": "synthetic", "source_stage": "synthetic-fixture",
            "config_sha256": artifact("source-config.json")["sha256"], "source_tree_sha256": tree_sha,
            "schema_versions": {"feature": 1, "hazard_model": 1, "passage_event": 1, "provenance": 1, "topology_state": 1, "closure_gate": 1, "stage10_admission": 1, "event_timing": 1, "closure_evidence": 1, "time_mapping": 1},
            "artifacts": artifacts, "artifact_roles": roles,
            "software": {"python": "test"}, "seeds": {"passage_seed": 0}, "lineage": lineage,
        }
    return provenances, {name: root for name in provenances}


class TopologyReplayTests(unittest.TestCase):
    def setUp(self):
        self.provenance = load_provenance(FIXTURES / "provenance.json")
        self.model = BoundedLogLinearHazardModel(load_model())

    def replay(self, **overrides):
        unavailable = UnavailableOpenChainTracker(OpenChainTopologyGate.unavailable("closure"))
        arguments = dict(
            features=load_features(), model=self.model,
            tracker=unavailable,
            executor=SyntheticExecutor(), initial_global_state={"count": 0}, seed=0,
            provenance_records={self.provenance["provenance_id"]: self.provenance},
            provenance_roots={self.provenance["provenance_id"]: FIXTURES},
            purpose="synthetic_dry_run",
        )
        arguments.update(overrides)
        return replay_passage_candidates(**arguments)

    def test_passage_off_topology_invariance(self):
        result = self.replay(passage_enabled=False)
        self.assertGreater(sum(event["execution"]["status"] == "passage_off" for event in result.events), 0)
        self.assertTrue(all(not event["executed"] for event in result.events))
        self.assertTrue(all(event["topology_before"] == event["topology_after"] for event in result.events))
        self.assertEqual(result.final_global_state, {"count": 0})

    def test_noop_executor_cannot_self_assert_explicit_passage(self):
        class NoOpExecutor(SyntheticExecutor):
            def execute(self, global_state, contour_indices, *, operation_id):
                return PassageExecutionResult(copy.deepcopy(global_state), {})

        with self.assertRaisesRegex(ValueError, "no whole-chain state transition"):
            self.replay(executor=NoOpExecutor())

    def test_ring_reference_path_updates_only_after_execution(self):
        tracker = RingReferenceTracker(
            ring_observer, implementation="synthetic-ring-global/v1", chain_id="synthetic-ring",
        )
        before = tracker.observe({"count": 0})
        updated = SyntheticExecutor().execute({"count": 0}, (4, 8), operation_id="ring-reference-event").whole_chain_state
        after = tracker.observe(updated)
        self.assertEqual(before["chain_form"], "ring")
        self.assertNotEqual(before, after)
        with self.assertRaisesRegex(ValueError, "chain_form"):
            self.replay(tracker=tracker)

    def test_seeded_replay_is_deterministic(self):
        gate = OpenChainTopologyGate.unavailable("closure")
        kwargs = dict(tracker=UnavailableOpenChainTracker(gate))
        self.assertEqual(self.replay(**kwargs), self.replay(**kwargs))

    def test_segmented_replay_equals_uninterrupted_across_resume(self):
        with tempfile.TemporaryDirectory() as directory:
            features = load_features()
            provenances, roots = replay_bundle(Path(directory) / "replay", features, split_at=2)
            common = dict(
                model=self.model, tracker=UnavailableOpenChainTracker(OpenChainTopologyGate.unavailable("closure")),
                executor=SyntheticExecutor(), seed=0, provenance_records=provenances,
                provenance_roots=roots, purpose="synthetic_dry_run",
            )
            uninterrupted = replay_passage_candidates(features, initial_global_state={"count": 0}, **common)
            first = replay_passage_candidates(features[:2], initial_global_state={"count": 0}, **common)
            second = replay_passage_candidates(features[2:], initial_global_state=first.final_global_state, cursor=first.cursor, **common)
            self.assertEqual(uninterrupted.events, first.events + second.events)
            self.assertEqual(uninterrupted.final_global_state, second.final_global_state)

    def test_three_segment_resume_binds_distinct_terminal_rng_and_checkpoints(self):
        with tempfile.TemporaryDirectory() as directory:
            features = load_features()
            provenances, roots = replay_bundle(Path(directory) / "replay", features, split_at=(1, 3))
            terminal_pairs = {
                (
                    value["lineage"]["terminal_checkpoint_sha256"],
                    value["lineage"]["terminal_rng_state_sha256"],
                )
                for value in provenances.values()
            }
            self.assertEqual(len(terminal_pairs), 3)
            common = dict(
                model=self.model, tracker=UnavailableOpenChainTracker(OpenChainTopologyGate.unavailable("closure")),
                executor=SyntheticExecutor(), seed=0, provenance_records=provenances,
                provenance_roots=roots, purpose="synthetic_dry_run",
            )
            uninterrupted = replay_passage_candidates(features, initial_global_state={"count": 0}, **common)
            state, cursor, events = {"count": 0}, None, []
            for segment in (features[:1], features[1:3], features[3:]):
                result = replay_passage_candidates(segment, initial_global_state=state, cursor=cursor, **common)
                state, cursor = result.final_global_state, result.cursor
                events.extend(result.events)
            self.assertEqual(uninterrupted.events, tuple(events))
            self.assertEqual(uninterrupted.final_global_state, state)

    def test_resume_rejects_swapped_parent_rng_role(self):
        with tempfile.TemporaryDirectory() as directory:
            features = load_features()
            provenances, roots = replay_bundle(Path(directory) / "replay", features, split_at=2)
            child = provenances["synthetic-provenance-segment-1"]
            child["lineage"]["parent_rng_state_sha256"] = child["lineage"]["terminal_rng_state_sha256"]
            child["artifact_roles"]["parent_rng_state"] = child["artifact_roles"]["rng_state"]
            with self.assertRaisesRegex((ValueError, ContractError), "parent|RNG"):
                replay_passage_candidates(
                    features, model=self.model,
                    tracker=UnavailableOpenChainTracker(OpenChainTopologyGate.unavailable("closure")),
                    executor=SyntheticExecutor(), initial_global_state={"count": 0}, seed=0,
                    provenance_records=provenances, provenance_roots=roots,
                    purpose="synthetic_dry_run",
                )

    def test_runtime_ood_rejected_before_execution(self):
        with tempfile.TemporaryDirectory() as directory:
            features = load_features()[:1]
            features[0]["local"]["rho"] = 0.5
            provenances, roots = replay_bundle(Path(directory) / "ood", features)
            with self.assertRaises(DomainError):
                self.replay(features=features, executor=SyntheticExecutor(), provenance_records=provenances, provenance_roots=roots)

    def test_model_digest_must_be_provenance_covered(self):
        provenance = copy.deepcopy(self.provenance)
        role = provenance["artifact_roles"]["hazard_model"]
        provenance["artifacts"][role]["sha256"] = "0" * 64
        with self.assertRaises((ValueError, ContractError)):
            self.replay(provenance_records={provenance["provenance_id"]: provenance}, provenance_roots={provenance["provenance_id"]: FIXTURES})

    def test_in_memory_feature_mutation_is_not_provenance_covered(self):
        features = load_features()
        features[0]["local"]["rho"] += 0.001
        with self.assertRaisesRegex(ValueError, "provenance-covered"):
            self.replay(features=features)

    def test_event_rng_hazard_and_identity_are_reproducible(self):
        event = copy.deepcopy(self.replay(passage_enabled=False).events[0])
        event["rng"].update({"seed": 999, "counter_key": "forged", "draw": 0.999})
        with self.assertRaisesRegex(ContractError, "RNG"):
            validate_passage_event(event)
        event = copy.deepcopy(self.replay(passage_enabled=False).events[0])
        event["hazard"]["nu_pass_per_block"] = 123.0
        with self.assertRaises(ContractError):
            validate_passage_event(event)
        event = copy.deepcopy(self.replay(passage_enabled=False).events[0])
        event["event_id"] = "forged"
        with self.assertRaisesRegex(ContractError, "identity"):
            validate_passage_event(event)

    def test_persisted_event_seed_must_equal_executor_provenance(self):
        events = [copy.deepcopy(item) for item in self.replay(passage_enabled=False).events]
        for event in events:
            counter_key, draw = _counter_draw(
                1, event["config_sha256"], event["run_id"], event["feature_record_id"],
            )
            event["rng"] = {"algorithm": "sha256-counter-v1", "seed": 1, "counter_key": counter_key, "draw": draw}
            selected = draw < event["hazard"]["attempt_probability"]
            event["executed"] = False
            event["execution"]["status"] = "passage_off" if selected else "not_selected"
        with self.assertRaisesRegex(ValueError, "seed disagrees"):
            verify_passage_event_stream_against_model(
                events, model=self.model,
                provenance_records={self.provenance["provenance_id"]: self.provenance},
                provenance_roots={self.provenance["provenance_id"]: FIXTURES},
                purpose="synthetic_dry_run",
            )

    def test_persisted_event_cannot_invent_stage10_trust_identity(self):
        events = [copy.deepcopy(item) for item in self.replay(passage_enabled=False).events]
        events[0]["stage10_trust_policy_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "Stage-10 admission identity"):
            verify_passage_event_stream_against_model(
                events, model=self.model,
                provenance_records={self.provenance["provenance_id"]: self.provenance},
                provenance_roots={self.provenance["provenance_id"]: FIXTURES},
                purpose="synthetic_dry_run",
            )

    def test_persisted_event_executor_name_must_come_from_bound_source(self):
        events = [copy.deepcopy(item) for item in self.replay().events]
        for event in events:
            event["execution"]["executor_implementation_id"] = "forged-implementation/v1"
            receipt = event["execution"]["receipt"]
            if receipt is not None:
                receipt["executor_implementation_id"] = "forged-implementation/v1"
                event["execution"]["receipt_sha256"] = sha256_bytes(
                    canonical_json(receipt).encode("utf-8")
                )
        with self.assertRaisesRegex(ValueError, "source declarations"):
            verify_passage_event_stream_against_model(
                events, model=self.model,
                provenance_records={self.provenance["provenance_id"]: self.provenance},
                provenance_roots={self.provenance["provenance_id"]: FIXTURES},
                purpose="synthetic_dry_run",
            )

    def test_event_snapshot_does_not_alias_caller_feature(self):
        features = load_features()
        result = self.replay(features=features)
        original_rho = result.events[0]["feature_snapshot"]["local"]["rho"]
        features[0]["local"]["rho"] = 0.999
        self.assertEqual(result.events[0]["feature_snapshot"]["local"]["rho"], original_rho)

    def test_cursor_authenticates_terminal_global_state(self):
        first = self.replay(features=load_features()[:2])
        with self.assertRaisesRegex(ValueError, "terminal state"):
            self.replay(features=load_features()[2:], cursor=first.cursor, initial_global_state={"count": 999})

    def test_cursor_and_provenance_reject_seed_switch(self):
        first = self.replay(features=load_features()[:2])
        with self.assertRaisesRegex(ValueError, "seed|cursor"):
            self.replay(
                features=load_features()[2:], cursor=first.cursor,
                initial_global_state=first.final_global_state, seed=1,
            )

    def test_feature_stream_cannot_switch_chain_identity(self):
        with tempfile.TemporaryDirectory() as directory:
            features = load_features()[:2]
            features[1]["loop_geometry"]["chain_id"] = "different-chain"
            provenances, roots = replay_bundle(Path(directory) / "chain-switch", features)
            with self.assertRaisesRegex(ValueError, "chain identity"):
                self.replay(features=features, provenance_records=provenances, provenance_roots=roots)

    def test_feature_stream_cannot_switch_provenance_inside_segment(self):
        with tempfile.TemporaryDirectory() as directory:
            features = load_features()[:2]
            root = Path(directory) / "provenance-switch"
            provenances, roots = replay_bundle(root, features, split_at=1)
            features[1]["segment_id"] = features[0]["segment_id"]
            path = root / "features-segment-1.jsonl"
            path.write_text(json.dumps(features[1], sort_keys=True, separators=(",", ":")) + "\n", encoding="utf-8")
            second = provenances["synthetic-provenance-segment-1"]
            second["artifacts"]["features-segment-1.jsonl"] = {
                "sha256": sha256_file(path), "bytes": path.stat().st_size,
            }
            with self.assertRaisesRegex(ValueError, "switch provenance_ref"):
                self.replay(features=features, provenance_records=provenances, provenance_roots=roots)

    def test_feature_stream_cannot_reuse_basis_id_with_changed_semantics(self):
        with tempfile.TemporaryDirectory() as directory:
            features = load_features()[:2]
            features[1]["time_basis"]["block_definition"] = "same id, different duration semantics"
            provenances, roots = replay_bundle(Path(directory) / "time-switch", features)
            with self.assertRaisesRegex(ValueError, "time/chain identity"):
                self.replay(features=features, provenance_records=provenances, provenance_roots=roots)

    def test_reference_records_cannot_drive_runtime(self):
        features = load_features()[:1]
        features[0]["data_class"] = "reference"
        features[0]["partition_role"] = "reference"
        with self.assertRaises(ValueError):
            self.replay(features=features)

    def test_open_chain_unavailable_has_no_knot_fields(self):
        gate = OpenChainTopologyGate.unavailable("three_closure_methods")
        observation = UnavailableOpenChainTracker(gate).observe({"count": 0})
        self.assertEqual(set(observation), {"$schema", "status", "chain_form", "gate"})
        self.assertEqual(observation["status"], "unavailable")
        with self.assertRaises(GateError):
            ValidatedOpenChainTracker(gate)
        with self.assertRaisesRegex(GateError, "construct"):
            OpenChainTopologyGate(artifact={}, missing=())

    def test_open_chain_gate_requires_provenance_covered_evidence(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "closure"
            artifact, provenance = closure_bundle(root)
            gate = OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)
            self.assertTrue(gate.passed)
            self.assertEqual(gate.passage_executor_identity, (
                "synthetic-closure-passage/v1", "synthetic-closure-passage/v1",
                sha256_file(root / "closure-observer.py"), "closure-prov",
            ))
            tracker = ValidatedOpenChainTracker(gate)
            for field, forged in (
                ("passage_executor_identity", ("forged",) * 4),
                ("_observer", lambda state: {"forged": state}),
                ("_implementation", "forged-observer/v1"),
                ("_gate", OpenChainTopologyGate.unavailable("forged")),
            ):
                with self.subTest(field=field), self.assertRaises(AttributeError):
                    setattr(tracker, field, forged)
            with self.assertRaises(AttributeError):
                gate._runtime_observer_source_path = str(root / "forged-observer.py")
            for capability, field in ((gate, "_provenance_root"), (tracker, "_gate")):
                with self.subTest(delete_field=field), self.assertRaises(AttributeError):
                    delattr(capability, field)
            (root / "evidence-0.json").write_text("tampered\n", encoding="utf-8")
            with self.assertRaisesRegex(GateError, "live provenance"):
                tracker.validate_runtime_capability()
            with self.assertRaisesRegex(GateError, "live provenance"):
                tracker.observe({"whole_chain": [1, 2, 3]})
            with self.assertRaisesRegex(GateError, "evidence"):
                OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)

    def test_custom_open_chain_tracker_cannot_forge_available_topology(self):
        class ForgedAvailableTracker:
            chain_form = "open_chain"
            chain_id = "synthetic-chain"

            @staticmethod
            def observe(global_state):
                del global_state
                return {
                    "$schema": "urn:topolock:integration:topology-state:v1",
                    "status": "available", "chain_form": "open_chain", "gate": "passed",
                    "state_id": "forged", "global_invariant": {"knot_type": "3_1"},
                    "closure_audit": {"methods": [
                        "direct_bridging", "stochastic_infinity", "minimally_interfering",
                    ]},
                }

        with self.assertRaisesRegex(ValueError, "framework-issued tracker capability"):
            self.replay(tracker=ForgedAvailableTracker())

    def test_exact_open_chain_tracker_object_fabrication_is_rejected(self):
        for tracker_type in (UnavailableOpenChainTracker, ValidatedOpenChainTracker):
            with self.subTest(tracker_type=tracker_type.__name__):
                fabricated = object.__new__(tracker_type)
                with self.assertRaisesRegex(GateError, "issuance seal"):
                    self.replay(tracker=fabricated)
        legitimate = UnavailableOpenChainTracker(OpenChainTopologyGate.unavailable("closure"))
        with self.assertRaises(AttributeError):
            legitimate.observe = lambda state: state

    def test_hash_covered_but_untyped_closure_evidence_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "closure"
            artifact, provenance = closure_bundle(root)
            evidence_path = root / "evidence-0.json"
            evidence_path.write_text('{"status":"passed"}\n', encoding="utf-8")
            evidence_digest = sha256_file(evidence_path)
            artifact["methods"]["direct_bridging"]["evidence_sha256"] = evidence_digest
            provenance["artifacts"]["evidence-0.json"] = {"sha256": evidence_digest, "bytes": evidence_path.stat().st_size}
            (root / "closure-gate.json").write_text(json.dumps(artifact, sort_keys=True, separators=(",", ":")) + "\n", encoding="utf-8")
            provenance["artifacts"]["closure-gate.json"] = {"sha256": sha256_file(root / "closure-gate.json"), "bytes": (root / "closure-gate.json").stat().st_size}
            with self.assertRaisesRegex(GateError, "schema/identity"):
                OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)

    def test_validated_open_chain_requires_per_observation_agreement(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "closure"
            artifact, provenance = closure_bundle(root)
            gate = OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)
            tracker = ValidatedOpenChainTracker(gate)
            self.assertEqual(tracker.observe({"whole_chain": [1, 2, 3]})["status"], "available")
            with self.assertRaisesRegex(GateError, "disagree"):
                tracker.observe({"whole_chain": [1, 2, 3], "observer_disagree": True})

    def test_open_chain_runtime_observer_is_source_and_state_bound(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "closure"
            artifact, provenance = closure_bundle(root)
            gate = OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)
            tracker = ValidatedOpenChainTracker(gate)
            with self.assertRaisesRegex(GateError, "whole-chain state"):
                tracker.observe({"whole_chain": [1, 2, 3], "observer_wrong_state": True})
            (root / "closure-observer.py").write_text("# tampered after gate\n", encoding="utf-8")
            with self.assertRaisesRegex(GateError, "live provenance"):
                ValidatedOpenChainTracker(gate)

    def test_stochastic_closure_sample_gate_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "closure"
            artifact, provenance = closure_bundle(root)
            artifact["methods"]["stochastic_infinity"]["sample_count"] = 2
            with self.assertRaisesRegex(GateError, "sample"):
                OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)

    def test_stochastic_closure_samples_require_independent_seeds(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "closure"
            artifact, provenance = closure_bundle(root)
            evidence = json.loads((root / "evidence-1.json").read_text())
            for sample in evidence["observations"][0]["samples"]:
                sample["seed"] = 0
            (root / "evidence-1.json").write_text(json.dumps(evidence, sort_keys=True) + "\n", encoding="utf-8")
            rebind_closure_evidence(root, artifact, provenance, 1)
            with self.assertRaisesRegex(GateError, "unique seeds"):
                OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)

    def test_sensitivity_must_bind_declared_consensus_and_categories(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "closure"
            artifact, provenance = closure_bundle(root)
            evidence = json.loads((root / "evidence-3.json").read_text())
            for index, record in enumerate(evidence["perturbations"]):
                record["perturbation_id"] = f"arbitrary-{index % 2}"
                record["baseline_invariant"] = record["perturbed_invariant"] = {"unrelated": index // 2}
            (root / "evidence-3.json").write_text(json.dumps(evidence, sort_keys=True) + "\n", encoding="utf-8")
            rebind_closure_evidence(root, artifact, provenance, 3)
            with self.assertRaisesRegex(GateError, "consensus|closure_radius"):
                OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)

    def test_baseline_closure_results_must_equal_admitted_consensus(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "closure"
            artifact, provenance = closure_bundle(root)
            evidence = json.loads((root / "evidence-4.json").read_text())
            forged = {name: {"adet": [9, 9]} for name in artifact["methods"]}
            evidence["records"][0]["before_closure_results"] = forged
            evidence["records"][0]["after_closure_results"] = forged
            (root / "evidence-4.json").write_text(json.dumps(evidence, sort_keys=True) + "\n", encoding="utf-8")
            rebind_closure_evidence(root, artifact, provenance, 4)
            with self.assertRaisesRegex(GateError, "required behavior"):
                OpenChainTopologyGate.from_artifact(artifact, provenance_records={"closure-prov": provenance}, provenance_root=root)

    def test_event_cannot_change_topology_without_execution(self):
        result = self.replay(passage_enabled=False)
        event = copy.deepcopy(result.events[0])
        event["topology_after"] = copy.deepcopy(event["topology_before"])
        event["topology_after"]["state_id"] = "forged"
        with self.assertRaises(ContractError):
            validate_passage_event(event)

    def test_open_chain_topology_claim_requires_full_closure_audit(self):
        forged = {
            "$schema": "urn:topolock:integration:topology-state:v1", "status": "available",
            "chain_form": "open_chain", "gate": "passed", "state_id": "forged",
            "global_invariant": {"knot_probability": 1.0, "knot_type": "3_1"},
            "closure_audit": {
                "methods": ["direct_bridging", "stochastic_infinity", "minimally_interfering"],
                "gate_artifact_sha256": "a" * 64,
            },
        }
        with self.assertRaises(ContractError):
            from topolock_integration.contracts import validate_topology_state
            validate_topology_state(forged)


if __name__ == "__main__":
    unittest.main()
