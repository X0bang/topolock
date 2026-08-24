"""Whole-chain topology trackers backed by versioned gate evidence."""

from __future__ import annotations

import copy
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
from types import MappingProxyType
from typing import Any, Callable, Mapping, Protocol

from .contracts import CLOSURE_EVIDENCE_SCHEMA, CLOSURE_GATE_SCHEMA, TOPOLOGY_SCHEMA, validate_topology_state
from .errors import ContractError, GateError
from .provenance import validate_provenance, verify_artifacts


CLOSURE_METHODS = frozenset({"direct_bridging", "stochastic_infinity", "minimally_interfering"})
_GATE_CONSTRUCTION_TOKEN = object()


def _digest(value: Any, name: str) -> str:
    if not isinstance(value, str) or len(value) != 64 or any(char not in "0123456789abcdef" for char in value):
        raise GateError(f"{name} must be a lowercase SHA-256 digest")
    return value


def _number(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
        raise GateError(f"{name} must be finite numeric evidence")
    return float(value)


def _canonical(value: Any) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def _load_digest_artifact(root: Path, provenance: Mapping[str, Any], digest: str) -> dict[str, Any]:
    matches = [relative for relative, record in provenance["artifacts"].items() if record["sha256"] == digest]
    if len(matches) != 1:
        raise GateError("closure evidence digest must resolve to exactly one provenance artifact")
    try:
        value = json.loads((root / matches[0]).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise GateError(f"cannot read closure evidence: {exc}") from exc
    if not isinstance(value, dict):
        raise GateError("closure evidence must contain an object")
    return value


def _evidence_identity(value: Mapping[str, Any], artifact: Mapping[str, Any]) -> None:
    expected = {
        "run_id": artifact["run_id"], "config_sha256": artifact["config_sha256"],
        "polymer_contract_sha256": artifact["polymer_contract_sha256"],
        "data_class": artifact["data_class"], "chain_id": artifact["chain_id"],
    }
    if value.get("$schema") != CLOSURE_EVIDENCE_SCHEMA or any(value.get(name) != expected_value for name, expected_value in expected.items()):
        raise GateError("closure evidence schema/identity mismatch")


class OpenChainTopologyGate:
    """Immutable gate; a passed instance can only come from validated evidence."""

    def __init__(
        self, *, artifact: Mapping[str, Any] | None, missing: tuple[str, ...],
        runtime_observer_source_sha256: str | None = None,
        method_implementations: Mapping[str, str] | None = None,
        _token: object | None = None,
    ) -> None:
        if _token is not _GATE_CONSTRUCTION_TOKEN:
            raise GateError("construct open-chain gates through unavailable() or from_artifact()")
        self._artifact = None if artifact is None else MappingProxyType(copy.deepcopy(dict(artifact)))
        self._missing = missing
        self._runtime_observer_source_sha256 = runtime_observer_source_sha256
        self._method_implementations = None if method_implementations is None else MappingProxyType(dict(method_implementations))
        self._sha256 = None if artifact is None else hashlib.sha256(
            (json.dumps(artifact, sort_keys=True, separators=(",", ":"), ensure_ascii=True) + "\n").encode("utf-8")
        ).hexdigest()

    @classmethod
    def unavailable(cls, *missing: str) -> "OpenChainTopologyGate":
        reasons = tuple(item.strip() for item in missing if isinstance(item, str) and item.strip())
        if not reasons:
            reasons = ("closure_gate_artifact",)
        return cls(artifact=None, missing=reasons, _token=_GATE_CONSTRUCTION_TOKEN)

    @classmethod
    def from_artifact(
        cls,
        raw: Mapping[str, Any],
        *,
        provenance_records: Mapping[str, Mapping[str, Any]],
        provenance_root: str | Path,
    ) -> "OpenChainTopologyGate":
        artifact = copy.deepcopy(dict(raw))
        required = {
            "$schema", "run_id", "config_sha256", "polymer_contract_sha256", "chain_id", "data_class", "provenance_ref", "methods", "cross_method",
            "localization_method", "topology_preserving_baseline", "explicit_passage_execution",
        }
        if set(artifact) != required or artifact.get("$schema") != CLOSURE_GATE_SCHEMA:
            raise GateError("closure gate artifact fields/schema mismatch")
        if artifact["data_class"] not in {"synthetic", "real"}:
            raise GateError("closure gate data_class must be synthetic or real")
        for field in ("run_id", "chain_id"):
            if not isinstance(artifact[field], str) or not artifact[field].strip():
                raise GateError(f"closure gate {field} is required")
        _digest(artifact["config_sha256"], "closure gate config_sha256")
        _digest(artifact["polymer_contract_sha256"], "closure gate polymer_contract_sha256")
        if not isinstance(artifact["provenance_ref"], str) or not artifact["provenance_ref"].strip():
            raise GateError("closure gate provenance_ref is required")
        if artifact["provenance_ref"] not in provenance_records:
            raise GateError("closure gate provenance reference is unresolved")
        try:
            provenance = validate_provenance(provenance_records[artifact["provenance_ref"]])
            verify_artifacts(provenance_root, provenance)
        except Exception as exc:
            raise GateError(f"closure gate provenance is invalid: {exc}") from exc
        if (provenance["data_class"], provenance["run_id"], provenance["config_sha256"]) != (
            artifact["data_class"], artifact["run_id"], artifact["config_sha256"]
        ):
            raise GateError("closure gate/provenance class/run/config mismatch")
        methods = artifact["methods"]
        if not isinstance(methods, Mapping) or set(methods) != CLOSURE_METHODS:
            raise GateError("closure gate requires exactly three methods")
        for name in CLOSURE_METHODS:
            record = methods[name]
            expected = {
                "status", "evidence_sha256", "implementation", "observation_count",
                "ambiguous_fraction",
            }
            if name == "stochastic_infinity":
                expected |= {
                    "sample_count", "minimum_samples_per_observation",
                    "within_method_agreement", "minimum_within_method_agreement",
                }
            if not isinstance(record, Mapping) or set(record) != expected:
                raise GateError(f"closure method {name} fields mismatch")
            if record["status"] != "passed":
                raise GateError(f"closure method {name} did not pass")
            _digest(record["evidence_sha256"], f"{name} evidence")
            if not isinstance(record["implementation"], str) or not record["implementation"].strip():
                raise GateError(f"{name} implementation is required")
            ambiguous = _number(record["ambiguous_fraction"], f"{name} ambiguous_fraction")
            if not 0 <= ambiguous <= 1:
                raise GateError(f"{name} ambiguous_fraction is invalid")
            if not isinstance(record["observation_count"], int) or isinstance(record["observation_count"], bool) or record["observation_count"] < 1:
                raise GateError(f"{name} observation_count is invalid")
            if name == "stochastic_infinity":
                sample_count = record["sample_count"]
                minimum = record["minimum_samples_per_observation"]
                if (
                    not isinstance(sample_count, int) or isinstance(sample_count, bool)
                    or not isinstance(minimum, int) or isinstance(minimum, bool)
                    or minimum < 100 or sample_count < minimum * record["observation_count"]
                ):
                    raise GateError("stochastic closure per-observation sample count is insufficient")
                minimum_agreement = _number(record["minimum_within_method_agreement"], "minimum_within_method_agreement")
                agreement = _number(record["within_method_agreement"], "within_method_agreement")
                if not 0.95 <= minimum_agreement <= agreement <= 1:
                    raise GateError("stochastic within-method agreement gate failed")
        cross = artifact["cross_method"]
        if not isinstance(cross, Mapping) or set(cross) != {"agreement_fraction", "minimum_agreement", "ambiguous_fraction", "maximum_ambiguous_fraction", "sensitivity_passed", "evidence_sha256"}:
            raise GateError("cross-method closure gate fields mismatch")
        minimum_cross = _number(cross["minimum_agreement"], "cross minimum_agreement")
        observed_cross = _number(cross["agreement_fraction"], "cross agreement_fraction")
        if not 0.95 <= minimum_cross <= observed_cross <= 1:
            raise GateError("cross-method agreement threshold failed")
        ambiguous_cross = _number(cross["ambiguous_fraction"], "cross ambiguous_fraction")
        maximum_ambiguous = _number(cross["maximum_ambiguous_fraction"], "cross maximum_ambiguous_fraction")
        if not 0 <= ambiguous_cross <= maximum_ambiguous <= 0.05:
            raise GateError("closure ambiguity threshold failed")
        if cross["sensitivity_passed"] is not True:
            raise GateError("closure sensitivity gate failed")
        _digest(cross["evidence_sha256"], "cross-method evidence")
        if artifact["localization_method"] != "bottom_up":
            raise GateError("open-chain knot localization must be bottom_up")
        for gate_name in ("topology_preserving_baseline", "explicit_passage_execution"):
            evidence = artifact[gate_name]
            if not isinstance(evidence, Mapping) or set(evidence) != {"evaluated", "passed", "evidence_sha256"}:
                raise GateError(f"{gate_name} evidence fields mismatch")
            if evidence["evaluated"] is not True or evidence["passed"] is not True:
                raise GateError(f"{gate_name} gate did not pass")
            _digest(evidence["evidence_sha256"], f"{gate_name} evidence")
        gate_digest = hashlib.sha256(
            (json.dumps(artifact, sort_keys=True, separators=(",", ":"), ensure_ascii=True) + "\n").encode("utf-8")
        ).hexdigest()
        gate_role = provenance["artifact_roles"].get("closure_gate")
        if gate_role is None or provenance["artifacts"][gate_role]["sha256"] != gate_digest:
            raise GateError("closure gate artifact digest is not provenance-covered")
        try:
            recorded_gate = json.loads((Path(provenance_root) / gate_role).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise GateError(f"cannot read provenance-covered closure gate: {exc}") from exc
        if recorded_gate != artifact:
            raise GateError("closure gate mapping differs from provenance-covered artifact")
        covered_digests = {record["sha256"] for record in provenance["artifacts"].values()}
        evidence_digests = {
            record["evidence_sha256"] for record in methods.values()
        } | {
            artifact["cross_method"]["evidence_sha256"],
            artifact["topology_preserving_baseline"]["evidence_sha256"],
            artifact["explicit_passage_execution"]["evidence_sha256"],
        }
        if not evidence_digests <= covered_digests:
            raise GateError("closure evidence digest is not provenance-covered")
        polymer_role = provenance["artifact_roles"].get("polymer_contract")
        if polymer_role is None or provenance["artifacts"][polymer_role]["sha256"] != artifact["polymer_contract_sha256"]:
            raise GateError("closure polymer contract is not provenance-role covered")
        observer_role = provenance["artifact_roles"].get("closure_observer_source")
        if observer_role is None:
            raise GateError("closure runtime observer source is not provenance-role covered")
        observer_source_sha256 = provenance["artifacts"][observer_role]["sha256"]

        invariant_by_method: dict[str, dict[str, str]] = {}
        state_by_method: dict[str, dict[str, str]] = {}
        ambiguous_by_method: dict[str, set[str]] = {}
        root = Path(provenance_root)
        for name, summary in methods.items():
            evidence = _load_digest_artifact(root, provenance, summary["evidence_sha256"])
            _evidence_identity(evidence, artifact)
            required_evidence = {
                "$schema", "evidence_type", "run_id", "config_sha256", "polymer_contract_sha256",
                "data_class", "chain_id", "method", "implementation", "observations",
            }
            if set(evidence) != required_evidence or evidence["evidence_type"] != "closure_method" or evidence["method"] != name or evidence["implementation"] != summary["implementation"]:
                raise GateError(f"closure method {name} evidence fields mismatch")
            observations = evidence["observations"]
            if not isinstance(observations, list) or not observations:
                raise GateError(f"closure method {name} has no observations")
            invariants: dict[str, str] = {}
            state_digests: dict[str, str] = {}
            ambiguous_ids: set[str] = set()
            per_observation_agreements: list[float] = []
            sample_count = 0
            for observation in observations:
                if not isinstance(observation, Mapping) or set(observation) != {"observation_id", "state_sha256", "samples"}:
                    raise GateError(f"closure method {name} observation fields mismatch")
                observation_id = observation["observation_id"]
                if not isinstance(observation_id, str) or not observation_id or observation_id in invariants:
                    raise GateError(f"closure method {name} observation identity is invalid")
                state_digests[observation_id] = _digest(
                    observation["state_sha256"], f"{name}/{observation_id} state_sha256",
                )
                samples = observation["samples"]
                if not isinstance(samples, list) or not samples:
                    raise GateError(f"closure method {name} observation has no closure samples")
                if name != "stochastic_infinity" and len(samples) != 1:
                    raise GateError(f"deterministic closure method {name} requires one sample per observation")
                if name == "stochastic_infinity" and len(samples) < summary["minimum_samples_per_observation"]:
                    raise GateError("stochastic closure per-observation sample count is insufficient")
                seen_samples: set[str] = set()
                seen_seeds: set[int] = set()
                unambiguous: list[str] = []
                for sample in samples:
                    if not isinstance(sample, Mapping) or set(sample) != {"sample_id", "seed", "invariant", "ambiguous"}:
                        raise GateError(f"closure method {name} sample fields mismatch")
                    sample_id = sample["sample_id"]
                    if not isinstance(sample_id, str) or not sample_id or sample_id in seen_samples:
                        raise GateError(f"closure method {name} sample identity is invalid")
                    seen_samples.add(sample_id)
                    seed = sample["seed"]
                    if name == "stochastic_infinity":
                        if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
                            raise GateError("stochastic closure sample requires a non-negative seed")
                        if seed in seen_seeds:
                            raise GateError("stochastic closure samples require unique seeds per observation")
                        seen_seeds.add(seed)
                    elif seed is not None:
                        raise GateError(f"deterministic closure method {name} must use a null seed")
                    if not isinstance(sample["invariant"], Mapping) or not isinstance(sample["ambiguous"], bool):
                        raise GateError(f"closure method {name} sample payload is invalid")
                    if not sample["ambiguous"]:
                        unambiguous.append(_canonical(sample["invariant"]))
                sample_count += len(samples)
                consensus_count = 0 if not unambiguous else Counter(unambiguous).most_common(1)[0][1]
                agreement = consensus_count / len(samples)
                per_observation_agreements.append(agreement)
                if not unambiguous or (name == "stochastic_infinity" and agreement < summary["minimum_within_method_agreement"]):
                    ambiguous_ids.add(observation_id)
                    invariants[observation_id] = ""
                else:
                    invariants[observation_id] = Counter(unambiguous).most_common(1)[0][0]
            computed_ambiguous = len(ambiguous_ids) / len(observations)
            if summary["observation_count"] != len(observations) or not math.isclose(float(summary["ambiguous_fraction"]), computed_ambiguous, abs_tol=1e-12):
                raise GateError(f"closure method {name} ambiguous_fraction is not evidence-derived")
            if name == "stochastic_infinity":
                minimum_observed_agreement = min(per_observation_agreements)
                if summary["sample_count"] != sample_count or not math.isclose(float(summary["within_method_agreement"]), minimum_observed_agreement, abs_tol=1e-12):
                    raise GateError("stochastic closure summary is not evidence-derived")
            invariant_by_method[name] = invariants
            state_by_method[name] = state_digests
            ambiguous_by_method[name] = ambiguous_ids

        observation_sets = {frozenset(records) for records in invariant_by_method.values()}
        if len(observation_sets) != 1:
            raise GateError("closure methods did not evaluate the same observation set")
        observation_ids = next(iter(observation_sets))
        if any(
            len({records[observation_id] for records in state_by_method.values()}) != 1
            for observation_id in observation_ids
        ):
            raise GateError("closure methods did not evaluate identical whole-chain states")
        ambiguous_union = set().union(*ambiguous_by_method.values())
        agreed = sum(
            observation_id not in ambiguous_union
            and len({records[observation_id] for records in invariant_by_method.values()}) == 1
            for observation_id in observation_ids
        )
        computed_cross_agreement = agreed / len(observation_ids)
        computed_cross_ambiguous = len(ambiguous_union) / len(observation_ids)
        if not math.isclose(float(cross["agreement_fraction"]), computed_cross_agreement, abs_tol=1e-12) or not math.isclose(float(cross["ambiguous_fraction"]), computed_cross_ambiguous, abs_tol=1e-12):
            raise GateError("cross-method summary is not evidence-derived")

        sensitivity = _load_digest_artifact(root, provenance, cross["evidence_sha256"])
        _evidence_identity(sensitivity, artifact)
        expected_sensitivity = {"$schema", "evidence_type", "run_id", "config_sha256", "polymer_contract_sha256", "data_class", "chain_id", "evaluated", "passed", "perturbations"}
        if set(sensitivity) != expected_sensitivity or sensitivity["evidence_type"] != "cross_method_sensitivity" or sensitivity["evaluated"] is not True or sensitivity["passed"] is not True or not isinstance(sensitivity["perturbations"], list) or not sensitivity["perturbations"]:
            raise GateError("closure sensitivity evidence did not pass")
        perturbations_by_observation: dict[str, set[str]] = {key: set() for key in observation_ids}
        for record in sensitivity["perturbations"]:
            expected = {
                "perturbation_id", "observation_id", "state_sha256",
                "baseline_invariant", "perturbed_invariant", "passed",
            }
            if not isinstance(record, Mapping) or set(record) != expected:
                raise GateError("closure sensitivity perturbation fields mismatch")
            observation_id = record["observation_id"]
            perturbation_id = record["perturbation_id"]
            if observation_id not in observation_ids or not isinstance(perturbation_id, str) or not perturbation_id:
                raise GateError("closure sensitivity observation/perturbation identity is invalid")
            expected_state = next(iter(state_by_method.values()))[observation_id]
            if record["state_sha256"] != expected_state:
                raise GateError("closure sensitivity state digest does not match closure observations")
            if (
                not isinstance(record["baseline_invariant"], Mapping)
                or not isinstance(record["perturbed_invariant"], Mapping)
                or record["passed"] is not True
                or _canonical(record["baseline_invariant"]) != _canonical(record["perturbed_invariant"])
            ):
                raise GateError("closure sensitivity result is not evidence-derived")
            consensus = next(iter(invariant_by_method.values()))[observation_id]
            if _canonical(record["baseline_invariant"]) != consensus:
                raise GateError("closure sensitivity baseline differs from admitted closure consensus")
            perturbations_by_observation[observation_id].add(perturbation_id)
        required_perturbations = {"closure_radius", "infinity_direction"}
        if any(values != required_perturbations for values in perturbations_by_observation.values()):
            raise GateError("closure sensitivity must cover closure_radius and infinity_direction for every observation")

        def closure_audit_invariant(value: Any, label: str) -> str:
            if not isinstance(value, Mapping) or set(value) != CLOSURE_METHODS:
                raise GateError(f"{label} must contain exactly three closure method results")
            if any(not isinstance(item, Mapping) for item in value.values()):
                raise GateError(f"{label} closure results must be invariant mappings")
            canonical = {_canonical(item) for item in value.values()}
            if len(canonical) != 1:
                raise GateError(f"{label} closure methods disagree")
            return next(iter(canonical))

        for gate_name in ("topology_preserving_baseline", "explicit_passage_execution"):
            evidence = _load_digest_artifact(root, provenance, artifact[gate_name]["evidence_sha256"])
            _evidence_identity(evidence, artifact)
            expected_fields = {"$schema", "evidence_type", "run_id", "config_sha256", "polymer_contract_sha256", "data_class", "chain_id", "records"}
            if set(evidence) != expected_fields or evidence["evidence_type"] != gate_name or not isinstance(evidence["records"], list) or not evidence["records"]:
                raise GateError(f"{gate_name} typed evidence is invalid")
            if gate_name == "topology_preserving_baseline":
                covered: set[str] = set()
                passed = True
                for item in evidence["records"]:
                    expected = {
                        "observation_id", "before_state_sha256", "after_state_sha256",
                        "before_closure_results", "after_closure_results", "passage_executed",
                    }
                    if not isinstance(item, Mapping) or set(item) != expected:
                        passed = False
                        break
                    observation_id = item["observation_id"]
                    if observation_id not in observation_ids or observation_id in covered or item["passage_executed"] is not False:
                        passed = False
                        break
                    _digest(item["before_state_sha256"], "baseline before_state_sha256")
                    _digest(item["after_state_sha256"], "baseline after_state_sha256")
                    if item["before_state_sha256"] != next(iter(state_by_method.values()))[observation_id]:
                        passed = False
                        break
                    before = closure_audit_invariant(item["before_closure_results"], "baseline before")
                    after = closure_audit_invariant(item["after_closure_results"], "baseline after")
                    if before != after or before != next(iter(invariant_by_method.values()))[observation_id]:
                        passed = False
                        break
                    covered.add(observation_id)
                passed = passed and covered == set(observation_ids)
            else:
                passed = True
                seen_operations: set[str] = set()
                for item in evidence["records"]:
                    expected = {
                        "operation_id", "event_artifact_sha256", "before_state_sha256",
                        "after_state_sha256", "before_closure_results", "after_closure_results",
                        "executed",
                    }
                    if not isinstance(item, Mapping) or set(item) != expected:
                        passed = False
                        break
                    operation_id = item["operation_id"]
                    if not isinstance(operation_id, str) or not operation_id or operation_id in seen_operations or item["executed"] is not True:
                        passed = False
                        break
                    before_state = _digest(item["before_state_sha256"], "passage before_state_sha256")
                    after_state = _digest(item["after_state_sha256"], "passage after_state_sha256")
                    if before_state == after_state:
                        passed = False
                        break
                    closure_audit_invariant(item["before_closure_results"], "passage before")
                    closure_audit_invariant(item["after_closure_results"], "passage after")
                    event_digest = _digest(item["event_artifact_sha256"], "passage event_artifact_sha256")
                    receipt = _load_digest_artifact(root, provenance, event_digest)
                    receipt_fields = {
                        "$schema", "operation_id", "operation_type", "executed",
                        "before_state_sha256", "after_state_sha256",
                    }
                    if (
                        set(receipt) != receipt_fields
                        or receipt["$schema"] != "urn:topolock:integration:passage-execution-receipt:v1"
                        or receipt["operation_id"] != operation_id
                        or receipt["operation_type"] != "explicit_strand_passage"
                        or receipt["executed"] is not True
                        or receipt["before_state_sha256"] != before_state
                        or receipt["after_state_sha256"] != after_state
                    ):
                        passed = False
                        break
                    seen_operations.add(operation_id)
            if not passed:
                raise GateError(f"{gate_name} records do not demonstrate the required behavior")
        return cls(
            artifact=artifact, missing=(),
            runtime_observer_source_sha256=observer_source_sha256,
            method_implementations={name: record["implementation"] for name, record in methods.items()},
            _token=_GATE_CONSTRUCTION_TOKEN,
        )

    @property
    def passed(self) -> bool:
        return self._artifact is not None and not self._missing

    @property
    def missing(self) -> tuple[str, ...]:
        return self._missing

    @property
    def artifact_sha256(self) -> str:
        if not self.passed or self._sha256 is None:
            raise GateError("closure gate artifact is unavailable")
        return self._sha256

    @property
    def provenance_ref(self) -> str:
        if not self.passed or self._artifact is None:
            raise GateError("closure gate artifact is unavailable")
        return str(self._artifact["provenance_ref"])

    @property
    def identity(self) -> tuple[str, str, str, str]:
        if not self.passed or self._artifact is None:
            raise GateError("closure gate artifact is unavailable")
        return (
            str(self._artifact["run_id"]), str(self._artifact["config_sha256"]),
            str(self._artifact["data_class"]), str(self._artifact["chain_id"]),
        )

    @property
    def polymer_contract_sha256(self) -> str:
        if not self.passed or self._artifact is None:
            raise GateError("closure gate artifact is unavailable")
        return str(self._artifact["polymer_contract_sha256"])

    @property
    def runtime_observer_source_sha256(self) -> str:
        if not self.passed or self._runtime_observer_source_sha256 is None:
            raise GateError("closure runtime observer source is unavailable")
        return self._runtime_observer_source_sha256

    @property
    def method_implementations(self) -> Mapping[str, str]:
        if not self.passed or self._method_implementations is None:
            raise GateError("closure method implementations are unavailable")
        return self._method_implementations


class GlobalTopologyTracker(Protocol):
    def observe(self, global_state: Any) -> dict[str, Any]:
        """Observe the complete chain state; local features are not accepted."""


class RingReferenceTracker:
    chain_form = "ring"

    def __init__(self, observer: Callable[[Any], Mapping[str, Any]], *, implementation: str, chain_id: str) -> None:
        if not isinstance(implementation, str) or not implementation.strip():
            raise ValueError("ring tracker implementation must be named")
        if not isinstance(chain_id, str) or not chain_id.strip():
            raise ValueError("ring tracker chain_id must be named")
        self._observer, self._implementation = observer, implementation.strip()
        self.chain_id = chain_id.strip()

    def observe(self, global_state: Any) -> dict[str, Any]:
        invariant = self._observer(global_state)
        if not isinstance(invariant, Mapping) or not isinstance(invariant.get("state_id"), str) or not invariant["state_id"].strip():
            raise GateError("ring observer must return a non-empty whole-chain state_id")
        return validate_topology_state({
            "$schema": TOPOLOGY_SCHEMA, "status": "available", "chain_form": "ring", "gate": "passed",
            "state_id": invariant["state_id"],
            "global_invariant": {key: item for key, item in invariant.items() if key != "state_id"},
            "closure_audit": {"methods": ["closed_ring"], "implementation": self._implementation},
        })


class UnavailableOpenChainTracker:
    chain_form = "open_chain"

    def __init__(self, gate: OpenChainTopologyGate) -> None:
        if gate.passed:
            raise ValueError("use ValidatedOpenChainTracker for a passed gate")
        self.gate = gate

    def observe(self, global_state: Any) -> dict[str, Any]:
        del global_state
        return validate_topology_state({
            "$schema": TOPOLOGY_SCHEMA, "status": "unavailable", "chain_form": "open_chain",
            "gate": "missing:" + ",".join(self.gate.missing),
        })


class ValidatedOpenChainTracker:
    chain_form = "open_chain"

    def __init__(self, gate: OpenChainTopologyGate, observer: Any) -> None:
        if not gate.passed:
            raise GateError("open-chain topology gate is incomplete")
        observer_id = getattr(observer, "observer_id", None)
        source_digest = getattr(observer, "source_artifact_sha256", None)
        implementations = getattr(observer, "implementation_ids", None)
        if not isinstance(observer_id, str) or not observer_id.strip() or not callable(getattr(observer, "observe", None)):
            raise GateError("open-chain runtime observer must be a typed observer object")
        if source_digest != gate.runtime_observer_source_sha256:
            raise GateError("open-chain runtime observer source digest disagrees with closure provenance")
        if not isinstance(implementations, Mapping) or dict(implementations) != dict(gate.method_implementations):
            raise GateError("open-chain runtime closure implementations disagree with the passed gate")
        self._gate, self._observer, self._implementation = gate, observer, observer_id.strip()
        self.chain_id = gate.identity[3]
        self.polymer_contract_sha256 = gate.polymer_contract_sha256

    @property
    def identity(self) -> tuple[str, str, str, str]:
        return self._gate.identity

    def observe(self, global_state: Any) -> dict[str, Any]:
        try:
            state_sha256 = hashlib.sha256(_canonical(global_state).encode("utf-8")).hexdigest()
        except (TypeError, ValueError) as exc:
            raise GateError("whole-chain state must be canonical-JSON serializable") from exc
        result = self._observer.observe(global_state)
        if not isinstance(result, Mapping) or set(result) != {"state_sha256", "closure_results"} or result["state_sha256"] != state_sha256:
            raise GateError("open-chain observer result is not bound to the supplied whole-chain state")
        closures = result.get("closure_results")
        if not isinstance(closures, Mapping) or set(closures) != CLOSURE_METHODS:
            raise GateError("open-chain observer must return all three closure results")
        invariants = []
        for name, record in closures.items():
            if not isinstance(record, Mapping) or set(record) != {"status", "invariant", "ambiguous", "implementation"}:
                raise GateError(f"closure result {name} fields mismatch")
            if record["status"] != "available" or record["ambiguous"] is not False:
                raise GateError(f"closure result {name} is unavailable or ambiguous")
            if record["implementation"] != self._gate.method_implementations[name]:
                raise GateError(f"closure result {name} implementation mismatch")
            invariants.append(record["invariant"])
        canonical = {json.dumps(item, sort_keys=True, separators=(",", ":")) for item in invariants}
        if len(canonical) != 1:
            raise GateError("three closure methods disagree for this observation")
        return validate_topology_state({
            "$schema": TOPOLOGY_SCHEMA, "status": "available", "chain_form": "open_chain", "gate": "passed",
            "state_id": state_sha256,
            "global_invariant": copy.deepcopy(invariants[0]),
            "closure_audit": {
                "methods": sorted(CLOSURE_METHODS), "results": copy.deepcopy(dict(closures)),
                "implementation": self._implementation, "gate_artifact_sha256": self._gate.artifact_sha256,
                "gate_provenance_ref": self._gate.provenance_ref,
            },
        })
