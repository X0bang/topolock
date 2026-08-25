"""Local passage-hazard interface with bounded prediction and uncertainty."""

from __future__ import annotations

import copy
from dataclasses import dataclass
import hashlib
import json
import math
from types import MappingProxyType
from typing import Any, Mapping, Protocol

from .contracts import MODEL_SCHEMA, STANDARD_ERROR_FIELDS, validate_feature_record, validate_time_basis
from .errors import ContractError, DomainError


ALLOWED_PREDICTORS = frozenset(STANDARD_ERROR_FIELDS)
FORBIDDEN_PREDICTORS = frozenset(
    {"motor_speed", "v_le", "k_knot", "p_create", "p_remove", "b_topo", "topology_before", "topology_after"}
)


@dataclass(frozen=True)
class DomainAssessment:
    status: str
    mask: Mapping[str, bool]
    reasons: tuple[str, ...]


@dataclass(frozen=True)
class HazardEstimate:
    model_id: str
    nu_pass_per_block: float | None
    ci95_per_block: tuple[float, float] | None
    attempt_probability: float | None
    attempt_probability_ci95: tuple[float, float] | None
    domain: DomainAssessment
    uncertainty_method: str
    time_basis_id: str
    model_time_basis_id: str
    time_conversion_factor: float
    time_mapping_relative_variance: float
    time_mapping_uncertainty_refs: tuple[str, ...]


class LocalHazardModel(Protocol):
    model_id: str
    data_class: str
    artifact_sha256: str
    model_provenance_ref: str
    calibration_provenance_ref: str
    time_basis: Mapping[str, Any]
    artifact: Mapping[str, Any]

    def estimate(
        self, feature_record: Mapping[str, Any], *, strict_domain: bool = True,
        time_mapping_standard_errors: Mapping[str, float] | None = None,
        time_mapping_authorizations: Mapping[str, bool] | None = None,
    ) -> HazardEstimate:
        """Estimate local passage attempts; never return a topology outcome."""

    def validate_calibration_stream(self, records: list[Mapping[str, Any]]) -> None:
        """Bind a real model to the exact semantics and support of its calibration stream."""


def canonical_sha256(value: Mapping[str, Any]) -> str:
    # Canonical model artifacts are UTF-8 canonical JSON terminated by one LF.
    text = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True) + "\n"
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def semantic_sha256(value: Mapping[str, Any]) -> str:
    text = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _freeze(value: Any) -> Any:
    if isinstance(value, Mapping):
        return MappingProxyType({key: _freeze(item) for key, item in value.items()})
    if isinstance(value, list):
        return tuple(_freeze(item) for item in value)
    return value


def _require_positive_semidefinite(matrix: list[list[float]], *, tolerance: float = 1e-12) -> None:
    """Dependency-free LDLᵀ check; reject covariance with a negative pivot."""

    size = len(matrix)
    lower = [[0.0] * size for _ in range(size)]
    diagonal = [0.0] * size
    for i in range(size):
        lower[i][i] = 1.0
        for j in range(i):
            remainder = matrix[i][j] - sum(lower[i][k] * diagonal[k] * lower[j][k] for k in range(j))
            if abs(diagonal[j]) <= tolerance:
                if abs(remainder) > tolerance:
                    raise ContractError("parameter_covariance is not positive semidefinite")
                lower[i][j] = 0.0
            else:
                lower[i][j] = remainder / diagonal[j]
        pivot = matrix[i][i] - sum(lower[i][k] ** 2 * diagonal[k] for k in range(i))
        if pivot < -tolerance:
            raise ContractError("parameter_covariance is not positive semidefinite")
        diagonal[i] = max(pivot, 0.0)


def feature_vector(record: Mapping[str, Any]) -> dict[str, float]:
    value = validate_feature_record(record)
    local, loop, ctd = value["local"], value["loop_geometry"], value["ctd_state"]
    return {
        "rho": float(local["rho"]), "n_contacts": float(local["n_contacts"]),
        "alpha_rad": float(local["alpha_rad"]), "theta_g_rad": float(local["theta_g_rad"]),
        "loop_length_beads": float(loop["loop_length_beads"]),
        "left_intake": float(loop["left_intake"]), "right_intake": float(loop["right_intake"]),
        "ctd_bridge_count": float(ctd["bridge_count"]),
        "ctd_capture_fraction": float(ctd["capture_fraction"]),
        "ctd_residence_blocks": float(ctd["residence_blocks"]),
    }


class BoundedLogLinearHazardModel:
    """Auditable evaluator for a pre-fit local log-linear hazard artifact."""

    def __init__(self, artifact: Mapping[str, Any]) -> None:
        value = copy.deepcopy(dict(artifact))
        required = {
            "$schema", "model_id", "data_class", "fit_role", "intercept_log_rate",
            "coefficients", "parameter_covariance", "domain", "joint_domain", "time_basis",
            "feature_contract", "model_provenance_ref", "calibration_provenance_ref",
            "calibration_contract",
        }
        if set(value) != required:
            raise ContractError(f"hazard model fields mismatch: {sorted(set(value) ^ required)}")
        if value["$schema"] != MODEL_SCHEMA:
            raise ContractError(f"unsupported hazard model schema {value['$schema']!r}")
        for name in ("model_id", "model_provenance_ref", "calibration_provenance_ref"):
            if not isinstance(value[name], str) or not value[name].strip():
                raise ContractError(f"{name} must be non-empty")
        if value["data_class"] not in {"synthetic", "real"}:
            raise ContractError("model data_class must be synthetic or real")
        if value["fit_role"] not in {"synthetic_fixture", "calibration"}:
            raise ContractError("invalid fit_role")
        if value["data_class"] == "real" and value["fit_role"] != "calibration":
            raise ContractError("real models must be calibration artifacts")
        if value["data_class"] == "synthetic" and value["fit_role"] != "synthetic_fixture":
            raise ContractError("synthetic models must be synthetic_fixture artifacts")
        intercept = self._finite(value["intercept_log_rate"], "intercept_log_rate")
        coefficients = value["coefficients"]
        if not isinstance(coefficients, Mapping) or not coefficients:
            raise ContractError("coefficients must be non-empty")
        names = set(coefficients)
        if names & FORBIDDEN_PREDICTORS or not names <= ALLOWED_PREDICTORS:
            raise ContractError("model contains forbidden or unknown predictors")
        for name, coefficient in coefficients.items():
            self._finite(coefficient, f"coefficient {name}")
        domain = value["domain"]
        if not isinstance(domain, Mapping) or set(domain) != names:
            raise ContractError("domain must define exactly every predictor")
        for name, bounds in domain.items():
            if not isinstance(bounds, list) or len(bounds) != 2:
                raise ContractError(f"domain {name} must have [lower,upper]")
            if self._finite(bounds[0], f"domain {name} lower") > self._finite(bounds[1], f"domain {name} upper"):
                raise ContractError(f"domain {name} bounds are reversed")
        joint = value["joint_domain"]
        expected_joint = {
            "method", "predictors", "centers", "scales", "max_normalized_distance",
            "support_sha256",
        }
        if not isinstance(joint, Mapping) or set(joint) != expected_joint or joint["method"] != "scaled_nearest_calibration_neighbor":
            raise ContractError("joint_domain fields/method mismatch")
        predictors = sorted(names)
        if joint["predictors"] != predictors:
            raise ContractError("joint_domain predictors must be sorted model predictors")
        centers = joint["centers"]
        if not isinstance(centers, list) or not centers:
            raise ContractError("joint_domain requires calibration centers")
        normalized_centers: list[list[float]] = []
        for row in centers:
            if not isinstance(row, list) or len(row) != len(predictors):
                raise ContractError("joint_domain center shape mismatch")
            normalized_centers.append([
                self._finite(item, f"joint_domain center {index}")
                for index, item in enumerate(row)
            ])
        scales = joint["scales"]
        if not isinstance(scales, Mapping) or set(scales) != names:
            raise ContractError("joint_domain scales must define every predictor")
        if any(self._finite(scales[name], f"joint_domain scale {name}") <= 0 for name in predictors):
            raise ContractError("joint_domain scales must be positive")
        threshold = self._finite(joint["max_normalized_distance"], "joint_domain max_normalized_distance")
        if threshold <= 0:
            raise ContractError("joint_domain max_normalized_distance must be positive")
        support_sha = semantic_sha256({"centers": normalized_centers})
        if joint["support_sha256"] != support_sha:
            raise ContractError("joint_domain support digest mismatch")
        calibration_contract = value["calibration_contract"]
        if not isinstance(calibration_contract, Mapping):
            raise ContractError("calibration_contract must be an object")
        if value["data_class"] == "synthetic":
            if dict(calibration_contract) != {
                "kind": "synthetic_fixture", "target_artifact_sha256": None,
                "fit_artifact_sha256": None,
            }:
                raise ContractError("synthetic hazard must declare a synthetic calibration contract")
        else:
            if set(calibration_contract) != {"kind", "target_artifact_sha256", "fit_artifact_sha256"} or calibration_contract.get("kind") != "explicit_local_passage_fit":
                raise ContractError("real hazard requires an explicit local-passage fit contract")
            for field in ("target_artifact_sha256", "fit_artifact_sha256"):
                digest = calibration_contract.get(field)
                if not isinstance(digest, str) or len(digest) != 64 or any(char not in "0123456789abcdef" for char in digest):
                    raise ContractError(f"calibration_contract.{field} must be a SHA-256 digest")
        parameters = ["intercept", *sorted(names)]
        covariance = value["parameter_covariance"]
        if not isinstance(covariance, Mapping) or set(covariance) != set(parameters):
            raise ContractError("parameter_covariance rows mismatch")
        for row_name in parameters:
            row = covariance[row_name]
            if not isinstance(row, Mapping) or set(row) != set(parameters):
                raise ContractError("parameter_covariance columns mismatch")
            for column_name, item in row.items():
                self._finite(item, f"covariance {row_name},{column_name}")
                if not math.isclose(float(item), float(covariance[column_name][row_name]), abs_tol=1e-12):
                    raise ContractError("parameter_covariance must be symmetric")
            if float(row[row_name]) < 0:
                raise ContractError("parameter_covariance diagonal must be non-negative")
        _require_positive_semidefinite([
            [float(covariance[row][column]) for column in parameters]
            for row in parameters
        ])
        time_basis = validate_time_basis(value["time_basis"])
        contract = value["feature_contract"]
        if not isinstance(contract, Mapping) or set(contract) != {"extractor_id", "extractor_version", "allowed_ctd_modes", "observable_definition_sha256", "units_sha256"}:
            raise ContractError("feature_contract fields mismatch")
        if not isinstance(contract["extractor_id"], str) or not contract["extractor_id"].strip():
            raise ContractError("feature_contract.extractor_id must be non-empty")
        if not isinstance(contract["extractor_version"], int) or isinstance(contract["extractor_version"], bool) or contract["extractor_version"] < 1:
            raise ContractError("feature_contract.extractor_version must be positive")
        modes = contract["allowed_ctd_modes"]
        if not isinstance(modes, list) or not modes or len(modes) != len(set(modes)) or not set(modes) <= {"off", "implicit_spring", "explicit_particles"}:
            raise ContractError("feature_contract.allowed_ctd_modes is invalid")
        for name in ("observable_definition_sha256", "units_sha256"):
            if not isinstance(contract[name], str) or len(contract[name]) != 64 or any(character not in "0123456789abcdef" for character in contract[name]):
                raise ContractError(f"feature_contract.{name} must be a SHA-256 digest")
        self._artifact = value
        self.artifact = _freeze(copy.deepcopy(value))
        self.model_id = value["model_id"]
        self.data_class = value["data_class"]
        self.model_provenance_ref = value["model_provenance_ref"]
        self.calibration_provenance_ref = value["calibration_provenance_ref"]
        self.time_basis_id = time_basis["basis_id"]
        self.time_basis = _freeze(copy.deepcopy(time_basis))
        self.artifact_sha256 = canonical_sha256(value)
        self._intercept = intercept

    @staticmethod
    def _finite(value: Any, name: str) -> float:
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
            raise ContractError(f"{name} must be finite")
        return float(value)

    def assess_domain(self, vector: Mapping[str, float]) -> DomainAssessment:
        mask: dict[str, bool] = {}
        reasons: list[str] = []
        for name, bounds in self._artifact["domain"].items():
            inside = bounds[0] <= vector[name] <= bounds[1]
            mask[name] = inside
            if not inside:
                reasons.append(f"{name}={vector[name]:g} outside [{bounds[0]:g},{bounds[1]:g}]")
        joint = self._artifact["joint_domain"]
        predictors = joint["predictors"]
        minimum_distance = min(
            math.sqrt(sum(
                ((float(vector[name]) - float(center[index])) / float(joint["scales"][name])) ** 2
                for index, name in enumerate(predictors)
            ))
            for center in joint["centers"]
        )
        joint_inside = minimum_distance <= float(joint["max_normalized_distance"])
        mask["joint_support"] = joint_inside
        if not joint_inside:
            reasons.append(
                f"joint predictor distance {minimum_distance:.6g} exceeds "
                f"{float(joint['max_normalized_distance']):.6g}"
            )
        return DomainAssessment("in_domain" if all(mask.values()) else "out_of_domain", MappingProxyType(mask), tuple(reasons))

    def validate_calibration_stream(self, records: list[Mapping[str, Any]]) -> None:
        if self.data_class != "real" or not records:
            raise ContractError("real calibration validation requires a non-empty real model stream")
        features = [validate_feature_record(record) for record in records]
        contract = self._artifact["feature_contract"]
        modes = set(contract["allowed_ctd_modes"])
        for record in features:
            definition = record["observable_definition"]
            if record["data_class"] != "real" or record["partition_role"] != "calibration":
                raise ContractError("model calibration stream has the wrong class/partition")
            if record["time_basis"] != self._artifact["time_basis"]:
                raise ContractError("model calibration stream time basis mismatch")
            if (definition["extractor_id"], definition["extractor_version"]) != (
                contract["extractor_id"], contract["extractor_version"],
            ):
                raise ContractError("model calibration extractor contract mismatch")
            if semantic_sha256(definition) != contract["observable_definition_sha256"]:
                raise ContractError("model calibration observable definitions mismatch")
            if semantic_sha256(record["units"]) != contract["units_sha256"]:
                raise ContractError("model calibration units mismatch")
            if record["ctd_state"]["mode"] not in modes:
                raise ContractError("model calibration stream contains an undeclared CTD mode")
        observed_modes = {record["ctd_state"]["mode"] for record in features}
        if not modes <= observed_modes:
            raise ContractError("hazard model allows a CTD mode absent from its calibration stream")
        vectors = [feature_vector(record) for record in features]
        for name, bounds in self._artifact["domain"].items():
            observed = [vector[name] for vector in vectors]
            if float(bounds[0]) < min(observed) or float(bounds[1]) > max(observed):
                raise ContractError(f"hazard model domain for {name} exceeds calibration support")
        predictors = self._artifact["joint_domain"]["predictors"]
        observed_centers = sorted({
            tuple(float(vector[name]) for name in predictors) for vector in vectors
        })
        declared_centers = sorted(tuple(float(item) for item in row) for row in self._artifact["joint_domain"]["centers"])
        if observed_centers != declared_centers:
            raise ContractError("joint hazard support is not derived from the calibration stream")

    def estimate(
        self, feature_record: Mapping[str, Any], *, strict_domain: bool = True,
        time_mapping_standard_errors: Mapping[str, float] | None = None,
        time_mapping_authorizations: Mapping[str, bool] | None = None,
    ) -> HazardEstimate:
        record = validate_feature_record(feature_record)
        if record["data_class"] != self.data_class:
            raise ContractError("feature/model data_class mismatch")
        definition = record["observable_definition"]
        contract = self._artifact["feature_contract"]
        if (definition["extractor_id"], definition["extractor_version"]) != (contract["extractor_id"], contract["extractor_version"]):
            raise ContractError("feature extractor contract does not match model calibration")
        if semantic_sha256(record["observable_definition"]) != contract["observable_definition_sha256"]:
            raise ContractError("observable definitions differ from model calibration")
        if semantic_sha256(record["units"]) != contract["units_sha256"]:
            raise ContractError("feature units differ from model calibration")
        if record["ctd_state"]["mode"] not in contract["allowed_ctd_modes"]:
            raise ContractError("CTD model line is outside this hazard model contract")
        feature_time = record["time_basis"]
        model_time = self._artifact["time_basis"]
        if feature_time == model_time:
            time_conversion = 1.0
            mapping_relative_variance = 0.0
            mapping_refs: tuple[str, ...] = ()
        elif self.data_class == "real":
            # v1 deliberately has no authority-bearing kinetic calibration
            # object.  Caller-supplied booleans/errors must never unlock a
            # cross-engine scientific rate conversion.
            del time_mapping_standard_errors, time_mapping_authorizations
            raise ContractError(
                "real cross-engine prediction is unavailable until a role-bound "
                "raw kinetic calibration can be reconstructed"
            )
        else:
            raise ContractError("feature/model time_basis mismatch without physical cross-engine calibration")
        vector = feature_vector(record)
        errors = dict(record["uncertainty"]["standard_error"])
        # Time-valued predictors are calibrated in model blocks.  Convert both
        # the point estimate and its SE before domain checking or prediction.
        vector["ctd_residence_blocks"] *= time_conversion
        errors["ctd_residence_blocks"] = float(errors["ctd_residence_blocks"]) * time_conversion
        assessment = self.assess_domain(vector)
        if assessment.status != "in_domain":
            if strict_domain:
                raise DomainError("; ".join(assessment.reasons))
            return HazardEstimate(
                self.model_id, None, None, None, None, assessment,
                "rejected_before_extrapolation", feature_time["basis_id"],
                self.time_basis_id, time_conversion, mapping_relative_variance, mapping_refs,
            )
        log_rate = self._intercept + sum(float(coefficient) * vector[name] for name, coefficient in self._artifact["coefficients"].items())
        parameters = ["intercept", *sorted(self._artifact["coefficients"])]
        design = {"intercept": 1.0, **{name: vector[name] for name in self._artifact["coefficients"]}}
        covariance = self._artifact["parameter_covariance"]
        parameter_variance = sum(design[a] * float(covariance[a][b]) * design[b] for a in parameters for b in parameters)
        measurement_variance = sum((float(coefficient) * float(errors[name])) ** 2 for name, coefficient in self._artifact["coefficients"].items())
        time_sensitivity = 1.0 + float(self._artifact["coefficients"].get("ctd_residence_blocks", 0.0)) * vector["ctd_residence_blocks"]
        mapping_variance = time_sensitivity ** 2 * mapping_relative_variance
        variance = parameter_variance + measurement_variance + mapping_variance
        if variance < -1e-12:
            raise ContractError("combined log-rate variance is negative")
        sigma = math.sqrt(max(variance, 0.0))
        try:
            rate = math.exp(log_rate) * time_conversion
            rate_low = math.exp(log_rate - 1.96 * sigma) * time_conversion
            rate_high = math.exp(log_rate + 1.96 * sigma) * time_conversion
        except OverflowError as exc:
            raise DomainError("hazard or uncertainty interval overflow") from exc
        if not all(math.isfinite(item) for item in (rate, rate_low, rate_high)):
            raise DomainError("hazard or uncertainty interval overflow")
        dt = record["dt_blocks"]
        probability = -math.expm1(-rate * dt)
        p_low = -math.expm1(-rate_low * dt)
        p_high = -math.expm1(-rate_high * dt)
        return HazardEstimate(
            self.model_id, rate, (rate_low, rate_high), probability, (p_low, p_high),
            assessment, "delta_method_parameter_covariance_plus_independent_feature_se",
            feature_time["basis_id"], self.time_basis_id, time_conversion,
            mapping_relative_variance, mapping_refs,
        )
