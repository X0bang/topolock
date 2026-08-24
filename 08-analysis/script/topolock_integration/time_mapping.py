"""Typed, provenance-role-bound physical block-time calibration."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Mapping

from .contracts import TIME_MAPPING_SCHEMA, validate_time_basis
from .errors import ContractError, ProvenanceError


def validate_time_mapping_artifact(
    raw: Any, *, expected_provenance_ref: str, expected_time_basis: Mapping[str, Any],
) -> dict[str, Any]:
    if not isinstance(raw, Mapping):
        raise ContractError("time mapping artifact must be an object")
    value = dict(raw)
    required = {
        "$schema", "provenance_ref", "status", "evaluated", "passed", "time_basis",
        "calibration_method", "derivation", "standard_error_seconds_per_block",
    }
    if set(value) != required or value.get("$schema") != TIME_MAPPING_SCHEMA:
        raise ContractError("time mapping artifact fields/schema mismatch")
    if value["provenance_ref"] != expected_provenance_ref:
        raise ContractError("time mapping provenance identity mismatch")
    if value["status"] != "calibrated" or value["evaluated"] is not True or value["passed"] is not True:
        raise ContractError("physical time mapping gate did not pass")
    basis = validate_time_basis(value["time_basis"])
    if basis != dict(expected_time_basis) or basis["mapping_provenance_ref"] != expected_provenance_ref:
        raise ContractError("time mapping artifact does not match the referenced time basis")
    method = value["calibration_method"]
    if not isinstance(method, str) or not method.strip():
        raise ContractError("time mapping calibration_method is required")
    derivation = value["derivation"]
    if not isinstance(derivation, Mapping) or set(derivation) != {"kind", "timestep_seconds", "steps_per_block"} or derivation["kind"] != "integrator_product":
        raise ContractError("time mapping derivation must be an integrator product")
    timestep = derivation["timestep_seconds"]
    steps = derivation["steps_per_block"]
    if isinstance(timestep, bool) or not isinstance(timestep, (int, float)) or not math.isfinite(float(timestep)) or float(timestep) <= 0 or not isinstance(steps, int) or isinstance(steps, bool) or steps < 1:
        raise ContractError("invalid integrator-product time mapping inputs")
    derived_seconds = float(timestep) * steps
    if not math.isclose(float(basis["physical_seconds_per_block"]), derived_seconds, rel_tol=1e-12, abs_tol=0.0):
        raise ContractError("physical block duration is not derived from timestep × steps")
    error = value["standard_error_seconds_per_block"]
    if isinstance(error, bool) or not isinstance(error, (int, float)) or not math.isfinite(float(error)) or float(error) < 0:
        raise ContractError("time mapping uncertainty must be finite and non-negative")
    if float(error) != 0.0:
        raise ContractError("integrator-product time mapping has zero calibration uncertainty")
    return value


def load_role_bound_time_mapping(
    provenance: Mapping[str, Any], root: str | Path, *, expected_time_basis: Mapping[str, Any],
) -> dict[str, Any]:
    role = provenance["artifact_roles"].get("time_mapping")
    if role is None:
        raise ProvenanceError("physical mapping provenance lacks a time_mapping artifact role")
    try:
        raw = json.loads((Path(root) / role).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ProvenanceError(f"cannot read time mapping artifact: {exc}") from exc
    return validate_time_mapping_artifact(
        raw, expected_provenance_ref=provenance["provenance_id"],
        expected_time_basis=expected_time_basis,
    )
