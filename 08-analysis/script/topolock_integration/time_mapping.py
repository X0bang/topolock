"""Typed block-time evidence with an explicit cross-engine authorization gate."""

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
        "cross_engine_rate_allowed",
    }
    if set(value) != required or value.get("$schema") != TIME_MAPPING_SCHEMA:
        raise ContractError("time mapping artifact fields/schema mismatch")
    if value["provenance_ref"] != expected_provenance_ref:
        raise ContractError("time mapping provenance identity mismatch")
    if value["status"] not in {"nominal_integrator_time", "kinetically_calibrated"} or value["evaluated"] is not True or value["passed"] is not True:
        raise ContractError("time mapping gate did not pass")
    if not isinstance(value["cross_engine_rate_allowed"], bool):
        raise ContractError("cross_engine_rate_allowed must be boolean")
    basis = validate_time_basis(value["time_basis"])
    if basis != dict(expected_time_basis) or basis["mapping_provenance_ref"] != expected_provenance_ref:
        raise ContractError("time mapping artifact does not match the referenced time basis")
    method = value["calibration_method"]
    if not isinstance(method, str) or not method.strip():
        raise ContractError("time mapping calibration_method is required")
    error = value["standard_error_seconds_per_block"]
    if isinstance(error, bool) or not isinstance(error, (int, float)) or not math.isfinite(float(error)) or float(error) < 0:
        raise ContractError("time mapping uncertainty must be finite and non-negative")
    derivation = value["derivation"]
    if value["status"] == "nominal_integrator_time":
        if value["cross_engine_rate_allowed"] is not False:
            raise ContractError("nominal integrator time cannot authorize cross-engine rates")
        if method != "integrator_timestep_times_md_steps_per_block":
            raise ContractError("nominal time requires the integrator-product method")
        if not isinstance(derivation, Mapping) or set(derivation) != {"kind", "timestep_seconds", "steps_per_block"} or derivation["kind"] != "integrator_product":
            raise ContractError("nominal time derivation must be an integrator product")
        timestep = derivation["timestep_seconds"]
        steps = derivation["steps_per_block"]
        if isinstance(timestep, bool) or not isinstance(timestep, (int, float)) or not math.isfinite(float(timestep)) or float(timestep) <= 0 or not isinstance(steps, int) or isinstance(steps, bool) or steps < 1:
            raise ContractError("invalid integrator-product time mapping inputs")
        derived_seconds = float(timestep) * steps
        if not math.isclose(float(basis["physical_seconds_per_block"]), derived_seconds, rel_tol=1e-12, abs_tol=0.0):
            raise ContractError("nominal block duration is not derived from timestep × steps")
        if float(error) != 0.0:
            raise ContractError("integrator-product nominal time has zero arithmetic uncertainty")
    else:
        raise ContractError(
            "kinetic mapping admission is unavailable until role-bound raw anchor "
            "artifacts/configs/seeds can be reconstructed"
        )
    return value


def load_role_bound_time_mapping(
    provenance: Mapping[str, Any], root: str | Path, *, expected_time_basis: Mapping[str, Any],
    require_cross_engine: bool = False,
) -> dict[str, Any]:
    role = provenance["artifact_roles"].get("time_mapping")
    if role is None:
        raise ProvenanceError("physical mapping provenance lacks a time_mapping artifact role")
    try:
        raw = json.loads((Path(root) / role).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ProvenanceError(f"cannot read time mapping artifact: {exc}") from exc
    value = validate_time_mapping_artifact(
        raw, expected_provenance_ref=provenance["provenance_id"],
        expected_time_basis=expected_time_basis,
    )
    if require_cross_engine and value["cross_engine_rate_allowed"] is not True:
        raise ProvenanceError("nominal integrator time does not authorize cross-engine rate conversion")
    return value
