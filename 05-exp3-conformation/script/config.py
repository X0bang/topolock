"""Strict configuration and canonical hashing for step 05.

This module has no LAMMPS dependency so dry-runs and validation work in either
project Python environment.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import yaml


SCHEMA_VERSION = 1
STAGE = "exp3_conformation"
FAMILIES = (
    "random_globule",
    "static_loop",
    "local_bend",
    "forced_crossing",
    "mirrored_crossing",
)

_EXPECTED: dict[str, object] = {
    "schema_version": None,
    "stage": None,
    "chain": {
        "model": None,
        "n_beads": None,
        "bond_length_sigma": None,
        "sigma_nm": None,
        "bp_per_bead": None,
    },
    "families": None,
    "replicas": None,
    "seed_base": None,
    "topo": {
        "placement": None,
        "segment_length": None,
        "soft_A_kbt": None,
        "soft_memory_kbt": None,
        "relocation_rate": None,
    },
    "confinement": {"sphere_radius_sigma": None, "compress_steps": None},
    "schedule": {
        "n_equil": None,
        "n_prod": None,
        "chunk": None,
        "dump_every": None,
        "checkpoint_every": None,
        "timestep_tau": None,
    },
    "passage": {"every": None, "min_sep_beads": None, "frames_max": None},
    "geometry": {
        "partner_min_sep_beads": None,
        "tangent_span_beads": None,
        "contact_distance_sigma": None,
        "distance_k_start_kbt_per_sigma2": None,
        "distance_k_kbt_per_sigma2": None,
        "bend_target_deg": None,
        "bend_k_kbt_per_rad2": None,
        "crossing_target_deg": None,
        "chirality_k_start_kbt": None,
        "chirality_k_kbt": None,
    },
    "control": {"topo_off_families": None, "replicas": None},
    "cadence_sensitivity": {"families": None, "every": None, "replicas": None},
    "analysis": {
        "burn_in_steps": None,
        "rho_radius_nm": None,
        "contact_cutoff_nm": None,
        "min_contour_separation_bp": None,
        "tangent_half_window_bp": None,
        "debounce_steps": None,
        "bootstrap_samples": None,
        "match_rho_relative": None,
        "match_N_c_absolute": None,
        "match_alpha_rad": None,
        "match_theta_G_rad": None,
        "match_R_g_relative": None,
    },
}


def _check_shape(node: object, expected: object, prefix: str = "") -> None:
    if not isinstance(expected, dict):
        return
    if not isinstance(node, dict):
        raise ValueError(f"{prefix or 'config'} must be a mapping")
    got, want = set(node), set(expected)
    unknown = sorted(got - want)
    missing = sorted(want - got)
    if unknown:
        raise ValueError(f"unknown config fields under {prefix or '<root>'}: {unknown}")
    if missing:
        raise ValueError(f"missing config fields under {prefix or '<root>'}: {missing}")
    for key, child_expected in expected.items():
        _check_shape(node[key], child_expected, f"{prefix}.{key}".strip("."))


def _positive_int(value: object, name: str, *, allow_zero: bool = False) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{name} must be an integer")
    if value < (0 if allow_zero else 1):
        op = ">= 0" if allow_zero else "> 0"
        raise ValueError(f"{name} must be {op}, got {value}")
    return value


def _positive_float(value: object, name: str, *, allow_zero: bool = False) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be numeric")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value}")
    if value < (0.0 if allow_zero else 1e-300):
        op = ">= 0" if allow_zero else "> 0"
        raise ValueError(f"{name} must be {op}, got {value}")
    return value


def validate_config(cfg: dict[str, Any]) -> dict[str, Any]:
    _check_shape(cfg, _EXPECTED)
    if cfg["schema_version"] != SCHEMA_VERSION:
        raise ValueError(
            f"schema_version must be {SCHEMA_VERSION}, got {cfg['schema_version']!r}"
        )
    if cfg["stage"] != STAGE:
        raise ValueError(f"stage must be {STAGE!r}, got {cfg['stage']!r}")
    if cfg["chain"]["model"] != "plain":
        raise ValueError("05a accepts only the torsion-free plain Level-1 ring")

    n = _positive_int(cfg["chain"]["n_beads"], "chain.n_beads")
    _positive_float(cfg["chain"]["bond_length_sigma"], "chain.bond_length_sigma")
    _positive_float(cfg["chain"]["sigma_nm"], "chain.sigma_nm")
    _positive_float(cfg["chain"]["bp_per_bead"], "chain.bp_per_bead")
    families = cfg["families"]
    if not isinstance(families, list) or not families or len(set(families)) != len(families):
        raise ValueError("families must be a non-empty list without duplicates")
    if tuple(families) != FAMILIES:
        raise ValueError(
            "families must preserve the frozen order " + ", ".join(FAMILIES)
        )
    _positive_int(cfg["replicas"], "replicas")
    _positive_int(cfg["seed_base"], "seed_base")

    topo = cfg["topo"]
    if topo["placement"] != "static":
        raise ValueError(
            "05a requires uniform static placement; geometry/chirality-biased placement "
            "would violate the symmetric-rule control"
        )
    seg_len = _positive_int(topo["segment_length"], "topo.segment_length")
    if seg_len >= n // 2:
        raise ValueError("topo.segment_length must be less than half the ring")
    _positive_float(topo["soft_A_kbt"], "topo.soft_A_kbt")
    _positive_float(topo["soft_memory_kbt"], "topo.soft_memory_kbt")
    rate = _positive_float(
        topo["relocation_rate"], "topo.relocation_rate", allow_zero=True
    )
    if rate != 0.0:
        raise ValueError("static placement requires topo.relocation_rate=0")

    confinement = cfg["confinement"]
    _positive_float(confinement["sphere_radius_sigma"], "confinement.sphere_radius_sigma")
    _positive_int(confinement["compress_steps"], "confinement.compress_steps")
    schedule = cfg["schedule"]
    for key in ("n_equil", "n_prod", "chunk", "dump_every", "checkpoint_every"):
        _positive_int(schedule[key], f"schedule.{key}", allow_zero=(key == "n_equil"))
    _positive_float(schedule["timestep_tau"], "schedule.timestep_tau")
    if schedule["n_prod"] % schedule["chunk"]:
        raise ValueError("schedule.n_prod must be divisible by schedule.chunk")
    if schedule["dump_every"] % schedule["chunk"]:
        raise ValueError("schedule.dump_every must be divisible by schedule.chunk")
    if schedule["checkpoint_every"] % schedule["chunk"]:
        raise ValueError("schedule.checkpoint_every must be divisible by schedule.chunk")

    passage = cfg["passage"]
    _positive_int(passage["every"], "passage.every")
    _positive_int(passage["min_sep_beads"], "passage.min_sep_beads")
    _positive_int(passage["frames_max"], "passage.frames_max")
    if schedule["chunk"] % passage["every"]:
        raise ValueError("schedule.chunk must be divisible by passage.every")

    geometry = cfg["geometry"]
    min_sep = _positive_int(
        geometry["partner_min_sep_beads"], "geometry.partner_min_sep_beads"
    )
    span = _positive_int(geometry["tangent_span_beads"], "geometry.tangent_span_beads")
    if min_sep <= seg_len + 2 * span:
        raise ValueError(
            "geometry.partner_min_sep_beads must exclude the full gate and tangent windows"
        )
    if min_sep >= n // 2:
        raise ValueError("geometry.partner_min_sep_beads must be less than n_beads/2")
    for key in (
        "contact_distance_sigma",
        "distance_k_start_kbt_per_sigma2",
        "distance_k_kbt_per_sigma2",
        "bend_k_kbt_per_rad2",
        "chirality_k_start_kbt",
        "chirality_k_kbt",
    ):
        _positive_float(geometry[key], f"geometry.{key}")
    if geometry["distance_k_start_kbt_per_sigma2"] > geometry["distance_k_kbt_per_sigma2"]:
        raise ValueError("geometry distance Kstart must not exceed Kstop")
    if geometry["chirality_k_start_kbt"] > geometry["chirality_k_kbt"]:
        raise ValueError("geometry chirality Kstart must not exceed Kstop")
    for key in ("bend_target_deg", "crossing_target_deg"):
        val = _positive_float(geometry[key], f"geometry.{key}")
        if not 0.0 < val < 180.0:
            raise ValueError(f"geometry.{key} must lie between 0 and 180 degrees")

    control = cfg["control"]
    if control["topo_off_families"] != list(FAMILIES):
        raise ValueError("control.topo_off_families must include all five families")
    _positive_int(control["replicas"], "control.replicas")
    cadence = cfg["cadence_sensitivity"]
    if cadence["families"] != ["forced_crossing", "mirrored_crossing"]:
        raise ValueError("cadence_sensitivity.families must be forced and mirrored crossing")
    _positive_int(cadence["every"], "cadence_sensitivity.every")
    _positive_int(cadence["replicas"], "cadence_sensitivity.replicas")
    if schedule["chunk"] % cadence["every"]:
        raise ValueError("schedule.chunk must be divisible by cadence_sensitivity.every")
    if cadence["every"] >= passage["every"]:
        raise ValueError("cadence sensitivity must sample more frequently than the primary cadence")

    analysis = cfg["analysis"]
    for key in ("burn_in_steps", "debounce_steps", "bootstrap_samples"):
        _positive_int(analysis[key], f"analysis.{key}", allow_zero=(key == "burn_in_steps"))
    if analysis["burn_in_steps"] >= schedule["n_prod"]:
        raise ValueError("analysis.burn_in_steps must leave positive production exposure")
    for key in (
        "rho_radius_nm",
        "contact_cutoff_nm",
        "min_contour_separation_bp",
        "tangent_half_window_bp",
        "match_rho_relative",
        "match_N_c_absolute",
        "match_alpha_rad",
        "match_theta_G_rad",
        "match_R_g_relative",
    ):
        _positive_float(analysis[key], f"analysis.{key}", allow_zero=False)
    frozen_features = {
        "rho_radius_nm": 7.5,
        "contact_cutoff_nm": 3.75,
        "min_contour_separation_bp": 73.0,
        "tangent_half_window_bp": 43.8,
    }
    for key, expected in frozen_features.items():
        if not math.isclose(float(analysis[key]), expected, rel_tol=0.0, abs_tol=1e-12):
            raise ValueError(
                f"analysis.{key} is frozen at {expected} for feature contract v1"
            )
    return cfg


def load_config(path: str | Path) -> dict[str, Any]:
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"config not found: {path}")
    cfg = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(cfg, dict):
        raise ValueError(f"{path}: top level must be a mapping")
    return validate_config(cfg)


def with_overrides(
    cfg: dict[str, Any],
    *,
    n_prod: int | None = None,
    replicas: int | None = None,
    dump_every: int | None = None,
) -> dict[str, Any]:
    out = copy.deepcopy(cfg)
    if n_prod is not None:
        out["schedule"]["n_prod"] = n_prod
        if out["analysis"]["burn_in_steps"] >= n_prod:
            out["analysis"]["burn_in_steps"] = 0
    if replicas is not None:
        out["replicas"] = replicas
    if dump_every is not None:
        out["schedule"]["dump_every"] = dump_every
        out["schedule"]["checkpoint_every"] = dump_every
    return validate_config(out)


def canonical_json(value: object) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def sha256_json(value: object) -> str:
    return hashlib.sha256(canonical_json(value).encode("utf-8")).hexdigest()


def resolved_run_config(
    cfg: dict[str, Any],
    *,
    tag: str,
    family: str,
    block_id: int,
    seed: int,
    topo_enabled: bool,
    passage_every: int,
    role: str,
) -> dict[str, Any]:
    resolved = {
        "contract": "topolock.05a.resolved_run/v1",
        "base_config": cfg,
        "run": {
            "tag": tag,
            "family": family,
            "block_id": block_id,
            "seed": seed,
            "topo_enabled": topo_enabled,
            "passage_every": passage_every,
            "role": role,
        },
    }
    resolved["config_hash"] = sha256_json(resolved)
    return resolved
