"""Frozen feature contract and geometry calculations shared by 05a and 05b."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
from pathlib import Path
from typing import Any, Iterable

import numpy as np


FORMAT = "topolock.conformation_features"
SCHEMA_VERSION = 1
FEATURE_COLUMNS = (
    "schema_version",
    "source_kind",
    "tag",
    "geometry_id",
    "condition_id",
    "motor_activity",
    "bridge_present",
    "topo_enabled",
    "block_id",
    "replica_id",
    "time",
    "time_unit",
    "motor_mode",
    "configured_motor_mode",
    "motor_mode_realized",
    "motor_speed",
    "motor_speed_unit",
    "left",
    "right",
    "left_role",
    "right_role",
    "left_intake",
    "right_intake",
    "total_intake",
    "update_id",
    "event_id",
    "event_type",
    "bound",
    "motor_status",
    "loop_length",
    "loop_length_unit",
    "force_condition",
    "force_value",
    "force_unit",
    "endpoint_condition",
    "endpoint_detail",
    "surface_condition",
    "surface_detail",
    "field_condition",
    "field_detail",
    "rho",
    "rho_unit",
    "rho_definition_id",
    "N_c",
    "N_c_definition_id",
    "alpha",
    "alpha_unit",
    "alpha_valid",
    "alpha_partner",
    "alpha_partner_distance",
    "alpha_partner_distance_unit",
    "alpha_partner_source",
    "chirality_sign",
    "theta_G",
    "theta_G_unit",
    "contour_separation",
    "contour_separation_unit",
    "loop_geometry",
    "R_g",
    "R_g_unit",
    "constraint_energy",
    "constraint_energy_unit",
    "ctd_state",
    "exposure_time",
    "exposure_unit",
    "n_pass",
    "nu_pass",
    "nu_pass_unit",
    "source_frame",
    "source_md_block",
    "resume_segment",
    "seed",
    "seed_detail",
    "config_hash",
    "provenance",
    "out_of_domain",
)

MOTOR_EVENT_COLUMNS = (
    "schema_version",
    "source_kind",
    "tag",
    "condition_id",
    "configured_motor_mode",
    "motor_mode_realized",
    "event_id",
    "update_id",
    "md_block",
    "event_type",
    "old_left",
    "old_right",
    "new_left",
    "new_right",
    "left_intake",
    "right_intake",
    "total_intake",
    "loop_length",
    "bound",
    "motor_status",
    "remainder_side",
    "reason",
    "resume_segment",
    "seed",
    "config_hash",
    "provenance",
)

HAZARD_COLUMNS = (
    "schema_version",
    "source_kind",
    "tag",
    "geometry_id",
    "role",
    "block_id",
    "seed",
    "config_hash",
    "debounce_steps",
    "n_pass",
    "exposure_time",
    "exposure_unit",
    "nu_pass",
    "nu_pass_unit",
    "ci_lower",
    "ci_upper",
    "ci_method",
    "zero_event",
    "provenance",
)

RHO_DEFINITION = "contour_length_density_sphere_r7p5nm/v1"
NC_DEFINITION = "gate_contacts_sample20bp_r3p75nm_sep73bp/v1"
CONTACT_SAMPLE_BP = 20.0


def _atomic_text(path: Path, text: str) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _artifact_record(path: Path) -> dict[str, Any]:
    path = Path(path)
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return {"size": path.stat().st_size, "sha256": digest.hexdigest()}


def update_analysis_manifest(
    batch_dir: Path,
    *,
    producer: str,
    sources: dict[str, Path],
    inputs: dict[str, Path],
    outputs: dict[str, Path],
) -> None:
    """Atomically record exact inputs, sources, and outputs for one analysis step."""
    batch_dir = Path(batch_dir)
    manifest_path = batch_dir / "analysis_manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if manifest.get("contract") != "topolock.05.analysis_manifest/v1":
            raise ValueError(f"{manifest_path}: incompatible analysis manifest")
    else:
        manifest = {
            "contract": "topolock.05.analysis_manifest/v1",
            "batch": batch_dir.name,
            "producers": {},
        }
    if manifest.get("batch") != batch_dir.name:
        raise ValueError(f"{manifest_path}: batch identity mismatch")

    def inventory(paths: dict[str, Path]) -> dict[str, dict[str, Any]]:
        records = {}
        for label, path in sorted(paths.items()):
            path = Path(path)
            if not path.is_file():
                raise FileNotFoundError(f"analysis provenance input is missing: {path}")
            records[label] = _artifact_record(path)
        return records

    manifest["producers"][producer] = {
        "sources": inventory(sources),
        "inputs": inventory(inputs),
        "outputs": inventory(outputs),
    }
    _atomic_text(
        manifest_path,
        json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
    )


def write_tsv(path: Path, rows: Iterable[dict[str, Any]], columns: tuple[str, ...]) -> None:
    path = Path(path)
    rows = list(rows)
    from io import StringIO

    buffer = StringIO(newline="")
    writer = csv.DictWriter(
        buffer, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="raise"
    )
    writer.writeheader()
    for row in rows:
        missing = set(columns) - set(row)
        extra = set(row) - set(columns)
        if missing or extra:
            raise ValueError(f"TSV row/header mismatch: missing={sorted(missing)}, extra={sorted(extra)}")
        encoded = {
            key: (
                json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
                if isinstance(value, (dict, list))
                else value
            )
            for key, value in row.items()
        }
        writer.writerow(encoded)
    _atomic_text(path, buffer.getvalue())


def read_tsv(path: Path) -> list[dict[str, str]]:
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _wrapped_index(index: int, n: int, ring: bool) -> int:
    if ring:
        return index % n
    return min(max(index, 0), n - 1)


def _contour_distance(i: np.ndarray | int, j: int, n: int, ring: bool) -> np.ndarray:
    delta = np.abs(np.asarray(i, dtype=int) - int(j))
    return np.minimum(delta, n - delta) if ring else delta


def _unit(vector: np.ndarray) -> np.ndarray:
    norm = float(np.linalg.norm(vector))
    if norm <= 1e-15:
        return np.zeros(3, dtype=float)
    return vector / norm


def tangent(coords: np.ndarray, center: int, span: int, *, ring: bool) -> np.ndarray:
    n = len(coords)
    left = _wrapped_index(center - span, n, ring)
    right = _wrapped_index(center + span, n, ring)
    return _unit(coords[right] - coords[left])


def bend_angle(coords: np.ndarray, center: int, span: int, *, ring: bool) -> float:
    n = len(coords)
    left = _wrapped_index(center - span, n, ring)
    right = _wrapped_index(center + span, n, ring)
    a = _unit(coords[left] - coords[center])
    b = _unit(coords[right] - coords[center])
    return float(np.arccos(np.clip(np.dot(a, b), -1.0, 1.0)))


def dihedral_angle(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    b0 = a - b
    b1 = c - b
    b2 = d - c
    b1u = _unit(b1)
    v = b0 - np.dot(b0, b1u) * b1u
    w = b2 - np.dot(b2, b1u) * b1u
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1u, v), w))
    return float(np.arctan2(y, x))


def _resample_contour(
    coords: np.ndarray, *, bp_per_bead: float, ring: bool
) -> tuple[np.ndarray, np.ndarray, float]:
    """Interpolate a chain onto the contract's fixed physical arclength grid."""
    n = len(coords)
    total_bp = (n if ring else n - 1) * bp_per_bead
    sample_s = np.arange(0.0, total_bp, CONTACT_SAMPLE_BP, dtype=float)
    if not ring and (len(sample_s) == 0 or sample_s[-1] < total_bp):
        sample_s = np.append(sample_s, total_bp)
    bead_coordinate = sample_s / bp_per_bead
    left = np.floor(bead_coordinate).astype(int)
    fraction = bead_coordinate - left
    if ring:
        left %= n
        right = (left + 1) % n
    else:
        left = np.minimum(left, n - 1)
        right = np.minimum(left + 1, n - 1)
        fraction[left == n - 1] = 0.0
    sampled = coords[left] * (1.0 - fraction[:, None]) + coords[right] * fraction[:, None]
    return sampled, sample_s, total_bp


def _arclength_distance(
    values: np.ndarray, anchor: float, total: float, *, ring: bool
) -> np.ndarray:
    delta = np.abs(values - anchor)
    return np.minimum(delta, total - delta) if ring else delta


def _physical_contact_count(
    coords: np.ndarray,
    *,
    gate: int,
    ring: bool,
    bp_per_bead: float,
    contact_cutoff_nm: float,
    min_contour_separation_bp: float,
    anchor_half_window_bp: float,
) -> int:
    sampled, sample_s, total_bp = _resample_contour(
        coords, bp_per_bead=bp_per_bead, ring=ring
    )
    anchor_mask = (
        _arclength_distance(
            sample_s, gate * bp_per_bead, total_bp, ring=ring
        )
        <= anchor_half_window_bp
    )
    contacts: set[tuple[int, int]] = set()
    for i in np.nonzero(anchor_mask)[0]:
        contour = _arclength_distance(sample_s, sample_s[i], total_bp, ring=ring)
        spatial = np.linalg.norm(sampled - sampled[i], axis=1)
        for j in np.nonzero(
            (contour >= min_contour_separation_bp)
            & (spatial < contact_cutoff_nm)
        )[0]:
            if i != j:
                contacts.add(tuple(sorted((int(i), int(j)))))
    return len(contacts)


def constraint_energy(coords_sigma: np.ndarray, restraints: list[dict[str, Any]]) -> float:
    energy = 0.0
    for item in restraints:
        ids = [int(v) - 1 for v in item["atoms"]]
        k = float(item["k"])
        target = float(item["target"])
        if item["kind"] == "bond":
            distance = float(np.linalg.norm(coords_sigma[ids[0]] - coords_sigma[ids[1]]))
            energy += k * (distance - target) ** 2
        elif item["kind"] == "angle":
            va = _unit(coords_sigma[ids[0]] - coords_sigma[ids[1]])
            vb = _unit(coords_sigma[ids[2]] - coords_sigma[ids[1]])
            theta = float(np.arccos(np.clip(np.dot(va, vb), -1.0, 1.0)))
            target_rad = math.radians(target)
            energy += k * (theta - target_rad) ** 2
        elif item["kind"] == "dihedral":
            phi = dihedral_angle(*(coords_sigma[index] for index in ids))
            target_rad = math.radians(target)
            multiplicity = int(item.get("multiplicity", 1))
            # LAMMPS fix_restrain.cpp uses the CHARMM-form restraint
            # K * (1 + cos(n*phi - target)); keep the archived diagnostic
            # numerically identical to the force implementation.
            energy += k * (1.0 + math.cos(multiplicity * phi - target_rad))
        else:
            raise ValueError(f"unknown restraint kind: {item['kind']!r}")
    return float(energy)


def compute_features(
    coords_nm: np.ndarray,
    *,
    gate: int,
    partner: int | None,
    partner_policy: str,
    ring: bool,
    bp_per_bead: float,
    contour_step_nm: float,
    rho_radius_nm: float,
    contact_cutoff_nm: float,
    min_contour_separation_bp: float,
    tangent_half_window_bp: float,
) -> dict[str, float | int]:
    coords = np.asarray(coords_nm, dtype=float)
    if coords.ndim != 2 or coords.shape[1] != 3 or len(coords) < 4:
        raise ValueError(f"coords_nm must have shape (n>=4,3), got {coords.shape}")
    if not np.all(np.isfinite(coords)):
        raise ValueError("coords_nm contains non-finite values")
    n = len(coords)
    gate %= n
    if partner is not None:
        partner %= n
    design_partner = partner
    span = max(1, int(round(tangent_half_window_bp / bp_per_bead)))
    if not ring and (gate - span < 0 or gate + span >= n):
        raise ValueError("open-chain feature window reaches an endpoint")

    center = coords[gate]
    within = np.linalg.norm(coords - center, axis=1) < rho_radius_nm
    rho = float(np.count_nonzero(within) * contour_step_nm / (4.0 * math.pi * rho_radius_nm**3 / 3.0))

    min_sep_beads = int(math.ceil(min_contour_separation_bp / bp_per_bead))
    if partner_policy == "nearest_eligible":
        distances = np.linalg.norm(coords - coords[gate], axis=1)
        allowed = _contour_distance(np.arange(n), gate, n, ring) >= min_sep_beads
        distances[~allowed] = np.inf
        selected = int(np.argmin(distances))
        partner = selected if distances[selected] < contact_cutoff_nm else None
        design_partner = partner
    elif partner_policy != "fixed":
        raise ValueError(f"unknown partner_policy: {partner_policy!r}")

    partner_distance = (
        float(np.linalg.norm(coords[design_partner] - coords[gate]))
        if design_partner is not None
        else None
    )
    if partner_policy == "fixed" and (
        partner_distance is None or partner_distance >= contact_cutoff_nm
    ):
        partner = None

    if partner is not None and not ring and (
        partner - span < 0 or partner + span >= n
    ):
        raise ValueError("open-chain partner feature window reaches an endpoint")
    contacts = _physical_contact_count(
        coords,
        gate=gate,
        ring=ring,
        bp_per_bead=bp_per_bead,
        contact_cutoff_nm=contact_cutoff_nm,
        min_contour_separation_bp=min_contour_separation_bp,
        anchor_half_window_bp=tangent_half_window_bp,
    )

    tg = tangent(coords, gate, span, ring=ring)
    theta = bend_angle(coords, gate, span, ring=ring)
    if partner is None:
        alpha = None
        chirality = None
        contour_sep = (
            float(_contour_distance(design_partner, gate, n, ring) * bp_per_bead)
            if design_partner is not None
            else None
        )
    else:
        tp = tangent(coords, partner, span, ring=ring)
        alpha = float(np.arccos(np.clip(abs(float(np.dot(tg, tp))), 0.0, 1.0)))
        triple = float(np.dot(np.cross(tg, tp), coords[partner] - coords[gate]))
        chirality = int(np.sign(triple))
        contour_sep = float(_contour_distance(partner, gate, n, ring) * bp_per_bead)
    centered = coords - coords.mean(axis=0)
    rg = float(np.sqrt(np.mean(np.sum(centered * centered, axis=1))))
    return {
        "rho": rho,
        "N_c": contacts,
        "alpha": alpha,
        "alpha_valid": partner is not None,
        "alpha_partner": partner,
        "alpha_partner_distance": partner_distance,
        "design_partner": design_partner,
        "chirality_sign": chirality,
        "theta_G": theta,
        "contour_separation": contour_sep,
        "R_g": rg,
    }
