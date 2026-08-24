"""Fail-closed reader and adapter for future step-10 coupled archives."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import yaml

from feature_contract import (
    MOTOR_EVENT_COLUMNS,
    NC_DEFINITION,
    RHO_DEFINITION,
    SCHEMA_VERSION,
    compute_features,
)


class CoupledGateError(ValueError):
    """The source run is incomplete or semantically incompatible with 05b."""


EVENT_FIELDS = (
    "schema_version",
    "event_id",
    "event_type",
    "selected_mode",
    "old_left",
    "old_right",
    "new_left",
    "new_right",
    "left_intake",
    "right_intake",
    "total_intake",
    "loop_length",
    "bound",
    "status",
    "remainder_side",
    "reason",
    "rng_state",
)


@dataclass(frozen=True)
class CoupledRun:
    run_dir: Path
    config: dict[str, Any]
    metadata: dict[str, Any]
    manifest: dict[str, Any]
    positions_nm: np.ndarray
    polymer_blocks: np.ndarray
    anchors_bead: np.ndarray
    bound: np.ndarray
    update_id: np.ndarray
    lef_blocks: np.ndarray
    events: tuple[dict[str, Any], ...]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _config_sha256(config: dict[str, Any]) -> str:
    """Reproduce step 10's canonical config hash without importing its package."""
    canonical = json.dumps(
        config, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    )
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def _validate_sha256(value: object, name: str) -> str:
    text = str(value)
    if len(text) != 64 or any(char not in "0123456789abcdef" for char in text):
        raise CoupledGateError(f"{name} is not a lowercase SHA256")
    return text


def _manifest_entry(manifest: dict[str, Any], relative: str) -> dict[str, Any]:
    files = manifest.get("files")
    if not isinstance(files, dict) or relative not in files:
        raise CoupledGateError(f"manifest does not cover required artifact {relative}")
    entry = files[relative]
    if not isinstance(entry, dict):
        raise CoupledGateError(f"manifest entry for {relative} is invalid")
    return entry


def _verify_manifest_file(run_dir: Path, manifest: dict[str, Any], relative: str) -> None:
    entry = _manifest_entry(manifest, relative)
    path = run_dir / relative
    if not path.is_file():
        raise CoupledGateError(f"missing required artifact: {relative}")
    if entry.get("bytes") != path.stat().st_size:
        raise CoupledGateError(f"manifest size mismatch: {relative}")
    if entry.get("sha256") != _sha256(path):
        raise CoupledGateError(f"manifest SHA256 mismatch: {relative}")


def _read_polymer(path: Path) -> tuple[np.ndarray, np.ndarray, str]:
    with h5py.File(path, "r") as handle:
        if handle.attrs.get("format") != "condensin_ii.polymer_trajectory":
            raise CoupledGateError("polymer HDF5 format mismatch")
        if int(handle.attrs.get("schema_version", -1)) != 1:
            raise CoupledGateError("polymer HDF5 schema must be 1")
        if set(handle.keys()) != {"positions_nm", "md_block"}:
            raise CoupledGateError("polymer HDF5 datasets do not match schema 1")
        if handle["positions_nm"].attrs.get("unit") != "nanometer":
            raise CoupledGateError("polymer positions unit is not nanometer")
        if handle["md_block"].attrs.get("unit") != "simulation_block":
            raise CoupledGateError("polymer md_block unit mismatch")
        if handle["positions_nm"].dtype != np.dtype("<f4"):
            raise CoupledGateError("polymer positions dtype must be little-endian float32")
        if handle["md_block"].dtype != np.dtype("<i8"):
            raise CoupledGateError("polymer md_block dtype must be little-endian int64")
        positions = np.asarray(handle["positions_nm"])
        blocks = np.asarray(handle["md_block"], dtype=np.int64)
        config_hash = _validate_sha256(
            handle.attrs.get("config_sha256", ""), "polymer config_sha256"
        )
    if positions.ndim != 3 or positions.shape[2] != 3 or positions.shape[0] != len(blocks):
        raise CoupledGateError("polymer trajectory shapes are inconsistent")
    if not np.all(np.isfinite(positions)):
        raise CoupledGateError("polymer trajectory contains non-finite coordinates")
    if len(blocks) < 1 or np.any(np.diff(blocks) <= 0):
        raise CoupledGateError("polymer md_block must be strictly increasing")
    return positions, blocks, config_hash


def _read_lef(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, str]:
    with h5py.File(path, "r") as handle:
        if handle.attrs.get("format") != "condensin_ii.lef_trajectory":
            raise CoupledGateError("LEF HDF5 format mismatch")
        if int(handle.attrs.get("schema_version", -1)) != 1:
            raise CoupledGateError("LEF HDF5 schema must be 1")
        expected = {"anchors_bead", "bound", "update_id", "md_block"}
        if set(handle.keys()) != expected:
            raise CoupledGateError("LEF HDF5 datasets do not match schema 1")
        units = {
            "anchors_bead": "zero_based_bead_index",
            "bound": "boolean",
            "update_id": "motor_update",
            "md_block": "simulation_block",
        }
        for name, unit in units.items():
            if handle[name].attrs.get("unit") != unit:
                raise CoupledGateError(f"LEF {name} unit mismatch")
        expected_dtypes = {
            "anchors_bead": np.dtype("<i4"),
            "bound": np.dtype("bool"),
            "update_id": np.dtype("<i8"),
            "md_block": np.dtype("<i8"),
        }
        for name, dtype in expected_dtypes.items():
            if handle[name].dtype != dtype:
                raise CoupledGateError(f"LEF {name} dtype must be {dtype}")
        anchors = np.asarray(handle["anchors_bead"], dtype=np.int64)
        bound = np.asarray(handle["bound"], dtype=bool)
        update = np.asarray(handle["update_id"], dtype=np.int64)
        blocks = np.asarray(handle["md_block"], dtype=np.int64)
        config_hash = _validate_sha256(
            handle.attrs.get("config_sha256", ""), "LEF config_sha256"
        )
    if anchors.ndim != 2 or anchors.shape[1] != 2:
        raise CoupledGateError("LEF anchors must have shape (frames,2)")
    if not (len(anchors) == len(bound) == len(update) == len(blocks)):
        raise CoupledGateError("LEF arrays have inconsistent lengths")
    if np.any(anchors[:, 0] >= anchors[:, 1]):
        raise CoupledGateError("LEF anchors violate left < right")
    if len(blocks) < 1 or np.any(np.diff(blocks) <= 0):
        raise CoupledGateError("LEF md_block must be strictly increasing")
    if np.any(np.diff(update) < 0):
        raise CoupledGateError("LEF update_id must be non-decreasing")
    return anchors, bound, update, blocks, config_hash


def _read_events(path: Path) -> tuple[dict[str, Any], ...]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != EVENT_FIELDS:
            raise CoupledGateError("motor event TSV header does not match schema 1")
        rows = []
        for raw in reader:
            row: dict[str, Any] = dict(raw)
            for key in (
                "schema_version",
                "event_id",
                "old_left",
                "old_right",
                "new_left",
                "new_right",
                "left_intake",
                "right_intake",
                "total_intake",
                "loop_length",
                "rng_state",
            ):
                row[key] = int(row[key])
            if row["schema_version"] != 1 or row["bound"] not in {"0", "1"}:
                raise CoupledGateError("motor event row violates schema 1")
            row["bound"] = row["bound"] == "1"
            rows.append(row)
    if [row["event_id"] for row in rows] != list(range(len(rows))):
        raise CoupledGateError("motor event IDs have a gap or duplicate")
    return tuple(rows)


def _verify_event_replay(
    anchors: np.ndarray,
    bound: np.ndarray,
    update_id: np.ndarray,
    events: tuple[dict[str, Any], ...],
) -> None:
    if len(events) + 1 != len(anchors):
        raise CoupledGateError("LEF state count must equal motor event count + 1")
    if not np.array_equal(update_id, np.arange(len(anchors), dtype=np.int64)):
        raise CoupledGateError("LEF update_id must exactly enumerate committed states")
    for index, event in enumerate(events):
        before = anchors[index]
        after = anchors[index + 1]
        if [event["old_left"], event["old_right"]] != before.tolist():
            raise CoupledGateError(f"event {index} old anchors do not replay")
        if [event["new_left"], event["new_right"]] != after.tolist():
            raise CoupledGateError(f"event {index} new anchors do not replay")
        if event["left_intake"] + event["right_intake"] != event["total_intake"]:
            raise CoupledGateError(f"event {index} intake accounting is inconsistent")
        if event["left_intake"] != event["old_left"] - event["new_left"]:
            raise CoupledGateError(f"event {index} left intake does not match anchor delta")
        if event["right_intake"] != event["new_right"] - event["old_right"]:
            raise CoupledGateError(f"event {index} right intake does not match anchor delta")
        if event["loop_length"] != event["new_right"] - event["new_left"]:
            raise CoupledGateError(f"event {index} loop length is inconsistent")
        if bool(event["bound"]) != bool(bound[index + 1]):
            raise CoupledGateError(f"event {index} bound state does not replay")
        if min(event["left_intake"], event["right_intake"], event["total_intake"]) < 0:
            raise CoupledGateError(f"event {index} intake must be non-negative")
        mode = str(event["selected_mode"])
        if mode == "one_sided_left" and event["right_intake"] != 0:
            raise CoupledGateError(f"event {index} erases one-sided-left ground truth")
        if mode == "one_sided_right" and event["left_intake"] != 0:
            raise CoupledGateError(f"event {index} erases one-sided-right ground truth")


def read_coupled_run(run_dir: str | Path) -> CoupledRun:
    run_dir = Path(run_dir).resolve()
    required = [
        "metadata.json",
        "manifest.json",
        "polymer_trajectory.h5",
        "lef_trajectory.h5",
        "motor_events.tsv",
        "analysis_summary.json",
    ]
    config_name = next(
        (name for name in ("config.resolved.yaml", "config.yaml") if (run_dir / name).is_file()),
        None,
    )
    if config_name is None:
        raise CoupledGateError("missing resolved config YAML")
    required.append(config_name)
    for name in required:
        if not (run_dir / name).is_file():
            raise CoupledGateError(f"missing required same-run artifact: {name}")
    metadata = json.loads((run_dir / "metadata.json").read_text(encoding="utf-8"))
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    analysis_summary = json.loads(
        (run_dir / "analysis_summary.json").read_text(encoding="utf-8")
    )
    config = yaml.safe_load((run_dir / config_name).read_text(encoding="utf-8"))
    if not isinstance(config, dict):
        raise CoupledGateError("resolved config is not a mapping")
    for name in required:
        if name != "manifest.json":
            _verify_manifest_file(run_dir, manifest, name)

    positions, polymer_blocks, polymer_hash = _read_polymer(
        run_dir / "polymer_trajectory.h5"
    )
    anchors, bound, update, lef_blocks, lef_hash = _read_lef(
        run_dir / "lef_trajectory.h5"
    )
    config_hash = _validate_sha256(
        metadata.get("config_sha256", ""), "metadata config_sha256"
    )
    if not config_hash or not (config_hash == polymer_hash == lef_hash):
        raise CoupledGateError("metadata/polymer/LEF config SHA256 mismatch")
    if _config_sha256(config) != config_hash:
        raise CoupledGateError("resolved config canonical SHA256 mismatch")
    if metadata.get("production_gate_evaluated") is not True:
        raise CoupledGateError("production_gate_evaluated is not true")
    if metadata.get("production_gate_passed") is not True:
        raise CoupledGateError("production_gate_passed is not true")
    if metadata.get("kind") not in {"phase3_coupled_pilot", "coupled_pilot"}:
        raise CoupledGateError("metadata kind is not an executed coupled pilot")
    if not isinstance(analysis_summary, dict):
        raise CoupledGateError("analysis summary is not a mapping")
    if analysis_summary.get("runs_md") is not True:
        raise CoupledGateError("analysis summary does not prove coupled MD execution")
    if analysis_summary.get("production_gate_evaluated") is not True:
        raise CoupledGateError("analysis summary production gate was not evaluated")
    if analysis_summary.get("production_gate_passed") is not True:
        raise CoupledGateError("analysis summary production gate did not pass")
    if analysis_summary.get("topology_claim") is not False:
        raise CoupledGateError("analysis summary must explicitly disclaim topology")
    events = _read_events(run_dir / "motor_events.tsv")
    _verify_event_replay(anchors, bound, update, events)
    if polymer_blocks[0] < lef_blocks[0] or polymer_blocks[-1] > lef_blocks[-1]:
        raise CoupledGateError("polymer blocks extend outside committed LEF state coverage")
    state_for_frame = np.searchsorted(lef_blocks, polymer_blocks, side="right") - 1
    if np.any(state_for_frame < 0):
        raise CoupledGateError("a polymer frame has no causal LEF state")
    lineage = metadata.get("restart_lineage", {})
    if lineage.get("resumed"):
        checkpoint_relative = "checkpoint/latest.json"
        if not (run_dir / checkpoint_relative).is_file():
            raise CoupledGateError("resumed run lacks checkpoint/latest.json lineage")
        _verify_manifest_file(run_dir, manifest, checkpoint_relative)
        try:
            checkpoint = json.loads(
                (run_dir / checkpoint_relative).read_text(encoding="utf-8")
            )
        except (OSError, json.JSONDecodeError) as exc:
            raise CoupledGateError("checkpoint/latest.json is not valid JSON") from exc
        if checkpoint.get("config_sha256") != config_hash:
            raise CoupledGateError("checkpoint config SHA256 mismatch")
        next_update = checkpoint.get("next_update_id")
        if (
            not isinstance(next_update, int)
            or isinstance(next_update, bool)
            or not 0 <= next_update <= len(events)
        ):
            raise CoupledGateError("checkpoint next_update_id is outside event lineage")
        artifacts = checkpoint.get("artifacts")
        if not isinstance(artifacts, dict) or set(artifacts) != {
            "binary",
            "portable",
            "motor",
        }:
            raise CoupledGateError("checkpoint artifact bundle is incomplete")
        for artifact in artifacts.values():
            if not isinstance(artifact, dict):
                raise CoupledGateError("checkpoint artifact metadata is invalid")
            filename = str(artifact.get("filename", ""))
            if Path(filename).name != filename or not filename:
                raise CoupledGateError("checkpoint artifact filename is unsafe")
            relative = f"checkpoint/{filename}"
            _verify_manifest_file(run_dir, manifest, relative)
            path = run_dir / relative
            if artifact.get("size_bytes") != path.stat().st_size:
                raise CoupledGateError("checkpoint artifact size metadata mismatch")
            if artifact.get("sha256") != _sha256(path):
                raise CoupledGateError("checkpoint artifact SHA256 metadata mismatch")
        segments = metadata.get("resume_segments")
        if not isinstance(segments, list) or len(segments) < 2:
            raise CoupledGateError("resumed run lacks explicit resume segment boundaries")
        try:
            starts = [int(segment["start_md_block"]) for segment in segments]
        except (KeyError, TypeError, ValueError) as exc:
            raise CoupledGateError("resume segment boundary is invalid") from exc
        if starts != sorted(set(starts)) or starts[0] > int(polymer_blocks[0]):
            raise CoupledGateError("resume segment starts must be unique and increasing")
        committed_blocks = set(int(value) for value in polymer_blocks) | set(
            int(value) for value in lef_blocks
        )
        if any(start not in committed_blocks for start in starts):
            raise CoupledGateError("resume segment boundary lacks a committed state/frame")
    return CoupledRun(
        run_dir=run_dir,
        config=config,
        metadata=metadata,
        manifest=manifest,
        positions_nm=positions,
        polymer_blocks=polymer_blocks,
        anchors_bead=anchors,
        bound=bound,
        update_id=update,
        lef_blocks=lef_blocks,
        events=events,
    )


def _force_protocol(config: dict[str, Any]) -> dict[str, Any]:
    geometry = config["geometry"]
    force = float(geometry.get("endpoint_constant_force_pn", 0.0) or 0.0)
    tether = float(geometry.get("endpoint_tether_k_kj_per_mol_nm2", 0.0) or 0.0)
    plane = bool(geometry.get("plane_enabled", False))
    body = np.asarray(geometry.get("body_force_pn", [0.0, 0.0, 0.0]), dtype=float)
    endpoint_condition = (
        "constant_force" if force > 0 else "harmonic_tether" if tether > 0 else "none"
    )
    force_condition = (
        "constant_force" if force > 0 else "harmonic_tether" if tether > 0 else "none"
    )
    return {
        "force_condition": force_condition,
        "force_value": force if force > 0 else float(geometry["endpoint_separation_nm"]) if tether > 0 else "",
        "force_unit": "pN" if force > 0 else "nm" if tether > 0 else "",
        "endpoint_condition": endpoint_condition,
        "endpoint_detail": {
            "constant_force_pn": force,
            "target_separation_nm": float(geometry["endpoint_separation_nm"]),
            "tether_k_kj_per_mol_nm2": tether,
        },
        "surface_condition": "plane" if plane else "none",
        "surface_detail": {
            "plane_z_nm": geometry.get("plane_z_nm"),
            "plane_k_kj_per_mol_nm2": float(
                geometry.get("plane_k_kj_per_mol_nm2", 0.0) or 0.0
            ),
        },
        "field_condition": "body_force" if np.linalg.norm(body) > 0 else "none",
        "field_detail": {"body_force_pn": body.tolist()},
    }


def _resume_segment(metadata: dict[str, Any], block: int) -> int:
    segments = metadata.get("resume_segments")
    if not segments:
        return 0
    starts = [int(segment["start_md_block"]) for segment in segments]
    return max(0, int(np.searchsorted(starts, block, side="right") - 1))


def adapt_motor_events(run: CoupledRun) -> list[dict[str, Any]]:
    """Return one lossless row per committed motor event."""
    condition = run.config.get("condition", {})
    configured_mode = str(run.config["motor"]["mode"])
    seeds = dict(run.metadata.get("seeds", run.config.get("seeds", {})))
    config_hash = str(run.metadata["config_sha256"])
    rows: list[dict[str, Any]] = []
    for index, event in enumerate(run.events):
        state_index = index + 1
        block = int(run.lef_blocks[state_index])
        rows.append(
            {
                "schema_version": SCHEMA_VERSION,
                "source_kind": "05b_coupled_motor_event",
                "tag": run.run_dir.name,
                "condition_id": str(condition.get("condition_id", "")),
                "configured_motor_mode": configured_mode,
                "motor_mode_realized": str(event["selected_mode"]),
                "event_id": int(event["event_id"]),
                "update_id": int(run.update_id[state_index]),
                "md_block": block,
                "event_type": str(event["event_type"]),
                "old_left": int(event["old_left"]),
                "old_right": int(event["old_right"]),
                "new_left": int(event["new_left"]),
                "new_right": int(event["new_right"]),
                "left_intake": int(event["left_intake"]),
                "right_intake": int(event["right_intake"]),
                "total_intake": int(event["total_intake"]),
                "loop_length": int(event["loop_length"]),
                "bound": bool(event["bound"]),
                "motor_status": str(event["status"]),
                "remainder_side": str(event["remainder_side"]),
                "reason": str(event["reason"]),
                "resume_segment": _resume_segment(run.metadata, block),
                "seed": int(seeds.get("motor_seed", -1)),
                "config_hash": config_hash,
                "provenance": {
                    "source_run": run.run_dir.name,
                    "motor_event_manifest_sha256": _manifest_entry(
                        run.manifest, "motor_events.tsv"
                    )["sha256"],
                    "alignment": "event i commits LEF state i+1 at its exact lef md_block",
                },
            }
        )
    return rows


def adapt_features(run: CoupledRun, feature_config: dict[str, Any]) -> list[dict[str, Any]]:
    config = run.config
    polymer = config["polymer"]
    bp_per_bead = float(polymer["bp_per_bead"])
    contour_step_nm = float(polymer["bond_length_nm"])
    configured_mode = str(config["motor"]["mode"])
    protocol = _force_protocol(config)
    config_hash = str(run.metadata["config_sha256"])
    state_indices = np.searchsorted(run.lef_blocks, run.polymer_blocks, side="right") - 1
    seeds = dict(run.metadata.get("seeds", config.get("seeds", {})))
    condition = config.get("condition", {})
    rows: list[dict[str, Any]] = []
    for frame, (block_raw, coords, state_index_raw) in enumerate(
        zip(run.polymer_blocks, run.positions_nm, state_indices)
    ):
        block = int(block_raw)
        state_index = int(state_index_raw)
        left, right = (int(value) for value in run.anchors_bead[state_index])
        if not 0 <= left < right < len(coords):
            raise CoupledGateError(f"frame {frame}: LEF anchors fall outside polymer")
        state_event = run.events[state_index - 1] if state_index > 0 else None
        event = (
            state_event
            if state_event is not None and int(run.lef_blocks[state_index]) == block
            else None
        )
        realized = (
            str(state_event["selected_mode"])
            if state_event is not None
            else str(
                run.metadata.get(
                    "selected_motor_mode",
                    run.metadata.get("selected_mode", configured_mode),
                )
            )
        )
        delta_state_blocks = (
            int(run.lef_blocks[state_index] - run.lef_blocks[state_index - 1])
            if state_index > 0
            else 0
        )
        left_intake = int(event["left_intake"]) if event else 0
        right_intake = int(event["right_intake"]) if event else 0
        total_intake = int(event["total_intake"]) if event else 0
        motor_speed: float | str = (
            total_intake * bp_per_bead / delta_state_blocks if delta_state_blocks > 0 else 0.0
        )
        is_bound = bool(run.bound[state_index])
        geometry_out_of_domain: bool | str = "not_evaluated"
        if is_bound:
            try:
                metrics = compute_features(
                    coords,
                    gate=left,
                    partner=None,
                    partner_policy="nearest_eligible",
                    ring=False,
                    bp_per_bead=bp_per_bead,
                    contour_step_nm=contour_step_nm,
                    rho_radius_nm=float(feature_config["analysis"]["rho_radius_nm"]),
                    contact_cutoff_nm=float(feature_config["analysis"]["contact_cutoff_nm"]),
                    min_contour_separation_bp=float(
                        feature_config["analysis"]["min_contour_separation_bp"]
                    ),
                    tangent_half_window_bp=float(
                        feature_config["analysis"]["tangent_half_window_bp"]
                    ),
                )
            except ValueError as exc:
                if "endpoint" not in str(exc):
                    raise
                geometry_out_of_domain = True
                centered = coords - coords.mean(axis=0)
                metrics = {
                    "rho": "",
                    "N_c": "",
                    "alpha": "",
                    "alpha_valid": False,
                    "alpha_partner": None,
                    "alpha_partner_distance": None,
                    "chirality_sign": "",
                    "theta_G": "",
                    "contour_separation": "",
                    "R_g": float(np.sqrt(np.mean(np.sum(centered * centered, axis=1)))),
                }
        else:
            geometry_out_of_domain = True
            centered = coords - coords.mean(axis=0)
            metrics = {
                "rho": "",
                "N_c": "",
                "alpha": "",
                "alpha_valid": False,
                "alpha_partner": None,
                "alpha_partner_distance": None,
                "chirality_sign": "",
                "theta_G": "",
                "contour_separation": "",
                "R_g": float(np.sqrt(np.mean(np.sum(centered * centered, axis=1)))),
            }
        slip = config.get("slip_link", {})
        constraint_kbt = 0.0
        if slip.get("enabled") and is_bound:
            distance = float(np.linalg.norm(coords[left] - coords[right]))
            energy_kj = 0.5 * float(slip["stiffness_kj_per_mol_nm2"]) * (
                distance - float(slip["equilibrium_length_nm"])
            ) ** 2
            kbt_kj = 0.008314462618 * float(config["dynamics"]["temperature_kelvin"])
            constraint_kbt = energy_kj / kbt_kj
        # Coupled rows are exact point snapshots. Motor updates can occur
        # between polymer frames, so assigning any forward/backward interval
        # would silently smear state transitions. The lossless event table is
        # the temporal authority for interval construction downstream.
        exposure = 0
        provenance = {
            "source_run": run.run_dir.name,
            "polymer_manifest_sha256": _manifest_entry(
                run.manifest, "polymer_trajectory.h5"
            )["sha256"],
            "lef_manifest_sha256": _manifest_entry(run.manifest, "lef_trajectory.h5")[
                "sha256"
            ],
            "join": "exact polymer snapshot with latest causally committed LEF state",
            "event_table": "separate lossless topolock.05b.motor_events/v1 rows",
            "feature_time": "exact point snapshot; exposure is deliberately zero",
            "topology_claim": False,
        }
        rows.append(
            {
                "schema_version": SCHEMA_VERSION,
                "source_kind": "05b_coupled",
                "tag": run.run_dir.name,
                "geometry_id": str(config["geometry"]["geometry_id"]),
                "condition_id": str(condition.get("condition_id", "")),
                "motor_activity": str(condition.get("motor_activity", "")),
                "bridge_present": bool(condition.get("bridge_present", False)),
                "topo_enabled": False,
                "block_id": 0,
                "replica_id": 0,
                "time": block,
                "time_unit": "simulation_block",
                "motor_mode": realized if is_bound else "unbound",
                "configured_motor_mode": configured_mode,
                "motor_mode_realized": realized,
                "motor_speed": motor_speed,
                "motor_speed_unit": "bp/simulation_block",
                "left": left,
                "right": right,
                "left_role": "lef_left_anchor",
                "right_role": "lef_right_anchor",
                "left_intake": left_intake,
                "right_intake": right_intake,
                "total_intake": total_intake,
                "update_id": int(run.update_id[state_index]),
                "event_id": int(event["event_id"]) if event else "",
                "event_type": str(event["event_type"]) if event else "initial_state",
                "bound": is_bound,
                "motor_status": str(event["status"]) if event else "initial",
                "loop_length": right - left if is_bound else "",
                "loop_length_unit": "bead",
                **protocol,
                "rho": metrics["rho"],
                "rho_unit": "nm^-2",
                "rho_definition_id": RHO_DEFINITION,
                "N_c": metrics["N_c"],
                "N_c_definition_id": NC_DEFINITION,
                "alpha": metrics["alpha"],
                "alpha_unit": "radian",
                "alpha_valid": metrics["alpha_valid"],
                "alpha_partner": (
                    metrics["alpha_partner"]
                    if is_bound and metrics["alpha_partner"] is not None
                    else ""
                ),
                "alpha_partner_distance": (
                    metrics["alpha_partner_distance"] if is_bound else ""
                ),
                "alpha_partner_distance_unit": "nm",
                "alpha_partner_source": (
                    "nearest_eligible" if is_bound and geometry_out_of_domain is not True else "unavailable"
                ),
                "chirality_sign": metrics["chirality_sign"],
                "theta_G": metrics["theta_G"],
                "theta_G_unit": "radian",
                "contour_separation": metrics["contour_separation"],
                "contour_separation_unit": "bp",
                "loop_geometry": (
                    str(config["geometry"]["geometry_id"]) if is_bound else "unbound"
                ),
                "R_g": metrics["R_g"],
                "R_g_unit": "nm",
                "constraint_energy": constraint_kbt,
                "constraint_energy_unit": "kBT",
                "ctd_state": "none",
                "exposure_time": exposure,
                "exposure_unit": "simulation_block",
                "n_pass": "",
                "nu_pass": "",
                "nu_pass_unit": "",
                "source_frame": frame,
                "source_md_block": block,
                "resume_segment": _resume_segment(run.metadata, block),
                "seed": int(seeds.get("motor_seed", -1)),
                "seed_detail": seeds,
                "config_hash": config_hash,
                "provenance": provenance,
                "out_of_domain": geometry_out_of_domain,
            }
        )
    return rows


def scan_coupled_gate(project_root: str | Path) -> dict[str, Any]:
    project_root = Path(project_root).resolve()
    phase10 = project_root / "10-open-chain-condensin-II"
    coupled_out = phase10 / "04-coupled-pilot" / "outfile"
    candidates = []
    qualified = []
    if coupled_out.is_dir():
        for run_dir in sorted(path for path in coupled_out.iterdir() if path.is_dir()):
            record: dict[str, Any] = {"run": str(run_dir.relative_to(project_root))}
            try:
                run = read_coupled_run(run_dir)
            except (CoupledGateError, OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
                record.update({"qualified": False, "reason": str(exc)})
            else:
                record.update(
                    {
                        "qualified": True,
                        "config_hash": run.metadata["config_sha256"],
                        "polymer_frames": len(run.polymer_blocks),
                        "lef_states": len(run.lef_blocks),
                        "motor_events": len(run.events),
                    }
                )
                qualified.append(record["run"])
            candidates.append(record)
    inventory = {
        "polymer_only_runs": len(list(phase10.glob("02-open-chain-polymer-calibration/outfile/*/polymer_trajectory.h5"))),
        "motor_only_runs": len(list(phase10.glob("03-motor-unit-tests/outfile/*/lef_trajectory.h5"))),
        "coupled_outfile_exists": coupled_out.is_dir(),
    }
    return {
        "contract": "topolock.05b.real_data_gate/v1",
        "status": "open" if qualified else "blocked",
        "qualified_runs": qualified,
        "candidates": candidates,
        "inventory": inventory,
        "prohibition": "polymer-only and motor-only runs must never be joined across directories",
    }
