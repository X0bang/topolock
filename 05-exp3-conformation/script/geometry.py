"""Build deterministic static-geometry interventions for step 05a."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any

import numpy as np


HERE = Path(__file__).resolve()
PROJECT_ROOT = HERE.parents[2]
import sys

sys.path.insert(0, str(PROJECT_ROOT / "lib"))

from topolock import build_ring, datafile, topo_segment  # noqa: E402


GEOMETRY_CONTRACT = "topolock.05a.geometry/v1"


def _atomic_text(path: Path, text: str) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _canonical(value: object) -> bytes:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=False
    ).encode("utf-8")


def _coords_hash(coords: np.ndarray) -> str:
    arr = np.ascontiguousarray(coords, dtype="<f8")
    return hashlib.sha256(arr.tobytes()).hexdigest()


def _contour_distance(i: np.ndarray | int, j: int, n: int) -> np.ndarray:
    delta = np.abs(np.asarray(i, dtype=int) - int(j))
    return np.minimum(delta, n - delta)


def _partner(coords: np.ndarray, gate_center: int, min_sep: int) -> int:
    n = len(coords)
    ids = np.arange(n)
    allowed = _contour_distance(ids, gate_center, n) >= min_sep
    d2 = np.sum((coords - coords[gate_center]) ** 2, axis=1)
    d2[~allowed] = np.inf
    partner = int(np.argmin(d2))
    if not np.isfinite(d2[partner]):
        raise RuntimeError("no contour-distant partner segment is available")
    return partner


def _id(i: int, n: int) -> int:
    """Convert a wrapped zero-based contour index to a LAMMPS atom ID."""
    return int(i % n) + 1


def _restraints(
    family: str,
    gate: int,
    partner: int,
    cfg: dict[str, Any],
) -> list[dict[str, Any]]:
    n = int(cfg["chain"]["n_beads"])
    g = cfg["geometry"]
    span = int(g["tangent_span_beads"])
    contact = float(g["contact_distance_sigma"])
    k_dist = float(g["distance_k_kbt_per_sigma2"])
    k_bend = float(g["bend_k_kbt_per_rad2"])
    k_chiral = float(g["chirality_k_kbt"])
    bond_length = float(cfg["chain"]["bond_length_sigma"])

    if family == "random_globule":
        return []
    if family == "static_loop":
        return [
            {
                "kind": "bond",
                "atoms": [_id(gate + offset, n), _id(partner + offset, n)],
                "k": k_dist,
                "target": contact,
            }
            for offset in (-span, 0, span)
        ]
    if family == "local_bend":
        return [
            {
                "kind": "angle",
                "atoms": [_id(gate - span, n), _id(gate, n), _id(gate + span, n)],
                "k": k_bend,
                "target": float(g["bend_target_deg"]),
            }
        ]
    if family in {"forced_crossing", "mirrored_crossing"}:
        half = span * bond_length
        endpoint_distance = float(np.sqrt(2.0 * half * half + contact * contact))
        out: list[dict[str, Any]] = [
            {
                "kind": "bond",
                "atoms": [_id(gate, n), _id(partner, n)],
                "k": k_dist,
                "target": contact,
            }
        ]
        for goff in (-span, span):
            for toff in (-span, span):
                out.append(
                    {
                        "kind": "bond",
                        "atoms": [_id(gate + goff, n), _id(partner + toff, n)],
                        "k": k_dist,
                        "target": endpoint_distance,
                    }
                )
        sign = -1.0 if family == "mirrored_crossing" else 1.0
        out.append(
            {
                "kind": "dihedral",
                "atoms": [
                    _id(gate - span, n),
                    _id(gate + span, n),
                    _id(partner - span, n),
                    _id(partner + span, n),
                ],
                "k": k_chiral,
                "target": sign * float(g["crossing_target_deg"]),
                "multiplicity": 1,
            }
        )
        return out
    raise ValueError(f"unknown geometry family: {family!r}")


def _fix_line(restraints: list[dict[str, Any]]) -> str | None:
    if not restraints:
        return None
    pieces = ["fix geometry all restrain"]
    for item in restraints:
        atoms = " ".join(str(v) for v in item["atoms"])
        k = float(item["k"])
        target = float(item["target"])
        if item["kind"] == "bond":
            # r0stop is documented as optional, but it becomes syntactically
            # ambiguous when another restraint keyword follows: this LAMMPS
            # build then tries to parse the next ``bond`` as a float. Repeat
            # the target explicitly so multi-restraint fixes are unambiguous.
            pieces.append(
                f"bond {atoms} {k:.17g} {k:.17g} {target:.17g} {target:.17g}"
            )
        elif item["kind"] == "angle":
            pieces.append(f"angle {atoms} {k:.17g} {k:.17g} {target:.17g}")
        elif item["kind"] == "dihedral":
            mult = int(item.get("multiplicity", 1))
            pieces.append(
                f"dihedral {atoms} {k:.17g} {k:.17g} {target:.17g} mult {mult}"
            )
        else:
            raise ValueError(f"unknown restraint kind: {item['kind']!r}")
    return " ".join(pieces)


def prepare_geometry(
    run_dir: Path,
    cfg: dict[str, Any],
    *,
    family: str,
    seed: int,
    config_hash: str,
) -> dict[str, Any]:
    """Create init.data, LAMMPS overlays, and immutable geometry metadata."""
    run_dir = Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    n = int(cfg["chain"]["n_beads"])
    data_path = run_dir / "init.data"
    build_ring.build_plain_ring(
        n,
        data_path,
        seed=seed,
        bond_length=float(cfg["chain"]["bond_length_sigma"]),
    )
    df = datafile.read_data(data_path)
    base_coords = df.unwrapped().copy()
    base_hash = _coords_hash(base_coords)
    mirror_sign = -1 if family == "mirrored_crossing" else 1
    if mirror_sign == -1:
        # Reflection preserves every distance, bond length, R_g and contact count.
        # It flips only orientation-sensitive quantities.
        df.coords[:, 2] *= -1.0
        df.images[:, 2] *= -1
        datafile.write_data(df, data_path, timestep=0)
    coords = datafile.read_data(data_path).unwrapped()

    rng = np.random.default_rng(seed)
    loc = topo_segment.choose_loc(
        n,
        "static",
        rng=rng,
        seg_len=int(cfg["topo"]["segment_length"]),
    )
    topo_beads = topo_segment.segment_beads(
        loc, int(cfg["topo"]["segment_length"]), n, window="behind"
    )
    gate = int(topo_beads[len(topo_beads) // 2])
    partner = _partner(
        coords, gate, int(cfg["geometry"]["partner_min_sep_beads"])
    )
    restraints = _restraints(family, gate, partner, cfg)

    setup_text = (
        "# generated by 05-exp3-conformation/script/geometry.py\n"
        "include ../forcefield/setup_nar2022.lam\n"
        "atom_modify map array\n"
    )
    ff_lines = [
        "# generated by 05-exp3-conformation/script/geometry.py",
        "include ../forcefield/ff_nar2022.lam",
    ]
    fix_line = _fix_line(restraints)
    if fix_line:
        ff_lines.extend(
            [
                fix_line,
                "fix_modify geometry energy yes",
                "thermo_style custom step temp pe f_geometry",
            ]
        )
    ff_text = "\n".join(ff_lines) + "\n"
    _atomic_text(run_dir / "setup_geometry.lam", setup_text)
    _atomic_text(run_dir / "geometry_restraints.lam", ff_text)

    separation = int(_contour_distance(partner, gate, n))
    loop_geometry = {
        "random_globule": "unconstrained_globule",
        "static_loop": "parallel_slip_link_proxy",
        "local_bend": "local_bend_proxy",
        "forced_crossing": "near_contact_crossing_branch_a",
        "mirrored_crossing": "near_contact_crossing_branch_b",
    }[family]
    metadata: dict[str, Any] = {
        "contract": GEOMETRY_CONTRACT,
        "family": family,
        "loop_geometry": loop_geometry,
        "seed": seed,
        "config_hash": config_hash,
        "n_beads": n,
        "topo_loc_zero_based": loc,
        "topo_window": "behind",
        "topo_beads_zero_based": [int(v) for v in topo_beads],
        "gate_bead_zero_based": gate,
        "partner_bead_zero_based": partner,
        "contour_separation_beads": separation,
        "mirror_axis": "z" if mirror_sign == -1 else "none",
        "mirror_sign": mirror_sign,
        "base_geometry_hash": base_hash,
        "initial_geometry_hash": _coords_hash(coords),
        "restraints": restraints,
        "restraint_lifecycle": "active during compression, equilibration, and production; reissued after restart",
        "symmetric_passage_rule": True,
        "passage_rule_uses_geometry": False,
        "setup_overlay_sha256": hashlib.sha256(setup_text.encode()).hexdigest(),
        "forcefield_overlay_sha256": hashlib.sha256(ff_text.encode()).hexdigest(),
    }
    metadata["geometry_hash"] = hashlib.sha256(_canonical(metadata)).hexdigest()
    _atomic_text(
        run_dir / "geometry.json",
        json.dumps(metadata, indent=2, ensure_ascii=False) + "\n",
    )
    return metadata


def verify_geometry(run_dir: Path, expected_config_hash: str) -> dict[str, Any]:
    run_dir = Path(run_dir)
    meta = json.loads((run_dir / "geometry.json").read_text(encoding="utf-8"))
    if meta.get("contract") != GEOMETRY_CONTRACT:
        raise ValueError(f"{run_dir}: incompatible geometry contract")
    if meta.get("config_hash") != expected_config_hash:
        raise ValueError(f"{run_dir}: geometry/config hash mismatch")
    saved_hash = meta.pop("geometry_hash", None)
    calculated = hashlib.sha256(_canonical(meta)).hexdigest()
    meta["geometry_hash"] = saved_hash
    if saved_hash != calculated:
        raise ValueError(f"{run_dir}: geometry.json was modified after preparation")
    for name, field in (
        ("setup_geometry.lam", "setup_overlay_sha256"),
        ("geometry_restraints.lam", "forcefield_overlay_sha256"),
    ):
        got = hashlib.sha256((run_dir / name).read_bytes()).hexdigest()
        if got != meta[field]:
            raise ValueError(f"{run_dir}: {name} hash mismatch")
    return meta
