"""Bounded Phase-0 installation and API smoke tests."""

from __future__ import annotations

import json
from pathlib import Path
import time
import traceback
from typing import Any, Callable, Iterable

import numpy as np
import openmm
from openmm import unit
import polychrom
from polychrom import hdf5_format

from .dynamic_bond import FixedIndexBondRegistry, make_inactive_candidate_force
from .hdf5io import (
    PolymerTrajectory,
    read_polymer_trajectory,
    write_polymer_trajectory,
)
from .polymer import (
    PolymerModel,
    build_open_chain_system,
    create_context,
    make_integrator,
    positions_from_context,
    straight_chain,
)
from .provenance import (
    artifact_manifest,
    create_run_directory,
    runtime_metadata,
    snapshot_source_tree,
    write_json,
)


def _tiny_model() -> PolymerModel:
    return PolymerModel(
        n_beads=12,
        bond_length_nm=0.5,
        maximum_bond_extension_nm=0.2,
        bond_stiffness_kj_per_mol_nm2=2000.0,
        excluded_diameter_nm=0.8,
        excluded_epsilon_kj_per_mol=2.5,
        persistence_length_nm=2.0,
    )


def openmm_platform_smoke(platform_name: str) -> dict[str, Any]:
    """Create a real Context, integrate ten steps, and report finite energies."""

    model = _tiny_model()
    positions = straight_chain(model)
    system = build_open_chain_system(model, positions)
    integrator = make_integrator(
        temperature_kelvin=model.temperature_kelvin,
        collision_rate_per_picosecond=1.0,
        timestep_femtoseconds=1.0,
        seed=107,
    )
    start = time.perf_counter()
    context = create_context(system, integrator, platform_name=platform_name)
    try:
        context.setPositions(positions * unit.nanometer)
        context.setVelocitiesToTemperature(model.temperature_kelvin * unit.kelvin, 107)
        initial = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole
        )
        integrator.step(10)
        final = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole
        )
        final_positions = positions_from_context(context)
        if not np.isfinite((initial, final)).all() or not np.isfinite(final_positions).all():
            raise RuntimeError("OpenMM smoke produced non-finite energy or coordinates")
        properties = {
            name: context.getPlatform().getPropertyValue(context, name)
            for name in context.getPlatform().getPropertyNames()
        }
        return {
            "status": "pass",
            "requested_platform": platform_name,
            "actual_platform": context.getPlatform().getName(),
            "platform_properties": properties,
            "initial_energy_kj_per_mol": initial,
            "final_energy_kj_per_mol": final,
            "elapsed_seconds": time.perf_counter() - start,
        }
    finally:
        del context
        del integrator


def fixed_bond_smoke() -> dict[str, Any]:
    registry = FixedIndexBondRegistry(
        ((0, 5), (1, 6), (2, 7)),
        initial_active_pair=(0, 5),
        k_active_kj_mol_nm2=20.0,
        r0_nm=0.5,
    )
    system = openmm.System()
    for _ in range(8):
        system.addParticle(1.0)
    system.addForce(registry.force)
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(
        system,
        integrator,
        openmm.Platform.getPlatformByName("Reference"),
    )
    try:
        context.setPositions([openmm.Vec3(index * 0.2, 0, 0) for index in range(8)])
        context_identity = id(context)
        registry.set_active_pair(context, (1, 6))
        registry.assert_invariants()
        return {
            "status": "pass",
            "candidate_count": len(registry.candidate_pairs),
            "active_pair": list(registry.active_pair),
            "active_pair_count": len(registry.active_pairs_from_parameters()),
            "upload_count": registry.upload_count,
            "context_rebuilt": id(context) != context_identity,
            "registry_sha256": registry.registry_sha256,
        }
    finally:
        del context
        del integrator


def _reference_energy_forces(
    system: openmm.System,
    positions_nm: np.ndarray,
    *,
    force_group: int,
) -> tuple[float, np.ndarray]:
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(
        system,
        integrator,
        openmm.Platform.getPlatformByName("Reference"),
    )
    try:
        context.setPositions(positions_nm * unit.nanometer)
        state = context.getState(getEnergy=True, getForces=True, groups={force_group})
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        forces = state.getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer
        )
        return float(energy), np.asarray(forces, dtype=float)
    finally:
        del context
        del integrator


def inactive_candidate_nonbonded_null_smoke() -> dict[str, Any]:
    """Verify that zero-k candidates leave WCA energy and forces unchanged."""

    model = PolymerModel(
        n_beads=4,
        bond_length_nm=0.5,
        maximum_bond_extension_nm=0.2,
        bond_stiffness_kj_per_mol_nm2=2000.0,
        excluded_diameter_nm=0.8,
        excluded_epsilon_kj_per_mol=2.5,
        persistence_length_nm=2.0,
    )
    # Non-neighbour pair (0, 2) lies inside the WCA cutoff, so a silent
    # nonbonded exclusion would change both the reported energy and forces.
    positions = np.array(
        ((0.0, 0.0, 0.0), (0.4, 0.3, 0.0), (0.7, 0.0, 0.0), (1.1, 0.3, 0.0)),
        dtype=float,
    )
    candidate_pairs = ((0, 2), (1, 3))
    nonbonded_group = 17
    baseline = build_open_chain_system(model, positions)
    with_candidates = build_open_chain_system(
        model,
        positions,
        extra_forces=(
            make_inactive_candidate_force(
                candidate_pairs,
                r0_nm=model.bond_length_nm,
                force_group=31,
            ),
        ),
    )
    exclusion_counts: list[int] = []
    for system in (baseline, with_candidates):
        matches = []
        for index in range(system.getNumForces()):
            force = system.getForce(index)
            if force.getName() == "open_chain_wca_excluded_volume":
                force.setForceGroup(nonbonded_group)
                matches.append(force)
        if len(matches) != 1:
            raise RuntimeError("expected exactly one WCA force")
        exclusion_counts.append(matches[0].getNumExclusions())

    baseline_energy, baseline_forces = _reference_energy_forces(
        baseline,
        positions,
        force_group=nonbonded_group,
    )
    candidate_energy, candidate_forces = _reference_energy_forces(
        with_candidates,
        positions,
        force_group=nonbonded_group,
    )
    energy_delta = abs(candidate_energy - baseline_energy)
    force_delta = float(np.max(np.abs(candidate_forces - baseline_forces)))
    tolerance = 1e-12
    if baseline_energy <= 0:
        raise RuntimeError("null-equivalence probe did not exercise WCA interactions")
    if exclusion_counts[0] != exclusion_counts[1]:
        raise RuntimeError("inactive candidate force changed WCA exclusions")
    if energy_delta > tolerance or force_delta > tolerance:
        raise RuntimeError("inactive candidate force changed WCA energy or forces")
    return {
        "status": "pass",
        "platform": "Reference",
        "candidate_pairs": [list(pair) for pair in candidate_pairs],
        "baseline_nonbonded_energy_kj_per_mol": baseline_energy,
        "candidate_nonbonded_energy_kj_per_mol": candidate_energy,
        "max_abs_energy_delta_kj_per_mol": energy_delta,
        "max_abs_force_delta_kj_per_mol_nm": force_delta,
        "baseline_exclusion_count": exclusion_counts[0],
        "candidate_exclusion_count": exclusion_counts[1],
        "tolerance": tolerance,
    }


def project_hdf5_roundtrip(output_dir: Path) -> dict[str, Any]:
    sha = "1" * 64
    source = PolymerTrajectory(
        positions_nm=np.arange(2 * 4 * 3, dtype=float).reshape(2, 4, 3) / 10,
        md_block=np.array([0, 1]),
        config_sha256=sha,
    )
    path = write_polymer_trajectory(output_dir / "project_roundtrip.h5", source)
    restored = read_polymer_trajectory(path, expected_config_sha256=sha)
    np.testing.assert_allclose(restored.positions_nm, source.positions_nm, rtol=1e-6)
    return {"status": "pass", "frames": 2, "format": "condensin_ii v1"}


def polychrom_hdf5_roundtrip(output_dir: Path) -> dict[str, Any]:
    folder = output_dir / "polychrom_roundtrip"
    reporter = hdf5_format.HDF5Reporter(str(folder), max_data_length=2)
    expected = []
    for block in range(2):
        positions = np.full((4, 3), block, dtype=np.float32)
        expected.append(positions)
        reporter.report("data", {"pos": positions, "block": block})
    reporter.dump_data()
    uris = hdf5_format.list_URIs(str(folder))
    restored = [hdf5_format.load_URI(uri) for uri in uris]
    for block, record in enumerate(restored):
        np.testing.assert_array_equal(record["pos"], expected[block])
        if int(record["block"]) != block:
            raise RuntimeError("polychrom block metadata did not round trip")
    return {
        "status": "pass",
        "frames": len(restored),
        "polychrom_version": getattr(polychrom, "__version__", "0.1.1"),
    }


def _capture(name: str, operation: Callable[[], dict[str, Any]]) -> dict[str, Any]:
    try:
        return operation()
    except Exception as exc:  # Phase-0 report must preserve all backend failures.
        report = {
            "status": "fail",
            "check": name,
            "error_type": type(exc).__name__,
            "error": str(exc),
            "traceback": traceback.format_exc(),
        }
        if name == "CUDA" and any(
            marker in report["error"]
            for marker in ("CUDA_ERROR_NO_DEVICE", "No compatible CUDA device")
        ):
            # Keep the backend check failed while distinguishing an invisible
            # device from a driver/toolkit compatibility failure.
            report["classification"] = "no_visible_cuda_device"
        return report


def run_phase0_smoke(
    output_dir: str | Path,
    *,
    platforms: Iterable[str] = ("Reference", "CPU", "CUDA"),
) -> dict[str, Any]:
    """Run bounded installation checks and write a complete non-overwriting report."""

    destination = create_run_directory(output_dir)
    snapshot_source_tree(Path(__file__).resolve().parents[2], destination / "source_snapshot")
    metadata = runtime_metadata(Path(__file__).resolve().parents[2])
    metadata["openmm_version"] = openmm.__version__
    metadata["available_openmm_platforms"] = [
        openmm.Platform.getPlatform(index).getName()
        for index in range(openmm.Platform.getNumPlatforms())
    ]
    write_json(destination / "metadata.json", metadata)

    platform_results = {
        name: _capture(name, lambda name=name: openmm_platform_smoke(name))
        for name in platforms
    }
    fixed = _capture("fixed_bond", fixed_bond_smoke)
    inactive_null = _capture(
        "inactive_candidate_nonbonded_null",
        inactive_candidate_nonbonded_null_smoke,
    )
    project_hdf5 = _capture(
        "project_hdf5", lambda: project_hdf5_roundtrip(destination)
    )
    polychrom_hdf5 = _capture(
        "polychrom_hdf5", lambda: polychrom_hdf5_roundtrip(destination)
    )
    write_json(destination / "platform_smoke.json", platform_results)
    write_json(destination / "fixed_bond_smoke.json", fixed)
    write_json(destination / "inactive_candidate_nonbonded_null.json", inactive_null)
    write_json(destination / "hdf5_roundtrip.json", project_hdf5)
    write_json(destination / "polychrom_roundtrip.json", polychrom_hdf5)

    summary = {
        "schema_version": 1,
        "platforms": platform_results,
        "fixed_bond": fixed,
        "inactive_candidate_nonbonded_null": inactive_null,
        "project_hdf5": project_hdf5,
        "polychrom_hdf5": polychrom_hdf5,
    }
    source = metadata["polychrom_source"]
    environment_specs = metadata["environment_specs"]
    reproducible_environment = bool(
        source.get("exact_commit")
        and all(record.get("sha256") for record in environment_specs.values())
    )
    summary["environment_reproducibility"] = {
        "status": "pass" if reproducible_environment else "fail",
        "polychrom_exact_commit": source.get("exact_commit", False),
        "environment_specs_hashed": all(
            record.get("sha256") for record in environment_specs.values()
        ),
    }
    software_required = (
        platform_results.get("Reference", {}).get("status"),
        platform_results.get("CPU", {}).get("status"),
        fixed.get("status"),
        inactive_null.get("status"),
        project_hdf5.get("status"),
        polychrom_hdf5.get("status"),
        summary["environment_reproducibility"]["status"],
    )
    software_status = "pass" if all(item == "pass" for item in software_required) else "fail"
    summary["software_gate"] = {
        "status": software_status,
        "scope": "installation, Reference/CPU APIs, fixed bonds, null equivalence, HDF5",
    }
    cuda_result = platform_results.get("CUDA")
    if cuda_result is None:
        summary["cuda_status"] = "not_requested"
        device_status = "not_evaluated"
    elif cuda_result.get("classification") == "no_visible_cuda_device":
        summary["cuda_status"] = "no_visible_cuda_device"
        device_status = "fail"
    else:
        summary["cuda_status"] = cuda_result.get("status", "fail")
        device_status = "pass" if cuda_result.get("status") == "pass" else "fail"
    summary["cuda_phase3_device_gate"] = {
        "status": device_status,
        "phase3_cuda_authorized": device_status == "pass",
        "scope": "real-device CUDA Context required before a CUDA Phase-3 pilot",
    }
    if software_status == "fail" or device_status == "fail":
        phase0_status = "fail"
    elif device_status == "not_evaluated":
        phase0_status = "incomplete"
    else:
        phase0_status = "pass"
    summary["phase0_gate"] = {
        "status": phase0_status,
        "complete": phase0_status == "pass",
    }
    # Backward-compatible key with corrected semantics: it now denotes the
    # complete Phase-0 gate, not only the CPU/software subset.
    summary["required_status"] = phase0_status
    write_json(destination / "summary.json", summary)
    write_json(destination / "manifest.json", artifact_manifest(destination))
    return summary
