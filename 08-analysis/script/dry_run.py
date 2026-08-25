#!/usr/bin/env python3
"""Self-contained synthetic integration replay; never emits a scientific claim."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import sys
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from topolock_integration.contracts import validate_feature_record  # noqa: E402
from topolock_integration.hazard import BoundedLogLinearHazardModel  # noqa: E402
from topolock_integration.integration import (  # noqa: E402
    PassageExecutionResult, replay_passage_candidates,
    verify_passage_event_stream_against_model,
)
from topolock_integration.level1 import load_ctd_endpoint_reference, load_density_reference  # noqa: E402
from topolock_integration.contracts import PROVENANCE_SCHEMA  # noqa: E402
from topolock_integration.provenance import (  # noqa: E402
    artifact_records, canonical_json, load_provenance, sha256_bytes, sha256_file,
    verify_artifacts,
)
from topolock_integration.topology import OpenChainTopologyGate, UnavailableOpenChainTracker  # noqa: E402


ROOT = SCRIPT_DIR.parent
FIXTURES = ROOT / "tests" / "fixtures"
INPUT_ARTIFACTS = (
    "features.jsonl", "hazard-model.json", "provenance.json",
    "source-config.json", "source-manifest.json", "passage-executor-source.py",
)
PACKAGE_FILES = (
    "__init__.py", "alignment.py", "contracts.py", "errors.py", "hazard.py",
    "integration.py", "level1.py", "openchain.py", "provenance.py",
    "time_mapping.py", "topology.py",
)
SCHEMA_IDS = {
    "closure-evidence-v1.schema.json": "urn:topolock:integration:closure-evidence:v1",
    "closure-gate-v1.schema.json": "urn:topolock:integration:closure-gate:v1",
    "event-timing-v1.schema.json": "urn:topolock:integration:event-timing:v1",
    "feature-v1.schema.json": "urn:topolock:integration:feature:v1",
    "hazard-model-v1.schema.json": "urn:topolock:integration:hazard-model:v1",
    "passage-event-v1.schema.json": "urn:topolock:integration:passage-event:v1",
    "phase1-convergence-windows-v1.schema.json": "urn:topolock:stage10:phase1-convergence-windows:v1",
    "phase1-raw-diagnostics-v1.schema.json": "urn:topolock:stage10:phase1-raw-diagnostics:v1",
    "provenance-v1.schema.json": "urn:topolock:integration:provenance:v1",
    "stage10-admission-v1.schema.json": "urn:topolock:integration:stage10-admission:v1",
    "time-mapping-v1.schema.json": "urn:topolock:integration:time-mapping:v1",
    "topology-state-v1.schema.json": "urn:topolock:integration:topology-state:v1",
}
PACKAGE_ARTIFACTS = tuple(f"topolock_integration/{name}" for name in PACKAGE_FILES)
SCHEMA_ARTIFACTS = tuple(f"schema/{name}" for name in sorted(SCHEMA_IDS))
REFERENCE_ARTIFACTS = ("density-reference.tsv", "ctd-reference.tsv")
SUPPORT_ARTIFACTS = ("dry_run.py", "verify_dry_run_bundle.py", "runtime-metadata.json")
REQUIRED_DRY_RUN_ARTIFACTS = frozenset({
    *INPUT_ARTIFACTS, *PACKAGE_ARTIFACTS, *SCHEMA_ARTIFACTS,
    *REFERENCE_ARTIFACTS, *SUPPORT_ARTIFACTS, "output-source-manifest.json",
    "output-provenance.json", "passage-events.jsonl", "dry-run-summary.json",
})


class SyntheticPassageExecutor:
    """Explicitly changes a synthetic whole-chain token; never assigns knot type."""

    engine_id = "test-explicit-passage/v2"
    implementation_id = "test-explicit-passage/v2"
    source_artifact_sha256 = "68986dddef3a37f276e84ccd3848d4e4038cb1a2055477214eed01c56793e39a"
    provenance_ref = "synthetic-provenance-v1"

    def execute(self, global_state: Any, contour_indices: tuple[int, int], *, operation_id: str) -> PassageExecutionResult:
        history = list(global_state["executed_operations"])
        history.append({"operation_id": operation_id, "contour_indices": list(contour_indices)})
        state = {"executed_operations": history}
        before_sha256 = sha256_bytes(canonical_json(global_state).encode("utf-8"))
        after_sha256 = sha256_bytes(canonical_json(state).encode("utf-8"))
        receipt = {
            "$schema": "urn:topolock:integration:passage-execution-receipt:v1",
            "operation_id": operation_id, "operation_type": "explicit_strand_passage",
            "contour_indices": list(contour_indices),
            "before_state_sha256": before_sha256, "after_state_sha256": after_sha256,
            "engine": self.engine_id, "executor_implementation_id": self.implementation_id,
            "executor_source_sha256": self.source_artifact_sha256,
            "executor_provenance_ref": self.provenance_ref,
        }
        return PassageExecutionResult(state, receipt)


def _load_features() -> list[dict[str, Any]]:
    return [
        validate_feature_record(json.loads(line))
        for line in (FIXTURES / "features.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def _write_manifest(destination: Path, relative_paths: list[str]) -> dict[str, Any]:
    manifest = {
        "schema_version": 1,
        "files": {
            relative: {"bytes": (destination / relative).stat().st_size, "sha256": sha256_file(destination / relative)}
            for relative in sorted(relative_paths)
        },
    }
    (destination / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return manifest


def verify_dry_run_bundle(destination: str | Path) -> None:
    root = Path(destination)
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    if set(manifest) != {"schema_version", "files"} or manifest["schema_version"] != 1:
        raise RuntimeError("dry-run manifest schema mismatch")
    if set(manifest["files"]) != REQUIRED_DRY_RUN_ARTIFACTS:
        raise RuntimeError("dry-run manifest is missing or adding an artifact")
    contents = list(root.rglob("*"))
    if any(path.is_symlink() for path in contents):
        raise RuntimeError("dry-run bundle cannot contain symlinks")
    regular_files = {
        path.relative_to(root).as_posix()
        for path in contents
        if path.is_file() and path.name != "manifest.json"
    }
    if regular_files != REQUIRED_DRY_RUN_ARTIFACTS:
        raise RuntimeError("dry-run directory and manifest artifact sets disagree")
    expected_directories = {
        parent.as_posix()
        for relative in REQUIRED_DRY_RUN_ARTIFACTS
        for parent in Path(relative).parents
        if parent != Path(".")
    }
    actual_directories = {path.relative_to(root).as_posix() for path in contents if path.is_dir()}
    if actual_directories != expected_directories:
        raise RuntimeError("dry-run directory layout is not canonical")
    for relative, expected in manifest["files"].items():
        if not isinstance(relative, str):
            raise RuntimeError("dry-run manifest path must be text")
        relative_path = Path(relative)
        if relative_path.is_absolute() or relative_path.as_posix() != relative or any(part in {"", ".", ".."} for part in relative_path.parts):
            raise RuntimeError(f"dry-run manifest path is unsafe: {relative!r}")
        if not isinstance(expected, dict) or set(expected) != {"bytes", "sha256"} or not isinstance(expected["bytes"], int) or isinstance(expected["bytes"], bool) or expected["bytes"] < 0 or not isinstance(expected["sha256"], str) or len(expected["sha256"]) != 64:
            raise RuntimeError(f"dry-run manifest entry is invalid: {relative}")
        path = root / relative_path
        if path.is_symlink() or any(parent.is_symlink() for parent in path.parents if parent != root.parent) or not path.is_file() or not path.resolve().is_relative_to(root.resolve()) or path.stat().st_size != expected["bytes"] or sha256_file(path) != expected["sha256"]:
            raise RuntimeError(f"dry-run artifact integrity mismatch: {relative}")
    provenance = load_provenance(root / "provenance.json")
    verify_artifacts(root, provenance)
    output_provenance = load_provenance(root / "output-provenance.json")
    verify_artifacts(root, output_provenance)
    try:
        runtime = json.loads((root / "runtime-metadata.json").read_text(encoding="utf-8"))
        expected_runtime_fields = {
            "schema_version", "python", "dependencies", "entrypoints", "bundle_layout",
        }
        if not isinstance(runtime, dict) or set(runtime) != expected_runtime_fields:
            raise ValueError("runtime metadata fields mismatch")
        python_runtime = runtime["python"]
        if (
            runtime["schema_version"] != 1
            or python_runtime != {
                "implementation": sys.implementation.name,
                "required_major_minor": f"{sys.version_info.major}.{sys.version_info.minor}",
                "generated_with": output_provenance["software"]["python"],
            }
            or runtime["dependencies"] != {
                "verification_external_packages": [], "verification_stdlib_only": True,
            }
            or runtime["entrypoints"] != {"verify": "verify_dry_run_bundle.py"}
            or runtime["bundle_layout"] != {
                "package": "topolock_integration", "schemas": "schema",
            }
        ):
            raise ValueError("runtime metadata is incompatible with this bundle")
        for name, expected_id in SCHEMA_IDS.items():
            schema = json.loads((root / "schema" / name).read_text(encoding="utf-8"))
            if (
                not isinstance(schema, dict)
                or schema.get("$schema") != "https://json-schema.org/draft/2020-12/schema"
                or schema.get("$id") != expected_id
            ):
                raise ValueError(f"bundled schema identity mismatch: {name}")
        events = [
            json.loads(line) for line in (root / "passage-events.jsonl").read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        model = BoundedLogLinearHazardModel(
            json.loads((root / "hazard-model.json").read_text(encoding="utf-8"))
        )
        verify_passage_event_stream_against_model(
            events, model=model,
            provenance_records={provenance["provenance_id"]: provenance},
            provenance_roots={provenance["provenance_id"]: root},
            purpose="synthetic_dry_run",
        )
        summary = json.loads((root / "dry-run-summary.json").read_text(encoding="utf-8"))
        expected_fields = {
            "schema_version", "data_class", "partition_role", "scientific_result",
            "candidate_records", "executed_passages", "deterministic_seeded_replay",
            "topology", "level1_references", "real_data",
        }
        if not isinstance(summary, dict) or set(summary) != expected_fields:
            raise ValueError("dry-run summary fields mismatch")
        if (
            summary["schema_version"] != 1 or summary["data_class"] != "synthetic"
            or summary["partition_role"] != "synthetic_fixture"
            or summary["scientific_result"] is not False
            or summary["deterministic_seeded_replay"] is not True
            or summary["candidate_records"] != len(events)
            or summary["executed_passages"] != sum(event["executed"] for event in events)
        ):
            raise ValueError("dry-run summary counters/classification are not evidence-derived")
        expected_topology = {
            "status": "unavailable",
            "missing_gates": [
                "three_closure_methods", "topology_preserving_baseline",
                "explicit_passage_execution",
            ],
            "knot_probability_emitted": False, "knot_type_emitted": False,
            "protease_resistant_claim_emitted": False,
        }
        if summary["topology"] != expected_topology:
            raise ValueError("synthetic dry-run topology must remain unavailable and claim-free")
        density = load_density_reference(root / "density-reference.tsv")
        ctd = load_ctd_endpoint_reference(root / "ctd-reference.tsv")
        expected_references = {
            "role": "level1_regression_reference_only", "runtime_transition_input": False,
            "density_rows": len(density), "ctd_endpoint_rows": len(ctd),
        }
        if summary["level1_references"] != expected_references:
            raise ValueError("dry-run Level-1 reference summary is not evidence-derived")
        expected_real_data = {
            "admitted": False, "evaluated": False, "inspected": None,
            "reason": "real Stage-10 admission is an external gate and is not evaluated by a synthetic dry-run",
        }
        if summary["real_data"] != expected_real_data:
            raise ValueError("synthetic dry-run cannot self-assert a real Stage-10 admission result")
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        raise RuntimeError(f"dry-run semantic replay verification failed: {exc}") from exc


def run(out_dir: str | Path) -> dict[str, Any]:
    destination = Path(out_dir)
    source_package_files = {
        path.name for path in (SCRIPT_DIR / "topolock_integration").glob("*.py")
    }
    source_schema_files = {path.name for path in (ROOT / "schema").glob("*.json")}
    if source_package_files != set(PACKAGE_FILES):
        raise RuntimeError("integration package file set changed; update the dry-run bundle contract")
    if source_schema_files != set(SCHEMA_IDS):
        raise RuntimeError("schema file set changed; update the dry-run bundle contract")
    if destination.is_symlink():
        raise FileExistsError(f"refusing to write a dry-run bundle through a symlink: {destination}")
    if destination.exists() and any(destination.iterdir()):
        raise FileExistsError(f"refusing to overwrite non-empty dry-run directory: {destination}")
    destination.mkdir(parents=True, exist_ok=True)
    provenance = load_provenance(FIXTURES / "provenance.json")
    verify_artifacts(FIXTURES, provenance)
    model = BoundedLogLinearHazardModel(json.loads((FIXTURES / "hazard-model.json").read_text(encoding="utf-8")))
    features = _load_features()
    gate = OpenChainTopologyGate.unavailable(
        "three_closure_methods", "topology_preserving_baseline", "explicit_passage_execution",
    )
    arguments = dict(
        features=features, model=model, tracker=UnavailableOpenChainTracker(gate),
        executor=SyntheticPassageExecutor(), initial_global_state={"executed_operations": []},
        seed=provenance["seeds"]["passage_seed"],
        provenance_records={provenance["provenance_id"]: provenance}, purpose="synthetic_dry_run",
        provenance_roots={provenance["provenance_id"]: FIXTURES},
    )
    first = replay_passage_candidates(**arguments)
    second = replay_passage_candidates(**arguments)
    deterministic = first.events == second.events and first.final_global_state == second.final_global_state
    if not deterministic:
        raise RuntimeError("seeded replay was not deterministic")

    density = load_density_reference(FIXTURES / "level1" / "density_reference.tsv")
    ctd = load_ctd_endpoint_reference(FIXTURES / "level1" / "ctd_endpoint_reference.tsv")
    for relative in INPUT_ARTIFACTS:
        shutil.copyfile(FIXTURES / relative, destination / relative)
    shutil.copyfile(FIXTURES / "level1" / "density_reference.tsv", destination / REFERENCE_ARTIFACTS[0])
    shutil.copyfile(FIXTURES / "level1" / "ctd_endpoint_reference.tsv", destination / REFERENCE_ARTIFACTS[1])
    with (destination / "passage-events.jsonl").open("x", encoding="utf-8") as handle:
        for event in first.events:
            handle.write(json.dumps(event, sort_keys=True, separators=(",", ":")) + "\n")
    summary = {
        "schema_version": 1, "data_class": "synthetic", "partition_role": "synthetic_fixture",
        "scientific_result": False, "candidate_records": len(first.events),
        "executed_passages": sum(event["executed"] for event in first.events),
        "deterministic_seeded_replay": deterministic,
        "topology": {
            "status": "unavailable", "missing_gates": list(gate.missing),
            "knot_probability_emitted": False, "knot_type_emitted": False,
            "protease_resistant_claim_emitted": False,
        },
        "level1_references": {
            "role": "level1_regression_reference_only", "runtime_transition_input": False,
            "density_rows": len(density), "ctd_endpoint_rows": len(ctd),
        },
        "real_data": {
            "admitted": False, "evaluated": False, "inspected": None,
            "reason": "real Stage-10 admission is an external gate and is not evaluated by a synthetic dry-run",
        },
    }
    (destination / "dry-run-summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    package_dir = destination / "topolock_integration"
    schema_dir = destination / "schema"
    package_dir.mkdir()
    schema_dir.mkdir()
    shutil.copyfile(Path(__file__), destination / "dry_run.py")
    shutil.copyfile(SCRIPT_DIR / "verify_dry_run_bundle.py", destination / "verify_dry_run_bundle.py")
    for name in PACKAGE_FILES:
        shutil.copyfile(SCRIPT_DIR / "topolock_integration" / name, package_dir / name)
    for name in sorted(SCHEMA_IDS):
        shutil.copyfile(ROOT / "schema" / name, schema_dir / name)
    runtime_metadata = {
        "schema_version": 1,
        "python": {
            "implementation": sys.implementation.name,
            "required_major_minor": f"{sys.version_info.major}.{sys.version_info.minor}",
            "generated_with": sys.version.split()[0],
        },
        "dependencies": {
            "verification_external_packages": [], "verification_stdlib_only": True,
        },
        "entrypoints": {"verify": "verify_dry_run_bundle.py"},
        "bundle_layout": {"package": "topolock_integration", "schemas": "schema"},
    }
    (destination / "runtime-metadata.json").write_text(
        json.dumps(runtime_metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    source_files = artifact_records(
        destination,
        [
            "source-config.json", *PACKAGE_ARTIFACTS, *SCHEMA_ARTIFACTS,
            *SUPPORT_ARTIFACTS,
        ],
    )
    output_source_manifest = {
        "schema_version": 1, "files": source_files,
        "tree_sha256": sha256_bytes(canonical_json(source_files).encode("utf-8")),
    }
    (destination / "output-source-manifest.json").write_text(
        json.dumps(output_source_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    output_artifact_paths = [
        *INPUT_ARTIFACTS, *PACKAGE_ARTIFACTS, *SCHEMA_ARTIFACTS,
        *REFERENCE_ARTIFACTS, *SUPPORT_ARTIFACTS, "output-source-manifest.json",
        "passage-events.jsonl", "dry-run-summary.json",
    ]
    output_provenance = {
        "$schema": PROVENANCE_SCHEMA, "provenance_id": "synthetic-dry-run-output-v1",
        "run_id": provenance["run_id"], "data_class": "synthetic", "source_stage": "08-analysis",
        "config_sha256": provenance["config_sha256"],
        "source_tree_sha256": output_source_manifest["tree_sha256"],
        "schema_versions": dict(provenance["schema_versions"]),
        "artifacts": artifact_records(destination, output_artifact_paths),
        "artifact_roles": {
            "canonical_config": "source-config.json", "source_manifest": "output-source-manifest.json",
            "feature_stream": "features.jsonl", "hazard_model": "hazard-model.json",
            "passage_event_stream": "passage-events.jsonl", "dry_run_summary": "dry-run-summary.json",
            "executor_source": "dry_run.py", "bundle_verifier": "verify_dry_run_bundle.py",
            "runtime_metadata": "runtime-metadata.json", "input_provenance": "provenance.json",
        },
        "software": {"python": sys.version.split()[0], "integration_framework": "v1"},
        "seeds": dict(provenance["seeds"]),
        "lineage": {"segment_id": "segment-0", "parent_segment_id": None, "resume_mode": "fresh", "parent_checkpoint_sha256": None, "parent_rng_state_sha256": None, "terminal_checkpoint_sha256": None, "terminal_rng_state_sha256": None},
    }
    (destination / "output-provenance.json").write_text(
        json.dumps(output_provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    covered = sorted(REQUIRED_DRY_RUN_ARTIFACTS)
    _write_manifest(destination, covered)
    verify_dry_run_bundle(destination)
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    print(json.dumps(run(arguments.out), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
