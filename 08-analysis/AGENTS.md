# Repository Guidelines

## Project Structure & Module Organization

`08-analysis/` is the cross-stage integration layer, not an independent LAMMPS stage. Read `README.md` for its scientific contract before editing. Put runtime code in `script/topolock_integration/`, interchange definitions in `schema/`, and synthetic fixtures/tests in `tests/`. Store generated models, event tables, and reports in `outfile/`; large trajectories and derived data must remain untracked.

Shared code lives in `../lib/topolock/`. Inputs come from stages 03/04/05/10; frozen outputs feed 06/09. Read `../AGENTS.md`, `../README.md`, and `../TopoLock-Projecr-Plan.md` before changing model behavior.

## Build, Test, and Development Commands

Run commands from the repository root unless noted:

```bash
source tools/common.sh
bash tools/check_portability.sh
"${ANALYSIS_PY}" -m unittest discover -s 08-analysis/tests -v
"${ANALYSIS_PY}" 08-analysis/script/validate_schemas.py
dry_dir="$(mktemp -d /tmp/topolock-08.XXXXXX)"
"${ANALYSIS_PY}" 08-analysis/script/dry_run.py --out "${dry_dir}/run"
"${ANALYSIS_PY}" lib/tests/test_observables.py
"${ANALYSIS_PY}" lib/tests/test_kmt.py
"${LAMMPS_PY}" lib/tests/test_passage.py
```

`common.sh` defines portable paths and the correct Python environments. The portability check validates path conventions and stage mappings. This directory has no separate build step; dry-runs refuse to overwrite non-empty output directories. Do not start MD, parameter scans, batch analysis, or other heavy CPU/GPU work without user approval.

## Coding Style & Naming Conventions

Use Python with four-space indentation, `snake_case` for functions and files, `PascalCase` for classes, and `UPPER_CASE` for constants. Prefer small pure-computation functions with typed, documented inputs. Resolve paths through `topolock.paths` or relative to `Path(__file__)`; never embed machine-specific absolute paths. Preserve provenance, units, seeds, schema versions, and calibration/validation labels in every artifact.

## Testing Guidelines

Repository tests are executable Python assertion scripts, not pytest suites. Name additions `test_<module>.py` and run them with the environment appropriate to their imports. Add focused synthetic cases for time alignment, domain rejection, uncertainty propagation, and topology-event traceability. Passage-off controls must leave topology unchanged. Open-chain topology claims require the documented three-closure gate; unavailable results must remain explicitly unavailable rather than inferred.

## Commit & Pull Request Guidelines

Recent commits use short, imperative subjects such as `run Nprot30 matched-release pilot` and scoped forms such as `docs(exp2): simplify stage README`. Keep commits focused and exclude generated trajectories. Pull requests should state the scientific assumption, affected stages/schemas, validation commands, and artifact provenance; link reports and include before/after figures when conclusions change.

## Scientific Guardrails

Fit only the local passage hazard; never map extrusion velocity directly to knotting rate or use `P_create` as a runtime transition lookup. Keep local passage exposure separate from explicit global topology updates, and flag out-of-domain inputs instead of silently extrapolating.
