# Repository Guidelines

## Project Structure & Module Organization

This directory is stage 05 of the TopoLock pipeline and is not a standalone repository. Read `README.md` and the root-level `../AGENTS.md`, `../README.md`, and `../TopoLock-Projecr-Plan.md` before changing scientific behavior.

- `infile/`: versioned YAML or LAMMPS inputs for controlled conformations.
- `script/`: simulation and data-generation entry points.
- `analysis/`: stage-specific aggregation, validation, and plotting code.
- `outfile/`: generated trajectories, checkpoints, tables, and reports; avoid committing large raw artifacts.
- `../lib/topolock/`: shared Python modules. Add reusable logic here rather than duplicating it in stage scripts.
- `../lib/tests/`: hand-written assertion scripts for shared modules (not `pytest` tests).

Keep the two workstreams explicit: `05a` covers static controlled geometry, while `05b` consumes time-aligned extrusion output from stage 10. Both retain the symmetric passage rule.

## Build, Test, and Development Commands

Run commands from this directory unless noted:

```bash
source ../tools/common.sh
bash ../tools/check_portability.sh
"${LAMMPS_PY}" ../lib/tests/test_passage.py
"${ANALYSIS_PY}" ../lib/tests/test_observables.py
```

`common.sh` defines project paths and the separate LAMMPS and analysis Python environments. The portability check validates directory layout, stage mappings, and forbidden absolute paths. There is currently no build step for stage 05.

Do not launch MD runs, parameter scans, batch analysis, or large builds without first reporting the command, concurrency, memory estimate, and wall time and obtaining approval.

## Coding Style & Naming Conventions

Use four-space indentation and `snake_case` for Python functions, variables, scripts, and table columns; use `UPPER_SNAKE_CASE` for constants. Keep pure computational modules free of LAMMPS imports and subprocesses. Derive paths through `topolock.paths`; Bash entry points must source `tools/common.sh`. Never hard-code user, project-version, or storage-root paths. Record config, seed, software version, and checkpoint lineage in outputs.

## Testing Guidelines

Add deterministic assertions to the relevant `../lib/tests/test_*.py` script for shared code and focused stage checks under `analysis/` for data contracts. Test matched controls, mirror/repeat geometries, resume boundaries, and failure cases. No coverage percentage is mandated; scientific invariants and provenance are required.

## Commit & Pull Request Guidelines

History favors short, imperative subjects such as `add ...`, `refine ...`, or scoped forms like `docs:` and `feat:`. Keep commits focused. Pull requests should state whether they affect `05a`, `05b`, or shared code; describe scientific assumptions; list validation commands; link relevant plans/issues; and include representative tables or figures when outputs change.
