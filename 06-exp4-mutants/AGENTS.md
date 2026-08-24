# Repository Guidelines

## Project Structure & Module Organization

This directory is stage 06 of the TopoLock pipeline. It assembles four preregistered mutant/control conditions after stages `04`, `10`, `05`, and `08` have frozen their interfaces. Read `README.md`, then the repository-root `AGENTS.md`, `README.md`, and `TopoLock-Projecr-Plan.md` before implementation.

- `infile/`: portable YAML or LAMMPS inputs and condition matrices.
- `script/`: simulation and orchestration entry points.
- `analysis/`: matched-condition analyses and figure-generation code.
- `outfile/`: generated configs, logs, checkpoints, tables, and figures; do not treat outputs as source code.
- `../lib/topolock/`: shared reusable modules. Extend these instead of copying logic into this stage.

## Build, Test, and Development Commands

Run commands from the repository root:

```bash
source tools/common.sh
bash tools/check_portability.sh
"${LAMMPS_PY}" lib/tests/test_passage.py
"${LAMMPS_PY}" lib/tests/test_ctd.py
"${ANALYSIS_PY}" lib/tests/test_observables.py
"${ANALYSIS_PY}" lib/tests/test_kmt.py
"${LAMMPS_PY}" lib/tests/test_brackley.py
```

The five test files are standalone assertion scripts, not `pytest` suites. Use `--dry-run` for new batch drivers when available. Do not launch MD, parameter scans, batch analysis, or other heavy jobs without first reporting resource use, command, concurrency, memory, and estimated wall time and receiving approval.

## Coding Style & Naming Conventions

Use four-space Python indentation, `snake_case` for functions and variables, `PascalCase` for classes, and descriptive condition tags. Derive paths through `topolock.paths`; never embed machine-specific absolute paths. Keep pure computational modules free of LAMMPS imports and subprocesses. Preserve config, seed, and code-version provenance for every run.

Model mutants through explicit mechanism switches: active versus frozen motor, passage on/off, and CTD bridge on/off or altered `ctd_k_off`. Do not substitute `sphere_radius` or `topo_rate` for these mechanisms.

## Testing Guidelines

Add deterministic assertions for new shared behavior and small smoke tests for stage drivers. Match substrates, force protocol, observation windows, replica policy, and analysis versions across conditions. Test constant-force and removal branches from matched starting states. After any `.py`, `.sh`, `.lam`, or `.yaml` change, run the portability check plus relevant assertion scripts.

## Commit & Pull Request Guidelines

Follow the history’s concise, imperative style, for example `add mutant condition matrix` or `validate constant-force branch`. Keep commits scoped to one logical change. Pull requests should state the scientific question, mechanism switches, affected paths, commands run, and output/provenance impact; link relevant issues and include figures only when results or visuals change.
