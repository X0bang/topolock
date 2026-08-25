# Repository Guidelines

## Project Structure & Module Organization

Gated prototype for open-chain DNA and human condensin II loop extrusion. Read `README.md` for status and `plan.md` for model assumptions and acceptance gates. Phase 0–2, G00/C0 initialization, directed collision stress, and a bounded energy-limited one-cycle Phase 3 kernel pass. Coupled probes have run, but multi-cycle checkpoint/resume and production have not.

The repository uses a phase-oriented layout:

- `src/condensin_ii/`: project-owned motor, OpenMM/polychrom, I/O, and checkpoint code.
- `tests/`: unit and integration tests.
- `01-*` through `07-*`: Phase 0–6 work directories; each phase owns its configs, scripts, analysis, and outputs as needed.
- `environment.yml` and `environment.lock.yml`: reproducible environment specifications.

Keep this prototype independent of existing LAMMPS stages. Its CLI, schema-v2 condition-aware configuration, and immutable output contract remain project-local; do not add it to `topolock.paths.STAGE_DIRS` without an explicit integration decision.

## Build, Test, and Development Commands

Use the dedicated Miniforge environment; do not install into system Python:

```bash
conda run -n topolock-polychrom python -m pytest -q
conda run -n topolock-polychrom condensin-ii calibrate-polymer --config 02-open-chain-polymer-calibration/infile/calibration.yaml --dry-run
bash ../tools/check_portability.sh
git diff --check
```

Before changing dependencies, obtain approval and update both environment specifications. Keep Python, OpenMM, polychrom's exact commit, and analysis packages pinned.

## Coding Style & Naming Conventions

Use four-space indentation and PEP 8 conventions for Python. Prefer `snake_case` for modules, functions, and configuration keys; `PascalCase` for classes; and explicit physical units in names or metadata. Separate the deterministic 1D motor state machine from 3D OpenMM coupling. Derive paths from the repository location—do not embed machine-specific absolute paths.

## Testing Guidelines

Place tests under `tests/` and name files `test_*.py`. Pure motor tests must cover one-/two-sided index sequences, endpoint guards, odd-step remainders, seeded replay, invalid states, serialization, and resume. Coupled tests must check fixed-index bond activation, HDF5 round trips, motor-off controls, NaN/bond overstretch detection, and crossing artifacts. Run the full suite after each behavioral change.

## Commit & Pull Request Guidelines

History favors short, imperative subjects such as `add ...`, `refine ...`, and scoped forms like `docs(exp2): ...`. Keep each commit focused. Pull requests should state the scientific question, changed assumptions, validation commands and results, reproducibility impact, and output/config schema changes. Link relevant issues and attach compact plots for observable changes, but never commit large trajectories.

## Resource and Reproducibility Rules

Request approval before GPU runs, parameter scans, or dependency installation. Check `nvidia-smi` and `free -g` first. Every run must record git state, software versions, platform properties, seeds, units, motor mode, checkpoint lineage, and configuration.
