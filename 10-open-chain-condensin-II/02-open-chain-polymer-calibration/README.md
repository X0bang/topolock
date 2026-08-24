# Phase 1: Open-chain polymer calibration

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../../README.md) 项目总览与状态｜[`AGENTS.md`](../../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

This phase calibrates bond lengths, persistence length, force-extension,
relaxation time, and the G00–G11 observation geometries with motor and slip-link
disabled. `infile/calibration.yaml` is a bounded pilot configuration, not a
production parameter scan. The no-crossing gate requires continuous CCD every
block, cadence-halving agreement, at least 300 relaxation times of exposure,
zero events, and a Poisson upper 95% rate below 0.01 crossing/chain/τ_R.
That rate statement assumes a homogeneous Poisson counting model and a
validated detector; injected-crossing sensitivity and cadence halving remain
mandatory because linear interpolation between block endpoints cannot recover
an arbitrary nonlinear substep path.

Validate the schema and resource estimate without creating an OpenMM context:

```bash
conda run -n topolock-polychrom condensin-ii calibrate-polymer \
  --config 02-open-chain-polymer-calibration/infile/calibration.yaml --dry-run
```

For a bounded local smoke run, provide a new immutable output directory and an
explicit block cap:

```bash
conda run -n topolock-polychrom condensin-ii calibrate-polymer \
  --config 02-open-chain-polymer-calibration/infile/calibration.yaml \
  --max-blocks 2 --out 02-open-chain-polymer-calibration/outfile/<run-id>
```

`script/run_calibration.py` is the portable wrapper for the same workflow.

The runner disables motor/slip-link, applies continuous CCD every block, and
writes strict HDF5, diagnostics, metadata, and a hash manifest. Even the full
pilot reports `production_gate_evaluated=false`; it cannot establish the
`>=300 τ_R` gate.

Longer runs checkpoint at `output.checkpoint_every_blocks`. Resume never edits
the parent and requires a new output directory outside the parent run:

```bash
conda run -n topolock-polychrom condensin-ii calibrate-polymer \
  --config 02-open-chain-polymer-calibration/infile/<same-config>.yaml \
  --resume-from 02-open-chain-polymer-calibration/outfile/<parent> \
  --out 02-open-chain-polymer-calibration/outfile/<new-child>
```

Same-Platform binary resume preserves the integrator RNG and continuous CCD
interval; portable XML is recovery-only and explicitly nonexact. The child
writes a newly materialized combined HDF5 plus a checkpoint-boundary/suffix
part and lineage metadata. A finalize-only child commits a fresh checkpoint and
can itself be resumed. Checkpoints currently accumulate saved-frame
history, so storage grows with trajectory length.

## 2026-08-23 diagnostic result

`G00-C0-pilot-schema2-r1` (20 blocks) and
`G00-C0-relaxation-pilot-schema2-r1` (1000 blocks, 100 ps) completed on one CPU
thread with zero detected crossings and zero bond-limit violations. Their hash
manifests verify. The longer run is a **failed scientific calibration**, not a
gate pass: `Rg` barely changed and the fitted persistence length was
`51,770 nm` rather than `50 nm`, so its apparent `tau_R≈69 blocks` reflects the
unrelaxed deterministic U initializer. Do not use that value to size or claim a
`300 tau_R` exposure. `infile/G00-C0-relaxation-pilot.yaml` is retained as a
reproducible diagnostic; the next run requires an equilibrium-like initializer
and explicit convergence/burn-in checks.

The equilibrium-like initializer is now implemented and recorded in metadata.
Three independent 2000-block WLC runs (`rep00`–`rep02`) completed with 6000
aggregate blocks, zero crossings, zero bond-limit violations, and verified
manifests. The read-only report
`analysis/G00-C0-wlc-convergence-audit-r1.json` nevertheless rejects relaxation
selection: full/half-window Q1–Q3 and Rg fits are nonstationary and disagree
between replicas, so `selected_tau_blocks=null`. A paired 100 ps dynamics test
at 10 fs and 5 fs was numerically stable, but is not long enough to claim
equilibrium timestep convergence. The double-tether relaxation audit excludes
end-to-end ACF and compares chord-relative Q1–Q3 with Rg instead.
