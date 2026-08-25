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

## Staged equilibrium workflow

Direct Langevin relaxation is not used to erase whole-chain initializer bias.
The fixed-end crankshaft sampler applies a symmetric Metropolis rule to the
fixed-bond bending+WCA Hamiltonian; a short accelerated Langevin stage then
restores the production FENE bond fluctuations:

```bash
conda run -n topolock-polychrom condensin-ii sample-equilibrium \
  --config 02-open-chain-polymer-calibration/infile/G00-C0-wlc-convergence-rep00.yaml \
  --out 02-open-chain-polymer-calibration/outfile/<new-shape-run> \
  --moves 500000 --seed 92001 --sample-every 500 \
  --checkpoint-every 250000 --maximum-angle 0.5

conda run -n topolock-polychrom condensin-ii calibrate-polymer \
  --config 02-open-chain-polymer-calibration/infile/G00-C0-shape-burnin-rep00.yaml \
  --initial-shape-run 02-open-chain-polymer-calibration/outfile/<complete-shape-run> \
  --out 02-open-chain-polymer-calibration/outfile/<new-burnin-run>
```

`sample-equilibrium` has generation-specific hash checkpoints and exact
NumPy-RNG/float64 resume. The parent is never modified. Its canonical claim is
limited to fixed-bond shape degrees; it deliberately reports
`full_fene_equilibrium_claim=false`.

The read-only `analysis/shape_sampler_audit.py` requires four independent
replicas and applies Chodera burn-in selection plus rank-normalized split-Rhat,
bulk ESS, and tail ESS to Rg, Q1–Q3, and local tangent correlation. The 50k and
500k batches are archived failed gates. With per-observable burn-in, the 500k
global Rg/Q1–Q3 checks pass, but local tangent remains nonconverged. At 3.5M
moves per chain, every global observable passes strongly; tangent improves to
`Rhat=1.0322`, bulk ESS `250.3`, and tail ESS `538.7`, but still correctly
fails the fixed `1.01/400/400` gate. Its pooled post-burn-in tangent mean
`0.864829` is within 0.10% of the free discrete-WLC analytic reference
`coth(lp/b)-b/lp=0.864001`; this is a sanity check, not a replacement for the
multi-chain gate. `analysis/numerical_stress_audit.py` separately
handles injected-crossing sensitivity, detector-cadence halving, and timestep
halving; it never evaluates the `300 tau_R` Poisson exposure gate.

The first stress attempt (`r1`) exposed an unseeded initial-velocity stream in
polychrom: `init_velocities()` omitted OpenMM's `randomSeed`. The project-owned
constructor now sets a deterministic, domain-separated velocity seed and
records it in metadata. The current non-overwriting `r4` stress report passes: all
three arms have zero crossings and bond violations, coarse versus half-cadence
coordinates match bitwise at all 101 shared frames, and 10 fs versus 5 fs
changes the fitted persistence length by 1.72%.

All formal audits record the analysis script and project-owned dependency
SHA-256 values plus each input manifest hash. Shape checkpoints also identify
the proposal implementation as `fixed_end_uniform_span_crankshaft_v1`; legacy
outputs from the same implementation are explicitly marked rather than
silently treated as versionless.

## 2026-08-25 gate result

The final `4×8M` shape audit passes every predeclared gate. The slowest
observable, mean adjacent tangent dot, has split-Rhat `1.00765`, bulk ESS
`549.5`, and tail ESS `1225.7`; Rg and Q1–Q3 pass more strongly. A first
`4×200 ps` FENE burn-in remained insufficient because one replica's late
persistence length was `60.69 nm`, just outside the fixed `50±20% nm` bound.
That report is retained unchanged.

A uniformly extended, independent `4×1 ns` batch passes without relaxing the
criteria: late persistence lengths are `50.35`, `48.27`, `55.91`, and
`59.67 nm`; all runs have zero crossings and zero bond-limit violations, and
all Q1–Q3/Rg/tangent ensemble-drift checks pass. This validates G00/C0
equilibrium initialization only. The staged report explicitly retains
`relaxation_time_selected=false`, `no_crossing_300_tau_gate_evaluated=false`,
and `coupled_readiness=false`.

The authoritative `r2` batch preserves the original per-replica integrator
seeds; each first-200-ps prefix (101 saved frames) is bitwise identical to the
archived 200-ps run. A prior 1-ns `r1` batch with a different documented seed
series is non-authoritative and retained only as an immutable diagnostic.
