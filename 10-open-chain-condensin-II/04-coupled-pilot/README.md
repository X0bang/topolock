# Phase 3: Coupled pilot

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../../README.md) 项目总览与状态｜[`AGENTS.md`](../../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

The original planning-only dry run remains available:

```bash
conda run -n topolock-polychrom condensin-ii coupled-dry-run \
  --config 04-coupled-pilot/infile/coupled_pilot.yaml
```

`script/run_dry_run.py` is the portable wrapper for the same read-only plan.

The command validates `infile/coupled_pilot.yaml`, precomputes the 1D motor,
and reports bead count, MD steps, motor updates, candidate bonds, raw
coordinate storage, and requested platform. It deliberately creates no OpenMM
`Context`, runs no MD, and marks device timing and memory as
`benchmark_required`. No production scan belongs in this phase.

All schema-v2 conditions are explicit: controls `C0/C1/C2` and active
`E1/E2/E3`. Bridge-bearing conditions require positive pre-equilibration and
stiffness-ramp intervals plus a capture-radius recheck. For the current E2
initializer, the dry-run reports an initial anchor distance of `169.182 nm`
and an immediate harmonic penalty of about `105451 kBT`; therefore
`safe_to_activate_immediately=false` and `pilot_ready_for_activation=false` are
mandatory safety gates. Do not execute those legacy YAML files as instantaneous
bond jumps.

The revised bounded protocol is documented in `analysis/report.md` and
`analysis/readiness-decision-20260825-r2.json`. Directed collision stress
(`600/600`, 0 crossing) replaces the infeasible passive `300 tau_R` gate.
Energy-limited one-bead crossfades select `r0=14 nm`, `k=1 kJ mol-1 nm-2`, and
`40 response blocks/microstep`. Four independent complete 100-bp cycles and a
12-run active/static/passive matched-control matrix pass all numerical gates.

This is real, bounded coupled MD and validates the one-cycle executor kernel.
It is not a multi-cycle extrusion experiment or production kinetics:
multi-cycle exact checkpoint/resume, the full condition matrix, held-out
validation, and physical time mapping remain pending. `coupled_readiness` is
therefore still false.
