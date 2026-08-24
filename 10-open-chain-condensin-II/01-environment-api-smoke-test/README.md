# Phase 0: Environment and API smoke tests

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../../README.md) 项目总览与状态｜[`AGENTS.md`](../../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

This phase locks OpenMM and polychrom provenance, then verifies real Reference,
CPU, and CUDA contexts, fixed-index bond updates, and both project and polychrom
HDF5 round trips. Runs are written beneath `outfile/` and are never overwritten.

```bash
conda run -n topolock-polychrom condensin-ii phase0-smoke \
  --out 01-environment-api-smoke-test/outfile/<run-id>
```

The Reference and CPU checks are mandatory. A CUDA failure is preserved with
its complete exception and must be resolved before a coupled GPU pilot.

The current `phase0-20260823-r5` archive passed its software gate: Reference and
CPU contexts, fixed-index bond updates without Context rebuild, inactive-bond
nonbonded null-equivalence, project/polychrom HDF5 round trips, exact polychrom
commit and environment hashes. Its CUDA check returned `CUDA_ERROR_NO_DEVICE
(100)` because this sandbox does not expose the host GPU. Consequently
`phase0_gate=fail` and `phase3_cuda_authorized=false`. Treat this as **CUDA
unverified**, not as evidence of a broken host driver; a real-device Context
still gates Phase 3. The archive also contains a source snapshot.
