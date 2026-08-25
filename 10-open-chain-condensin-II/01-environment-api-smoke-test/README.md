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

The current real-device archive is `phase0-20260824-r7`; every gate passes and
`phase3_cuda_authorized=true`. The preceding non-overwriting `r6` is the useful
failure control: the locked environment supplies `cuda-nvrtc 12.9.86`, whereas
driver `560.35.03` supports PTX through CUDA 12.6, so an unqualified launch
fails with `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)`. Preloading the installed
CUDA 12.6 NVRTC resolves the mismatch without changing the environment:

```bash
env LD_PRELOAD=/usr/local/cuda-12.6/lib64/libnvrtc.so.12.6.85 \
  LD_LIBRARY_PATH=/usr/local/cuda-12.6/lib64 \
  conda run -n topolock-polychrom condensin-ii phase0-smoke \
  --out 01-environment-api-smoke-test/outfile/<run-id>
```

Use the same explicit preload for any CUDA pilot on this host until the lock is
rebuilt against CUDA 12.6. Both `r6` and `r7` retain source snapshots and full
exceptions/provenance; do not relabel the preload workaround as a dependency
lock fix.
