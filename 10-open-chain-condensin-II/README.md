# 10-open-chain-condensin-II —— open-chain DNA + human condensin II loop extrusion

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> 状态：**Phase 0–2 与 G00/C0 equilibrium initialization 已完成；Phase 3 的定向 collision gate、energy-limited one-cycle executor 和 matched controls 已通过。已运行 bounded coupled MD，但 multi-cycle checkpoint/resume、完整 condition matrix 与 physical time mapping 尚未完成，因此 production 未授权**（2026-08-25）。
> 完整模型、对照、验收标准与文献证据见 [`plan.md`](plan.md)。

## 要回答的问题

在一条双端 tethered 的 open-chain DNA 上，用一个动态 slip-link 表示 **human
condensin II**；规定的 1D extrusion 能否产生无数值 artifact、可在 3D/2D projection 中
观测的 loop-growth signature，并区分 one-sided、two-sided 与 mixed extrusion？

这里的 `condensin II` 是真核 SMC complex，**不是 topoisomerase II（TopoII）**。

## v0 范围

首版只建立最小、可校准的 extrusion-only 模型：

- OpenMM 负责 Brownian/Langevin polymer dynamics；
- polychrom 负责 simulation lifecycle、force wrapper 与 HDF5 输出；
- 一条 λ-DNA 尺度的 open chain，双端 tethered；
- 一个项目自有的 1D motor state machine；
- 用可更新的 OpenMM bond 把 1D motor 映射到 3D dynamic slip-link；
- one-sided、two-sided、mixed 三组独立比较。

首版**不做** TopoII strand passage、knot typing、CTD、twist/supercoiling、nucleosome、
多个 LEF、barrier 或 explicit condensin structure。先把 extrusion 本身做对，再逐层增加物理。

## 最直接的实验锚点

《[Human Condensin I and II Drive Extensive ATP-Dependent Compaction of
Nucleosome-Bound DNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC7335352/)》，
**Molecular Cell** (2020) 直接观察到 human condensin II：

- ATP-dependent DNA compaction / loop extrusion；
- 在 U-shaped、双端 biotinylated naked λ-DNA assay 中，CII 的 median (IQR)
  extrusion velocity 为 `0.105 (0.077) µm/s ≈ 535 bp/s`；
- 既有 symmetric 也有 asymmetric 事件；
- 约一半 CII 事件被分类为 two-sided（作为 mixed-mode 的候选比例，不当成固定常数，
  也不代表单分子 residence 内绝不 switching）。

yeast condensin 的 `60–200 bp/step`、`≤1500 bp/s` 等结果只作为跨体系机制先验，
不会冒充 human condensin II 参数。

## 为什么不直接复制 polychrom notebook

polychrom 的官方 [`examples/loopExtrusion`](https://github.com/open2c/polychrom/tree/master/examples/loopExtrusion)
把 1D LEF trajectory 与 3D polymer simulation 分开，这是正确架构；但其 README 明确称
代码为 **draft**，而且示例针对大规模 chromosome polymer，不是单条 λ-DNA。

因此本目录会复用 polychrom API 与设计思想，但自己实现并测试：

1. 1D condensin-II state machine；
2. dynamic bond updater；
3. U-shaped curtain proxy；
4. calibration 与 artifact checks。

## 与现有 TopoLock pipeline 的关系

这是一个相对现有项目分辨率更细、但仍属 **coarse-grained bead-spring** 的 open-chain
extrusion prototype，不是现有 `01–07` LAMMPS
stage 的直接续跑，也不是项目原定义的 Level 2（后者是 `0.2–1 kbp/bead`）：

- 现有 Level 1 代码默认 closed ring，不能原样接管 open chain；
- `passage.detect_passages(..., ring=False)` 与 `KymoKnot_linear.x` 将来可复用；
- 但 open-chain knot typing 仍缺 direct bridging / stochastic closure / minimally
  interfering closure 的项目自定三方案验收，所以 topology 不进入 v0；
- 当前不把本目录加入 `topolock.paths.STAGE_DIRS`，也不承接 Level 1 → Level 2 kernel；
  它有独立 package、CLI、config 与 output contract，但仍须先通过各 Phase gate，再决定是否
  登记为正式 stage。

## 目录与实施状态

本目录采用 phase-oriented layout，不套用现有 LAMMPS stage 的固定四件套：

```text
10-open-chain-condensin-II/
├── README.md
├── plan.md
├── environment.yml / environment.lock.yml
├── pyproject.toml
├── src/condensin_ii/                 # motor、polymer、dynamic bond、I/O 与 checkpoint
├── tests/                            # unit/integration tests
├── 01-environment-api-smoke-test/    # Phase 0
├── 02-open-chain-polymer-calibration/ # Phase 1
├── 03-motor-unit-tests/              # Phase 2
├── 04-coupled-pilot/                 # Phase 3
├── 05-human-CII-calibration/         # Phase 4
├── 06-mechanochemical-refinement/    # Phase 5
└── 07-TopoLock-coupling/             # Phase 6
```

当前 `topolock-polychrom` environment 已建立并锁定；package、Phase 0 smoke-test 入口、
polymer primitives、motor、dynamic bond、HDF5/checkpoint 与 tests 已落地。全测试基线为
`253 passed, 30 subtests passed`（2026-08-25）。最新 real-device Phase 0 `r7` 的
Reference/CPU/CUDA、fixed bond、inactive-bond null-equivalence、HDF5 与 provenance gates
全部通过。未加兼容环境的 `r6` 会因 locked NVRTC 12.9 超过 driver 560 所支持的 CUDA 12.6
而报 `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)`；`r7` 通过显式 preload 系统 NVRTC 12.6
验证，细节与二进制 hash 见 Phase 0 compatibility sidecar。这消除了 device smoke blocker，
但不等于 dependency lock 已修复，也不等于 Phase 1 scientific calibration 已通过。
Phase 2 当前 replay archive 是
`03-motor-unit-tests/outfile/mixed_rep00-schema2-r1`，240 个事件及 manifest 已逐文件校验。

Phase 1 已完成 20-block smoke 与 1000-block relaxation diagnostic。两次均为 0 crossing、
0 bond-limit violation；长 run 的最大 bond 为 `6.987 nm < 7.1 nm`。但 100 ps 后 `Rg`
仍只从 `2418.278` 变到 `2418.132 nm`，persistence-length fit 为 `51,770 nm`
（目标 `50 nm`），说明 deterministic U 初态远未达到弯曲平衡。其 `tau_R≈69 blocks`
不是可信的全链 relaxation time；归档正确保留 `production_gate_evaluated=false`。

为消除 initializer bias，现已采用 fixed-end Metropolis crankshaft sampler。最终 `4×8M`
shape audit 的 Rg、Q1–Q3 与 local tangent 全部通过预设 `Rhat≤1.01`、bulk/tail ESS `≥400`
门槛；最慢的 tangent 为 `Rhat=1.00765`、bulk/tail ESS `549.5/1225.7`。随后 `4×1 ns`
motor/slip-link-off FENE Langevin burn-in 也通过：late persistence length 为
`48.27–59.67 nm`，0 crossing、0 bond violation，所有 ensemble-drift gates 通过。先前
`200 ps` 批次因一个副本 `60.69 nm` 超出预设容差而保留为 failed audit，没有降低阈值。

## Phase 3 最新进展与下一步

被动 `300 tau_R` 暴露已由 600-trial directed collision matrix 取代：5/10 fs 两组均为
300/300 零失败，单侧 95% failure-probability 上界 `0.009936 < 0.01`。runtime 对任何 CCD
crossing 采用 fail-closed，并保留 failure frame/checkpoint/manifest。

Phase 3 选定 `r0=14 nm, k=1 kJ mol⁻¹ nm⁻²`、`10-block crossfade + 40-block response` 的
one-bead microstep。4 个完整 100-bp cycles 与 12-run matched-control matrix 均安全通过；
active final virtual anchor 均值 `14.33 nm`，static/passive 为 `37.66/36.22 nm`。loop `Rg`
尚不构成稳定 signature。下一步是 multi-cycle exact checkpoint/resume 与完整 condition
matrix；在此之前 `coupled_readiness=false`，不得启动 production parameter scan。

## 环境与常用命令

环境位于 `~/miniforge3/envs/topolock-polychrom`，无需 activate，也不要使用 system Python：

```bash
cd ~/project/topoLock-v1-26-08-10/10-open-chain-condensin-II
~/miniforge3/bin/conda run -n topolock-polychrom python -m pytest -q

# 本机完整 Phase 0；CUDA 12.6 preload 是 driver 560 的必要兼容层
env LD_PRELOAD=/usr/local/cuda-12.6/lib64/libnvrtc.so.12.6.85 \
  LD_LIBRARY_PATH=/usr/local/cuda-12.6/lib64 \
  ~/miniforge3/bin/conda run -n topolock-polychrom condensin-ii phase0-smoke \
  --out 01-environment-api-smoke-test/outfile/<run-id>

# 先 dry-run，再提交 immutable CPU calibration output
~/miniforge3/bin/conda run -n topolock-polychrom condensin-ii calibrate-polymer \
  --config 02-open-chain-polymer-calibration/infile/calibration.yaml --dry-run

# 从 checkpoint exact-resume；必须写入新的 immutable child directory
~/miniforge3/bin/conda run -n topolock-polychrom condensin-ii calibrate-polymer \
  --config 02-open-chain-polymer-calibration/infile/calibration.yaml \
  --resume-from <parent-run-or-manifest> --out <new-child-run>

# fixed-end canonical shape sampling；之后仍须运行 FENE Langevin burn-in
~/miniforge3/bin/conda run -n topolock-polychrom condensin-ii sample-equilibrium \
  --config 02-open-chain-polymer-calibration/infile/G00-C0-wlc-convergence-rep00.yaml \
  --out <new-shape-run> --moves 500000 --seed 92001 \
  --sample-every 500 --checkpoint-every 250000 --maximum-angle 0.5

# pure-Python motor replay 与 planning-only coupled safety report
~/miniforge3/bin/conda run -n topolock-polychrom condensin-ii motor-generate \
  --config 03-motor-unit-tests/infile/motor.yaml --out <new-output-dir>
~/miniforge3/bin/conda run -n topolock-polychrom condensin-ii coupled-dry-run \
  --config 04-coupled-pilot/infile/coupled_pilot.yaml
```

每个 run 目录包含 resolved config、seeds、software/platform metadata、source snapshot 与
SHA-256 manifest；输出目录存在时 CLI 拒绝覆盖。`environment.yml` 是可读声明，
`environment.lock.yml` 是 exact conda build lock；polychrom 固定为 commit
`1e9ac0f7955c1158b86c98367869ffabe2a04938`。

Phase 1 checkpoint 保存 exact binary Context（含 integrator RNG）、明确 nonexact 的 portable
State 以及 CCD/trajectory progress；resume 会先验证 config/OpenMM/Platform/hash，再创建 child。
child 必须位于 parent run 之外；finalize-only child 也会重新提交 checkpoint，可继续 resume。
combined project HDF5 与 suffix part 是权威续跑产物，polychrom raw reporter 只覆盖当前 suffix。
