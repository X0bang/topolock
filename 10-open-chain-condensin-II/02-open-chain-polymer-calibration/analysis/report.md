# Phase 1 Polymer Equilibration and Numerical-Safety Report

> 日期：2026-08-25  
> 范围：G00/C0、48.5 kbp、20 bp/bead、双端 tether、motor/slip-link off  
> 当前结论：equilibrium initialization gate 与 targeted collision replacement 已通过；bounded Phase 3 one-cycle probes 已运行，production 尚未授权。

## 问题诊断

原先从 deterministic U shape 直接做 Langevin relaxation。100 ps 后 `Rg` 几乎不变，
persistence fit 却为 `51,770 nm`（目标 `50 nm`）；3×2000-block WLC runs 的
Q1–Q3/Rg 跨窗口和跨 replica 也未收敛。因此问题不是“再猜一个稍长时间”即可解决，
而是全链初态偏置与物理 relaxation time 混在了一起。

解决方案把两件事分开：先用 fixed-end Metropolis crankshaft moves 采样 fixed-bond
bending+WCA canonical shape ensemble，再用短 Langevin stage 恢复 FENE radial bond
fluctuations。Monte Carlo moves 不代表物理时间，也不计入 no-crossing exposure。

## 实现与验收

`condensin-ii sample-equilibrium` 保持两个 tether 和全部 bond length 精确不变；proposal
角度对称，accept/reject 使用与 OpenMM Reference 数值一致的 bending+WCA energy。
checkpoint 保存 float64 coordinates、累计能量和 NumPy RNG state；续跑写新 child，父目录
只读。proposal implementation 标识为
`fixed_end_uniform_span_crankshaft_v1`，旧输出明确标为 legacy implicit v1。
rep05–07 的实际 partial-parent resume 也已核验：各 child 前 3500 samples 与 1.75M parent
checkpoint 在 HDF5 float32 contract 下逐位一致，且 lineage manifest hash 非空。

每个 observable 独立采用 Chodera retained-ESS maximization 选择 burn-in，然后在所有
replicas 使用共同起点。硬门槛预先固定为：至少 4 条独立链、acceptance `[0.15,0.85]`、
累计能量误差 `≤1e-6 kJ/mol`、rank-normalized folded split-Rhat `≤1.01`、bulk/tail ESS
均 `≥400`。Rg、chord-relative Q1–Q3、mean adjacent tangent dot 必须全部通过。

## 已落盘的形状采样证据

| 批次 | 结论 | 最慢 observable |
|---|---|---|
| 4×50k | insufficient | tangent `Rhat=2.622`, bulk ESS `4.9` |
| 4×500k | insufficient | tangent `Rhat=1.521`, bulk ESS `9.3` |
| 4×3.5M | insufficient | tangent `Rhat=1.0322`, bulk/tail ESS `250.3/538.7` |
| 8×3.5M | insufficient | tangent `Rhat=1.0243`, bulk/tail ESS `473.3/789.3` |
| 4×8M | **pass** | tangent `Rhat=1.00765`, bulk/tail ESS `549.5/1225.7` |

3.5M 时 Rg 与 Q1–Q3 已强通过；唯一不足是 local tangent mixing。其 post-burn-in
pooled mean 为 `0.864829`，与自由 discrete-WLC 解析参考
`coth(lp/b)-b/lp=0.864001` 相差 0.10%。这支持 Hamiltonian/采样正确性，但不能替代
multi-chain Rhat/ESS gate。能量 tracking 误差为 `1e-10–7e-9 kJ/mol`，acceptance
约 `0.618–0.620`。

增加到 8 条独立 3.5M chains 后，tangent ESS 已越过阈值，但 split-Rhat 仍为
`1.0243`。这把两个 failure mode 分开：replica/sample count 已足够，单链 mixing length
仍不足；门控 workflow 因此没有从该批次启动 Langevin burn-in。

把四条 chain 统一延长到 8M moves 后，没有调整任何门槛，local tangent 与全部 global
observables 同时通过。Q1/Q2/Q3/Rg 的 split-Rhat 分别为
`1.00035/1.00044/1.00018/1.00085`；对应 bulk ESS 均高于 `7500`。tangent pooled mean
`0.864766` 与解析 sanity reference 一致。

## FENE Langevin burn-in

第一批 `4×200 ps` 审计保留为 `insufficient`：replica 002 的 late persistence length
`60.69 nm` 略超预设 `50±20% nm`，其余 gate 均通过。没有因接近边界而降低阈值。

预先统一延长的 `4×1 ns` 批次正式通过。四个 late persistence length 为
`50.35/48.27/55.91/59.67 nm`；总计 0 crossing、0 bond violation，最大 bond
`6.967 nm < 7.1 nm`。Q1–Q3/Rg relative ensemble drift 最大为 `0.422%`，mean tangent
absolute drift 为 `0.00175`。正式 `r2` 保持原 replica seeds，四条轨迹的前 101 frames
均与 200 ps parent 逐位一致。因此 G00/C0 的 canonical shape + FENE radial equilibration
已验收，但 Monte Carlo moves 不代表物理时间。

## Numerical-safety gate

第一次 stress (`r1`) 暴露 polychrom `init_velocities()` 未传 OpenMM `randomSeed`；不同
Context 因此从 `osrngseed()` 取得不同初速度。项目 constructor 现以 integrator seed
domain-separate 出确定性 nonzero velocity seed，并记录 metadata；integrator seed 0 也已在
schema/API 边界拒绝。

修复后的正式 `r4` report 通过：synthetic transverse/coplanar positives 被检出，near miss
被拒绝，time reversal 与 detector cadence halving 一致；coarse 与 half-cadence 的 101 个
共同 frames 坐标逐位相同，三臂均为 0 crossing/0 bond violation。10 fs 对 5 fs 的 Rg/Q1–Q3
差异低于 0.03%，mean tangent absolute difference `0.00303`，mean bond relative difference
`6.79e-6`，persistence relative difference `1.72%`。

## Targeted collision replacement 与剩余 production 条件

`300 tau_R` feasibility report 只给量级估算，不把 Rouse estimate 冒充 fitted WLC
relaxation time。在 gamma `0.01/ps`、10 fs 下，估算为 `3.68e8` steps/tau、
`1.10e11` steps/300 tau；按实测 CPU `417 steps/s` 约需 8.39 年。更重要的是，WLC 在
tether/finite-extensibility 条件下不应盲用简单 Rouse time。因此
原 gate 因此不再作为 brute-force production blocker。替代的 directed collision matrix
覆盖 5 个角度、3 个冲击速度、5/10 fs、每 cell 20 seeds，共 600 trials；两种 timestep
各 300/300 零失败，单侧 95% failure-probability 上界均为 `0.009936 < 0.01`。该 stress
test 与 runtime fail-closed policy 共同构成可计算的数值拓扑安全门槛，但不宣称 mathematical
hard-core proof。

Phase 0 real-device `r7` 已在系统 NVRTC 12.6 preload 下通过；无 preload 的 `r6` 因 locked
NVRTC 12.9 与 driver 560 不兼容而返回 `CUDA_ERROR_UNSUPPORTED_PTX_VERSION`。这消除了
device smoke blocker，但 dependency lock 仍待重建。Phase 3 已验证 pre-equilibration、
capture recheck、stiffness ramp 与 5 个 one-bead crossfades 的 bounded one-cycle kernel；
完整 100-bp cycle 为 4/4 pass、0 crossing。multi-cycle exact checkpoint/resume、完整
condition matrix 与 physical time mapping 仍未完成，因此不启动 production。

## 方法依据

- 《[A Simple Method for Automated Equilibration Detection in Molecular Simulations](https://pmc.ncbi.nlm.nih.gov/articles/PMC4945107/)》，*Journal of Chemical Theory and Computation* (2016)：以 retained effective samples 最大化选择 burn-in。
- 《[Rank-normalization, folding, and localization: An improved R-hat for assessing convergence of MCMC](https://doi.org/10.1214/20-BA1221)》，*Bayesian Analysis* (2021)：rank/folded split-Rhat 与 bulk/tail ESS。
- 《[Efficient chain moves for Monte Carlo simulations of a wormlike DNA model: excluded volume, supercoils, site juxtapositions, knots, and comparisons with random-flight and lattice models](https://pubmed.ncbi.nlm.nih.gov/18412482/)》，*The Journal of Chemical Physics* (2008)：WLC Monte Carlo chain moves与 autocorrelation-based efficiency assessment。
- 《[Analytical Calculation of the Relaxation Dynamics of Partially Stretched Flexible Chain Molecules: Necessity of a Wormlike Chain Description](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.82.1843)》，*Physical Review Letters* (1999)：WLC relaxation spectrum 对简单 Rouse relaxation 的显著修正。

## 权威产物

- `G00-C0-shape-mcmc-audit-8m-r1.json`：正式 4-chain shape gate；
- `G00-C0-shape-mcmc-audit-3p5m-8rep-r1.json`：8-chain length diagnosis；
- `G00-C0-staged-equilibration-audit-8m-1ns-r2.json`：正式 FENE burn-in gate；
- `G00-C0-numerical-stress-audit-200ps-r4.json`：正式 numerical stress gate；
- `G00-C0-300tau-feasibility-r1.json`：300τ 量级与不可行性边界；
- `../outfile/G00-C0-directed-collision-matrix-600-r1/`：targeted collision replacement；
- `../../04-coupled-pilot/analysis/readiness-decision-20260825-r2.json`：最新 coupled readiness 决策；
- `../../01-environment-api-smoke-test/analysis/phase0-20260824-r7-nvrtc-compatibility.json`：CUDA compatibility sidecar。

所有正式 audit 均记录 analysis code dependency SHA-256 与输入 run manifest SHA-256。
