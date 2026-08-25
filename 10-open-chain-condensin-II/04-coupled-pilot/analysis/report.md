# Phase 3 bounded coupled-probe report

> 日期：2026-08-25  
> 结论：energy-limited one-cycle executor kernel 已通过；multi-cycle coupled pilot 与 production 尚未授权。

## 为什么修改旧方案

旧 config 会把 `(1200,1225)` 一次跳成 `(1195,1225)`，并立即施加
`r0=7 nm, k=20 kJ mol⁻¹ nm⁻²`。四个 equilibrium frames 上，完整 5-bead jump 的瞬时
能量为 `461–3419 kBT`；即使只移动一 bead，旧参数也会产生 `487–605 kBT`，不能作为
稳定的 dynamic slip-link executor。

## 定向 collision gate

用生产 FENE/WCA 参数构造两段正面相撞的独立链段，扫描 5 个角度、3 个速度、2 个 timestep，
每个 cell 20 seeds，共 600 trials。结果为 600/600 pass、0 crossing；5 fs 与 10 fs 各有
300 个零失败 trials，单侧 95% failure-probability 上界均为 `0.009936 < 0.01`。这取代了
估计需单 CPU 约 8.39 年的被动 `300 tau_R` 暴露；它是 stress test，不是 mathematical
hard-core proof。

## Energy-limited microsteps

比较 `r0=14 nm, k=1` 与 sensitivity 条件 `r0=10 nm, k=2`。每组 4 个独立 equilibrium
frames，先 capture recheck，再 10-block activation、10-block one-bead crossfade，并扫描
10–320 response blocks。两组均在预注册的两次连续倍增判据下选出
`40 response blocks/microstep`。按事先规则首选 14-nm 条件；`14 nm` 来自 condensin
mechanochemical theory 对既有实验拟合得到的 collapsed-state distance `R2`，在这里仅作为
跨体系、结构启发的 coarse-grained prior，不是 human CII slip-link equilibrium length 的
直接测量。其
cumulative componentwise-positive work 为 `0.953–4.714 kBT`，低于 `40 kBT` gate。

## 完整 100-bp cycle 与 controls

同一 OpenMM `Context` 连续执行 5 次 one-bead microstep。4/4 replicas 均到达
`(1195,1225)`，0 crossing，最大 bond `6.945 nm`，最坏单阶段正向参数功 `11.76 kBT`。
duration/index-matched 的 `active/static_bridge/passive` 矩阵共 12/12 安全通过。final virtual
anchor 均值分别为 `14.33/37.66/36.22 nm`，支持 event-aligned anchor response；loop `Rg`
组间不稳定，不作为已验证 signature。以上复用了 calibration frames，因此不是 held-out
scientific validation。

机器可读决定见 `readiness-decision-20260825-r2.json`。完整测试基线为
`253 passed, 30 subtests passed`，portability 与 manifest hash 审计均通过。

参数语境依据：《[Theory and simulations of condensin mediated loop extrusion in
DNA](https://www.nature.com/articles/s41467-021-26167-1)》，*Nature Communications*
(2021)。该文采用 `R1=40 nm, R2=14 nm`；本项目不把其 yeast/generic mechanochemical
语境直接升级为 human CII 结构事实。
