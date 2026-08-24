# 05 构象控制与动态特征桥接计划

> 状态日期：2026-08-23。05a implementation、tests、smoke、resume/replay 与 bounded CPU pilot 已完成；05b schema/reader/adapter/synthetic tests 已完成。real-data gate 仍关闭，因为步骤 10 尚无同一 run 内严格对齐的 coupled polymer/LEF trajectory。

## Mandatory reading

开始实现、运行或解释本步骤前，必须完整阅读以下五份根文档；它们分别定义仓库导航、项目约束、协作边界、科学规格和命名规则，不能互相替代。

1. [`../README.md`](../README.md)
2. [`../AGENTS.md`](../AGENTS.md)
3. [`../CLAUDE.md`](../CLAUDE.md)
4. [`../TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md)
5. [`../目录与命名约定.md`](../目录与命名约定.md)

随后阅读 [`../docs/07-与设计文档的出入.md`](../docs/07-与设计文档的出入.md)、[`../docs/08-下一步.md`](../docs/08-下一步.md)、03/04 正式报告，以及步骤 10 的 README、plan、Phase README 和实际 `outfile/`。不得从旧 conversation 或状态文字推断产物。

## 目标与科学边界

05 回答“在完全相同的 symmetric soft-core passage rule 下，受控局部几何如何改变 local passage hazard”。05a 比较静态几何；05b 把同一 feature contract 应用于未来的 active-extrusion coupled frames。输出只包含 local `nu_pass`、exposure 与 uncertainty；不输出 knot type、`P_create/P_remove`、`k_knot(v_LE)`，也不把 2D loop signature 称为 topology。

禁止把 `alpha`、`theta_G`、chirality 或 density 放入 topo placement、接受率或 soft-core 势。所有 05a topo-on run 使用 uniform `static` placement：loc 在构型干预前由 seed 均匀抽取，之后固定，以便 exposure 落在预注册 gate。topo-off run 沿同一 detector 路径运行，但全链保持 hard-core；其验收是 `n_pass=0`。

## 05a：static controlled geometry

### 干预族

| family | 唯一主要干预 | 解释边界 |
|---|---|---|
| `random_globule` | confinement 中自由线团 | reference，不施加局部 restraint |
| `static_loop` | distant segments 的平行三点 contact restraint | constrained loop/slip-link proxy，不是 motor |
| `local_bend` | gate window 的 angle restraint | 只操纵 `theta_G` |
| `forced_crossing` | 近接、投影正交的 G/T segments | eligible juxtaposition，不以自交初态启动 |
| `mirrored_crossing` | crossing restraint 的反射/chiral control | parity QC，不是 H2 chirality preference |

初始化使用 `topolock.build_ring.build_plain_ring` 生成构造上为 unknot、无自交的 ring。每个 matched block 共享 base seed；gate loc 在任何 geometry outcome 之前固定。partner segment 从 base 初态中按 deterministic nearest-nonlocal rule 选择。05-local LAMMPS overlay 用 `fix restrain` 维持 geometry；bead IDs、target、`K`、mirror transform 与 overlay SHA256 全部归档。resume 时显式重建 fix，因为 LAMMPS binary restart 不保存 `fix restrain`。

### 预注册 feature 定义

冻结 contract 为 `topolock.conformation_features/v1`：

- `rho`：半径 7.5 nm 球内的 contour-length density，单位 `nm^-2`；不是 raw bead count。
- `N_c`：距离小于 3.75 nm、contour separation 至少 73 bp 的 unique nonlocal contacts。
- `alpha`：deterministic selected T contact 与 G tangent 的 acute angle，`acos(abs(dot))`，范围 `[0, pi/2]`；signed chirality 单列。
- `theta_G`：固定 43.8 bp half-window 上的 gate bend angle，单位 rad。
- `contour_separation`：G/T anchor 的最短 contour separation，单位 bp。
- `R_g`：全链 radius of gyration，单位 nm，仅作 global diagnostic。
- `constraint_energy`：归档 restraint 在当前 frame 上的总能量，单位 `kBT`。
- `exposure_time`：burn-in 后 at-risk MD steps；主 rate 单位为 events/MD step。

所有 geometry、feature 和 matching 决策先于 passage outcome。`features_v1.tsv` 保存逐 exposure window 特征；`hazard_v1.tsv` 保存按 independent run 聚合的 counts/rate。零事件是合法值，并给 one-sided 95% Poisson upper bound `2.996/T`。

### 统计与 matched controls

主估计为 `sum(n_pass)/sum(exposure_steps)`，同时报告 raw (`debounce=0`) 和预注册 reciprocal-recrossing sensitivity (`debounce=1000 steps`)。uncertainty 同时报 exact Poisson interval与按 replica/block cluster bootstrap。不得删除 zero-event replicas或对非零 run rate 求平均。

matched analysis 以 `block_id` 配对，对 outcome-blind 的 `rho/N_c/alpha/theta_G/contour separation/R_g` 做 tolerance audit；不在 common support 的 pair 仍保留但标记 `match_pass=false`。mirror contrast 单独报告 paired difference/rate ratio。bounded pilot 用于验证 rate scale、artifact 和 variance；若每组事件不足约 20，只报告 sparse CI/upper bound，不升级为机制结论。

### 运行矩阵

- smoke：5 topo-on + 5 topo-off，小链、短 exposure，用于端到端 artifact 检查。
- bounded pilot：5 families × 4 topo-on matched blocks，加每 family 1 个 topo-off；forced/mirror 各加一个 `passage_every=5` sensitivity run。
- 一个 smoke worker 在 checkpoint 后受控中断并以同一 archived config `--resume`，验证 part merge、event/exposure 去重及 restraint replay。
- concurrency 上限 24；每 run 单核。启动前检查 GPU、内存、磁盘和 load，并把快照写入 batch manifest。

## 05b：dynamic coupled adapter

### 当前 real-data gate

2026-08-23 实盘审计显示：`../10-open-chain-condensin-II/04-coupled-pilot/` 无 `outfile/`，CLI 只有 `coupled-dry-run`。Phase 1 只有 polymer HDF5，Phase 2 只有独立 motor HDF5/events，config hash 不同；禁止跨目录拼接。05b 因此只完成 schema、reader、adapter、synthetic tests 和 dry-run gate report。

real extraction 必须在单一 immutable run 中同时存在 resolved config、metadata、manifest、`polymer_trajectory.h5`、`lef_trajectory.h5`、motor events 和 checkpoint lineage，并满足：

1. metadata、HDF5 与 resolved config 的 SHA256 完全一致；
2. polymer/LEF `md_block` 严格递增，event IDs 连续且可 replay；
3. frame 只能 exact/causal join 到已提交 LEF state，不插值、不 nearest-neighbor；
4. resume boundary 重复记录只有在 state/coordinates identical 时才去重，否则 hard fail；
5. `configured_motor_mode` 与每次实际 `selected_motor_mode`、left/right intake 全保留；
6. `constant_force`、`fixed_separation`、`curtain` 和 `none` 分开编码；
7. `production_gate_evaluated=true`，且 physical-time mapping 未通过时只写 `simulation_block`。

统一最小列为：`time, motor_mode, motor_speed, left, right, loop_length, force_condition, rho, N_c, alpha, theta_G, loop_geometry, source_frame, seed, config_hash, provenance`。contract 另保留 units、source kind、realized motor mode、left/right intake、resume segment、feature definition IDs 和 out-of-domain flag。

## 工程与 provenance

- 所有路径从脚本位置或 `topolock.paths` 推导；`TOPOLOCK_OUT` override 必须生效。
- batch 在启动 worker 前原子写入 archived config、canonical resolved hash、resource snapshot 和 pending manifest。
- fresh run 拒绝非空目录；per-run `flock` 拒绝 duplicate dispatcher。
- worker 日志按 `worker.partN.log` 保存，不覆盖历史。
- checkpoint watcher 给 shared restart 补 SHA256 sidecar；resume 先验证 checkpoint、overlay、geometry 与 resolved config hash。
- part readers 以 `# start_step` 切弃 abandoned branch；不能拿稀疏 event 的第一行当 boundary。
- shared `driver.py` 的 Langevin RNG 不在 restart 中，因此 resume 不宣称 stochastic trajectory bitwise identical；验收是坐标/types/step lineage、无重复 exposure 和约束重建。

## 验收清单

结束前必须运行并记录：

1. 05 local unit/synthetic tests；
2. strict config validation；
3. 05a dry-run 与 05b gate dry-run；
4. smoke artifact report；
5. checkpoint/resume/replay test；
6. bounded pilot、feature extraction、hazard 与 matched-control analysis；
7. `git diff --check`；
8. `bash tools/check_portability.sh`；
9. Markdown local-link audit；
10. 独立 science review 与 engineering review，修复全部 P0/P1。

## 完成边界与交接

供 08 消费的 frozen interface 是 versioned TSV/JSON contract 和 05a pilot hazard，不是已拟合的 topology kernel。05b real extraction 继续保持 blocked，直到步骤 10 产生通过上述 gate 的 coupled archive。唯一下一优先任务将在最终 README 中按真实运行状态指定。

## 执行记录与最终状态

| item | status | evidence |
|---|---|---|
| five-family 05a implementation | completed | `script/run_05a.py`, `script/geometry.py` |
| local/synthetic tests | completed | 12 tests passed，含 canonical config-hash tamper rejection 与 LAMMPS dihedral-energy regression |
| config validation 与 dry-run | completed | smoke/pilot configs 均 strict validation；pilot matrix 27 runs |
| smoke | completed | `outfile/smoke-v2/`: 12/12 PASS，topo-off 0 |
| checkpoint/resume/replay | completed | `outfile/resume-smoke-v2/`: step 50,000 resume，2 parts，artifact PASS |
| bounded pilot | completed | `outfile/pilot-v1/`: 27/27 PASS，seed `505000–505003` |
| same-seed cadence audit | completed | `outfile/cadence-paired-v1/`: 2/2 PASS |
| matched geometry inference | blocked at inference gate | common-support coverage 6/16；不得解释为独立 geometry effect |
| 05b reader/adapter | completed | strict schema、synthetic fixtures、tests 与 gate scan |
| 05b real extraction | blocked | 10 尚无合格同-run coupled archive |
| global knot mapping | not started by design | 05 禁止直接拟合 global knot outcome |

正式结果和运行命令见 [`outfile/report.md`](outfile/report.md)。当前无 05 worker 仍在运行。下一步唯一优先任务是监测 10 的 coupled-data gate；gate 开放后用已冻结的 reader 做 real 05b extraction，再交给 08 做 common-support audit。
