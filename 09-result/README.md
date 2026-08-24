# 09-result —— 新版最终图表、结论矩阵与路线交付

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **主路线**：01/03 + **04 ✅** → 10 phase-gated extrusion → 05a/05b geometry →
> 08 symmetric-rule integration → 06 mechanism matrix → **`09`**；07 H2 只在系统性残差满足门槛时加入。

**状态：尚未开始。** 本目录只收定稿图、结论文字、数据/模型版本和每张图的 provenance。
原始轨迹、逐帧特征和事件流留在各步骤自己的 `outfile/`，不复制到这里。

## 路线状态

| 模块 | 当前地位 |
|---|---|
| 03 density response | 已有 symmetric-rule Level-1 基底 |
| 04 CTD | ✅ **已完成**；implicit/explicit 两条线、正式报告与 matched-release pilot 均已有记录 |
| 10 dynamic extrusion | 🚧 environment/核心软件/Phase 0 CPU/software sub-gates/Phase 2 tests 已完成；完整 Phase 0 待 CUDA，Phase 1 calibration 与 coupled simulation 待验收 |
| 05 geometry | 05a 静态受控基底 + 05b 动态 extrusion 构象接口，待实施 |
| 08 integration | local `nu_pass` + explicit global topology，待实施 |
| 06 mutants | 三机制因子组合，待 04+10+05+08 |
| 07 H2 | 条件分支；只有 symmetric baseline 出现可重复系统性残差才启动 |

本路线不再包含 active ΔLk 注入，也不再用 H3/H4 作为当前结论分类。扭转/超螺旋若未来重启，
必须作为新的独立研究问题重新立项，不能回填到这套图表中。

## 计划图表

| 图 | 核心内容 | 最低可发表条件 |
|---|---|---|
| F1 · Level-1 density response | 03 的 `rho → nu_pass/B_topo/reference rates` | 无-topo 对照、burn-in/persistence 敏感性、CI |
| F2 · CTD response | 04 explicit/implicit 的 compaction、durable endpoint、matched release | 明确两条模型边界；不把 generic binder 数映射成 pM |
| F3 · extrusion validation | 10 的 one-/two-sided/mixed、active/frozen/off、3D/2D loop growth | 通过其 Phase gate、crossing audit 与 time-mapping 限定 |
| F4 · geometry response | 05a 静态匹配几何 + 05b 动态 motor exposure windows | `rho,N_c` 匹配；静态大环明确标作 geometry control |
| F5 · integrated hazard/topology | 10 → geometry → `nu_pass` → explicit global topology | 不使用 `k_knot(v_LE)`；open chain 三 closure gate 通过后才画 topology |
| F6 · mutant mechanism matrix | WT+WT、WT+cat-dead、WT+ΔCTD、EQ+WT | extrusion/passage/CTD 开关可追溯；不用 `sphere_radius` 命名主组 |
| F7 · constant-force prediction | force 对 loop geometry、`nu_pass`、durable locking 的影响 | constant force，不用固定端点距离代替；匹配 geometry controls |
| F8 · protease/removal prediction | 同一 pre-release state 分叉后的 compaction release 与 topology retention | removal/retain matched starts；区分几何消散和拓扑残留 |
| F9 · conditional H2 | symmetric residual、H2 improvement、`1/80` self-check | 仅在 07 启动门槛全部通过时存在；否则明确写“未启动” |

## 结论矩阵

最终报告按“问题—证据—允许结论—禁止越界”组织：

| 问题 | 主要证据 | 允许结论 | 禁止越界 |
|---|---|---|---|
| density 是否提高局部 passage exposure？ | 03 + 08 replay | Level-1 symmetric baseline 的趋势与范围 | 直接外推实验秒或 open-chain knot probability |
| CTD 是否促进压实/维持？ | 04 两线 + matched release | CTD response 与模型线边界内的因果证据 | 把 `N_bridge/N_prot` 当实验浓度标定 |
| active extrusion 是否产生特殊 geometry？ | 10 + 05b | motor mode 对 `rho,N_c,alpha,theta_G`/loop geometry 的影响 | 用静态 “condensin ring” 代表 motor |
| local geometry 如何改变 passage hazard？ | 05a/05b + 08 | `nu_pass(X)` 与 uncertainty/domain | 直接写 `k_knot(v_LE)` |
| 四组突变体为何分离？ | 06 factor matrix | extrusion、passage、CTD 对 geometry 与 locking 的可分贡献 | 用 `sphere_radius`/`topo_rate` 代理 EQ/ΔCTD |
| H2 是否必要？ | 07 conditional test | symmetric baseline 之外的 held-out improvement | 用 `1/80` 卡 H1 或把 H2 当默认解释 |
| 外力与去蛋白后会怎样？ | F7/F8 matched protocols | constant-force 趋势与 geometry/topology 分离预测 | 固定伸长冒充恒力；几何残留冒充拓扑锁 |

## 与实验直接对照的更新

| 实验读出 | 新路线中的对应物 | 当前状态 |
|---|---|---|
| lump-vs-loop / symmetric-asymmetric extrusion | 10 的 1D ground truth + 3D/2D synthetic imaging | 待 10 phase gate 实施 |
| WT vs EQ 抗蛋白酶差异 | 06 active vs frozen motor，经 08 显式 topology 与 removal protocol | 待 10/05/08/06；不再依赖 ΔLk |
| catalytic-dead：能凝聚、不能锁 | 06 passage-off，motor/CTD 保持 active | 待集成；04 已提供“催化不影响成团”的 Level-1 证据 |
| ΔCTD | 06 bridge off / short residence，由 `ctd_k_off` 与 bridge strength/number 定义 | 04 参数边界已具备，待动态集成 |
| 打结概率随外力下降 | F7 constant-force scan | 待实施；固定 endpoint geometry 不能替代 |
| 去蛋白后结残留 | F8 matched protease/removal branches | 04 有 geometry-release pilot；open-chain topology claim 仍待三 closure gate |

## 每张图必须携带

1. **出处**：stage、config、batch、seed、git commit、模型/分析版本与 dirty state。
2. **统计口径**：副本数、独立单位、置信区间、burn-in、persistence、right censoring 与 held-out split。
3. **模型边界**：Level-1/动态 open chain、implicit/explicit CTD、proxy/control、species evidence level。
4. **topology 审计**：ring 的判型交叉验证；open chain 的三 closure 一致率与歧义率。
5. **单位与 protocol**：dimensionless/physical time、constant force、sampling cadence、release 操作。

若 open-chain topology gate 未通过，F5/F6/F8 中涉及 topology 的 panel 必须标为 unavailable，
只保留 extrusion、geometry 与 candidate hazard；不能用 2D loop、`P_create` reference 或
protease-like geometry persistence 填补缺失的 topology claim。

10 以 human condensin II 为直接实验锚点；将其 motor response 用于 condensin I WT/EQ 时，图注和
结论必须显式报告 species/complex transfer uncertainty，不能把转移后的参数称为 condensin I 标定值。

## 交付顺序

1. 冻结并引用 03/04 已有结果；
2. 10 按 Phase 0–2 建立环境、polymer 与 motor tests，再经批准进入 coupled pilot/后续 gate；
3. 并行完成 05a，10 合格后完成 05b；
4. 08 冻结 symmetric-rule integration contract 与 held-out validation；
5. 06 运行四组机制矩阵，并追加 constant-force、protease/removal predictions；
6. 审计是否满足 07 residual gate：满足才运行 H2，不满足则以“symmetric model 无需 H2”或
   “证据不足”如实收束；
7. 09 只接收上述冻结产物，形成图表、结论矩阵与可复现索引。
