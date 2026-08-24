# 07-H2-rule —— 条件性几何选择 passage rule（假说 H2）

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **路线地位**：[`10`](../10-open-chain-condensin-II/) +
> [`05`](../05-exp3-conformation/) + [`08`](../08-analysis/) 的 **symmetric-rule 集成模型**
> 先完成，再由 [`06`](../06-exp4-mutants/) 完成 mutant、constant-force 与 protein-removal
> held-out validation；只有这些验证仍留下可重复、系统性残差后才启动 **`07`**。

**状态：保留 H2，但推迟。** H2 检验 TopoII 是否对 hooked juxtaposition 的 crossing angle、
局部弯折或手性具有额外选择性。它不是 H1 的替代，也不是当前路线的默认下一步。

## 为什么必须后置

10 的 dynamic extrusion 本身会改变 `rho(t)`、`N_c(t)`、`alpha(t)`、`theta_G(t)` 和
loop/slip-link geometry；05 会测出这些几何变量在 symmetric rule 下对 local passage hazard
的影响；08 再显式执行 passage 并追踪全局 topology。在这条基线出现之前，直接加入 H2 会把
“condensin 产生了特殊几何”与“TopoII 偏爱特殊几何”混成一个不可识别参数。

因此，03/04 的正负结果、单个构型的偏差、或实验与模型的某个比例不一致，都不能单独启动 H2。

## 启动门槛

以下条件必须**同时满足**：

1. **10 extrusion gate**：active、frozen/zero-speed、bridge-only、motor-off 对照通过；motor log
   与 3D/2D response 对齐；crossing artifact audit 合格。
2. **05 geometry gate**：05a/05b 使用统一 schema 输出 `rho, N_c, alpha, theta_G` 与
   loop/slip-link geometry；静态和动态构象均有匹配对照与重复。
3. **08 integration gate**：symmetric-rule local hazard 已冻结，passage 后果由显式 global
   topology tracking 得到，不使用 `k_knot(v_LE)` 或直接的 `P_create` lookup 驱动状态。
4. **06 prospective-validation gate**：四组机制矩阵、matched constant-force scan 与
   protein-removal/release protocol 已完成，参数未针对这些 held-out endpoints 重新拟合。
5. **残差可重复**：预先定义的实验终点在独立 validation replicas、多个 seed 和合理分析窗口下
   同方向偏离；置信区间不能被零效应或 symmetric baseline 覆盖。
6. **残差具系统性**：偏差随 `alpha`、`theta_G`、hooked geometry 或手性呈一致结构，且不能由
   density、contact exposure、CTD、motor mode、force condition、closure choice 或 sampling
   cadence 解释。
7. **模型冻结**：10/05/08/06 的 baseline 参数与 held-out validation protocol 在开启 H2 前冻结，
   防止加入 H2 后移动 symmetric-rule goalpost。

未同时过门槛时，07 保持文档状态，不写 passage-selection engine、不跑参数扫描。

## 启动后要做什么

H2 改的是 **passage 决策规则**，不是构型生成器。候选规则可依次加入 crossing angle、局部弯折、
hookedness 与手性权重，但每次只增加一个可识别项，并与冻结的 symmetric rule 做 paired comparison。

现有 NAR 2022 soft-core 机制没有显式“判定”步骤；`passage.py` 只事后检测已发生的 crossing。
因此真正实施 H2 仍需要：

- 显式候选 juxtaposition 枚举与几何特征计算；
- 带权 passage decision；
- 不引入 teleportation 的 passage execution；
- 事件执行与 `passage.py` 检测的逐事件对账；
- 与 08 global topology tracker 的同接口接入。

## 1/80 基准的正确位置

TopoII 已知的 `1/80` topology-simplification factor 只用于 **H2 rule 自身启动后的 calibration/
self-check**：候选选择规则在自由、未受 condensin 驱动的 DNA 上应能达到合理的方向性简化。

它**不能卡 H1、03、04、05、08 的 symmetric-rule 验收**，也不能因为 H1 达不到 `1/80` 就宣称
H2 必须成立。对称软核规则本来就不承担持续方向性简化这一任务。

## 验收与停止条件

1. H2 在独立 calibration system 上通过自身 self-check，包括但不限于 `1/80` reference。
2. 在 condensin 集成体系中，H2 对预注册残差有 held-out predictive improvement，而不只是训练集拟合变好。
3. 加入 H2 后 density、CTD、motor 和 force 轴的既有结论不被未解释地推翻。
4. 参数必须有不确定度与可识别性分析；多个规则等价时不选“故事最好听”的那个。
5. 若 symmetric baseline 的残差在扩充副本或修正 closure/artifact 后消失，则停止 H2，不把零结果包装成选择性。

## 依赖状态

| 依赖 | 状态 |
|---|---|
| 10 dynamic extrusion baseline | 🚧 environment/核心软件/Phase 0 CPU/software sub-gates 已完成；完整 Phase 0 待 CUDA，scientific calibration 与 coupled baseline 待验收 |
| 05 static + dynamic geometry response | 🚧 尚未实施 |
| 08 symmetric-rule integration | 🚧 尚未实施 |
| 可重复、系统性 residual | ⛔ 尚不存在；这是启动条件，不是预设结论 |
| H2 decision/execution engine | ⏸️ 条件满足后才设计与实现 |
