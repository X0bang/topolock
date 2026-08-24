# 模拟 condensin 与 topo II 协同作用：当前科学计划

<!-- 背景导航 -->
> **工程实现与已知坑**：[`AGENTS.md`](AGENTS.md)｜**目录约定**：[`目录与命名约定.md`](目录与命名约定.md)｜**历史对账**：[`docs/07-与设计文档的出入.md`](docs/07-与设计文档的出入.md)
<!-- 背景导航 -->

> **当前修订：v3，2026-08-23。** 本版以已经完成的 01、03、04 和
> [`10-open-chain-condensin-II/plan.md`](10-open-chain-condensin-II/plan.md) 为事实基础，
> 取代旧版“active ΔLk / H3 / H4 → coarse Level 2”的执行路线。
>
> 文献引用统一采用“题目 + 期刊 + 年份”，不列作者姓名。不同物种、不同 condensin
> complex 或不同实验边界条件的证据必须保留语境标签，不能混作同一套定量参数。

---

## 0. 当前状态与唯一主路线

### 0.1 阶段状态

| 目录 | 科学职责 | 当前状态 |
|---|---|---|
| `01-baseline-repro/` | 验证 LAMMPS 软核 passage 与 topology analysis 链路 | ✅ 已完成，2026-08-11 通过 |
| `02-twist-calibration/` | 历史 TWLC 方案 | ⏸️ 暂缓，不在当前执行路线 |
| `03-H1-density/` | Level 1 对称 passage 下的 density response | ✅ 已完成，`B_topo(φ)` 主曲线已出 |
| `04-exp2-ctd/` | CTD bridge、compaction 与 topology response | ✅ 已完成；implicit `P1` 与 explicit `B-transition` 均完成 |
| `10-open-chain-condensin-II/` | OpenMM + polychrom 的 open-chain human CII extrusion prototype | 🚧 软件主体接近完成：environment/CLI、Phase 0 CPU/software sub-gates、Phase 2 motor 与 `164 passed + 30 subtests` 已完成；完整 Phase 0 待 real-device CUDA，Phase 1 scientific calibration 与 coupled pilot 待验收 |
| `05-exp3-conformation/` | 05a 静态几何基底 + 05b motor 产生的动态局部几何 | ⬜ 尚未实现 |
| `08-analysis/` | extrusion–CTD–TopoII 集成与跨尺度判读 | ⬜ 尚未实现；目录当前仍沿用历史名称 |
| `06-exp4-mutants/` | 机制性四组 mutant matrix | ⬜ 尚未实现 |
| `07-H2-rule/` | geometry-selective passage engine | ⏳ 条件性阶段，默认不启动 |
| `09-result/` | 最终图、报告与运行出处 | ⬜ 尚未开始 |

`04` 的两条线结论必须同时保留：implicit spring 是机制与工程对照；explicit particles
提供了可解析的 concentration response，更适合作为后续解释主线。但 explicit binder
仍未与 catalytic core tether 成完整 topo IIα，不能把 `N_prot` 直接换算成实验浓度，
也不能把某个格点直接命名为 WT 或 EQ。

### 0.2 当前唯一执行路线

```text
01 基线验证
  → 03 density response
  → 04 CTD bridge response
  → 10 open-chain human CII extrusion calibration
  → 05a static geometry + 05b dynamic slip-link geometry
  → 08 extrusion–CTD–TopoII integration
  → 06 mechanistic mutant matrix
  → constant-force predictions + protein-removal predictions
  → 07 H2 only if a systematic gap remains
  → 09 final figures and report
```

这里的编号是仓库历史编号，不代表数值顺序必须连续。`10` 暂时是独立 prototype，
**不加入** `topolock.paths.STAGE_DIRS`；`08-analysis/` 虽沿用旧目录名，本版赋予它的科学职责
已从“只合并表格”扩展为“集成接口、显式 topology update 与跨步骤判读”。本轮只更新科学计划，
不宣称相关代码或目录文档已经同步实现。

### 0.3 本版的硬边界

1. `10` 是 **fine-grained open-chain extrusion prototype**，候选分辨率为 `5–20 bp/bead`；
   它不是旧计划的 `0.2–1 kbp/bead` coarse Level 2。
2. `10` 的 v0 只做 extrusion：**不含 TopoII、knot、twist/supercoiling、CTD**。
3. Level 1 输出局部 passage attempt rate `ν_pass`；它不输出全局 topology outcome。
4. `P_create`、`P_remove` 与 `B_topo` 是 closed-ring validation/reference，不是可移植到
   open chain 的局部 lookup table。
5. 力扫描一律使用 **constant force**，不能用 fixed endpoint distance 代替。
6. open-chain topology claim 暂停，直到至少三种 closure method 的交叉验证通过。
7. H2 不是常规下一步；只有对称规则集成模型留下稳健、系统性的缺口时才启动。

---

## 一、科学问题与核心机制

### 1.1 要解释的实验现象

目标是为《Functional interplay between condensin I and topoisomerase IIα in
single-molecule DNA compaction》，**Nature Communications** (2025) 提供机制解释：
condensin I 与 topo IIα 协同形成 lump，其中只有一部分在 Proteinase K 处理后仍保留。

核心拆分保持不变：

> **geometric compaction 与 topological locking 是两件可分离的事。**

四组关键表型要求模型把 motor、passage、CTD bridge 分成独立机制，而不是用一个
`sphere_radius` 或一个“有效 knotting rate”包办：

- catalytic-dead topo IIα 可以保留 compaction，却必须关闭 passage；
- ΔCTD 可以保留 catalytic core，却失去 bridge 或显著缩短 bridge residence；
- ATP-hydrolysis-deficient condensin EQ 不是“较弱的球形 confinement”，而是
  frozen/zero-speed motor；
- WT + WT 同时具备 active extrusion、active passage 与 active CTD bridge。

### 1.2 当前机制链条

```text
active condensin extrusion
  → time-dependent loop geometry and local DNA delivery
  → local density and juxtaposition geometry
  → CTD-mediated capture and residence
  → local symmetric passage attempts
  → explicit global topology update
  → protein removal
  → persistent topological lock or relaxed DNA
```

condensin 的作用不是直接写入 knot，也不是通过一个经验式 `k_knot(v_LE)` 直接决定结局。
它改变局部构象随时间的分布；TopoII 提供 passage 通道；CTD 改变局部捕获和 residence；
每次 passage 的全局 topology 后果仍由整条链显式追踪决定。

### 1.3 当前假说

- **H1：ensemble-driven response。** extrusion 与 CTD 改变局部 density、contact number、
  crossing angle、G-segment bending 与 loop geometry；即使 passage rule 本身对称，
  passage attempt frequency 和全局 topology outcome 的统计也会改变。
- **H2：geometry-selective enzyme rule。** TopoII 本身对 hooked juxtaposition 有额外偏好。
  这是可能的附加机制，不是当前默认引擎。

H1 与 H2 不互斥。当前先完成 H1 的动态集成；只有 H1 无法解释预先定义的系统性缺口时，
才投入成本重写 H2 的 passage decision/execution engine。

### 1.4 已有实证地基

`03-H1-density/` 在 N=1000 closed ring、对称软核 passage 下测得：

| filling fraction `φ` | `B_topo` | `P_knot` |
|---:|---:|---:|
| 0 | −0.169 | 0.177 |
| 0.010 | +0.145 | 0.562 |
| 0.020 | +0.402 | 0.929 |
| 0.030 | +0.743 | 0.994 |

`B_topo = P_create - P_remove` 在 `φ≈0.007` 附近变号。这里两个概率的分母必须按 passage
发生前的 topology state 分开：

$$
P_{create}=\frac{n_{create}}{n_{pass\ from\ unknot}},\qquad
P_{remove}=\frac{n_{remove}}{n_{pass\ from\ knot}}.
$$

共同分母会退化成上下穿次数差的计数恒等式，不能用。

`04-exp2-ctd/` 进一步证明 CTD-like interactions 在无外加 spherical confinement 时可以
自发压实 DNA，并产生 concentration-dependent topology response。explicit line 的
`endpoint_resistant` 在 `N_prot=20–30` 出现 crossover；这一结果是范围覆盖和机制证据，
不是 pM 标定，也不是 WT/EQ 的无参数拟合。

---

## 二、尺度分工与模型边界

### 2.1 Level 1：局部响应标定

现有 Level 1 是 LAMMPS closed-ring 模型，N=1000、`σ=2.5 nm`，约 7.35 kbp。
它负责：

- 对称 soft-core passage 的工程验证；
- `ν_pass` 对 density 与局部 geometry 的响应；
- CTD bridge 对 compaction、residence 与 passage statistics 的影响；
- closed-ring 上 `P_create`、`P_remove`、`B_topo` 的 validation/reference。

它不负责采样实验的 minute-scale kinetics，也不能把局部 kernel 直接解释成 open-chain knot
probability。当前链的 persistence length 低于真实 dsDNA；凡把 `φ` 映射到实验 lump 尺寸，
都必须先做 stiffness sensitivity，不能把现有零点当作普适常数。

Level 1 面向集成层的主输出是：

$$
\nu_{pass}=f\!\left(\rho,N_c,\alpha,\theta_G,\mathcal G_{loop},
\text{CTD state}\right),
$$

其中 `ρ` 是局部 density，`N_c` 是 nonlocal contact count，`α` 是 crossing angle，
`θ_G` 是 gate-segment bending descriptor，`𝒢_loop` 是 loop neighborhood geometry。
`P_create` 只随同输出为 closed-ring reference curve，不进入主事件率接口。

### 2.2 步骤 10：fine-grained open-chain extrusion prototype

`10-open-chain-condensin-II/` 使用 OpenMM + polychrom，目标 substrate 是双端 tethered、
48.5 kbp λ-DNA，候选分辨率 `20/10/5 bp/bead`。它采用独立的 1D motor state machine 和
可更新的 3D dynamic slip-link，比较 one-sided、two-sided 与 mixed human CII extrusion。

v0 的唯一任务是验证：规定的 1D motor trajectory 能否产生可信、无 artifact 的 3D/2D
loop-growth response。1D contour growth 是输入，不是预测；必须同时有 motor-off、
bridge-only、ATP-off、resolution、timestep、crossing-artifact 与 CPU/CUDA sanity controls。

`10` 需输出完整时间序列，而不是一个“extrusion speed”标量：

- motor ground truth：`left(t)`、`right(t)`、`L_loop(t)`、left/right arm intake、mode；
- local response：`ρ(t)`、`N_c(t)`、`α(t)`、`θ_G(t)`；
- loop geometry：anchor positions、loop/tail contour、local curvature、loop `R_g`、
  asphericity、slip-link neighborhood coordinates；
- numerical audit：bond force/energy、active work、crossing candidates、metadata 与 resume lineage。

`10` 当前不加入 `STAGE_DIRS`，也不承接 Level 1 kernel。它已有稳定 CLI、schema-v1 config
与独立 output contract，但 08 只消费通过相应 scientific gate 的输出；unit tests 或 dry-run
不能替代 Phase 1 calibration、real-device CUDA smoke 与 Phase 3/4 动力学验收。

### 2.3 未来 coarse Level 2

旧计划的 Level 2 仍保留为未来层：`0.2–1 kbp/bead`，用于真正的 minute-scale、多个 loops、
多个 motors、multiple topological events 和长 DNA 统计。

它只在以下需求出现时启动：

1. 单个 fine-grained loop 已完成校准；
2. 研究问题确实需要 minute-scale 或多个 loop；
3. 局部 passage response 与 open-chain topology protocol 已冻结；
4. coarse graining 对 motor processivity、loop geometry 与 topology outcome 的误差可量化。

`10` 是这个未来层的参数与 validation 前置：它提供 single-motor dynamics、geometry response
和 coarse-graining target，**不是 coarse Level 2 的替代品**。

---

## 三、步骤 05：静态基底与动态 motor geometry

### 3.1 05a：静态受控几何基底

05a 在 Level 1 中固定总体 density，分别构造：

1. random globule；
2. controlled bend；
3. forced crossing；
4. chiral crossing。

每组必须报告实际 `ρ`、`R_g`、`N_c`、`α` 与 `θ_G`，并使用完全相同的对称 passage rule。
它回答的是“局部摆法在 density 之外贡献多少”，不是“TopoII 是否自带几何偏好”。

旧文档中的静态“condensin ring”只能更名为 **static loop proxy** 或
**constrained-loop geometry control**。它没有 motor state、contour flux、step、pause、
residence 或 force response，**不得冒充真实 condensin motor**，也不得用于拟合 extrusion
kinetics。

### 3.2 05b：来自步骤 10 的动态 slip-link 邻域

05b 从 10 的 trajectory 中抽取 slip-link 周围的动态构象，而不是手工摆一个固定大环。
抽取对象至少包含：

- `ρ(t)` 与 `N_c(t)`；
- crossing candidates 的 `α(t)`；
- gate-like segment 的 `θ_G(t)`；
- loop base、U-turn、两条 arm 与 tail 的局部坐标；
- one-sided、two-sided、mixed、frozen motor 的 mode label。

05b 用这些动态 neighborhood 在 Level 1 response model 中计算局部 `ν_pass(t)`，并与 05a
matched-geometry snapshot 对照。核心问题是：同样的瞬时 density/geometry 下，motor history
和非平衡 contour flux 是否留下额外、可重复的局部响应。

05a 是可解释的受控基底；05b 是生物相关的动态输入。二者缺一不可，且都不能直接输出
open-chain knot probability。

---

## 四、步骤 08：extrusion–CTD–TopoII 集成

### 4.1 唯一允许的接口

```text
10 motor and polymer trajectories
  → rho(t), N_c(t), alpha(t), theta_G(t), loop geometry
  → 03 density response + 05 geometry response
  → 04 CTD capture, bridge state and residence response
  → local nu_pass(t)
  → stochastic passage attempts
  → explicit whole-chain topology tracking
```

禁止的 shortcut 是：

$$
k_{knot}=g(v_{LE})
$$

或任何等价的“把 extrusion speed 直接映射成 knot rate”的写法。`v_LE` 只能通过它产生的
time-dependent polymer geometry 间接影响 `ν_pass`。即使两个 motor 有相同平均速度，
one-sided/two-sided mode、step cadence、relaxation ratio 与 CTD capture history 不同，
也不应被压成同一个 `k_knot`。

### 4.2 local kernel 与 global topology 的职责边界

Level 1 kernel 只决定“何时、何处尝试 passage”：

$$
P_{attempt}(t,t+\Delta t)=1-\exp[-\nu_{pass}(t)\Delta t].
$$

它不能决定 passage 后是 create、remove、catenation 或 composite knot。全局 topology outcome
必须由 passage execution 后的整链构象显式判定，并保留事件前后的 state。closed-ring
`P_create` 可用于 unit/validation reference：若集成模型在 matched closed geometry 上完全偏离
03/05 的统计，需要排查实现；但不能把它乘回局部 rate 后当成 open-chain production kernel。

### 4.3 CTD 集成边界

- bridge residence 由 `ctd_k_off` 或等价 CTD binding/unbinding kinetics 控制；
- `topo_rate` 是 catalytic segment relocation probability，**不是** CTD residence；
- ΔCTD 的机制开关是 bridge off，或在 sensitivity arm 中 short bridge residence；
- ΔCTD **不能**通过调 `topo_rate` 实现；
- implicit spring line 保留为机制对照；explicit particle line 是 concentration-response 主参考；
- 在把 binder 与 catalytic core tether 成完整 topo IIα 前，不能声称已实现完整分子模型；
- `ctd_k=10` 已知比 1.5 pN 标定目标偏硬，不能写成“已按 1.5 pN 标定”。

### 4.4 open-chain topology gate

步骤 10 v0 不做 topology。08 若要报告 open-chain knot，必须先对同一批构象至少比较：

1. direct bridging；
2. stochastic closure at infinity；
3. minimally-interfering closure。

必须预先定义一致性阈值、随机 closure 次数、ambiguous frame 处理与 knot-core localization
规则。KymoKnot CLI 当前只暴露一种 closure，故不能单独满足这个 gate；在三方案实现并通过
交叉验证前，可以分析 local passage attempt 与 geometry response，但所有 open-chain
`P_knot`、knot type、protease-resistant topology claim 均暂停。

---

## 五、步骤 06：机制性 mutant matrix

06 不再用单一 confinement 参数近似四组，而使用机制组件的组合矩阵：

| 实验组 | motor | passage | CTD bridge | 主判读 |
|---|---|---|---|---|
| WT condensin + WT topo IIα | **active extrusion** | **active** | **active** | compaction 与 topology locking 均高 |
| WT condensin + catalytic-dead topo IIα | **active extrusion** | **off** | **active** | high compaction、low topology locking |
| WT condensin + ΔCTD topo IIα | **active extrusion** | **active** | **off**；short residence 仅作 sensitivity | bridge-dependent capture 与 locking 下降 |
| EQ condensin + WT topo IIα | **frozen/zero-speed motor** | **active** | **active** | 可有静态 clamp，但无 active contour flux |

这里 WT/EQ 的区别首先是 motor dynamics，不是人为选择两个 `sphere_radius`。`sphere_radius`
只能标作 **legacy Level-1 proxy control**：用于和 03 的旧结果对拍、检查 density-only 极限，
不得作为 06 主模型，也不得写成“EQ 就是更大的球形笼子”。

主验收不是追求某一参数恰好给 80%/10%，而是同时复现可分离性：

1. catalytic-dead 组保持 compaction、失去 topology locking；
2. ΔCTD 组显示 bridge/capture 缺失，不把它误写成 passage 缺失；
3. EQ 组因 active extrusion 消失而降低动态 density/geometry exposure；
4. 只有 WT + WT 同时具有 active motor、passage 与 bridge；
5. 每个概率给出 replica count、置信区间与 persistence-window sensitivity。

---

## 六、constant-force 与 protein-removal 预测

### 6.1 两套实验语境必须分开

**human CII U-curtain calibration** 属于步骤 10，主要锚点来自
《Human Condensin I and II Drive Extensive ATP-Dependent Compaction of
Nucleosome-Bound DNA》，**Molecular Cell** (2020)：CII extrusion velocity、
symmetric/asymmetric event 与 synthetic-imaging geometry。curtain field 是 observation
proxy，不是 hydrodynamic flow 的完整复现，也不自动等于 TopoLock 的 force condition。

**TopoLock force prediction** 对应《Functional interplay between condensin I and
topoisomerase IIα in single-molecule DNA compaction》，**Nature Communications** (2025)：
基准约 `0.07±0.02 pN`，高力约 `1.2±0.33 pN`。这是 condensin I + topo IIα 的
TopoLock 条件，不能拿 human CII 的 velocity calibration 代替。

endpoint tether position 可以定义装置 geometry，但凡研究“力如何改变 extrusion、lump 或
locking”，必须施加 **constant force** 并报告实际 extension response；禁止把 fixed endpoint
distance 当作 force scan。

### 6.2 力扫描

对每个 mutant condition，在同一套 constant-force 网格上报告：

- motor processivity、loop intake 与 stall/stop；
- `ρ(t)`、`N_c(t)`、`α(t)`、`θ_G(t)`；
- CTD contacts 与 residence；
- `ν_pass(t)` 与累计 passage attempts；
- closure gate 通过后才报告 global topology outcomes。

预期方向是力升高削弱 loop growth、local compaction 与 topology locking，但这必须作为
可证伪预测检验，不能通过固定端距构造出预设结果。

### 6.3 去蛋白流程

在 matched state 上分叉：

1. 冻结同一时刻的 DNA 与 topology state；
2. 移除 condensin slip-link；
3. 关闭 CTD attraction/bridge 并移除显式 binder；
4. 关闭后续 TopoII passage；
5. 在规定 constant force 下继续弛豫；
6. 比较 retain、binding-off、remove 等 matched branches。

`04` 的 matched-release pilot 已支持“CTD attraction 对维持压实有因果贡献”，但它是单起点、
closed ring 的结果，不等于 open-chain protease resistance。未来的主读数包括 `R_g(t)`、
extension、contacts、relaxation time；只有三 closure gate 通过后，才允许把残留 nontrivial
topology 解释为 protease-resistant topological lock。

---

## 七、H2 的条件性启动规则

`07-H2-rule/` 只在完成 10、05、08、06 和 constant-force/protein-removal controls 后评估。
启动 H2 必须同时满足：

1. 对称规则集成模型在多个独立 observable 上存在同方向、可重复的 systematic gap；
2. gap 跨 seed、resolution、time mapping、CTD parameter 与 closure uncertainty 仍存在；
3. 不能由 one-/two-sided mode、dynamic geometry、motor cadence、polymer relaxation、
   CTD residence 或 force protocol 解释；
4. gap 在启动前写成可证伪的 quantitative target，而不是事后看图补机制。

若条件不满足，07 保持未启动。若启动，则必须新建显式 passage decision/execution engine，
把 `α`、`θ_G` 与 chirality 作为 enzyme rule 的输入；`passage.py` 只能作为事后 detector，
不能冒充执行器。H2 引擎还必须先在自由 DNA 上检验《Simplification of DNA Topology Below
Equilibrium Values by Type II Topoisomerases》，**Science** (1997) 的 `1/80` topology
simplification benchmark。该 benchmark 不适用于 01/03/04 的对称 soft-core rule。

---

## 八、当前 MVP、验收与优先级

### 8.1 当前 MVP

当前 MVP 不再是“closed ring density curve 结束即完成”，而是：

1. ✅ 01 验证 passage 与 analysis；
2. ✅ 03 建立 density response；
3. ✅ 04 建立 CTD response 与两种 bridge realization；
4. 实现并校准 10 的 single-human-CII open-chain extrusion-only prototype；
5. 完成 05a 静态 geometry basis 与 05b dynamic slip-link neighborhood response；
6. 在 08 以 `ρ,N_c,α,θ_G,loop geometry → ν_pass` 接口集成 extrusion、CTD 与 TopoII；
7. 完成 06 四组机制矩阵；
8. 完成 constant-force 与 matched protein-removal predictions；
9. 通过 open-chain 三 closure gate 后，才形成 topology conclusion；
10. 仅在系统性缺口存在时启动 07；最终结果进入 09。

### 8.2 步骤 10 的完成门

步骤 10 的详细 Phase 0–6 以其 `plan.md` 为准，最低完成门包括：

- version-locked OpenMM/polychrom environment 与 CPU/CUDA smoke tests；
- calibrated persistence length、force-extension、relaxation 与 crossing-artifact report；
- pure-Python motor tests 覆盖 one-/two-sided、replay、resume 与 endpoint guards；
- active、bridge-only、ATP-off 可区分；
- 1D ground truth 与 3D/2D loop signature 对齐；
- time mapping 有独立动力学锚点，或明确只报告 dimensionless rates；
- v0 不作任何 TopoII、knot、CTD、twist conclusion。

任何安装、GPU pilot、参数扫描或大量 CPU 分析仍需另行确认；本计划不构成资源任务授权。

### 8.3 优先级

| 优先级 | 工作 | 进入下一项的门 |
|---:|---|---|
| P0 | 10 Phase 0–2：环境、polymer calibration、motor unit tests | environment、CPU/software sub-gates 与 motor/tests 已完成；完整 Phase 0 待 real-device CUDA，另待 Phase 1 statistical/no-crossing gate |
| P1 | 10 coupled pilot 与 human CII calibration | extrusion-only baseline 冻结 |
| P2 | 05a + 05b | static/dynamic geometry 可同口径比较 |
| P3 | 08 local-response integration | 不存在 `k_knot(v_LE)` shortcut；global update 可审计 |
| P4 | 06 mutant matrix | 四个机制组合按定义实现 |
| P5 | constant-force + protein removal | matched branches 与 uncertainty 完整 |
| P6 | open-chain closure validation | 三方案达到预定义一致性 |
| P7 | 条件评估 07 H2 | 只在 systematic gap gate 通过时启动 |
| P8 | 09 figures/report | 每张图可追溯到 config、seed、版本与 CI |

---

## 九、可证伪预测

1. **Extrusion-only prediction。** active motor 产生与 1D ground truth 对齐的 3D/2D
   loop-growth signature；motor-off、bridge-only、ATP-off 不产生持续 intake。
2. **Mode prediction。** one-sided 与 two-sided 在 left/right arm intake 上可区分；mixed
   distribution 由显式 `two_sided_fraction` 控制，不靠改 polymer force field 伪造。
3. **Dynamic geometry prediction。** 在 matched density 下，05b 的 dynamic motor
   neighborhood 与 05a static proxy 若给出不同 `ν_pass`，差异必须可归因于 geometry history、
   cadence 或 relaxation，而不是把 static loop 称为 condensin。
4. **CTD synergy prediction。** active CTD 增加 capture/residence 与 local passage exposure；
   ΔCTD 通过 bridge off/short residence 改变结果，不通过 `topo_rate`。
5. **Mutant separation prediction。** WT + catalytic-dead 保持 compaction、失去 topology
   locking；这一组是“凝聚不等于拓扑锁”的关键 falsification control。
6. **EQ prediction。** frozen/zero-speed motor 相比 active WT 降低动态 contour delivery；
   `sphere_radius` proxy 只能作为 legacy density-only comparison。
7. **Force prediction。** 在 TopoLock constant-force 条件下，增大 force 应降低 loop intake、
   local compaction 和最终 resistant fraction；若不单调，必须报告并检查 stall、CTD 与
   relaxation competition，不能改用 fixed distance 掩盖。
8. **Protein-removal prediction。** 移除 motor/CTD 并关闭 passage 后，纯 compaction 应弛豫；
   只有经过 closure-validated global topology tracking 的 nontrivial state 才能称为 persistent lock。
9. **H2 contingency prediction。** 若对称规则已覆盖 mutant ordering、force trend 与 release
   behavior，则不需要 H2；若仍有预注册 systematic gap，H2 才作为附加机制接受检验。

---

## 十、最终图与报告结构

1. **Figure 1：当前机制与跨尺度接口。** active extrusion → dynamic geometry → CTD capture →
   local `ν_pass` → explicit global topology → protein removal。
2. **Figure 2：Level 1 validation。** 03 的 `B_topo(φ)`、`ν_pass(φ)` 与 sample-size limits。
3. **Figure 3：CTD response。** 04 implicit 与 explicit 两线分 panel；不把 `N_bridge` 与
   `N_prot` 共用数值横轴。
4. **Figure 4：human CII extrusion calibration。** one-/two-sided arm intake、1D ground truth、
   3D/2D loop growth 与 artifact controls。
5. **Figure 5：05a/05b geometry response。** matched density 下 static basis 与 dynamic
   slip-link neighborhoods 的 `ν_pass` 对比。
6. **Figure 6：integrated time series。** `ρ(t),N_c(t),α(t),θ_G(t),CTD state,ν_pass(t)`；
   不画未经显式追踪的 `k_knot(v_LE)`。
7. **Figure 7：mechanistic mutant matrix。** compaction 与 topology locking 分成两个读数。
8. **Figure 8：constant-force 与 matched protein removal。** 区分 human CII calibration 与
   TopoLock force conditions。
9. **Figure 9：closure validation。** direct、stochastic、minimally-interfering 三方案的一致性；
   gate 未通过时本图只报告 ambiguity，不给 open-chain knot claim。
10. **Figure 10：conditional H2。** 仅在 07 启动后加入 symmetric 与 geometry-selective rule
    的预注册缺口对比。

进入 `09-result/` 的每张图必须记录 source stage、config、seed、software version、replica
count、置信区间、operational definitions 与 proxy label。

---

## 十一、历史方案：已撤销或暂缓，不得混入当前执行路线

### 11.1 active ΔLk、`σ_sc`、H3/H4

旧版曾把 condensin 写成 feeding-and-twisting machine，并计划：

- 建立 active TWLC；
- 每个 extrusion step 注入 `ΔLk`；
- 以 `σ_sc` 为 kernel 主轴；
- 用 H3 torsion-driven 与 H4 combined 解释 WT/EQ；
- 在 coarse Level 2 中同时更新 slip-link 与 `ΔLk`。

**以上均已撤销出当前路线。** 被解释实验的 λ-DNA 两端是可自由旋转的单点锚定，体系中
还有 topo IIα，不能维持旧方案假定的 torsional constraint。论文也未主张特定 chirality，
并把 EQ 差异归因于较小 lump，而不是 active supercoiling。

`02-twist-calibration/` 作为历史技术方案保留，但不进入当前 MVP。未来只有在明确构建
torsionally constrained substrate、提出与当前实验不同的新问题并另行批准后，才可重启
twist/supercoiling；届时不得把历史 `ΔLk≈−0.6/step` 跨体系直接照搬。

### 11.2 旧 `k_knot` kernel

旧式

$$
k_{knot}=\nu_{pass}P_{create}
$$

可作为 closed-ring 数据的描述性分解，但不能作为 open-chain integrated model 的生产接口。
`ν_pass` 是可局部参数化的动力学量；`P_create` 依赖整条链当前 topology。把两者打包会让
local kernel 越权决定 global outcome。

### 11.3 静态 confinement 与旧 coarse Level 2

`sphere_radius` 与 static loop 仍可用于 Level 1 controls，但不能代替 active motor。
旧 `0.2–1 kbp/bead` Level 2 没有被 10 取代，只是推迟到 minute-scale、多-loop、
多-topology 问题真正需要时。

---

## 十二、理论表述

当前可检验的理论表述是：

> **Condensin supplies a nonequilibrium contour flux that reshapes the local DNA ensemble;
> the topo IIα CTD controls capture and residence, while the catalytic core supplies local
> strand-passage attempts. Persistent topological locking is a global outcome that must be
> tracked explicitly, not assigned by a local kernel.**

中文表述：condensin 提供非平衡 contour flux，持续改变局部 DNA 构象系综；topo IIα CTD
控制捕获与驻留，catalytic core 提供局部 strand-passage attempts。持久 topology locking
是整条链的全局结果，必须显式追踪，不能由局部 kernel 直接指定。

这一定义允许 geometric compaction 与 topological locking 被独立关闭，也使四组 mutant、
constant-force 和 protein-removal 预测共享同一套机制组件。H2 若最终需要，是叠加在这套
基线上、经过独立 benchmark 的 enzyme selectivity，而不是用来替代尚未完成的动态 extrusion。

---

## 十三、修订依据文献

### 被解释的实验与 human CII 标定

- 《Functional interplay between condensin I and topoisomerase IIα in single-molecule DNA
  compaction》，**Nature Communications** (2025)。TopoLock 主实验、force conditions、
  mutant phenotypes 与 protease readout。
- 《Human Condensin I and II Drive Extensive ATP-Dependent Compaction of
  Nucleosome-Bound DNA》，**Molecular Cell** (2020)。human CII extrusion velocity 与
  symmetric/asymmetric events；只用于步骤 10 的物种匹配标定。

### passage、topology 与 confinement

- 《Simplification of DNA Topology Below Equilibrium Values by Type II Topoisomerases》，
  **Science** (1997)。H2 的 topology-simplification benchmark。
- 《Mechanism of topology simplification by type II DNA topoisomerases》，**PNAS** (2001)。
  hooked juxtaposition 假说。
- 《Knotting probability of DNA molecules confined in restricted volumes: DNA knotting in
  phage capsids》，**PNAS** (2002)。confinement 与 knotting probability。
- 《Simulations of knotting in confined circular DNA》，**Biophysical Journal** (2008)。
  confined circular DNA 模拟。
- 《Dynamic and facilitated binding of topoisomerase accelerates topological relaxation》，
  **Nucleic Acids Research** (2022)。现有 Level 1 soft-core passage 的公开实现来源。

### loop extrusion

- 《Compaction and segregation of sister chromatids via active loop extrusion》，**eLife**
  (2016)。1D motor + 3D polymer coupling 范式。
- 《Limits of Chromosome Compaction by Loop-Extruding Motors》，**Physical Review X**
  (2019)。one-/two-sided extrusion 的 compaction limits。
- 《Chromosome organization by one-sided and two-sided loop extrusion》，**eLife** (2020)。
  motor symmetry。
- 《The interplay between asymmetric and symmetric DNA loop extrusion》，**eLife** (2021)。
  mixed modes 与 residence time。
- 《Theory and simulations of condensin mediated loop extrusion in DNA》，
  **Nature Communications** (2021)。future mechanochemical refinement；不是 human CII
  参数的直接来源。
- 《Real-time imaging of DNA loop extrusion by condensin》，**Science** (2018)，以及
  《Condensin extrudes DNA loops in steps up to hundreds of base pairs that are generated by
  ATP binding events》，**Nucleic Acids Research** (2022)。均为 yeast condensin，只作
  step-size、force response 与 mechanism sensitivity prior，不能标成 human CII 参数。
- 《Synergy of topoisomerase and structural-maintenance-of-chromosomes proteins creates a
  universal pathway to simplify genome topology》，**PNAS** (2019)。未来 extrusion–TopoII
  coupling 的科学依据；该文没有可直接复用的公开实现。

### open-chain topology

- 《Probing the entanglement and locating knots in ring polymers: a comparative study of
  different arc closure schemes》，**Progress of Theoretical Physics Supplement** (2011)。
  closure comparison。
- 《KymoKnot: A web server and software package to identify and locate knots in trajectories
  of linear or circular polymers》，**European Physical Journal E** (2018)。knot typing 与
  localization；当前 CLI closure 能力不足以单独通过三方案 gate。

### 历史 supercoiling 文献

下列文献只保留为历史或未来 torsionally constrained substrate 的背景，不支持当前 active
`ΔLk` 路线：《ATP-dependent positive supercoiling of DNA by 13S condensin: a biochemical
implication for chromosome condensation》，**Cell** (1997)；《13S Condensin actively
reconfigures DNA by introducing global positive Writhe: implications for chromosome
condensation》，**Cell** (1999)；《All eukaryotic SMC proteins induce a twist of -0.6 at each
DNA-loop-extrusion step》，**Science Advances** (2024)；《Cohesin supercoils DNA during
loop extrusion》，**Cell Reports** (2025)。这些工作物种、protein complex、phosphorylation
或 torsional boundary 与当前 TopoLock substrate 不同，不能直接提供当前模型参数。
