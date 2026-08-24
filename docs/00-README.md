# 00 · 导读：这套文档怎么读

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`AGENTS.md`](../AGENTS.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

这个目录是代码与建模的学习笔记，不是 API 手册。当前文档口径以 2026-08-23 的路线重构为准：

- 已完成的 Level-1 证据链是 `01 → 03 → 04`；
- 独立的 `10-open-chain-condensin-II/` extrusion prototype 已基本完成软件工作，下一关是
  Phase 1 scientific calibration/no-crossing exposure 与 Phase 3 coupled scientific pilot；
- 当前执行顺序是 **`01 → 03 → 04 → 10 → 05 → 08 → 06 → 条件性 07 → 09`**；
- 旧的 “condensin I 注入 supercoiling / `ΔLk`，由 `σ_sc` 区分 WT/EQ，继续检验 H3/H4”
  路线已经撤销，不再是 active model；
- 当前 WT/EQ 主模型是 **active motor vs frozen/zero-speed motor**。步骤 03 的 spherical
  confinement 是已完成的 Level-1 isolation experiment，也是历史上的 WT/EQ proxy，不能继续
  冒充动态 extrusion。

---

## 文档清单

| 编号 | 标题 | 讲什么 | 什么时候读 |
|---|---|---|---|
| 01 | [项目全景](01-项目全景.md) | 科学问题、已完成证据、新路线与模型边界 | **先读** |
| 02 | [整体架构](02-整体架构.md) | LAMMPS Level 1 与 OpenMM+polychrom 10 的并行数据流、未来耦合接口 | 第二读 |
| 03 | [物理模型](03-物理模型.md) | Level-1 bead-spring/soft-core/CTD 模型，以及 10 的 extrusion-only 边界 | 要解释模型参数时读 |
| 04 | [模块详解 · 模拟侧](04-模块详解-模拟侧.md) | `datafile.py` / `topo_segment.py` / `driver.py` / `build_ring.py` | 改现有 LAMMPS 模拟代码时读 |
| 05 | [模块详解 · 分析侧](05-模块详解-分析侧.md) | knot typing、KMT、passage、observables | 改拓扑分析时读 |
| 06 | [第三方代码](06-第三方代码.md) | 上游依赖、接口与已知坑 | 查实现出处时读 |
| 07 | [与设计文档的出入](07-与设计文档的出入.md) | 被证据推翻的旧假设 | **重要；旧计划与现状冲突时以这里和步骤报告为准** |
| 08 | [下一步](08-下一步.md) | 新执行顺序、integration contract、算力与验收门 | 接着推进时读 |

10 的专属规格不塞进上述 8 篇 Level-1 代码笔记：先读
[`10-open-chain-condensin-II/README.md`](../10-open-chain-condensin-II/README.md)，再读
[`plan.md`](../10-open-chain-condensin-II/plan.md)。

---

## 当前状态

| 目录 | 状态 | 当前定位 |
|---|---|---|
| `01-baseline-repro/` | ✅ 完成 | 验证 LAMMPS soft-core passage 与 topology analysis 管线 |
| `02-twist-calibration/` | ⏸️ 历史支路 | twist/supercoiling 不在 active route；保留技术档案 |
| `03-H1-density/` | ✅ 完成 | closed-ring Level-1 isolation：均匀 confinement 如何改变 passage 后果 |
| `04-exp2-ctd/` | ✅ 完成 | implicit-spring 与 explicit-particles 两条 CTD/bridging 线；以显式线为主解释线 |
| `10-open-chain-condensin-II/` | 🧰 软件骨架就位，科学阶段待跑 | environment/lock、package/CLI、Phase 0–3 scaffold 与 tests 已有；Phase 1/3 scientific runs 未完成 |
| `05-exp3-conformation/` | 🚧 待做 | `05a` 静态几何基底 + `05b` 10 输出的动态构象 |
| `08-analysis/` | 🚧 待做 | living integration layer；先集成对称 passage，再吸收 06/条件性 07 |
| `06-exp4-mutants/` | 🚧 待做 | 机制性突变体矩阵 |
| `07-H2-rule/` | ⏳ 条件性 | 只有集成后的对称规则留下系统残差才启动 |
| `09-result/` | 🚧 待做 | 最终图表、来源、误差和模型边界 |

04 的完成证据与限制见 [`04-exp2-ctd/outfile/report.md`](../04-exp2-ctd/outfile/report.md)：
两条线均有生产数据与同口径分析；explicit-particles 在 `N_prot=20–30` 给出可解析转变，
implicit-spring 保留为机制/工程对照。

---

## 两套执行系统，不要混成一个 stage

```text
现有 LAMMPS / Level 1 evidence
  01 → 03 → 04 ───────────────┐

独立 OpenMM + polychrom
  10 open-chain extrusion-only ├→ 05 → 08 → 06 → 条件性 07 → 09
                               ┘
```

`10-open-chain-condensin-II/`：

- 不进 `topolock.paths.STAGE_DIRS`；
- 不是原计划中 `0.2–1 kbp/bead` 的 coarse Level 2；
- v0 不含 TopoII、strand passage、knot typing、twist/supercoiling 或 CTD；
- 使用 human condensin II 作为直接 calibration anchor，但未来解释 condensin I WT/EQ 时必须
  保留 species transfer 的不确定性。

当前工程状态不是“仅设计”：`topolock-polychrom` environment/lock、project package/CLI、
calibration/coupled dry-run scripts 与 Phase 0–3 scaffold 已存在；pytest 基线为
`164 passed + 30 subtests`。Phase 0 已归档 Reference/CPU、fixed-bond 与 HDF5 round-trip 的
mandatory pass；CUDA 因当前 sandbox 不暴露 device 仍未作 real-device verification。Phase 2
已有可复查的持久化 motor output。尚未完成的是 Phase 1 scientific calibration/no-crossing
exposure，以及 Phase 3 coupled scientific simulation/production。

`08-analysis/` 和 `09-result/` 也不进 `STAGE_DIRS`：前者是跨工作线集成，后者是定稿结果。

---

## 最重要的接口纪律

未来耦合不是把 motor speed 直接塞进一个 knotting rate：

```text
10 动态构象
  ρ(t), N_c(t), α(t), θ_G(t), loop/slip-link geometry
                     │
                     ├── 03/05：密度与几何基底
                     └── 04：CTD bridge/retention 条件
                                      ↓
                           local passage attempt rate ν_pass
                                      ↓
                          explicit global topology tracking
```

禁止直接写 `k_knot(v_LE)`：motor speed 只通过它造成的构象历史影响局部 `ν_pass`，一次
passage 最终是 create、remove 还是不改变结型，必须由整条链的拓扑状态显式判定。

开链若要提出 topology claim，仍须至少三种 closure methods 交叉验证；只跑一种 closure
可以做探索性诊断，不能支撑正式结论。端点加载一律使用 constant force，不用固定端点距离
代替力学实验。

---

## 代码与目录地图

```text
<project>/
├── lib/topolock/                    Level-1 共享模块
├── forcefield/                      LAMMPS Level-1 力场
├── 01-baseline-repro/               ✅
├── 02-twist-calibration/            ⏸️ 历史支路
├── 03-H1-density/                   ✅ closed-ring isolation
├── 04-exp2-ctd/                     ✅ 两条 bridging 模型线
├── 05-exp3-conformation/            🚧 静态 + 动态构象
├── 06-exp4-mutants/                 🚧 机制性突变体矩阵
├── 07-H2-rule/                      ⏳ 条件性 residual model
├── 08-analysis/                     🚧 integration layer
├── 09-result/                       🚧 最终产物
└── 10-open-chain-condensin-II/      🧰 软件骨架就位，scientific runs 待完成
```

> ⚠️ `external/` 是 setup 时重新拉取的只读依赖，不要改。需要改变行为，在项目自己的模块中
> 包装。10 已使用独立 environment、version/commit lock、package/CLI 和 output contract；继续
> 保持与现有 Level-1 driver 隔离。

---

## 名词表

| 名词 | 当前含义 |
|---|---|
| `B_topo` | `P_create − P_remove`；两个条件概率使用不同起始态分母 |
| `ν_pass` | 给定局部构象与 CTD 条件下的 passage attempt rate；是未来耦合的局部接口 |
| `ρ(t), N_c(t)` | 动态局部密度与 contact number |
| `α(t), θ_G(t)` | juxtaposition 的局部夹角/几何描述量；定义必须在 05/08 固定 |
| active motor | 持续更新 1D anchors 并驱动 dynamic slip-link 的 motor |
| frozen/zero-speed motor | 保留 clamp/bridge 但不主动推进；当前 EQ 主模型与被动对照基础 |
| 03 confinement | 已完成的均匀压缩 isolation 与 legacy proxy，不是 loop extrusion |
| CTD residence | 由 `ctd_k_off` 或显式粒子的 binding/bridge 参数控制，**不是** `topo_rate` |
| `topo_rate` | Level-1 catalytic soft segment 的 relocation clock，不代表 CTD lifetime |
