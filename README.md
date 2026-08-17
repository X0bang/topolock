# TopoLock —— 闭环 DNA 的局部凝聚与 strand passage

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

粗粒化分子动力学 + 拓扑蒙特卡洛，用来解释 *Nat Commun* 16:7239 (2025)：
condensin I 与 topoisomerase IIα 协同在 DNA 上形成抗蛋白酶的 "lump"。

科学问题、四个假说、两级尺度的划分见 **[`TopoLock-Projecr-Plan.md`](TopoLock-Projecr-Plan.md)**（规格）。
代码逻辑的通俗讲解见 **[`docs/`](docs/00-README.md)**。

**当前范围**：在闭环 (ring) DNA 上，用**对称**的 strand passage 规则测量净打结偏置
`B_topo = P_create − P_remove`，考察**密度**对打结的贡献 —— 即计划文档三节**实验 1 的压缩组**。
不含 CTD 桥联（实验 2）、不含 kernel 拟合、不含开链体系、不含几何选择性规则（H2）。

> 🔴 **2026-08-12 范围修订：当前阶段不做超螺旋。**
> 查证被解释的实验（*Nat Commun* 16:7239，DOI 10.1038/s41467-025-62600-5）后发现：
> λDNA 底物**两端各只挂一个 biotin**，单点锚定可自由旋转，**存不住超螺旋**；
> 论文把 WT/EQ 的 8 倍差异归因于 **lump 尺寸**，并明说未观察到手性偏好。
> 详见 [`docs/07` 的 C4](docs/07-与设计文档的出入.md)。
>
> **后果**：`02-twist-calibration/` **暂缓**（目录与 plan 保留，
> `02/plan.md` 的技术修正仍然有效，将来重启直接用）。
> **WT vs EQ 改用压实程度建模**——EQ = 更小的 lump = 更松的 confinement，
> 落在 `03-H1-density/` 已有的扫描维度上，不需要扭转。
>
> **执行顺序因此变成：`01` ✅ → `03` → `05` → `06`**，编号不等于当前执行顺序。

---

## 这条流水线在做什么

```
                    ┌──────────────────────┐
                    │  01-baseline-repro   │  复现已发表工作，验证引擎与分析链路
                    │  （零新物理）         │  ← 这一步对不上，后面全不可解读
                    └──────────┬───────────┘
                               │
                    ┌──────────▼───────────┐
                    │ 02-twist-calibration │  给链加扭转自由度
                    │                      │  对 Brackley 解析理论标定
                    └──────────┬───────────┘
                               │
                    ┌──────────▼───────────┐
                    │    03-H1-density     │  实验 1 · 只调浓度，测 B_topo
                    │                      │  ✅ 主曲线已出
                    └──────────┬───────────┘
       ┌──────────────┬────────┴───────┬──────────────┐
┌──────▼──────┐┌──────▼───────┐┌───────▼──────┐┌──────▼──────┐
│ 04-exp2-ctd ││05-exp3-      ││06-exp4-      ││ 07-H2-rule  │
│ 实验 2      ││  conformation││  mutants     ││ 几何选择规则 │
│ CTD × 浓度  ││ 实验 3       ││ 实验 4       ││ 改的是规则   │
│ 协同 S_syn  ││ 固定浓度改摆法││ 四组突变体    ││ 不是条件     │
└──────┬──────┘└──────┬───────┘└───────┬──────┘└──────┬──────┘
       └──────────────┴────────┬───────┴──────────────┘
                    ┌──────────▼───────────┐
                    │     08-analysis      │  跨步骤判读 + 拟合 k_knot
                    └──────────┬───────────┘
                    ┌──────────▼───────────┐
                    │      09-result       │  最终图表与报告
                    └──────────────────────┘
```

**为什么 04–07 是四个平行目录而不是一个带开关的目录**：它们是同一套流水线跑多次，
差别是扫什么变量。它们必须**独立可重跑、结果并排比较**，合成一个目录会让"这张图
是哪一组出的"变成需要翻 config 才能回答的问题。假说的对照结构就是目录结构。

> H2（几何选择性规则）和 H4（组合）不在当前范围。H4 的判读在 `08-analysis/` 里做，
> 不需要单独跑一组；H2 需要自己写规则代码，动手前先跟用户确认（见 `CLAUDE.md`）。

---

## 目录

```
<project>/
├── TopoLock-Projecr-Plan.md   科学计划书（规格，450 行中文）
├── docs/                      代码讲解（从 00-README.md 进）
│
│   ── 共享物件：不属于任何一个步骤，所以不编号 ──
├── lib/topolock/              模拟与分析代码。paths.py 是全项目唯一的路径定义处
├── lib/tests/                 不需要 LAMMPS 的自检（test_passage.py）
├── forcefield/                LAMMPS 力场模板（include 引入，不含任何路径）
├── external/                  第三方代码，只读不改，由 tools/setup_external.sh 拉取
├── tools/                     setup_external.sh / check_portability.sh / common.sh
│
│   ── 流水线：按执行顺序编号 ──
├── 01-baseline-repro/         复现 NAR 2022
├── 02-twist-calibration/      加扭转自由度
├── 03-H1-density/             实验 1 · 只调浓度
├── 04-exp2-ctd/               实验 2 · CTD 与浓度的协同性
├── 05-exp3-conformation/      实验 3 · 浓度与几何构象的独立性
├── 06-exp4-mutants/           实验 4 · 四组突变体对照
├── 07-H2-rule/                几何选择性穿越规则（H2）
│   ├── infile/                  输入：参数 YAML、该步骤专用的 LAMMPS 片段
│   ├── script/                  入口脚本（run_*.py）
│   ├── outfile/                 模拟产出，按批次分目录 outfile/<批次>/<tag>/。
│   │                            gitignore，可用 TOPOLOCK_OUT 改到别处
│   ├── analysis/                这一步自己的分析脚本与图表
│   └── notebook/                （可选）跟命令行等价的 notebook 入口
│
├── 08-analysis/               跨步骤合并分析（script/ + outfile/）
└── 09-result/                 最终图表与报告
```

**01–03 内部是同一套 `infile / script / outfile / analysis` 四件套**。04 同时保留
implicit spring 与 explicit particles 两种 CTD 模型，因此在两个 `CDT-*-line/` 下各有
一套四件套；两线共享底层库但输入、入口、分析和输出互不混用。

**05 / 06 不是模拟步骤**（没有 LAMMPS 运行、没有副本、没有 `infile/`），
所以**不进阶段表** —— 它们在 `paths.py` 里各有一个独立常量（`CROSS_ANALYSIS_DIR` / `RESULT_DIR`）。

**阶段名 ↔ 目录名的映射集中在两处**：Python 在 `topolock.paths.STAGE_DIRS`，
Bash 在 `tools/common.sh` 的 `stage_dirname()`。
将来插入或重排步骤只改这两处，`check_portability.sh` 会检查它们是否一致（还会检查
表里写的目录在磁盘上真的存在 —— 两处同时改错仍然"一致"，但指向的目录不存在）。
代码里一律用**阶段名**（`baseline_repro`），不要写目录名。

## 起步

```bash
bash tools/setup_external.sh      # 拉取上游代码 + 编译 KymoKnot（单核几秒）
bash tools/check_portability.sh   # 可移植性 + 目录结构自检

~/miniforge3/envs/lammps/bin/python lib/tests/test_passage.py   # 几何自检 25/25
```

## 运行环境

**Level 1 全程 CPU，用 conda 环境 `~/miniforge3/envs/lammps`**（LAMMPS 20250722，
Python 模块 `import lammps` 可用）。N ~ 10³ bead 的珠簧链，GPU 完全没有意义 ——
kernel 启动开销远大于计算，而副本之间天然并行，单核跑一个副本才是对的形态。
不用 MPI：单个 N=10³ 体系跨核并行没有收益。

分析脚本跑在 `~/miniforge3/envs/md_analysis`（`lammps` 环境里没有 scipy）。

**不需要重新编译 LAMMPS。** topo 段重定位在 Python 驱动里用 `set` 命令完成，
不走上游那个针对 29Oct2020 写的自定义 fix（neighbor request API 已经变过，移植不划算）。

## 复用的第三方代码

| 来源 | 用途 | 说明 |
|---|---|---|
| [topo2-lammps-implementation](https://git.ecdf.ed.ac.uk/ygutier2/topo2-lammps-implementation) | topo II 软核段实现 + N=1000 的 3_1/5_1 结平衡构型 | NAR 50:4659 (2022) 的公开代码，可匿名 clone |
| [KymoKnot](https://github.com/luca-tubiana/KymoKnot) | 结型识别与结区定位（最小干扰闭合、bottom-up 搜索） | EPJ E 41:72 (2018) |
| Brackley et al., J. Chem. Phys. 140:135103 (2014) | 可扭转链 Model 1 的力场形式 | **不需要代码** —— 标准 LAMMPS 的 fix rigid + angle + dihedral 就能实现 |

### 三条与计划文档不一致的地方

1. **计划文档 2.4 / 2.5 / 九节都写「PNAS 116:8149 (2019) 开源代码可直接复用」，这是错的。**
   该文只说 "simulations performed in LAMMPS"，补充材料只有视频，没有代码。真正公开的是
   同组后续工作 NAR 2022 的仓库（上表第一行）。

2. **上游那份代码的穿越机制，跟计划文档 2.4 节设计的判据不是一回事。** 它不做 (i,j) 逐对的
   距离/夹角判定，而是把 topo 结合段换成另一种原子类型、对该类型用 `pair_style soft`
   代替 WCA，链段以 Boltzmann 概率互穿。这**相当于**计划文档的「规则一：随机近接规则」——
   不带角度、弯折、手性偏好的对称规则，正是实验 1 要求的那一条。
   *保留意见*：软核规则的穿越尝试率隐含依赖局部密度与构型，跟「固定常数 p₀」严格说不等同，
   解读实验 1 结论时要记住这一点。

3. **可扭转链不需要自定义 LAMMPS 代码。** Brackley Model 1 原文明确写可以用标准内置功能实现。
   只有 Model 2（椭球 atom style）才需要补充材料里的自定义 angle style。选 Model 1。

### 另外

**1/80 拓扑简化因子是「几何选择组」的自检基准**（计划文档 2.4 节末），属于假说 H2。
对称软核规则原则上产生不了持续的方向性简化，所以本阶段不该拿这条去卡验收。

### 四条实测踩出来的坑，动手前先读

1. **`type 5` 不是"topo 段边界"，是"topo 刚离开的段"。** 它是一次跳跃的记忆
   （A = 20 k_BT，挡住穿回去），不是几何意义上的段两端。早期注释和 config 字段名
   （`soft_edge`）按"边界"写过，已全部改成 `soft_mem`。

2. **穿越主通道是 (1,4) 而不是 (4,4)。** `pair_coeff * 4` 和 `* 5` 两行的**先后顺序有后果**：
   净效果是 type 4 对除 type 5 外的所有类型都软。实测 r=0.5σ 时
   `E(1-4) = E(4-4) = 2.34`、`E(4-5) = E(1-5) = 23.41` k_BT。
   穿过去的是自由 DNA（type 1），不是另一段 topo 段。两行互换会让记忆机制失效。

3. **KymoKnot 会把合成结误标成素结**（3_1#3_1 报成 8_20 之类）。它的查表只覆盖素结，
   但 Alexander 行列式数值本身是对的。**下游统计一律以 `(adet1, adet2)` 数值对为准，
   不要用它给的字符串标签。**

4. **上游漏调 `srand`**，64 个副本的 topo 段位置完全相同 —— 那是 bug，不要照抄。
   本项目每个副本用 `seed_base + replica_id`。
   另外上游 `0.InitialConfigurations/` 下**只有 `Eq.5_1.N1000.data` 是 N=1000**，
   其余 `Equilibrated.*` 全是 N=2000（上游 README 自身写错了）。

**KymoKnot 区分不了左右手三叶结**（Alexander 行列式对两者相同）。计划文档实验 5 期待的
手性偏好只能用结区平均 writhe 的符号做代理量，不是严格拓扑不变量，结果里必须标注。

**上游那个 `fix topo2` 我们不用**，除了 API 老化，还有一条决定性理由：它在 `init()` 里
硬拒绝任何 dihedral / improper style（`fix_topo2.cpp:251`，因为它会改原子类型，
作者没验证过与 dihedral 拓扑的交互）。而 Brackley Model 1 的**扭转项就是两个 dihedral
harmonic** —— 步骤 02 之后必然用到。所以重定位逻辑走 Python 驱动的 `set` 命令，
不移植那个 fix。配套地，现在的 `atom_style angle` 到步骤 02 也要换成能带 dihedral 的。

## 各步骤一览

| 目录 | 对应计划文档 | 假说 | 内容 | 验收 | 状态 |
|---|---|---|---|---|---|
| `01-baseline-repro/` | **无对应** —— 纯工程验证 | — | 复现 NAR 2022（无扭转 ring + 软核 topo 段） | 5_1 → 3_1 → unknot 衰减序列与时标量级对上；static 明显慢于 random | ✅ **已通过**（2026-08-11，10⁸ 步 × 8 副本 × 2 组）。结型单调向简；static 中位半衰期 3.05×10⁷ vs random 1.5×10⁶ 步，约 20× |
| `02-twist-calibration/` | §2.2 可扭转 DNA 力场 | ~~—~~ | 加扭转（Brackley Model 1 patchy bead） | ⟨cos β⟩、ξ_b、ξ_Tw 对上原文解析理论；Lk 严格守恒 | ⏸️ **暂缓**（不做超螺旋）。[`plan.md`](02-twist-calibration/plan.md) 已含三路审核的技术修正，可直接重启 |
| `03-H1-density/` | 三节 实验 1 · 压缩组 | **H1** | 关扭转，扫 confinement 半径；**WT/EQ 用压实程度区分** | 无 topo 段对照跑必须检出 0 次穿越；`B_topo(φ)` 趋势可判读 | 🚧 **两批生产已跑完**（2026-08-13）。`outfile/B-tier/` 定标定，`outfile/C-fine/` 出主结果：**`B_topo(φ)` 单调上升，零点在 φ≈0.007**（−0.169±0.075 → +0.743±0.093，6 个点），对照跑全部 0 次穿越 —— **验收前两条通过**。⚠️ 实测推翻两条设计假设，见 [`docs/07` A12/A13](docs/07-与设计文档的出入.md) ← **当前步骤** |
| `04-exp2-ctd/` | 三节 实验 2 | — | **v0.3：去掉外壁，让 CTD 桥联自己把链压实**，φ 变成测量量。主可观测量从稳态 `B_topo` 换成**速率 / 首达时间**（`S_syn` 降级为次要产出） | ①无 topo 段对照检出 0 次穿越 ②桥的实测 τ_res 对得上名义值 ③与实验**直接比概率**不反解靶值 | 🚧 **代码已落地，未跑生产批次**（2026-08-14）。`lib/topolock/ctd.py` + 30/30 自检、driver 集成（含续跑存桥、制备协议）、418-run 派发脚本、两个分析脚本。**验收①已提前通过**：topo 关 + 50 条桥检出 0 次穿越。⚠️ 实测发现体系在 N∈[25,75] **双稳**（滞后 13.7），批次必须指定制备协议，详见 [`04-exp2-ctd/plan.md`](04-exp2-ctd/plan.md) |
| `05-exp3-conformation/` | 三节 实验 3 | — | 固定浓度，改 DNA 排列方式 | 摆法之间差异可判读 | 🚧 空。**现有引擎够用** |
| `06-exp4-mutants/` | 三节 实验 4 | — | 四组突变体对照 | 四组定性排序对得上 | 🚧 空。**三组现有旋钮可近似** |
| `07-H2-rule/` | 2.4 节 规则二/三/四 | **H2** | 换成带角度/手性权重的穿越规则 | 自由 DNA 上重现 1/80 简化因子 | 🚧 空。需另写引擎 |
| `08-analysis/` | 三节 实验 1 的判读 | **H1** | ~~两组并排比较~~ → 密度组自身的 B_topo(ρ) 趋势 + 与实验硬指标对照 | B_topo 随密度的趋势可判读 | 🚧 空 |
| `09-result/` | — | — | 最终图表与报告 | — | 🚧 空 |

各步骤的详细说明和前置依赖见各自目录下的 `README.md`。

## 约定

- **可移植性**：代码里不允许出现绝对路径或项目目录名字面量。Python 走 `topolock.paths`，
  Bash 走 `tools/common.sh`，两者都从脚本自身位置推导。
  改动后跑 `bash tools/check_portability.sh`。
- **提交批量作业前先确认**：这是 13 人共享的机器（32 物理核 / 31 GB / 2 张卡）。
  派发副本前要先报命令、副本数、并发数、预计内存和墙钟。并发上限默认 **24**（2026-08-15 用户改的，原为 16）。
- **可重跑**：每次运行把 config、seed、代码版本写进输出目录。
