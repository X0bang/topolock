# 04-exp2-ctd —— 实验 2 · CTD 桥联

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **流水线位置**：01 ✅ → 03 ✅ → **`04`** / 05 / 06 → 07 → 08 → 09
> **对应计划文档**：三节 实验 2　**前一步**：[`03-H1-density/`](../03-H1-density/)　**判读在**：[`08-analysis/`](../08-analysis/)

**两条模型线均已跑通并有正式 pilot 数据**（2026-08-17）。完整方案见 **[`plan.md`](plan.md)**，
工程约定与实测的 LAMMPS 坑见 **[`CLAUDE.md`](CLAUDE.md)**。

> 🔵 **本目录按两条平行线整理，跑同一套骨架、只换“吸引从哪来”：**
>
> | | restraint 线 | **Brackley 线**（新） |
> |---|---|---|
> | 入口 | `CDT-implicit-spring-line/script/run_exp2_ctd.py` + `CDT-implicit-spring-line/infile/exp2_ctd.yaml` | `CDT-explicit-particles-line/script/run_brackley.py` + `CDT-explicit-particles-line/infile/brackley.yaml` |
> | 吸引 | driver 记账的 `fix restrain` 谐振子，**盒子里没有蛋白粒子** | 真的放会扩散的蛋白珠（PNAS 110:E3605, 2013） |
> | 扫描轴 | `n_bridges × k_offs` | `n_prots`（**浓度轴**），ε 固定 |
> | 热力学自洽 / 参数可抄文献 / 有浓度轴 | ❌ ❌ ❌ | ✅ ✅ ✅ |
> | 价数 | ✅ 硬上限 | ⚠️ 涌现，实测约 4 段 |
>
> **为什么要两条**：restraint 线的四条不严谨根都在"桥由外部时钟驱动"，
> 显式线全没有，代价是价数管不住。**互为对照，不是谁替代谁。**
> 完整对照表、代码支点、压实扫描结果见 [`plan.md`](plan.md) **§11**。
> 两条线各自有 `infile/script/analysis/outfile`，入口和数据不会串线；底层
> `lib/topolock/`、forcefield 与根目录的共享分析实现不复制。
> 逐线说明见 [`CDT-implicit-spring-line/`](CDT-implicit-spring-line/) 和
> [`CDT-explicit-particles-line/`](CDT-explicit-particles-line/)。

## 问什么

CTD 桥联能不能做出**均匀压缩做不到**的事。

原来的问法是"CTD 与高浓度有没有 1+1>2 的协同（`S_syn`）"。这个问法被两条证据改了：

- **`S_syn ≈ 0` 是可预期的**：`ΔCTD` 形不成 catenane，但**加 PEG 这个纯粹的
  大分子拥挤剂之后就恢复到 WT 水平**（*J. Biochem* 159:363 Fig. 4）。作者的结论是
  CTD 的功能就是"提高酶在底物附近的局部浓度"—— 而 confinement 干的正是这件事。
- **真正没解释的缺口是动力学的**：实验的 lump DNA 含量 WT/EQ 只差 **1.46×**，
  抗蛋白酶比例却差 **8.09×**。用稳态 `P_knot` 对不上（1.46× 只值 1.45×），
  换成**速率** `k_create` 才对得上一半（2.23×）。详见
  [`docs/07` C5](../docs/07-与设计文档的出入.md)。

## 体系（v0.3，2026-08-14 定）

```
N 个「只桥联、不催化」的 bridger（每个价数 2 = 一条桥）
     +  1 个催化 topo 段（软核段，负责 strand passage）
     +  **无外加 confinement** —— φ 是测量量，不是输入
```

**为什么不是"单个二聚体"**：单个二聚体（价数 1–2）压不动 1000 珠的链。
NC 2025 的 lump 里做压实的是 **condensin 的环挤出**，本模型没有 condensin。
所以标定目标换成 **Wu et al.**（bioRxiv 2024.10.15.618281）：topo IIα 单独、
无 ATP、在 ≤100 pM 触发聚合物塌缩，**Hill n = 10**（十来个分子协同）。
这个拆分对上了两条实验事实：lump 形成**依赖 CTD 但不依赖催化活性**、
压实**不需要 ATP**。

## 已经量出来的

**桥联确实压得动**（`scratchpad/probe_compact.py`，N=1000 真实体系，各 3×10⁶ 步）：

| N_bridge | 0 | 25 | 50 | 100 |
|---|---|---|---|---|
| R_g | 25.49 | 19.11 | 15.53 | **13.29** |
| **φ_eff** | 0.0035 | 0.0083 | 0.0155 | **0.0248** |
| MD 开销 | — | +2.7% | +5.8% | +11% |

`φ_eff` 落在 **[0.0035, 0.025]**，正好是 03 测出 `B_topo` 变号（φ≈0.007）、
`k_create` 跨 362× 的那一段。

`φ_eff = N / (8·(√(5/3)·R_g)³)`，**与 03 的 φ 同尺**（已验：均匀实心球 R=13.57
给出 0.05003 vs 03 的 0.05002）。定义写在共享实现
[`analysis/compaction.py`](analysis/compaction.py) 的 docstring 里；日常应从每条线自己的
`analysis/compaction.py` wrapper 进入。

## 怎么跑

```bash
source ../tools/common.sh

"${LAMMPS_PY}"   ../lib/tests/test_ctd.py            # 30/30
"${LAMMPS_PY}"   ../lib/tests/test_observables.py    # 51/51
bash ../tools/check_portability.sh

"${LAMMPS_PY}" CDT-implicit-spring-line/script/run_exp2_ctd.py --dry-run
"${LAMMPS_PY}" CDT-explicit-particles-line/script/run_brackley.py --dry-run

"${ANALYSIS_PY}" CDT-implicit-spring-line/analysis/compaction.py --batch P1
"${ANALYSIS_PY}" CDT-explicit-particles-line/analysis/compaction.py --batch B-transition
"${ANALYSIS_PY}" analysis/knot_rate.py --batch C-fine   # 04a，消费的是 03 的数据
"${ANALYSIS_PY}" CDT-implicit-spring-line/analysis/first_passage.py --batch <批次>   # 主可观测量：P_res(t)
"${ANALYSIS_PY}" CDT-explicit-particles-line/analysis/periodic_topology.py --batch <批次>
```

参数在 [`CDT-implicit-spring-line/infile/exp2_ctd.yaml`](CDT-implicit-spring-line/infile/exp2_ctd.yaml)，扫描轴是
**`n_bridges × k_offs`**（压实 × 驻留时间）。

## 验收

1. 🔴 **`ctd_n_bridge=0` 的对照跑必须与 03 的无约束跑同分布**，且**检出 0 次穿越**
   （若同时关掉 topo 段）。桥联是新的几何机制，它有没有制造假阳性穿越只能靠这条查。
   措辞注意：判据是"检出 0 次穿越"，不是"`B_topo = 0`"——`n_pass = 0` 时
   `B_topo` 是 **nan**。
2. **桥的实测 τ_res 要对得上名义值** `chunk / k_off`。明显偏小就说明 τ_res 这个轴
   没被控制住（候选耗尽补不上桥，或续跑点丢桥），而那是 04 的主轴。
3. **与实验对照用一致性检验，不要反解靶值。** 实验给的是同一协议下的
   `(P_WT, P_EQ) = (0.82, 0.10)`；反解出的 `k_WT/k_EQ ≈ 15.9` **不可用**
   （EQ 的 10.1% 低于 Y803F 的 15.15% 非拓扑本底，比值无上界）。详见 `docs/07` C5。

## 状态

| | |
|---|---|
| `lib/topolock/ctd.py` + `lib/tests/test_ctd.py` | ✅ 30/30 |
| `driver.py`：七个 `ctd_*` 字段、cycle 边界增删、续跑存桥、**制备协议** | ✅ `ctd_n_bridge=0` 时命令序列逐字不变 |
| `lib/topolock/knot_typing.py` | ✅ 2026-08-15 从 03 提取（03 的输出逐字节不变） |
| `CDT-implicit-spring-line/script/run_exp2_ctd.py` | ✅ P1：7 cells × 16 replicas，完整分析完成 |
| `CDT-implicit-spring-line/infile/exp2_ctd.yaml` | ✅ 扫描轴 `n_bridges × k_offs` + 制备协议 |
| `CDT-explicit-particles-line/script/run_brackley.py` | ✅ B-transition：主网格 32 replicas/cell 完成 |
| 两线的 `analysis/` | ✅ 各自入口已隔离；共享 compaction 实现 |
| 桥的抗张力标定（对上 1.5 pN） | 🟡 **已测出量级**：K=10 时屈服力 3–6 pN，比实验的 1.5 pN **偏硬 2–4 倍**。⚠️ K 同时决定成核，要二维扫 `(K, N_bridge)`；**在那之前不能说已按 1.5 pN 标定** |
| `schedule.n_prod` | ✅ 当前两线均采用 `4e6` steps；新参数仍须复核 censoring/drift |
| 正式参数扫描 | 🚧 pilot 已完成；扩大参数轴前先基于现有结果收窄网格 |

> 🔴 **一条必须知道的物理**：体系在 `N_bridge ∈ [25, 75]` 上**双稳**
> （伸展相 R_g≈29 / 压实相 R_g≈15–21，滞后最大 13.7）。
> 落在哪一相取决于**制备历史**，所以批次必须显式指定制备协议
> （`ctd.n_bridge_prep` / `ctd.prep_steps`）。
> 两个相正好落在 03 的 `B_topo` 变号点 φ≈0.007 两侧 —— 详见 [`plan.md`](plan.md)。
