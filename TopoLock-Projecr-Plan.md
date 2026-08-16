# 模拟 condensin 与 topo II 协同作用（修改后计划）

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`CLAUDE.md`](CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

> 本文档在导师原计划的基础上，结合对相关文献原文的核查，对核心物理假说、DNA 模型、CTD 建模、拓扑分析方法等做出系统性修订。结构与原计划一一对应，便于比对。文献引用统一采用"题目 + 期刊 + 年份"格式，不列作者姓名。对证据来自不同语境（如转录场景而非 condensin 场景）的引用，在正文中加入了明确说明，避免误导。

## 📌 v2 修订记录（2026-08-14）—— 先读这一节

> 本文档是**动手之前**写的科学规格。代码写完、实验跑过之后，其中若干条被事实推翻或
> 被实测回答。**本节是入口，正文里逐处标了 ✅（已实测回答）/ 🔴（已被推翻）/ ⏸️（暂缓）。**
>
> **权威顺序**：实测 / 原文出处 > [`docs/07-与设计文档的出入.md`](docs/07-与设计文档的出入.md)
> （逐条对账）> 各步骤 `plan.md` > 本文档。**冲突时本文档让位。**

### 本节的实验编号 ↔ 磁盘上的目录（2026-08-14 对齐）

⚠️ **这张表在 2026-08-14 之前是缺的**，导致目录结构照「假说 H1–H4」切，
而本文档第三节是照「实验 1–5」切，两套划分对不上：实验 2/3/4 一度没有任何目录。
**现已一一对应。**

| 本文档的实验 | 目录 | 状态 |
|---|---|---|
| —（工程验证，本文档无对应节） | `01-baseline-repro/` | ✅ 通过。`static` 中位半衰期 3.05×10⁷ vs `random` 1.5×10⁶ 步（20×）；162 项自检全绿 |
| §2.2 可扭转链力场 | `02-twist-calibration/` | ⏸️ 本阶段不做超螺旋。方案已定稿，可随时重启 |
| **实验 1** 浓度 → `B_topo` | `03-H1-density/` | ✅ **主曲线已出**，见[下方实测结果](#-实测结果2026-08-13c-档) |
| **实验 2** CTD 桥联 → 打结**速率** | `04-exp2-ctd/` | ✅ **代码已落地，生产批次未跑**（2026-08-14）。`lib/topolock/ctd.py` 267 行 + `test_ctd.py` 30/30；`driver.py` 集成 9 个 `ctd_*` 字段。⚠️ **v0.3 已改主可观测量**，见下 |
| **实验 3** 固定浓度、改排列方式 | `05-exp3-conformation/` | 🚧 空。**现有引擎就够用** |
| **实验 4** 四组突变体对照 | `06-exp4-mutants/` | 🚧 空。**三组用现有旋钮可近似** |
| §2.4 规则二/三/四（假说 H2） | `07-H2-rule/` | 🚧 空。要另写穿越判定引擎 |
| **实验 5** ΔLk 扫描 | **已删除** | 🔴 底物存不住超螺旋，见下 |

> ⚠️ **实验 1 在修订时被拆成了两条对照臂**——压缩组（H1）和扭转组（H3）。
> 前者就是 `03-H1-density/`；后者曾是 `04-H3-torsion/`，**现已随实验 5 一并删除**。
> 所以 03 不是"假说 H1 的目录"，它是**实验 1 的压缩臂**。

> ⚠️ **`07-H2-rule/` 不对应任何编号实验**：实验 1–4 改的都是体系与条件，
> 只有它改**穿越规则本身**。⚠️ 别把它和**实验 3** 混起来——实验 3 用同一条对称规则
> 只换构型，现有引擎就能跑；H2 要重写判定与执行。

### 三条被推翻的说法

| # | 本文档原来说 | 事实 |
|---|---|---|
| 1 | 2.4 / 2.5 / 九节：「PNAS 116:8149 (2019) 的开源 LAMMPS 代码可直接复用」 | **不存在这份代码**。改用同组后续 NAR 50:4659 (2022) 的公开仓库 |
| 2 | 2.2 节：可扭转链需要专门实现 | 标准 LAMMPS 内置功能即可（`fix rigid` + `angle` + `dihedral`），Brackley 原文明说 |
| 3 | **贯穿全文的超螺旋机制** | 🔴 **被解释的实验底物存不住超螺旋**，见下 |

### 🔴 最要紧的一条：超螺旋机制失去了实验支撑

查证被解释的那篇论文——*Functional interplay between condensin I and topoisomerase IIα
in single-molecule DNA compaction*，**Nat Commun** 16:7239 (2025)，
DOI `10.1038/s41467-025-62600-5`：

- **底物两端各只挂一个 biotin**（λ 的两条 cos 突出端寡核苷酸各把一个 T 换成
  biotinylated-dT）。单点 streptavidin 锚定 = 自由旋转铰链，**Lk 不守恒**；
  做扭转受限底物的标准做法是每端挂 3–10 个标记，本文没有。
- 拉伸是**流体拖曳**（20 μl/min → 0.07±0.02 pN；1 ml/min → 1.2±0.33 pN）。
- 体系里本来就有 topo IIα，即便扭转被约束住也会被松弛掉。
- 论文把 WT/EQ 的 8 倍差异归因于 **lump 尺寸**，不是超螺旋：
  *"An ATP hydrolysis-deficient mutant of condensin I forms **smaller lumps**,
  in which the probability of DNA knotting is markedly reduced."*
- 论文明确**不主张**观察到手性：*"it is uncertain whether they have specific
  chiralities"*，理由是重组 condensin I 未经有丝分裂磷酸化。

**后果**：H3（扭转驱动）与依赖它的一切（2.2 节扭转项、实验 5、Level 2 的 ΔLk 注入规则、
十一节的理论表述）**全部暂缓**。四假说结构缩为 **H1 / H2** 两条在推。

⚠️ **扭转本身并非无用**——它改变构象系综与 juxtaposition 几何，仍会影响 B_topo。
但**辩护理由要换**，且不能再引 *Cell* 98:239 (1997/1999) 的手性结论
（那是经有丝分裂磷酸化的天然 condensin，另一个体系）。

---

## 修订说明：核心假说的改变

原计划的隐含前提是"condensin 提高局部浓度 → topo II 随机 strand passage → 大概率导致打结"。这个前提在物理上不完全成立：真实的 II 型拓扑酶在自由 DNA 上表现出的是**方向性的拓扑简化**——把结/连环压到热力学平衡值的 1/80 以下，而非随机、对称的穿越。

依据：《Simplification of DNA Topology Below Equilibrium Values by Type II Topoisomerases》，**Science** 277:690–693 (1997)。

修订后的核心假说是：

> ~~condensin 通过 ATP 驱动的持续喂入 **以及超螺旋注入**，把 DNA 局部推入一个**高结概率的构象系综**（高密度 + 正超螺旋）~~；topo IIα 提供让体系弛豫到这个新平衡态的动力学通道；CTD 的作用是延长 topo II 在该区域的驻留时间，使"瞬时几何压实"有机会被催化转化为"持久拓扑锁定"。

🔴 **v2 修订**：划掉的部分里"超螺旋注入"一项失去实验支撑（见 v2 修订记录）。当前表述改为：

> condensin 通过 ATP 驱动的持续喂入，把 DNA 局部推入一个**高结概率的构象系综**（高密度）；
> topo IIα 提供弛豫到该新平衡态的动力学通道；CTD 延长驻留时间，
> 使"瞬时几何压实"有机会被催化转化为"持久拓扑锁定"。

✅ **"高密度 → 高结概率构象系综"这一句已由步骤 03 实测支持**：对称规则下
`B_topo(φ)` 随填充分数单调上升，零点在 φ ≈ 0.007。详见[§三 实验 1](#-实测结果2026-08-13c-档)。

这一改变影响后续几乎每个模块，具体见下文。

---

## 一、总体机理框架（修订）

保留原计划"lump formation/condensation ≠ topological locking/knotting"这一核心拆分——这与实验中 Y803F（能凝聚不能锁）、ΔCTD（不能凝聚）、EQ（能锁但概率低）三个突变体的分离结果直接吻合，是整个方案最重要的立足点，不需要改动。

总体协同过程改写为五个连续步骤：

1. condensin 捕获一段 DNA，形成 feeding loop，ATP 驱动下持续挤出、喂入新的 DNA contour；
2. ⏸️ ~~**在喂入的同时，向该段 DNA 净注入超螺旋（ΔLk）**~~
   —— **暂缓**：实验底物存不住超螺旋（见 v2 修订记录）。这一步当前不建模；
3. 被输送来的 DNA 在 topo IIα CTD 介导的少价、长驻留桥联下形成稳定 lump；
4. lump 内 DNA 密度和超螺旋应力升高，使这一局部构象的**平衡拓扑分布本身偏向多结**；topo IIα 在其中做 strand passage，催化体系向这个新平衡弛豫；
5. 去除蛋白质后，只有真正完成了拓扑锁定（打结）的结构保留为 protease-resistant lump——凝聚本身不足以耐蛋白酶。

原三假说改写为四个并列假说，模拟需要设计能区分它们的数值实验：

- **H1：density-driven**（纯密度驱动，无超螺旋、无几何选择性，对称 passage 规则）
- **H2：geometry-selective**（topo II 本身带钩状并置几何选择性，不依赖超螺旋）
- **H3：torsion-driven**（超螺旋注入是主因，passage 规则可以是对称的）
- **H4：combined**（密度 + 几何选择性 + 超螺旋 + CTD 驻留时间共同作用）

🔴 **v2 状态**：H3 与 H4 中的超螺旋分量**暂缓**（见 v2 修订记录）。
当前只推 **H1**（步骤 03，✅ 有正面证据）与 **H2**（尚未开始）。
⚠️ 原来"两组并排四选一判读"的对照结构随之失效——03 的结论只能作为 H1 的正面证据
**单独陈述**，**不能**据此说"因此不是 H3"。

依据：
- 《Simplification of DNA Topology Below Equilibrium Values by Type II Topoisomerases》，**Science** 277:690–693 (1997)（拓扑简化的实测量级）
- 《Mechanism of topology simplification by type II DNA topoisomerases》，**PNAS** 98:3045 (2001)（hooked juxtaposition 钩状并置模型）
- 《Knotting probability of DNA molecules confined in restricted volumes: DNA knotting in phage capsids》，**PNAS** 99:5373 (2002)（受限空间打结概率的实测数据）
- 《Simulations of knotting in confined circular DNA》，**Biophysical Journal** 95:3591 (2008)（受限空间打结概率的模拟研究）

---

## 二、Level 1：可扭转 DNA 模型——局部凝聚态中的 strand passage 与打结

### 2.1 研究目标（不变）

在多大 DNA 浓度、超螺旋密度、CTD 吸引强度、弯折程度和交叉几何条件下，strand passage 会从"主要解结"转变为"主要打结"？H1–H4 四个假说分别对应哪一组参数区间？

> ✅ **"从主要解结转变为主要打结"这个转变点，已经量出来一个了。**
> 步骤 03 在**纯密度**维度上测到 `B_topo` 的零点穿越在**填充分数 φ ≈ 0.007**：
> 低于它每次穿越净**解结**，高于它净**打结**。
> 无约束基准是 **−0.169 ± 0.075**（净解结，与 01 的 5₁→unknot 自洽），
> φ=0.03 时是 **+0.743 ± 0.093**。**是 confinement 把符号翻过来的。**
> 详见[§三 实验 1](#-实测结果2026-08-13c-档)。
>
> 其余三个维度：超螺旋 ⏸️ 暂缓；**CTD 代码已落地但生产批次未跑**（`ctd_k_off` 是桥的驻留时间，⚠️ **不是** `topo_rate` —— 后者是催化段的重定位速率，两个不同的量）；交叉几何属 H2。

### 2.2 DNA 模型（新增扭转自由度，P0 修订）

保留原计划的离散 worm-like chain 骨架：

$$U_{DNA} = U_{bond} + U_{bend} + U_{EV} + U_{CTD} + U_{twist}$$

bead 直径 σ = 2 nm，bond 长度 b = 2 nm（每 bead 约 6 bp），κ ≈ 25 k_BT（Lp=50 nm），排斥用 WCA 势——这些参数不变。

**新增扭转能项**：

$$U_{twist} = \frac{C}{2b} \sum_i (\Delta\phi_i - \Delta\phi_i^0)^2$$

其中 C 为扭转刚度（DNA 典型取值 C ≈ 100 nm·k_BT），Δφ_i 为相邻 bead 间的扭转角，Δφ_i^0 为该处施加的本征扭转（由 condensin 喂入注入，见五节）。每个 bead 需额外携带一个局部参考系（frame）以定义扭转角，可采用标准的可扭转 WLC 实现（discretized twistable worm-like chain，TWLC）——这不是本方案自创的写法，而是 DNA 粗粒化模拟领域已有专门方法论文支撑的标准做法，具体实现（含 LAMMPS 版本）与典型参数取值见下方依据。

依据：
- 《Models for twistable elastic polymers in Brownian dynamics, and their implementation for LAMMPS》，arXiv:1404.1704（专门讨论可扭转弹性链在布朗动力学中的实现，含 LAMMPS 具体实现，并指出弯曲+扭转同时存在时需注意能量函数是否正确回归连续弹性理论极限，是本节公式的直接方法论依据）
- 《Equilibrium Fluctuations of DNA Plectonemes》，arXiv:2205.07735（离散 TWLC 模型，弯曲刚度 A=40 nm、扭转刚度 C=100 nm，经磁镊实验数据校准，与本节采用的 C 典型取值一致）
- 《Topological tuning of DNA mobility in entangled solutions of supercoiled plasmids》，**Science Advances**（用谐振式势能约束扭转角、刚度取值与 DNA 扭转持续长度同量级，模拟超螺旋质粒 DNA，公式结构与本节一致）

不再采用"第一阶段省略扭转"的简化——这是原计划中影响最大的一处修改：省略扭转会导致模型原则上无法区分 WT 与 EQ condensin，也无法产生任何手性偏好。

**注意**：此处引用的《Transcriptional supercoiling boosts topoisomerase II-mediated knotting of intracellular DNA》一篇，其原始实验语境是**细胞内转录产生的超螺旋**对 topo II 打结的影响，并非直接研究 condensin/topo IIα 体外单分子体系；这里是把其"正超螺旋促进 topo II 打结"这一机制性结论，类比迁移到本体系（同样是"正超螺旋 + topo II"的组合），作为间接支持证据，不应理解为该文献直接研究了 condensin。

依据：
- 《ATP-dependent positive supercoiling of DNA by 13S condensin: a biochemical implication for chromosome condensation》，**Cell** 90:625–634 (1997)（condensin 引入正超螺旋的经典生化证据）
- 《13S Condensin actively reconfigures DNA by introducing global positive Writhe: implications for chromosome condensation》，**Cell** 98:239–248 (1999)（condensin 配合 II 型拓扑酶产生带正手性三叶结）
- 《All eukaryotic SMC proteins induce a twist of -0.6 at each DNA-loop-extrusion step》，**Science Advances** 10:eadt1832 (2024)（真核 SMC 每挤出步引入 ΔLk≈−0.6 的直接单分子测量）
- 《Cohesin supercoils DNA during loop extrusion》，**Cell Reports** 44:115856 (2025)（cohesin 每步 ΔLk=−0.63±0.12）
- 《Transcriptional supercoiling boosts topoisomerase II-mediated knotting of intracellular DNA》，**Nucleic Acids Research** 47:6946–6955 (2019)（正超螺旋使 topo II 介导打结概率提高 >25 倍；语境见上方注意事项）

**另需注意**：关于 ΔLk≈−0.6 一文测的是单步瞬时扭转的符号，与 condensin 正超螺旋两篇经典文献描述的净稳态超螺旋方向不完全是同一个测量语境，建模前需仔细核对本体系应采用的净超螺旋方向，不能想当然照搬符号。

### 2.3 CTD 建模（删除模型 A，P0 修订）

**删除原模型 A**（弥散 DNA-DNA 平均场吸引）。该模型隐含 CTD 能同时桥接任意多对 DNA 段，与实验直接测得的化学计量矛盾：论文中每个 lump 通常只含单个 topo IIα 二聚体（约 75%）和单个 condensin I 复合体（约 48%），单个二聚体不可能维持一个弥散吸引场。

**保留模型 B（显式动态 bridge），并限制价数**：

$$k_{on}, \quad k_{off}, \quad r_{bind}, \quad \tau_{res} = 1/k_{off}$$

新增约束：同一时刻至多 1–2 个 DNA-DNA 桥联接触，对应单个 CTD 无序区的物理价数上限。

**关键修改**：lump 的"20 分钟持久性"不再归因于桥联能量阱够深，而归因于**结本身这个拓扑锁**——一旦完成打结，即使去除全部蛋白约束，结构在拓扑上也无法自行解开。CTD 只负责让 topo II 在该区域待得够久、有机会完成催化反应，不负责维持结构形状。

保留模型 C（topo II 核心 + CTD 尾链）作为后期精细化选项，不作为优先实现。

依据：被解释的实验论文本身（图 2c/2d、Supplementary Fig. 2c–j 的单分子荧光光漂白定量）；《Guiding functions of the C-terminal domain of topoisomerase IIalpha advance mitotic chromosome assembly》，**Nature Communications** 12:2917 (2021)；《DNA-binding activity of rat DNA topoisomerase II alpha C-terminal domain contributes to efficient DNA catenation in vitro》，**Journal of Biochemistry** 159:363 (2016)。

### 2.4 strand passage 的 coarse-grained 实现（修订，P1）

**这一节要解决什么问题**：Topo IIα 真实的分子机制是——先抓住一段 DNA 双链（称为 G-segment，即"门段"），在 ATP 结合驱动下把附近另一段 DNA（称为 T-segment，即"被搬运段"）夹进来，然后把 G-segment 的两条链都切开、形成一个临时缺口，让 T-segment 穿过这个缺口到另一侧，最后缺口重新连接、T-segment 被释放。这一整套动作涉及双链断裂、跨链穿越、再连接，如果在计算机里逐原子甚至逐碱基对地模拟这个化学过程，计算量会大到完全无法承受，尤其考虑到本方案要跑的是几十 kbp、几十分钟时标的体系。

因此本节的目标是：用一条简化的规则，把"什么时候允许发生一次穿越、穿越后拓扑状态怎么变"抽象出来，不去管开门、切割、重连这些化学细节本身，只关心穿越前后 DNA 链的空间构型变化。这条规则要满足两个要求：一是物理上要合理（不能允许链凭空穿过自己），二是要能同时容纳"随机穿越"和"带方向偏好的穿越"这两类候选机制，因为目前并不确定 topo II 在这个具体体系里到底是不是带方向偏好——这正是本节设计的核心考量。

**判定"允许发生一次穿越"的三个条件**：对链上任意两段非相邻的 DNA 片段 i 和 j（可以理解成两小段虚拟的 G-segment 候选和 T-segment 候选），只有同时满足以下三个条件，才允许尝试一次穿越操作：

- **距离条件** $r_{ij} < r_{Topo}$（取值范围 $r_{Topo}=3\text{–}5$ nm）：这个距离对应 topo IIα 这个二聚体蛋白本身的物理尺寸——它能同时钳住两段 DNA 双链，但这两段必须靠得足够近，蛋白质才够得着。3–5 nm 大致相当于两到三个 DNA 双链的直径，是一个合理的"够得着"的物理范围。
- **序列距离条件** $|i-j| > n_{local}$：DNA 链本身是连续弯曲的，链上挨得很近（相隔几个 bead）的两小段，仅仅因为链自身弯曲，也可能在空间上凑得很近——但这种"近"只是同一段链自己拐了个弯，不是两段真正独立的 DNA 发生了交叉。不加这个条件，模型会把大量"局部自然弯曲"误判成"交叉"，产生假阳性的穿越事件。设置 $n_{local}$（沿链方向的最小间隔）就是为了排除这类局部弯曲，只保留链上相隔较远、真正"绕回来碰上了"的交叉。
- **几何条件** $\alpha = \arccos(|\mathbf{t}_i \cdot \mathbf{t}_j|)$：$\mathbf{t}_i$、$\mathbf{t}_j$ 分别是这两段 DNA 在该处的切向量，α 是两段交叉时的夹角。不同角度的交叉代表不同的局部几何——两段近乎平行贴在一起、和两段近乎垂直交叉，虽然都满足前两个条件，但物理上是完全不同的构型，下面的"带方向偏好的穿越规则"正是通过这个角度来区分"这是不是一个 topo II 偏好下手的构型"。

三个条件全部满足，才把这一对 (i, j) 标记为当前时刻一次候选的穿越事件，进入下一步——用某条概率规则决定这次候选事件是否真的发生。

**穿越发生后，拓扑状态具体怎么变**：一旦判定发生一次穿越，具体操作是把 j 这一小段 DNA 从 i 这一小段的一侧"挪到"另一侧（即让它穿过去），链的其余部分保持连续不断裂。这个操作会改变链的整体拓扑状态——可能把一个原本没有结的构型变成有结的，也可能把一个已经打结的构型解开一部分，具体是哪种取决于穿越发生前这个局部交叉在整条链拓扑结构里扮演的角色。这也是为什么单次穿越的"方向性"（打结还是解结）不是这条规则本身能预先规定的——规则只负责"要不要在这里穿一下"，不负责"穿完之后是变得更乱还是更整齐"。

**四种候选的穿越概率规则**：判定满足三个条件后，是否真的执行这次穿越，由一个概率 $P_{pass}$ 决定。原计划列出了四种递进的候选规则，本节予以保留：

1. **随机近接规则**：$P_{pass}=p_0$，$p_0$ 是固定常数，跟角度、构型完全无关——只要满足前面三个几何条件就以固定概率发生穿越，不带任何方向偏好。
2. **crossover 偏好规则**：$P_{pass}=p_0 \cdot g(\alpha)$，在随机规则基础上乘上一个跟交叉角 α 有关的权重函数 $g(\alpha)$，例如偏好接近垂直（α 接近 90°）的交叉——对应"topo II 更容易在近乎垂直的交叉处下手"这个几何选择性假设。
3. **弯折 G-segment 偏好规则**：$P_{pass}=p_0 \cdot g(\alpha) \cdot h(\theta_G)$，再乘一项跟 G-segment 局部弯折角 $\theta_G$ 有关的权重——对应"topo II 更容易结合已经弯折得比较厉害的那一段 DNA 作为 G-segment"这个假设。
4. **手性 crossover 偏好规则**：$P_{pass}=p_0 \cdot g(\alpha) \cdot h(\chi)$，其中局部手性指标 $\chi = (\mathbf{t}_i \times \mathbf{t}_j) \cdot \mathbf{r}_{ij}$（两段切向量叉乘后再跟连接两段的位置向量点乘，结果正负号代表这个交叉是"左手性"还是"右手性"）——对应"topo II 对某一种手性的交叉有偏好"这个假设，是唯一一条能在模型里产生手性偏好结果的规则。

**为什么必须把这四条规则分成两组做对照测试**：这是本节相比原计划最主要的修订之处。原计划只是把四条规则列出来供选用，但没有说清楚该怎么用它们回答一个更根本的问题——实验里观察到的净打结现象，到底是因为 topo II 这个酶本身带有方向性偏好，还是因为 condensin 把 DNA 压缩、加了扭转之后，DNA 的构象本身就变得更容易打结，topo II 只是恰好催化了这个已经存在的趋势？

这个问题之所以重要，是因为已知的经典拓扑酶学研究（对自由、未受挤压的 DNA 做的实验）发现，真实的 II 型拓扑酶在体外能把 DNA 结/连环的数量压低到热力学平衡值的最多 1/80——这是一个非常强的、有方向性的简化效应，不可能是一条完全随机、不带偏好的规则能做到的。这个结果被称为"hooked juxtaposition"（钩状并置）模型：拓扑酶似乎偏好在 DNA 自身形成锐角"钩状"弯折的地方下手，这种偏好系统性地导向解结而非打结。

所以不能简单假设"topo II 只要随机乱穿越，遇到高密度构型自然就会打结"——如果 topo II 本身真的带有这种解结方向的选择性，把它建模成完全随机的规则可能从根本上就是错的。但也不能直接假设"topo II 一定带有方向偏好"——因为如果 condensin 制造出来的高密度、高扭转构型本身在统计意义上就已经大幅偏向"打结"这一侧，那么哪怕 topo II 完全没有方向偏好、只是随机地在这些构型里做穿越，也可能表现出净打结的效果（此时"打结"来自构型本身的统计偏向，而不是酶的偏好）。这两种可能性在物理机制上完全不同，必须设计能够区分它们的对照实验，不能只跑一种规则、看到打结就下结论。具体分组：

- **对称组**：只使用规则一（随机近接规则），配合密度驱动假说（H1，只提高局部 DNA 浓度、不加扭转）或超螺旋驱动假说（H3，注入扭转但穿越规则本身不带偏好）来跑模拟。要检验的问题：不需要假设酶本身带任何方向性偏好，仅仅靠 condensin 改变 DNA 的构象系综（更密、更多扭转），能不能重现出实验观察到的净打结现象、且量级对得上？若能重现，说明酶的方向偏好不是必需的，构象系综的改变就足够了。
- **几何选择组**：使用规则二、三、四（带 crossover / 弯折 / 手性偏好），配合几何选择性假说（H2，酶本身带方向偏好，不依赖扭转也能起作用）来跑模拟。要检验的问题有两层：第一，酶本身带的几何选择性能不能独立于超螺旋、单靠自己就产生净打结？第二，也是更重要的一个自我验证标准——这组规则跑在自由、未受挤压的 DNA 构型上时，能不能重现前面提到的 1/80 简化因子？如果一条声称"带几何选择性"的规则，连这个已知的、经过反复验证的实验基准都对不上，说明这条规则本身的参数设定就有问题，不该拿去用在更复杂的 condensin 体系里。这个"能不能先在简单体系里对上已知基准"的检验，是判断这组规则本身是否设置合理的独立标尺，跟"能不能解释 condensin 实验"是两件分开验证的事。

两组分别跑完、对比结果，才能回答"净打结的根源，主要是密度/超螺旋驱动的构象系综改变，还是酶本身的方向选择性，抑或两者都有贡献、各自占多大比重"这个开放问题——这正是本节设计出来、原计划完全没有涉及的关键对照结构。

**实现方式的参考**：不需要从零编写这套 Monte Carlo 穿越规则的代码。这类"局部满足条件即以某种概率交换拓扑连接关系"的实现，在 DNA 拓扑学的粗粒化模拟领域已有现成的开源实现——具体做法是在 LAMMPS 模拟框架里，把候选的 T-segment 临时设成对 G-segment"隐身"（即临时关闭两者之间的排斥体积作用），允许它在这一步跨过去，随后再恢复排斥、继续正常的分子动力学演化。这种"phantom 段"（临时隐身段）的技巧已经被专门用于把环挤出和拓扑酶穿越耦合在一起的模拟工作中实现过，代码开源，可以直接复用作为本节的具体实现基础，不必自己重新设计底层的碰撞检测和拓扑更新逻辑。

依据：
- 《Simplification of DNA Topology Below Equilibrium Values by Type II Topoisomerases》，**Science** 277:690–693 (1997)（1/80 简化因子的原始实测数据，本节对称组与几何选择组共同的参照基准）
- 《Mechanism of topology simplification by type II DNA topoisomerases》，**PNAS** 98:3045 (2001)（hooked juxtaposition 钩状并置模型，几何选择性规则的机制依据）
- 《Synergy of Topoisomerase and Structural-Maintenance-of-Chromosomes Proteins Creates a Universal Pathway to Simplify Genome Topology》，**PNAS** 116:8149 (2019)（phantom 段的 LAMMPS 具体实现，开源代码可直接复用）
- 《Knotting probabilities after a local strand passage in unknotted self-avoiding polygons》，arXiv:1104.2855（局部穿越前后打结概率变化的格点自避多边形研究，可作为几何选择组参数设定的补充参考）

### 2.5 passage 操作的数值实现（不变）

保留原计划的两种方法：方法 1（短暂关闭局部排斥+短程牵引，用于验证代表性轨迹）；方法 2（拓扑 Monte Carlo move + Metropolis 接受率，用于快速扫描参数空间）。建议流程不变：先用方法 2 建立相图，再用方法 1 验证。

**实现建议**：不必从零编写，优先 fork 上述《Synergy of Topoisomerase and Structural-Maintenance-of-Chromosomes Proteins Creates a Universal Pathway to Simplify Genome Topology》一文已开源的 LAMMPS "phantom 段"实现，可显著降低工程风险。

### 2.6 力尺度（新增，原计划缺失，P1）

模拟应以恒力方式拉伸链的两端（而非固定端点距离），力值直接取实验标定值：

- 基准：**0.07 ± 0.02 pN**（对应 20 μl/min 流速）；
- 高值：**1.2 ± 0.33 pN**（对应 1 ml/min 流速）。

硬预测：打结概率、lump 效率应随外力单调下降；WT 形成的拓扑锁在 1.2 pN 下应仍存活，Y803F 形成的假 lump（无拓扑锁）应在高力下完全消失——这与论文本身观察到的"流速升高时 lump 效率下降、Y803F 残余假 lump 在 1 ml/min 下彻底消失"直接对应，可作为模型的关键验证点。

依据：被解释的实验论文本身 Methods（LUMICKS C-trap 光镊 + Marko-Siggia/Bouchiat 修正 WLC 拟合）；《Stretching response of knotted and unknotted polymer chains》，**Physical Review Letters** 115:188301 (2015)。

### 2.7 Level 1 的模拟几何（体系不变，体系 III 增补分析方法）

保留原计划三组体系（体系 I：固定长度 ring DNA；体系 II：单个 condensin loop；体系 III：U-shaped tethered DNA）及其研究目的。

**体系 III 新增要求**：由于链是开放的，closure 方法的选择本身会引入歧义，尤其在 lump 这种局部致密构象下更明显，因此必须比较至少三种闭合方案（direct bridging、stochastic closure at infinity、minimally-interfering closure）并交叉验证，具体做法见第八节。

---

## 三、Level 1 的核心数值实验（修订）

原计划的实验 1–4 框架保留，实验 1 需要修订，新增实验 5。

### 实验 1：局部浓度是否足以诱导高 knotting probability？（修订）

**这个实验要回答的问题**：condensin 造出来的 lump，本质上是把一段本来松散伸展的 DNA，硬塞进了一个很小的局部空间。这个实验要单独检验的是——**只靠这个"塞进小空间"的动作本身（不需要任何 CTD 吸引、也先不考虑扭转），DNA 打结的概率会不会自然升高**？如果答案是肯定的，说明"压缩"本身就是驱动打结的一个独立因素，不需要额外假设别的机制；如果答案是否定的，说明光压缩不够，还需要别的东西（比如扭转，或者酶本身的方向偏好）来补足。这是整个模拟里最基础、也是必须最先跑清楚的一个问题——后面所有更复杂的实验（CTD、几何构象、突变体对照）都是在这个基础问题之上叠加变量，如果连这一步都没搞清楚，后面的结果会很难解读。

**具体怎么设计**：把 CTD 的桥联/吸引作用**完全关闭**（也就是 2.3 节里的模型 B 暂时不启用），只保留最基本的 DNA 链本身（弯曲、排斥）和一个物理性的约束空间（confinement）。然后只调节两个变量之一：

- **confinement 尺寸**：把 DNA 放进一个球形或柱形的虚拟容器里，通过缩小容器半径来强迫链变得更紧凑；
- **packing fraction（填充分数）**：在固定体积里塞入不同长度的 DNA，链越长、这个体积里的填充分数越高，效果上跟缩小容器是等价的。

两种做法本质上都是在做同一件事——**在不引入任何蛋白质吸引力的前提下，单纯提高 DNA 自身的局部密度**，看这件事本身能不能让打结概率上升。

**测量哪些量，各自代表什么**：

- **$P_{knot}$**：某个给定条件下，DNA 处于"打结"状态的概率（跑很多次独立模拟，数有百分之多少最终是打结的）。这是最直观的结果量，但它只反映"最终状态"，看不出打结的动态过程是怎么发生的。
- **$P_{create}$**：在一次 strand passage 判定为"发生"之后，这次穿越恰好把一个无结的局部构型变成有结的构型的概率。
- **$P_{remove}$**：同样是一次穿越发生之后，这次穿越恰好把一个有结的局部构型解开的概率。
- **$B_{topo} = P_{create} - P_{remove}$**：这是这个实验里最重要的一个量，代表"净打结偏置"——如果 $B_{topo} > 0$，说明平均而言每一次穿越更倾向于制造结而不是消除结；如果 $B_{topo} < 0$，说明整体偏向解结；如果接近 0，说明这个体系里打结和解结大致对半，没有明显偏向。$B_{topo}$ 比单看 $P_{knot}$ 更有诊断价值，因为它直接反映的是"每一次穿越动作本身的倾向性"，而不是被很多次穿越叠加、稀释之后的最终结果。

**为什么原计划的设计里藏着一个容易被忽略的陷阱**：如果这个实验只是简单地把 confinement 调小、然后测 $B_{topo}$ 变没变正，看到 $B_{topo}>0$ 就直接下结论"密度升高会导致净打结"，这个推理其实是不完整的，因为它没有说清楚 $B_{topo}$ 升高的**原因**到底是什么。这里有两种完全不同的可能性会给出同样"$B_{topo}>0$"的表面结果：

第一种可能性：这个体系用的 strand passage 判定规则，本身对某些几何构型（比如特定角度的交叉）有天然的偏好——如果这条规则本身带有方向性，那测出来的 $B_{topo}>0$ 只是在证实"这条规则本身选择性地倾向于打结"，跟"压缩"这件事本身没有必然关系，压缩只是让这类构型出现得更频繁而已。

第二种可能性：即使 strand passage 判定规则本身完全对称、不带任何方向偏好（也就是不管遇到什么角度的交叉，穿越概率都一样），压缩之后 $B_{topo}$ 依然可能测出正值——这是因为**在被压缩的构型系综里，"有结"这一类构型本身在统计上的数量占比就已经比"无结"构型更多**，所以即使穿越规则完全公平地随机作用，最终统计出来的净效果也会表现为偏向打结，这纯粹是构象统计意义上的偏置，不是穿越规则本身有方向性。

这两种情况在物理机制上是完全不同的事，但如果只用一条不确定是否对称的规则去跑实验，测出 $B_{topo}>0$，是没法区分到底是哪一种原因造成的。这正是原计划里那句警告"对充分平衡、完全对称的 passage 规则，topo II 不一定表现出持续的净打结方向"想提醒的事——这句话反过来说也成立：**如果规则确实完全对称，那么测出来的任何 $B_{topo}>0$，就只能归因于构象统计本身的偏置，不可能是规则的锅**，这恰好是一个可以拿来做干净测试的条件，而不该只当作一句需要担心的警告写在脚注里。

**修订后的具体做法**：

1. **必须明确使用完全对称的 strand passage 规则**（对应 2.4 节四条候选规则里的"规则一：随机近接规则"，$P_{pass}=p_0$，不带任何角度或手性权重）来跑这个实验。这样一来，如果测出 $B_{topo}>0$，就可以排除"是规则本身带偏好"这个解释，唯一剩下的解释就只能是"压缩改变了构象系综本身的统计"——这是一次干净的检验，专门用来回答"密度驱动"这个假说（H1）能不能独立成立。
2. **新增一组对照：不改变密度，只注入超螺旋**。具体做法是保持 confinement 尺寸和 packing fraction 都固定在未压缩的基准水平，只启用 2.2 节新增的扭转能量项，给链注入一定量的净 ΔLk，同样用对称规则测 $B_{topo}$。这组要单独回答的问题是：**如果完全不压缩、只是让链带上扭转应力，够不够独立地产生净打结偏置**？这是专门用来检验超螺旋驱动假说（H3）的对照组。
3. 把这两组的结果放在一起比较，才能回答一个更完整的问题——密度和扭转，各自单独作用时分别能贡献多少净打结偏置，两者是否有叠加或协同效应（这一点会在实验 2 里进一步用 $S_{syn}$ 这个量做定量检验）。

**几种可能出现的结果模式，以及各自该怎么解读**：

- 若压缩组 $B_{topo}>0$、扭转组 $B_{topo}\approx 0$：说明密度本身就是充分的驱动因素，扭转不是必需的（H1 独立成立）。
- 若压缩组 $B_{topo}\approx 0$、扭转组 $B_{topo}>0$：说明纯粹压缩不够，真正起作用的是扭转应力（H3 独立成立，H1 不成立）。
- 若两组都 $B_{topo}>0$：说明两种因素各自都有贡献，需要在后续实验（尤其是实验 5）里进一步量化两者各自的贡献比例，以及是否存在协同增强的效应。
- 若两组都 $B_{topo}\approx 0$：说明在对称规则下，无论密度还是扭转都不足以独立产生净打结偏置，那么净打结现象很可能主要来自 topo II 本身的方向性偏好（指向几何选择性假说 H2），需要转而用 2.4 节的"几何选择组"规则重新检验。

依据：《Simplification of DNA Topology Below Equilibrium Values by Type II Topoisomerases》，**Science** 277:690–693 (1997)（对称/随机穿越规则不应产生持续方向性偏置的理论基础，是本实验设计逻辑的出发点）；《Knotting probability of DNA molecules confined in restricted volumes: DNA knotting in phage capsids》，**PNAS** 99:5373 (2002)（受限空间中构象统计本身会大幅提高打结概率的直接实测证据，是本实验第一组"压缩组"预期效应的实证依据）；《Simulations of knotting in confined circular DNA》，**Biophysical Journal** 95:3591 (2008)（受限空间打结概率随压缩程度变化的系统性模拟研究，可用于校准 confinement 尺寸与预期 $P_{knot}$ 的对应关系）。

#### ✅ 实测结果（2026-08-13，C 档）

批次 `03-H1-density/outfile/C-fine/`：7 个 φ × 2 副本 + 2 个对照 = 16 run × 1.6×10⁷ 步，
16 并发，墙钟 4.5 h，0/16 失败。**全程用对称规则**（`placement: random`），
符合上面"修订后的具体做法"第 1 条。

| φ | R (σ) | 穿越数 | **B_topo** | P_knot | R_g (σ) |
|---|---|---|---|---|---|
| 0（无约束） | — | 164 | **−0.169 ± 0.075** | 0.177 | 29.59 |
| 0.005 | 29.24 | 489 | −0.052 ± 0.036 | 0.345 | 17.75 |
| 0.010 | 23.21 | 778 | **+0.145 ± 0.033** | 0.562 | 14.54 |
| 0.015 | 20.27 | 1387 | +0.297 ± 0.037 | 0.814 | 12.94 |
| 0.020 | 18.42 | 1882 | +0.402 ± 0.040 | 0.929 | 11.92 |
| 0.030 | 16.09 | 3009 | **+0.743 ± 0.093** | 0.994 | 10.65 |

**落在上面四种结果模式里的哪一种**：压缩组 `B_topo > 0` 成立且随密度单调上升。
但**扭转组没有跑**（⏸️ 暂缓），所以四选一的判读**做不完**——
当前只能陈述"H1 有正面证据"，**不能**推出"H3 不成立"。

三条读数：

1. **零点穿越在 φ ≈ 0.007**（介于 −0.052 ± 0.036 与 +0.145 ± 0.033 之间）。
2. **无约束基准是负的**（−0.169 ± 0.075，2.3σ）——自由空间里 topo II 的净效果是
   拓扑简化，与 *Science* 277:690 (1997) 的方向一致，也与步骤 01 的 5₁→3₁→unknot 自洽。
   **confinement 把它翻了过来**，这正是本实验想抓的东西。
3. **二值 B_topo 的有效上限在 φ ≈ 0.03**：再往上 P_knot 饱和到 0.994，
   体系几乎不回无结态，`P_create` 没有分母。这是物理限制不是判型能力问题。

**对照跑（无 topo 段）全程 0 次穿越**，即检测器零假阳性——这是本实验最重要的自检。

#### ⚠️ 一处方法学修正：B_topo 的两个分母必须分开

原文"$B_{topo} = P_{create} - P_{remove}$"若按**共用分母**实现：

```
B_topo = (n_create − n_remove) / n_pass
```

则分子是同一个二值过程（unknot ↔ knotted）的上穿与下穿次数之差，**最多相差 1**——
这是计数恒等式，与物理无关，任何稳态下都恒等于 0。实测确实如此（29 vs 29、2 vs 2）。

正确的分母**写在定义的文字里**——"把**无结**局部构型变成有结的概率"，条件就在句中：

```
P_create = n_create / (起始于无结的穿越数)
P_remove = n_remove / (起始于有结的穿越数)
```

⚠️ 把共用分母算出的 0 读成"密度与打结无关"（上面第四种结果模式）是**错的**。

### 实验 2、3、4（保留，不变）—— 各自的目录见 [v2 对照表](#本节的实验编号--磁盘上的目录2026-08-14-对齐)

CTD 吸引与高浓度协同性测试（S_syn）、浓度与几何构象的独立性测试（N_Topo-competent 与 R_knot 的关系）、拆分 CTD 与催化活性的四组对照——设计逻辑与原计划一致，保留不变。

> 📌 **v2 补充：这三个实验的落地状态差别很大，别一视同仁。**
>
> | 实验 | 目录 | 卡在哪 |
> |---|---|---|
> | 实验 2 | `04-exp2-ctd/` | ✅ **代码已落地**（`ctd.py` 30/30 + driver 集成 + 418-run 派发脚本），生产批次未跑。⚠️ **v0.3 大改**：去掉外加 confinement 让桥联自己压实、φ 变成测量量、主观测量从 `S_syn` 换成**速率 / 首达时间 `P_res(t)`**。以 `04-exp2-ctd/plan.md` 为准 |
> | 实验 3 | `05-exp3-conformation/` | **不卡**。现有引擎够用，主体工作是受约束构型的生成 |
> | 实验 4 | `06-exp4-mutants/` | **三组不卡**：WT+catalytic-dead 只需把 `topo_soft_A` 从 2 调到 20；EQ+WT 只需放大 `sphere_radius`。**只有 ΔCTD 组要等实验 2** |
>
> ⚠️ ΔCTD 组若用「驻留时间 + confinement 松紧」代理，**分不开"不能凝聚"和"驻留短"
> 这两个因素**，只能作定性对照，报告里必须写明是代理而非机制建模。

四组对照表格保留：

| 体系 | stable lump | topological locking |
|---|---|---|
| WT+WT | 高 | 高 |
| WT+catalytic-dead | 高 | 低 |
| WT+ΔCTD | 低 | 低 |
| EQ+WT | 存在但较小 | 低 |

### 🔴 实验 5：超螺旋注入量对打结概率的独立贡献（新增）—— **已删除**

> 🔴 **已删除（2026-08-14）**：连同 `04-H3-torsion/` 目录一并移除。
> 本实验的前提是底物能维持注入的 ΔLk，
> 而实验底物两端单点锚定、可自由旋转（见 v2 修订记录）。
> 段末"非零 ΔLk 是模型中唯一能产生手性偏好的机制来源"一句也要重读——
> **论文自己明说未观察到手性偏好**，所以这条预测目前没有可对照的实验读数。

固定密度和 CTD 条件不变，只扫描注入的净 ΔLk（对应不同强度的 condensin ATP 水解活性），测量 P_knot 及结的手性分布。

预期：ΔLk 增大时 P_knot 上升；且非零 ΔLk 是模型中唯一能产生手性偏好（正/负三叶结比例偏离 50:50）的机制来源，可与 H1/H2 两组的消旋结果直接对比。

依据：《Transcriptional supercoiling boosts topoisomerase II-mediated knotting of intracellular DNA》，**Nucleic Acids Research** 47:6946 (2019)（注意语境说明见 2.2 节）。

---

## 四、Level 1 的输出：局部 knotting kernel（修订）

原计划的 kernel 形式保留：

$$k_{knot} = k_{knot}(\rho, N_c, \langle\alpha\rangle, \langle\theta_G\rangle, \epsilon_{CTD}, \tau_{res})$$

**新增变量**：需要加入超螺旋密度 σ_sc（或局部 ΔLk 密度）作为 kernel 的自变量之一：

$$k_{knot} = k_{knot}(\rho, N_c, \langle\alpha\rangle, \langle\theta_G\rangle, \sigma_{sc}, \epsilon_{CTD}, \tau_{res})$$

逆反应率 k_unknot(ρ, K, ε_CTD) 保留不变。

**方法论修订**：这个 kernel 只用来预测"每次尝试性穿越的发生速率"，**不用来预测穿越后具体产生什么结型**——结型是全局拓扑量，不能完全由局部构象量参数化。具体结型的变化在 Level 2 中必须通过对整条链的显式全局拓扑追踪来判定（见第八节），kernel 只负责"什么时候该尝试一次 passage"，不负责"这次 passage 的拓扑后果是什么"。

---

## 五、Level 2：大尺度 loop extrusion——持续卷入 DNA 并形成多重拓扑缠结（新增超螺旋注入）

### 5.1 研究目标（不变）

condensin 持续将新 DNA contour 输送进 lump 时，lump 的大小、密度、超螺旋应力、knot 数目和拓扑复杂度如何随时间增长？

### 5.2 大尺度 DNA 表示（新增状态变量）

每个大 bead 携带的状态变量在原计划基础上新增超螺旋密度：

$$\mathcal{B}_i = \{r_i, L_i, \rho_i, n_i^{cross}, q_i, \sigma_i^{sc}\}$$

其中 σ_i^sc 为该 bead 段的局部超螺旋密度，随 condensin 喂入而累积。

### 5.3 condensin 的表示：动态 slip-link（新增 ΔLk 注入规则）

保留原计划的 slip-link 抽象（连接 DNA 上两点 s_1(t)、s_2(t)），单侧/双侧 extrusion 公式不变。**不需要模拟 condensin 马达蛋白的构象循环细节**——超螺旋注入与马达机制细节是两件独立的事，可以直接在现有抽象上挂一条轻量规则：

$$\frac{d(\Delta Lk)}{dt} = -k_{Lk} \cdot v_{LE} \quad (\text{WT})$$

$$\frac{d(\Delta Lk)}{dt} = 0 \quad (\text{EQ，不挤出即不注入})$$

k_Lk 的取值参考《All eukaryotic SMC proteins induce a twist of -0.6 at each DNA-loop-extrusion step》测得的每挤出步 ΔLk ≈ −0.6（需核对符号与本体系是否一致，见 2.2 节注意事项）。

slip-link 本身的抽象和实现方式，参考环挤出粗粒化模拟的标准范式：

依据：《Compaction and segregation of sister chromatids via active loop extrusion》，**eLife** 5:e14864 (2016)（1D+3D slip-link 模型，标准范式，用于 condensin 环挤出的抽象表示，不涉及扭转/超螺旋）；《Theory and simulations of condensin mediated loop extrusion in DNA》，**Nature Communications** 12:5865 (2021)（力-速度关系）；《Limits of Chromosome Compaction by Loop-Extruding Motors》，**Physical Review X** 9:031007 (2019)（压实极限）。

### 5.4 lump 的表示（不变）

保留原计划的凝聚中心表示、$U_{lump} = -\epsilon_{eff}\sum\Theta(r_c-r_{ij})$、$R_{lump} \sim L_{in}^{\nu}$（紧密 globule ν≈1/3）等设定不变。

### 5.5 大尺度 topo II 反应（方法论修订）

保留原计划的调用逻辑：$P_{knot} = 1-\exp[-k_{knot}\Delta t]$，若发生事件则更新拓扑状态。

**修订**：结型状态 q 的更新不能仅由 kernel 的局部输出决定，必须结合对整条链当前全局拓扑的显式追踪（见第八节的闭合与定位方法）来确认更新后的具体结型，避免局部核"越权"决定全局拓扑量。

保留原计划对 intra-loop knot / inter-loop catenation / composite knot / localized multiple knots 的区分。

---

## 六、Level 2 的关键预测（保留四条，新增一条）

预测 1（knotting 存在延迟，$P_{res}(t)$ 非线性增长）、预测 3（ΔCTD 应实现为 τ_res↓、ε_CTD→0 而非 k_pass=0）、预测 4（早期以 trefoil 为主，后期复杂结增加，single-step→multi-step dissolution 转变）——**保留不变**，逻辑依然成立。

**预测 2 修订**：原表述"WT 和 condensin EQ 的差异主要来自输送的 DNA 总量"需要补充限定。实验数据显示 EQ 形成的 lump 只是"显著更小"（不是数量级差异），但抗蛋白酶比例从约 80%（WT）骤降到约 10%（EQ），接近 8 倍差距——这个"体积差不多、打结概率差一个数量级"的不匹配提示，纯粹的密度/体积差异很可能不足以解释全部差距。修订后的预测：

$$\int k_{knot}^{EQ}\,dt \ll \int k_{knot}^{WT}\,dt$$

这个差距应主要来自 **EQ 几乎不产生超螺旋**（不挤出、不注入 ΔLk），而非仅仅来自喂入总量偏少；若模型中关闭超螺旋注入后 WT/EQ 差距的量级仍与实验相符，则说明密度效应确已足够；若差距远小于实验值，则确认超螺旋是必要的第二驱动力。这本身就是可直接检验 H1 与 H3/H4 的关键判据。

**新增预测 5：打结概率与 lump 效率应随外力单调下降**

$$P_{knot}(F_1) < P_{knot}(F_2) \quad (F_1 > F_2)$$

在 F ≈ 1.2 pN 下，WT 拓扑锁应仍存活，Y803F 假 lump 应完全消失。依据同 2.6 节。

---

## 七、"抗蛋白酶"这一实验读出在模拟中的具体计算操作（新增，原计划缺失）

原计划未明确说明"去除蛋白质"在模拟中对应什么具体操作，现补全为两步流程：

1. lump 形成后，**移除全部蛋白约束**（删除 condensin slip-link、关闭 CTD 桥联相互作用）；
2. 让链在给定拉伸力（2.6 节标定值）下自由弛豫，随后用第八节的多闭合方案对弛豫后的构象做结型判定。

**残留非平凡结型 = 抗蛋白酶；弛豫回展开态 = 不耐蛋白酶。**

这个操作直接对应论文的实际实验（Proteinase K 处理后观察结构是否维持），也是检验"模型里的持久性到底来自能量阱还是拓扑锁"这一核心问题的关键计算实验。

---

## 八、开链拓扑分析方法（新增，原计划仅提及未展开）

原计划提到"用 closure 方法定义 knotted arc，并比较多种 closure 方向以避免人为结果"，现具体化为可操作流程。

**闭合方案需交叉验证，不能只用一种**：至少比较三种——

1. **direct bridging**：两端点直接用直线段连接；
2. **stochastic closure at infinity**：以链质心为中心画一个远大于回转半径的球，随机在球面选点连接两端，重复约 1000 次，取占比最高的结型（阈值 q=50% 或 90%）；
3. **minimally-interfering closure**：比较"直接搭桥"与"延伸到凸包外闭合"两种方式引入的额外干扰，取干扰更小的一种。

三种方案在链构象松散时结论一致，但在链被压缩成致密团（如 lump）时会出现明显分歧，必须交叉验证。研究表明，容忍度较高的随机闭合（q=50%）与最小干扰闭合在各压缩程度下高度一致，可作为主力方法组合；直接搭桥在高压缩时边界噪声明显更大，仅作参照。

**结核定位优先用 bottom-up 搜索**：从最短的可疑片段（如 lump 核心区）开始逐步扩大范围，找到与整链拓扑一致、且互补部分无结的最短片段。由于本体系（lump 局部致密、两侧连着大段松散 DNA）正是"局部致密、外围松散"的典型场景，bottom-up 比 top-down 更适合避免被外围松散段干扰导致定位模糊。

**优先复用现成开源工具**：上述最小干扰闭合算法与 bottom-up/top-down 定位已被打包为开源软件 **KymoKnot**，可直接调用，无需重新实现。

**可选补充方法**：knotoid 理论完全绕开闭合这一步，直接对开链的二维投影做拓扑分类，理论上更贴合本体系两端固定的开链几何，可作为交叉验证的补充手段。

依据：
- 《Probing the entanglement and locating knots in ring polymers: a comparative study of different arc closure schemes》，**Progress of Theoretical Physics Supplement** 191:192–204 (2011)（三种闭合方案的系统比较，本节主要依据）
- 《KymoKnot: A web server and software package to identify and locate knots in trajectories of linear or circular polymers》，**European Physical Journal E** 41:72 (2018)（开源工具，github.com/luca-tubiana/KymoKnot）
- **Physical Review E** 61:5545 (2000)（bottom-up/top-down 定位方法之一的原始来源；具体标题未能核实原文，暂以期刊-卷号-年份形式引用）
- 《What is the length of a knot in a polymer?》，**Journal of Physics A** 38:L15 (2005)
- **Journal of Chemical Physics** 133:044903 (2010)（定位方法原始来源之一；具体标题未能核实原文，暂以期刊-卷号-年份形式引用）
- 《Topological models for open-knotted protein chains using the concepts of knotoids and bonded knotoids》，**Polymers** 9:444 (2017)（knotoid 理论）

---

## 九、实施阶段与最小可行版本（MVP，大幅缩减范围）

原计划的全套实施（三种几何体系 × 四种穿越规则 × 三级 CTD 模型 × 两级尺度 × 五个数值实验）是数年、多人的工作量，不适合一名研究生独立在合理周期内完成。以下给出建议的 6–12 个月 MVP，作为原七阶段实施计划的替代：

🔴 **v2 已替换掉下面这份原 MVP**（划掉的条目理由见 v2 修订记录）：

1. ~~建立可扭转 DNA 链的基础力场~~ ⏸️ 暂缓
2. 两端施加恒力（基准 0.07 pN，扫描至 1.2 pN）—— 保留，尚未做
3. ~~condensin slip-link：WT 每挤出步注入正 ΔLk，EQ 不注入~~ ⏸️ 暂缓（且 EQ 的建模方式已改，见下）
4. ~~复用已开源的 LAMMPS strand-passage fix~~ 🔴 **那份代码不存在**；改用 NAR 2022 的公开仓库
5. ~~KymoKnot 多闭合方案交叉验证~~ 🟡 **KymoKnot 的 CLI 只暴露一种闭合**（`-c` 的分派代码被注释掉）。当前全用闭环 (ring) 不受影响；做开链之前要先解决
6. 四条硬指标 —— 保留

**v2 的实际 MVP**：

| # | 内容 | 状态 |
|---|---|---|
| 1 | 复现已发表基线，验证 MD + 软核穿越 + 拓扑分析链路 | ✅ 步骤 01 通过 |
| 2 | 无扭转闭环 + 球形 confinement 扫描，对称规则测 `B_topo(φ)` | ✅ 步骤 03 主曲线已出 |
| 3 | φ ↔ lump 尺寸的定量映射，对上 WT/EQ 的 8 倍差异 | 🚧 未做 |
| 4 | 恒力拉伸 → 打结概率随外力单调下降 | 🚧 未做 |
| 5 | 去蛋白后结残留率 | 🚧 未做 |

**WT vs EQ 改用压实程度建模，不用扭转**：论文测到 EQ 形成更小的 lump，
所以 EQ = 更松的 confinement（φ 更低）、WT = 更紧。这落在步骤 03 已有的扫描维度上。

⏸️ **暂缓**：可扭转链力场、ΔLk 注入、Level 2 的超螺旋部分。
方案文档保留在 `02-twist-calibration/plan.md`（含三路独立审核的技术修正），可直接重启。

几何选择性穿越规则（H2）、模型 C（topo II 核心+CTD 尾链精细化）、连环/writhe 联合追踪、体系 I/II 的系统相图扫描，作为 MVP 完成后的后续扩展，不纳入第一阶段。

依据：环挤出实现参考 polychrom（Mirny 组开源实现，属 Level 2，当前不在范围）；
🔴 ~~链穿越实现参考《Synergy of Topoisomerase and Structural-Maintenance-of-Chromosomes Proteins Creates a Universal Pathway to Simplify Genome Topology》开源代码~~
—— **该文没有公开代码**（正文只说 "simulations performed in LAMMPS"，补充材料只有视频）。
实际复用的是同组后续 *Nucleic Acids Research* 50:4659 (2022) 的公开仓库
`topo2-lammps-implementation`；时标可行性方面，2 nm 全分子（λDNA 需约 8000+ bead）无法采样到 20 分钟实验时标，故 Level-1 的 2 nm 模型只应用于短片段局部核标定，不用于长时程动力学模拟，长时程交给 Level-2 粗粒尺度（0.2–1 kbp/bead，100–250 bead）。

---

## 十、最终应输出的核心图（在原六类基础上新增两类）

- **Figure 1：模型示意图**——展示 extrusion + ΔLk 注入 → CTD-mediated lump → strand passage → knot locking（在原图基础上加入超螺旋注入环节）。
- **Figure 2：Level 1 knotting phase diagram**——$P_{knot}(\rho, \sigma_{sc}, \epsilon_{CTD})$（新增超螺旋维度）。
- **Figure 3：density versus geometry versus torsion**——比较相同密度、有无超螺旋、不同几何构象下的打结概率（在原图基础上新增超螺旋对照组）。
- **Figure 4：单次 strand passage 的拓扑统计**——对称规则组 vs 几何选择性组的 P_create、P_remove 对比（新增分组对照）。
- **Figure 5：Level 2 动态过程**——$L_{lump}(t)$，$\sigma_{sc}(t)$，$P_{knot}(t)$（新增超螺旋时间演化）。
- **Figure 6：四种 mutant/control 条件**——重现 lump formation 与 protease resistance 可分离的结果。
- **Figure 7（新增）：打结概率与 lump 效率随外力的变化曲线**——对应 2.6/6 节的力依赖性硬预测，直接与论文流速梯度实验对照。
- **Figure 8（新增）：多种闭合方案交叉验证的一致性检验**——展示 direct bridging / stochastic closure / minimally-interfering closure 在不同压缩程度下的判定一致性，作为分析方法可靠性的证明。

---

## 十一、理论结论（修订，融入超螺旋机制）

原计划的理论表述保留其核心精神，但需要把超螺旋机制显式纳入：

> 🔴 ~~**Condensin acts as a nonequilibrium DNA-feeding-and-twisting machine, while the topo II CTD converts transient, torsionally-stressed geometric compaction into persistent topological locking.**~~
>
> ~~（Condensin 是一台既投喂、又施加扭转的非平衡机器……）~~

**v2 表述**（去掉扭转分量）：

> **Condensin acts as a nonequilibrium DNA-feeding machine that drives a local
> conformational ensemble across a topological threshold, while the topo II CTD
> converts transient geometric compaction into persistent topological locking.**
>
> （Condensin 是一台非平衡投喂机器，把局部构象系综推过一个**拓扑阈值**；
> topo II 的 CTD 把瞬时几何压实转化为持久的拓扑锁定。）

✅ **"拓扑阈值"不是修辞，是量出来的**：步骤 03 测到 `B_topo` 在 φ ≈ 0.007 处变号——
低于阈值 topo II 净解结，高于阈值净打结。

具体机制链条：
- condensin 提供持续的非平衡 contour flux；~~**同时**注入净超螺旋~~ ⏸️
- **密度升高**把局部构象系综推过 `B_topo` 的变号阈值（φ ≈ 0.007，✅ 实测）；
  ~~与超螺旋应力共同~~ ⏸️
- CTD 通过少价、长驻留的桥联，把 flux 转化为局部高密度、长寿命 substrate；
- catalytic core（无论其穿越规则是否带几何选择性）催化体系向新的高结平衡弛豫，把可逆的物理凝聚转化为蛋白质移除后仍然存在的拓扑锁定；
- extrusion 持续进行时，新的 DNA 与新的超螺旋被不断加入同一个拓扑反应器，且 EQ 突变体因几乎不产生超螺旋而使这一转化效率大幅下降。

这个表述比原计划"随机 passage 在高浓度下打结"在物理上更站得住脚，也能同时解释 catalytic-dead、ΔCTD、condensin-EQ 三组结果之间"凝聚能力"与"拓扑锁定能力"分离的量级差异。

🔴 **但"只有超螺旋能解释 EQ 那个不匹配"这个论断，v2 撤回。**

原论证是：EQ 打结概率骤降近 8 倍，而 lump 体积仅"显著更小"，尺寸的适度变化解释不了
概率的大幅变化，所以需要超螺旋这个额外机制。

**步骤 03 的实测提供了一个不需要超螺旋的解释**：`B_topo(φ)` 在阈值附近**很陡**，
而且要**变号**——

| φ | B_topo | P_knot |
|---|---|---|
| 0（无约束） | −0.169 | 0.177 |
| 0.010 | +0.145 | 0.562 |
| 0.020 | +0.402 | 0.929 |

φ 变化一倍，`B_topo` 就从净解结翻成净打结、`P_knot` 从 0.18 走到 0.93。
**"lump 尺寸的适度变化"被阈值行为放大成"打结概率的大幅变化"是自然的**，
不需要额外机制。而这恰好与论文自己的归因一致（EQ forms smaller lumps）。

⚠️ **这是候选解释，不是已证实的结论。** 要坐实它必须补上 **φ ↔ lump 尺寸的定量映射**——
现在 φ 还是自由参数，"能拟合出 8 倍"不等于"预测了 8 倍"。这一项列在
[`03-H1-density/plan.md`](03-H1-density/plan.md) 的待办里。

> 🔴 **2026-08-14 更新：拿到 Source Data 之后，这条对不上了。**
> `Fig6.xlsx` 逐点重算：lump 的 **DNA 含量** WT `29.25 ± 4.82 kb` vs EQ `20.02 ± 6.87 kb`
> = **1.46×**，而抗蛋白酶比例 `81.7%` vs `10.1%` = **8.09×**。
> 照上表的 `P_knot(φ)` 查，1.46× 的 φ 变化最多带来约 **1.6×** 的 `P_knot` 变化，
> 要 8× 得跨约 **10×** 的 φ。**"陡"不够陡。**
>
> ⚠️ 但 Fig 6f 是**用荧光强度算的 DNA 含量，不是体积**（全文没报过 lump 的物理半径），
> 而 φ = N/V —— **拿到的是分子，缺的是分母**，所以映射仍然关不掉。
> 目前最像的出路是**动力学而非稳态**：EQ 形成速率低 3.8× 而 lump 存活时长与 WT 相同
> （17.6 vs 17.9 min），累积曝露量更小；我们测的是稳态 `P_knot`，他们测的是
> 约 200 秒固定窗口内曾打结的分子占比，**两者本就不是同一个量**。
> 逐条见 [`docs/07` 的 C5](docs/07-与设计文档的出入.md)。

---

## 十二、修订依据文献总表（全部核实标题原文，未能核实的如实标注）

**拓扑酶简化机制与几何选择性**
- 《Simplification of DNA Topology Below Equilibrium Values by Type II Topoisomerases》，**Science** 277:690–693 (1997)
- 《Mechanism of topology simplification by type II DNA topoisomerases》，**PNAS** 98:3045 (2001)

**受限空间中的打结概率**
- 《Knotting probability of DNA molecules confined in restricted volumes: DNA knotting in phage capsids》，**PNAS** 99:5373 (2002)
- 《Simulations of knotting in confined circular DNA》，**Biophysical Journal** 95:3591 (2008)

**可扭转 DNA 链模型的实现方法**
- 《Models for twistable elastic polymers in Brownian dynamics, and their implementation for LAMMPS》，arXiv:1404.1704
- 《Equilibrium Fluctuations of DNA Plectonemes》，arXiv:2205.07735
- 《Topological tuning of DNA mobility in entangled solutions of supercoiled plasmids》，**Science Advances**

**condensin/SMC 的超螺旋与扭转活性**
- 《ATP-dependent positive supercoiling of DNA by 13S condensin: a biochemical implication for chromosome condensation》，**Cell** 90:625–634 (1997)
- 《13S Condensin actively reconfigures DNA by introducing global positive Writhe: implications for chromosome condensation》，**Cell** 98:239–248 (1999)
- 《All eukaryotic SMC proteins induce a twist of -0.6 at each DNA-loop-extrusion step》，**Science Advances** 10:eadt1832 (2024)
- 《Cohesin supercoils DNA during loop extrusion》，**Cell Reports** 44:115856 (2025)
- 《Transcriptional supercoiling boosts topoisomerase II-mediated knotting of intracellular DNA》，**Nucleic Acids Research** 47:6946–6955 (2019) —— **语境说明：原实验为细胞内转录场景，非 condensin 体系，此处为机制类比引用**

**环挤出粗粒化模拟**
- 《Compaction and segregation of sister chromatids via active loop extrusion》，**eLife** 5:e14864 (2016) —— **用于第五节 condensin/slip-link 表示，与扭转自由度无关**
- 《Theory and simulations of condensin mediated loop extrusion in DNA》，**Nature Communications** 12:5865 (2021)
- 《Limits of Chromosome Compaction by Loop-Extruding Motors》，**Physical Review X** 9:031007 (2019)

**loop extrusion 与 topo II 耦合模拟**
- 《Synergy of Topoisomerase and Structural-Maintenance-of-Chromosomes Proteins Creates a Universal Pathway to Simplify Genome Topology》，**PNAS** 116:8149 (2019)
- 《Dynamic and facilitated binding of topoisomerase accelerates topological relaxation》，**Nucleic Acids Research** 50:4659 (2022)

**拉力对结构象的影响**
- 《Stretching response of knotted and unknotted polymer chains》，**Physical Review Letters** 115:188301 (2015)
- **ACS Macro Letters** 6:1285 (2017)（标题未能核实原文）
- **Macromolecules** 50:4074 (2017)（标题未能核实原文）

**开链拓扑分析方法**
- 《Probing the entanglement and locating knots in ring polymers: a comparative study of different arc closure schemes》，**Progress of Theoretical Physics Supplement** 191:192–204 (2011)
- 《KymoKnot: A web server and software package to identify and locate knots in trajectories of linear or circular polymers》，**European Physical Journal E** 41:72 (2018)
- **Physical Review E** 61:5545 (2000)（标题未能核实原文）
- 《What is the length of a knot in a polymer?》，**Journal of Physics A** 38:L15 (2005)
- **Journal of Chemical Physics** 133:044903 (2010)（标题未能核实原文）
- 《Topological models for open-knotted protein chains using the concepts of knotoids and bonded knotoids》，**Polymers** 9:444 (2017)

**局部穿越与打结概率的关系**
- 《Knotting probabilities after a local strand passage in unknotted self-avoiding polygons》，arXiv:1104.2855

**被解释的实验论文本身**
- 《Functional interplay between condensin I and topoisomerase IIα in single-molecule DNA compaction》，**Nature Communications** 16:7239 (2025)

*凡标注"标题未能核实原文"的条目，仅确认了期刊、卷号、年份的准确性，标题为推测或缺失，正式引用前请自行核实原文（可根据卷号页码在 Google Scholar 或期刊官网检索确认）。凡标注"语境说明"或"与……无关"的条目，请务必在引用时保留该说明，避免误导读者以为证据直接来自 condensin 体系。*
