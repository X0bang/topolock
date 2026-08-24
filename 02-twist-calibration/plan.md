# 02-twist-calibration 实施方案

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> ## ⏸️ 本步骤已暂缓（2026-08-12）
> **当前阶段不做超螺旋**，理由见 §2.3 与 [`docs/07` C4](../docs/07-与设计文档的出入.md)。
> 下面的技术内容**全部仍然有效**——三路独立审核的修正都已整合，重启时直接照做。
> 当前的下一步是 [`03-H1-density/`](../03-H1-density/)。

> 给接手推进这一步的人的完整交接。读完这份就能动手，不必先通读 `docs/`。
>
> **v2（2026-08-12）**：经三路独立审核（LAMMPS 实现 / 物理参数 / 代码影响面）大改。
> 审核推翻了 v1 的 6 处断言，其中 3 处会导致**静默错误**。凡是标 🔬 的结论都有实测或
> 原文出处，标 ❓ 的是仍未核实项。**v1 已作废，不要参照。**
>
> 相关：[本步骤 README](README.md)｜[顶层 README](../README.md)｜
> [`01-baseline-repro/plan.md`](../01-baseline-repro/plan.md)（上一步，已完成）｜
> [`docs/07-与设计文档的出入.md`](../docs/07-与设计文档的出入.md)

---

## 0. 一句话

**给链加上扭转自由度，并对两条与本项目无关的已发表基准做硬标定。**
这一步同样不产生科学结论——它的产出是"扭转实现是对的"这一句话。

### 0.1 用大白话说：在做什么

01 用的链是一串珠子，珠子之间只有两件事：连着（bond）、不能拐太急（angle）。
这样的链能弯、能打结，但**没有"转了多少圈"这个概念**——把一段捏住原地拧 360°，
模型里什么都没发生。

真实 DNA 不是这样。它是双螺旋，拧它会积累扭转应力，应力大了会盘绕成超螺旋
（像电话线绞成一团）。这个自由度叫 linking number，`Lk = Tw + Wr`。

02 就是把每个珠子从**一个点**变成**一个带朝向的小刚体**：

```
01：  ●———●———●———●        珠子只有位置
02：  ✳———✳———✳———✳        珠子还有朝向（一组正交标架）
```

有了朝向，相邻两珠之间才能定义"拧了多少度"，扭转能量项才有作用对象。
代价是原子数 ×4、单核吞吐降到 1/6（🔬 实测 1965 vs 11962 步/s）。

### 0.2 为什么要它

> 🔴 **这一节的论证在 2026-08-12 大幅弱化，读 §2.3 再回来看这里。**
> 原来的两条理由（"分不了 WT/EQ"、"产生不了手性"）都被被解释的那篇论文本身削弱了：
> 作者把 WT/EQ 归因于 **lump 尺寸**（→ H1），并明确表示**未观察到手性偏好**。

**仍然成立的理由**：扭转弹性改变**构象系综与 juxtaposition 几何**——两段 DNA 以什么
角度、什么频率靠到一起，直接决定 `B_topo`。这一条不依赖净超螺旋是否守恒，
所以不受 §2.3 的影响。

**已不能再用的理由**（别再引）：

- ~~"没有扭转就分不了 WT 和 EQ"~~ —— 论文归因于 lump 尺寸，不是超螺旋
- ~~"没有扭转就产生不了手性"~~ —— 论文自己说 *"it is uncertain whether they have
  specific chiralities"*，因为重组 condensin I 未经有丝分裂磷酸化

H3 这条假说、`04-H3-torsion/` 那整个目录，**需要按 §2.3 的三个方向之一重新定位**。

### 0.3 为什么值得先花一步去验

03/04 要测的 `B_topo = P_create − P_remove` 是个**很小的统计偏置**。这种量只有在下面
每一环都可信时才可解读。01 验了 MD 引擎 + topo 软核穿越 + 拓扑分析；02 验扭转。

**而且这一步的错误特别擅长伪装成"参数没调准"**——审核实测发现，对齐项方向写反时链
照样平衡、⟨cos β⟩ 照样出图、Lk 守恒照样通过，只有标架整体反了 180°，一路带进 04 的
手性结论。所以下面 §3.4 的坑清单和 §6.3 的自检不是形式主义。

---

## 1. 背景

### 1.1 Brackley Model 1 是什么

> *Models for twistable elastic polymers in Brownian dynamics, and their
> implementation for LAMMPS*，**J. Chem. Phys.** 140:135103 (2014) = arXiv:1404.1704

每个 DNA bead 从一个点扩展成一个**刚体**，携带正交标架 (û, f̂, v̂)。core 承担全部物理
相互作用，三个 patch 是**纯几何标记**，只用来定义标架从而定义扭转角。

🔬 **Model 1 的 Hamiltonian 是原文 Eq. (27)**：

```
E = Σ_i [ κ̄_b(1−cos θ_i) + (κ̄_t/2)(1−cos φ_i) + (κ̄_t/2)(1−cos ψ_i) + κ̄_a(1−cos ζ_i) ]
                                 κ̄_x ≡ κ_x / a，  a = bead 直径 = 名义键长
```

**不需要任何自定义 LAMMPS 代码**（`fix rigid` + `angle` + `dihedral` 就够）。
只有 Model 2（椭球 `atom_style`）才需要自定义 angle style。

> ❓ **原文不给任何 σ / 键长 / FENE / LJ / timestep / damping 的数值**（§VI 原话只有
> "Parameters used are shown on the plots"），也**不存在公开的 Model 1 输入文件**
> （作者站上只有 Model 2 的 `polytorsion`，脚注 43 说 Model 1 源码 "available on
> request"）。所以下面的 σ / FENE 数字来自**上游 NAR 2022**，不是 Model 1 原文。

### 1.2 01 交出了什么，02 从哪接

01 已完成（162 项自检全绿；`static` 中位半衰期 30.5×10⁶ vs `random` 1.5×10⁶ 步；判型双实现
1616 帧 100% 一致）。

> ⚠️ v1 写的"topo 段机制、穿越检测、判型这些 01 验过的东西原样保留"**是错的**。
> 三者的**算法**保留，但它们的**输入契约都是 1 原子 = 1 bead**：
> `passage.detect_passages` 按 `n_beads` 推键序、`knots.identify_ring` 收 `(n_beads,3)`、
> `topo_segment.set_commands` 默认用恒等映射 `atom_id = bead + 1`。
> 4 原子/bead 之后三处都要加 core 抽取层——**这是 02 要一并改掉的**，见 §5.1。

---

## 2. 两个前置问题

### 2.1 ✅ C1 持久长度——已澄清，但 v1 的换算是错的

上游 `run.lam` 的行内注释就是答案：`angle_coeff 1 5.0 #20 sigma for realistic DNA`。
**刻意软化 4 倍，不是笔误**（三个子目录逐字重复）。

> ⚠️ 🔬 **`l_p = K·b` 只是 K ≫ 1 的一阶近似，v1 拿它当等式用了。**
> `angle_style cosine` 给 `E = K(1−cos β)`，三维带立体角测度 `sin β dβ` 时精确解是
> Langevin 函数：
>
> ```
> ⟨cos β⟩ = coth K − 1/K        l_p = −b / ln⟨cos β⟩ ≈ (K − 1/2)·b
> ```

| 来源 | b | 刚度 | ⟨cos β⟩ | **l_p 精确** | `K·b`（v1 写的） |
|---|---|---|---|---|---|
| 计划文档 §2.2 | 2 nm | κ = 25 | 0.960000 | **48.99 nm** | 50.00 |
| 上游注释 "realistic" | 2.5 nm | K = 20 | 0.950000 | **48.74 nm** | 50.00 |
| 上游实际用的 | 2.5 nm | K = 5 | 0.800091 | **11.21 nm** | 12.50 |

还有两层修正：**b 是键长不是 bead 直径**（FENE(30,1.6)+WCA 的 ⟨r⟩ = 0.975σ
→ b = 2.44 nm → l_p ≈ 47.5 nm）；**有限 κ_a 会再往下压**（û 相对 t̂ 有 ⟨ζ²⟩ = 2/κ̄_a
的抖动，原文 §VI 自陈扭转相关长度也因此比理论短）。

**决定：目标 l_p = 50 nm，但 κ_b 的具体值由 §6.1 标定给出，不是拍脑袋填 20。**
先量出实际 l_p 再决定要不要调——这正是 02 存在的理由。κ_b 是标定的**输出**。

> ⚠️ 代价：硬链弛豫慢得多。01 在 K=5 下用了 **10⁸ 步**才退完结。
> **03/04 的步数预算必须重估。**

### 2.2 🚧 C3 超螺旋符号——仍需你拍板

| 证据 | 测的是什么 | 符号 |
|---|---|---|
| *Cell* 90:625 (1997)、98:239 (1999) | 整条底物在 ATP + topo 下的**净稳态**超螺旋 | **正** |
| *Sci Adv* 10:eadt1832 (2024)、*Cell Rep* 44:115856 (2025) | SMC **每挤出步**的瞬时 twist | **−0.6** |

**建议：不选符号，把符号变成扫描维度。** 04 本来就要扫 ΔLk，取成跨零对称
`σ_sc ∈ {−0.06, −0.03, 0, +0.03, +0.06}` 几乎不加成本，却把假设变成结果。

🔬 **范围的依据不是"生理值"**（真核细胞核 DNA 净 σ ≈ 0，扭转被核小体约束住了，
−0.06 那个数出自细菌质粒）。正确的依据是两条边界：
- **下界**：Δφ⁰(σ_sc=0.03) = 7.56°，而热涨落 `⟨Δφ²⟩ = 1/κ̄_t` 给出 Δφ_rms = 9.06°
  ——0.03 已经是"刚能从噪声里分辨"的下限，别再低。
- **上界**：condensin 每步注入 |ΔLk| ≈ 0.6，7.35 kbp 环上达到 σ = 0.03 只要 **35 步**，
  而单次结合可以走上千步。所以 ±0.03–0.06 从注入能力看是**保守**的。

### 2.3 🔴 实验底物**不是** torsionally constrained——已查证，这条改变 04 的设计

> **已核实（2026-08-12）**：*Functional interplay between condensin I and topoisomerase IIα
> in single-molecule DNA compaction*，**Nat Commun** 16:7239 (2025)，
> DOI `10.1038/s41467-025-62600-5`（开放获取，PMC12328728）。

🔬 **决定性证据在 Methods 的寡核苷酸构造**：48.5 kbp λDNA 两端各退火连接**一条** 12-mer
biotin 寡核苷酸——`5'-GGGCGGCGACC[bio-T]-3'` 和 `5'-AGGT[bio-T]CGCCGCCC-3'`，
正是 λ 的两个 cos 突出端序列、各把**一个** T 换成 biotinylated-dT。

**每端恰好一个 biotin → 单个 streptavidin → 一个锚点 → 可自由 swivel。**
（做 torsionally constrained 底物的标准做法是每端挂 3–10 个 biotin/digoxigenin，本文没有。）

拉伸方式是**流体拖曳**（20 μl/min → 0.07±0.02 pN；1 ml/min → 1.2±0.33 pN，
与计划文档记的数值完全一致），不是磁镊；光镊只用来标定力。

**独立佐证**：反应体系里本来就有 topo IIα，II 型酶即便扭转被约束住也会把超螺旋松弛掉。
两个方向都指向**稳态超螺旋密度 ≈ 0**。

> ⚠️ 全文**没有** "torsionally constrained" / "supercoiled" / "linking number" 这些词。
> 唯一相近的 "topologically constrained" 说的是**结**不是扭转——它论证的是
> "提高张力 lump 不散、降低张力尺寸回弹"。**不要把那句读成扭转约束的证据。**

#### 后果一：本项目的闭环 + Lk 守恒与实验不是同一个拓扑体系

实验是 **48.5 kb 线性链、两端单点锚定**；我们是 **7.35 kbp 闭合环、Lk 严格守恒**。
长度差 6.6×，拓扑类型不同。

#### 后果二：🔴 §0.2 为扭转辩护的两条理由都被这篇论文本身削弱了

| v2 §0.2 的论证 | 论文实际怎么说 |
|---|---|
| "没有扭转就分不了 WT 和 EQ" | 论文把 WT/EQ 差异归因于 **lump 尺寸**：*"An ATP hydrolysis-deficient mutant … forms **smaller lumps**, in which the probability of DNA knotting is markedly reduced."* 即作者的解释路径是 **H1**，不是 H3 |
| "没有扭转就产生不了手性" | 论文明确**不主张**观察到手性：*"it is uncertain whether they have specific chiralities"*，并给出理由——*"the recombinant condensin I complexes … are not subjected to mitotic phosphorylation, the knots … may not have specific chiralities"* |

论文提到手性只有一处，且是**假设性**的：*"It is also possible that topo IIα recognizes a
chiral DNA structure generated by condensin I, as human topo IIα **has been proposed** to
preferentially relax positive supercoils…"*——措辞是 "possible" / "has been proposed"。

**扭转自由度仍然值得保留**（扭转弹性改变构象系综与 juxtaposition 几何，直接影响 B_topo），
**但它的辩护理由必须换掉**，不能再引 *Cell* 98:239 (1999) 的手性结论去支持它——
那是另一个体系（经有丝分裂磷酸化的天然 condensin）。

#### 🚧 待你决定：三个方向

| 方向 | 做法 | 代价 |
|---|---|---|
| **A** 局部瞬时扭转 | 保留扭转实现，但 04 不扫守恒的全局 ΔLk，改扫**注入速率 vs 端点逃逸/弛豫速率之比**。实现上在环里留一个扭转自由铰（某 bead 不参与 alignment/twist dihedral），Wr 仍可算、Lk 不守恒 | 04 扫描表重做 + 要标定弛豫速率 |
| **B** 闭环降级为机制探针 | 闭环 ΔLk 扫描仍干净回答"纯扭转应力够不够产生净打结偏置"，但结论只作模型内部机制陈述，**不直接对照实验的 8× 差异**；WT/EQ 的解释责任交回 H1 + CTD 桥联 | 改动最小，且**与论文自己的归因一致**。需在 04 的 README 与结果里显式标注语境 |
| **C** 直接模拟线性链 | 最贴近实验（线性 + 双端单点锚定 + 恒力） | 开链结型判定需多闭合交叉验证，而 KymoKnot CLI **只暴露一种闭合**（`-c` 分派代码是注释掉的）。上这个方向前必须先解决开链判定 |

**这个决定同时影响 §2.2 的 ΔLk 符号问题**——若走 A 或 B，"全局稳态超螺旋的符号"这个
问题的重要性大幅下降，变成"局部瞬时扭转的符号"。

---

## 3. 模型规格

### 3.1 原子布局、类型与 molecule ID

N 个 bead → **4N 个原子**：

```
bead i (i = 0..N-1):
    atom 4i+1   core      type 1     r_i                mol = i+1
    atom 4i+2   patch_u   type 6     r_i + (a/2)·û_i    mol = i+1
    atom 4i+3   patch_f   type 7     r_i + (a/2)·f̂_i    mol = i+1
    atom 4i+4   patch_v   type 8     r_i + (a/2)·v̂_i    mol = i+1
```

> ⚠️ 🔬 **molecule ID 从"无所谓"变成"承载刚体划分"。** `fix rigid/small molecule`
> 就是靠 mol ID 分 body。01 的上游 data 里所有原子 mol 都是 1；02 必须写 mol = bead 序号。
> `datafile.py` 里任何对 mol 的归一化或丢弃，都会把 4000 个原子并成**一个**刚体——
> 而 LAMMPS 只会打印 "1 rigid bodies with 4000 atoms"，**不报错**。

**类型分配表**（`build_ring` 与 `.lam` 必须一致）：

| | 数量 | 说明 |
|---|---|---|
| atom types | **8** | 1=自由 core，4=topo 占据，5=topo 记忆，6/7/8=patch_u/f/v |
| bond types | **2** | 沿用 01 的 `bond_coeff 1` / `2`（`ff_nar2022.lam` 两条都有） |
| angle types | **2** | 1 = 弯曲 κ_b；2 = 对齐 κ_a。**同一 style 下不同 K 必须是不同 type** |
| dihedral types | **1** | f̂ 和 v̂ 两条扭转 K 相同，可共用一个 type |
| improper types | 0 | 归 `molecular` 管，round-trip 要容忍 |

**质量**：`mass 1 1.0`（core）+ `mass 6 1.0 / 7 1.0 / 8 1.0`（patch）。

> ⚠️ 🔬 patch 质量不是自由参数：它同时决定 (a) bead 总质量（等质量时是 01 的 4 倍
> → LJ 时间单位 τ 差 2 倍，"同样步数"不再是同样物理时间，`fix langevin` 的
> `damp=1.0` 也不再是同一摩擦）和 (b) 转动惯量，从而 dt 上限。**轻 patch 会让 dt 更糟。**
> `Masses` 段漏了 `write_data` 就不写该段（这是有意设计），LAMMPS 在 run 前报
> "All masses are not set"。

**臂长固定 a/2 = 0.5σ**（原文明写 `r_i + (a/2)û_i`，a = bead 直径）。

> ⚠️ 🔬 **不要"量级上取 0.5σ"**。臂长同时控制惯量（`dt_max ∝ 臂长`）、以及
> `D_rot/D_trans = Σm/Σm·d²`。臂长 0.5σ 时该比值是 8.0，Stokes 球（R=0.5σ）是 3.0
> ——模型的转动扩散已经比物理快 2.7 倍；臂长 0.25σ 会变成快 10 倍。这是个**非物理参数
> 在影响科学结论**（04 观测的"注入的 ΔLk 多快转成 writhe"），要在 04 的结果里标注。

> ❓ **三个 patch 全放正方向 → body 质心偏离 core `0.108σ`**（等质量、臂长 0.5σ）。
> 后果：惯量各向异性（🔬 实测主值 0.078/0.078/0.125，臂长 0.25σ 时）；所有力都作用在
> **core** 上而转动绕**质心**，每次成键力带一个 0.108σ 的力臂 → 恒定的平动–转动耦合；
> 排斥体积中心与转动中心不重合，**直接影响 `writhe()` / `twist()` 和 03/04 的穿越几何**。
> **任务 1 必须查原文确认 patch 布局是否对称化**（±a/2 成对？4 个 patch？）。

### 3.2 能量项 → LAMMPS 命令

| 物理项 | 命令 | 作用在 | 系数 |
|---|---|---|---|
| 成键 | `bond_style fene` | core(i)–core(i+1) | `30.0 R₀ 1.0 1.0`，**R₀ 见 §3.4 ⑤** |
| 排斥体积 | `pair_style hybrid lj/cut soft` | core–core | 见下，**不是"同 01 一字不改"** |
| 弯曲 | `angle_style cosine`，type 1 | core(i−1)–core(i)–core(i+1) | `angle_coeff 1 <κ_b>` |
| **对齐** | `angle_style cosine`，type 2 | patch_u(i)–core(i)–core(i+1) | **`angle_coeff 2 -90.0`** ← 见下 |
| 扭转 | `dihedral_style harmonic` | 两个四元组，见下 | `dihedral_coeff 1 20.0 -1 1` |
| 积分 | `fix rigid/nve/small molecule` + `fix langevin` | 全部 | — |

#### 对齐项：v1 写反了，正确写法是**负 K**

🔬 LAMMPS `angle_style cosine` 是 **`E = K[1 + cos θ]`，极小值在 θ = 180°**：

```
θ=  0°  →  E/K = 2.00   极大
θ=180°  →  E/K = 0.00   极小
```

- **弯曲项**：直链 = 180° = 极小 → **v1 正确**。
- **对齐项**：patch_u 在 `+（a/2)û`、û 沿切向，对齐时 θ = 0° = **极大**。
  🔬 实测按 v1 搭 N=60 的链：初始 `Eangle = 10620 = 59 × 90 × (1+cos0)`，
  200 步后 `⟨û·b̂⟩ = −0.49`，20000 步后 **−0.98，û 全部翻转**。
  N=1000 时初始能量 1.8×10⁵ k_BT，`read_data` 后第一步就炸。

**两种修法，实测比较过：**

| 方案 | 三元组 | K | 与 Eq.(27) 的关系 |
|---|---|---|---|
| A：顶点=patch | core(i)–patch_u(i)–core(i+1) | +22.5 | θ = π − η/(1−c)，**只在二阶等价**，η=0.6 时偏 **8.7%**；且 c 依赖键长，刚度有 ~5% 抖动 |
| **B：顶点=core，负 K** | patch_u(i)–core(i)–core(i+1) | **−90.0** | θ **就是** η，与臂长/键长无关 → **严格恒等**（差一个常数 −2κ_a） |

**选 B。** `E = −90(1+cos η) = −180 + 45η²`，而 Eq.(27) 的 `κ̄_a(1−cos η) ≈ 45η²`，
🔬 逐点相对误差 6.8×10⁻¹⁶。LAMMPS 不拒绝负 K（实测）。

> 🔬 **90 这个数的来历**：它是 Eq.(27) 里乘在 `ζ = angle(û, t̂)` 上的系数（Fig 2(b) 约定），
> 不是三元组角的系数。交叉印证：作者 Model 2 的 `polytorsion 70.0 30.0`，k_align 在同一
> 约定下给 35η²，Model 1 的 90 给 45η²，同量级。
> ⚠️ 副作用：每个角带 −180 的常数偏移，N=1000 时 PotEng 有 −1.8×10⁵ 的常数项。
> **这是正常的，别当 bug 去"修"。** 把这段推导写进 `.lam` 注释。
>
> ❓ 原文自身在 ζ 约定上有内部矛盾（Fig 2(b) 图注 vs 正文差 π，渲染出的 Eq.(31) 量纲
> 也不对，疑似 typo）。上述结论取 Fig 2(b) 约定 + Model 2 交叉印证，**未从 JCP 出版版
> PDF 二次确认**（付费墙）。任务 1 要拿到 PDF 核对。

#### 扭转项：四元组与"为什么是两个"

```
dihedral 1:  patch_f(i) – core(i) – core(i+1) – patch_f(i+1)
dihedral 2:  patch_v(i) – core(i) – core(i+1) – patch_v(i+1)
```

🔬 `dihedral_style harmonic` 是 `E = K[1 + d·cos(nφ)]`，取 `K=20, d=−1, n=1` 给
`20(1−cos φ)`，φ=0 是极小（LAMMPS 的 cis）。实测把 bead 的标架绕键转 ψ：
0/30/60/90/120/180° → `edihed` = 0/5.359/20/40/60/80，与 `40(1−cos ψ)` 逐位相同。

**κ_t 的算术**：C ≈ 100 nm·k_BT，b = 2.5 nm，`U=(C/2b)Δφ²`，`K(1−cos φ) ≈ (K/2)φ²`
→ `K_total = C/b = 40`，两个 dihedral 各 **20**。🔬 量纲、展开系数、Eq.(27) 逐字确认。

> ⚠️ **v1 给的理由（"拆成两半"）是错的。真正的原因是 β²（弯折角）误差抵消**：
> 原文 §V.1 展开 `cos φ` 与 `cos ψ` 到 β²，两式相加 β² 项**精确抵消**，并明说单 dihedral
> "would not exactly recover Eq. (9) to second order in β"。
> 🔬 数值验证：α=8.6° 时单 dihedral 偏差 **±7%**，双 dihedral **±0.07%**——差两个数量级。
> **将来若有人为省算力砍成一个 dihedral 并把 K 加倍，能量总量对，物理错。**

> ⚠️ 🔬 **dihedral 绝不能用 û。** `dihedral_harmonic.cpp:118-121` 在 vb1 ∥ vb2 时
> `if (rasq > 0) ra2inv = 1/rasq`，即**静默把力清零、能量给垃圾值，不报错**。
> f̂ ⊥ û 所以正常，但剧烈弯曲时 f̂ 可能接近与键共线——§6.3 加一条运行时统计。

#### pair 块：**必须显式写 8 类型版本**

原子类型从 5 涨到 8 之后，`pair_coeff * * lj/cut` 会覆盖 6/7/8，**patch 拿到完整 WCA**。
🔬 实测未排除时 `evdwl = 4.09×10⁹`，patch 上 `max|F| = 3.27×10⁹`。

```
pair_style      hybrid lj/cut 1.12246 soft 1.12246
pair_modify     shift yes
pair_coeff      * * lj/cut 1.0 1.0 1.12246
pair_coeff      * 4 soft ${softA}   1.12246
pair_coeff      * 5 soft ${softMem} 1.12246
neigh_modify    exclude type 6 1 ... （21 行，见 §3.4 ①）
```

> ⚠️ 🔬 **`pair_style hybrid` 要求每个声明的 sub-style 至少被用到一次。**
> §5.4 说 02 不跑 topo 段，若有人顺手删掉 `soft` 那两行，会报
> `Pair hybrid sub-style soft is not used`，**02 直接起不来**。保留它们。
>
> ⚠️ **排除 ≠ 免写 pair_coeff。** 只写 `pair_coeff 1*5 1*5` 会报
> `All pair coeffs are not set`，与有没有排除无关。

#### 其余必须写进 `.lam` 的三行

```
atom_modify     sort 0 0.0        # §3.4 ② —— 关掉空间重排
thermo_modify   norm no           # LJ 单位默认 norm yes，按 natoms 归一
timestep        0.005             # §3.4 ③ —— 不要沿用 01 的 0.01
```

### 3.3 `datafile.py` 扩到 `atom_style molecular`

🔬 **`molecular` 是唯一正确选择**：`atom_vec_angle.cpp:48` 与 `atom_vec_molecular.cpp:54`
的 `fields_data_atom` 完全相同（`id molecule type x`），实测直接用 `molecular` 读上游
`Eq.5_1.N1000.data`（`angle` 写的）**OK**；而 `atom_style full` 报
`Incorrect format in Atoms section`（多一列 q）。

**v1 对工作量的估计两个方向都错了：**

| v1 说要改 | 实际 |
|---|---|
| Atoms 行的列数校验 | ❌ **不用改**，两种 style 格式完全相同。Velocities / image flags / dump 列同理 |
| 加 Dihedrals 段解析与写出 | ✅ 要 |
| `n_dihedrals` / `n_dihedral_types` 头字段 | ✅ 要，另需 `impropers` / `improper types`（即使恒为 0） |

**v1 漏掉的四处：**

1. `write_data` **硬写 `"Atoms # angle"`**，且 header 无条件写三组计数。若把 dihedral
   计数也无条件写出，01 老文件回读再写会平白多出 `0 dihedrals` / `0 dihedral types`
   两行，**"逐字节不变"当场失败**。→ 给 `DataFile` 加 `atom_style: str = "angle"` 字段，
   按它选段注释与 header 行集合；dihedral 行**仅在 `n_dihedrals > 0` 时写**。
2. `_IGNORABLE_COUNTS` 目前对非零 dihedral 计数**主动报错**，要改走正常 header 通路。
3. **最要紧**：`contour_order()` / `_neighbors()` / `is_ring()` 要求 `n_bonds == n_atoms`
   且每个原子度数为 2。4N 原子文件里 **patch 没有任何 bond**（靠 `fix rigid` 绑），
   度数 0 → 直接抛 `beads with degree != 2`。而 `knot_decay.py:71` 和
   `check_artifacts.py:236` 都调它。→ 加一个 core 子图入口（`contour_order(subset=...)`
   或 `core_view()`），否则 03/04 的分析脚本无法照搬。
4. **mol ID 必须原样保留**，见 §3.1 的警告。

### 3.4 会静默错掉的地方

**① patch 的 pair 排除。** 🔬 后果比 v1 描述的更细：

- **同 body 内**（patch↔自己 core 0.5σ、patch↔patch 0.707σ）：`fix rigid` 精确抵消内力，
  **动力学无害**，但 `PotEng`/压强/维里被污染成 10⁹ 量级——任何按能量做的判据全废。
- **跨 body**（patch(i) ↔ core(i±1)）：**真实的虚假斥力**，污染有效链径和持久长度。

🔬 `special_bonds fene` **完全帮不上忙**：权重是从 bond 拓扑推的，patch 一根 bond 都没有
→ 对所有原子全权重。三种排除方式实测都有效（`evdwl=0`，patch 受力严格 0）：

| 做法 | 行数 | 坑 |
|---|---|---|
| `group patch type 6 7 8` + `neigh_modify exclude group patch all` | 1 | ⚠️ **与 dynamic group 不兼容**。03/04 若用 dynamic group 管 topo 段就会踩 |
| **`neigh_modify exclude type i j` ×21** | 21 | 运行时最省，不受 dynamic group 影响 → **推荐** |
| `pair_coeff * 6*8 none` | 1 | 不删 neighbor list 条目 |

> v1 说 `exclude` 能"省掉 3N 个无用条目"——理由**不成立**（`exclude` 只在建表时跳过，
> patch 照样进 binning）。正确的理由只有物理正确性。
> 最快的诊断是看 `thermo` 的 `epair`：正确排除时 O(N) k_BT，忘了排除是 O(10⁴N)。

**② 🔬 LAMMPS 会重排原子局部数组——这条 v1 完全没有，而它会毁掉 03/04 的穿越统计。**

`atom_modify sort` 默认开启（LJ 单位下每 1000 步按空间分箱重排）。🔬 实测 400 次采样里
**395–400 次**原子 id 顺序都变了。审核自己的均分定理探针就栽在这上面：缓存首帧映射
复用 → `T_trans=0.725 / T_rot=1.273`；每帧重读顺序 → `0.998 / 1.000`。
**总温度仍然正确（1.00），只有分解量错**——最难发现的那类。

放到 §10 的进程内穿越检测上就是：`frame_prev` 和 `frame_curr` 的第 k 行不是同一个 bead，
**穿越几何全是噪声**。

→ `atom_modify sort 0 0.0` 写进 `setup_twistable.lam`（实测重排归零，N~10³ 单核开销可忽略）；
或每帧按 `extract_atom("id")` 做 `argsort`；或改用 `gather_atoms`（按 id 排序）。
**并且要回查 01 已有代码里所有缓存过 index→bead 映射的地方。**

**③ 🔬 时间步长：v1 的诊断手段是弱的，实测结论是 dt = 0.005。**

最快的模式来自对齐项：`ω ≈ √(2κ_a/I_min) ≈ 48 τ⁻¹` → 周期 0.13 τ，dt=0.01 只有 13 步/周期。

| dt | T_trans | T_rot | 崩溃 |
|---|---|---|---|
| 0.01 | 1.006 | **1.020 (+2.0%)** | 短跑 0/3；长跑遇到过一次 `Bad FENE bond` 硬崩 |
| 0.005 | 1.007 | 1.004 (+0.4%) | 0/3 |
| 0.002 | 1.000 | 1.010 | 0/3 |

> ⚠️ **别用 ⟨cos β⟩ 做收敛判据**（v1 写的）——它是慢的集体量，转动自由度已经积分坏掉
> 很久了它还看着"收敛"。用这三个：`compute ke/rigid` 与 `compute erotate/rigid` 各自
> 除以 (3/2)N_body 必须都等于 T；关掉 langevin 跑纯 NVE 看 `etotal` 漂移；
> 统计 `Bad FENE bond` 崩溃率。

**④ 🔬 image flag 写错会静默造出巨型刚体。**

`fix rigid` 用 image flag 反折叠 body 内原子。实测构造一个跨周期边界、image flag 写 0 的 bead：

```
comm_modify cutoff 5.0  -> ERROR: Rigid body extent 19.75 > ghost atom cutoff
comm_modify cutoff 45.0 -> 无任何报错，body 沿 x 跨度 19.750σ（应为 0.25）
```

**只有错到超过 ghost cutoff 才报错**，cutoff 一大就静默通过。N=1000 闭环放周期盒子里，
必然有 bead 落在边界上。→ `build_ring` 必须写正确的 image flag；§6.3 用
`compute rigid/local <fixID> inertiax inertiay inertiaz` 在**第 0 步**就查。

**⑤ 🔬 FENE 的 R₀ = 1.6 不是 Kremer–Grest 的 1.5，而 §6.2 恰好在测链不可穿。**

KG 的 (30, 1.5, 1, 1) 是**为了让链不能互穿而挑的**：r→1.5σ 时发散。R₀=1.6 把硬壁挪开 0.1σ：

| r | R₀=1.6 | R₀=1.5 |
|---|---|---|
| 1.45σ | 66.1 k_BT | 92.0 k_BT |
| 1.49σ | **77.5 k_BT** | **145.8 k_BT** |
| 1.55σ | 107.1 k_BT | **∞** |

R₀=1.6 打开了一条**有限能量**的通道。01 无所谓（软链、topo 段本来就要让它穿）；
02 是全项目唯一去压这条边界的一步，而 σ_sc=0.06 的 plectoneme 正好制造那种构型。

→ 二选一：(a) 02 起改用 **R₀ = 1.5**（`ff_twistable.lam` 是新文件，不违反"不碰
`ff_nar2022.lam`"）；(b) 保留 1.6 但**加一项任务**实测穿越自由能势垒，低于 ~40 k_BT 就改。
**不做这条，§6.2 一旦漂移你分不清是"Tw/Wr 算错"还是"链真穿了"。**

**⑥ v1 的一条断言是错的，删掉：** "`fix rigid/nve` + `fix langevin` 温度会偏离设定值"。

🔬 实测（`compute ke/rigid` + `compute erotate/rigid` 交叉验证，target T=1.0）：

| 做法 | T_trans | T_rot |
|---|---|---|
| `rigid/nve/small` + 逐原子 `fix langevin` | 1.007 | 1.004 |
| `rigid/nve/small ... langevin` 内建关键字 | 1.006 | 1.006 |
| `rigid/nvt/small` | 1.003 | 1.005 |

逐原子 Langevin 作用在刚体上，涨落耗散关系严格满足（随机力方差 ∝ m_i，合力方差 = 2MkTγ，
合力矩方差 = 2IkTγ）。三种在**平衡分布上没有区别**。v1 说的"只对刚体质心自由度施加
langevin"**在 LAMMPS 里没有对应写法**。

→ 用 `fix rigid/nve/small molecule` + 逐原子 `fix langevin`（也是 Brackley 的隐式溶剂
Brownian dynamics 语义）。⚠️ 但两者**动力学**不同：逐原子给 τ_rot = damp 与 I 无关，
body 级是另一回事。**选定后写死，别中途换**——02 的标定和 04 的 ΔLk 动力学都受影响。

**⑦ `fix rigid/small` 而非 `fix rigid`。** 🔬 实测 N=1000 单核 1965 vs 1925 步/s，
这个规模没差别，但 `/small` 是为"多个小 body"设计的（per-body 数据分布存储）。
`fix rigid/small` **只接受 `molecule` 和 `custom`**，不接受 `single`/`group`；
`custom` 要多一层 `fix property/atom`，**没有理由用**——mol ID 是 `molecular` 白送的。

**⑧ 01 那三条 topo 段的坑原样有效**，只是现在作用在 core 上：`pair_coeff * 5` 不能漏、
retype 三步顺序不能颠倒、`set` 命令要**只选 core**（见 §5.1 的 `id_of_bead`）。

---

## 4. ΔLk 怎么注入

在构建初始构型时以拓扑方式注入，不改势函数：沿链给相邻 bead 的标架加恒定扭转偏置
`Δφ⁰ = 2π·ΔLk/N`，闭合条件保证 Lk 取整数。环闭合 + topo 段以外全硬核 → **MD 过程中
Lk 严格守恒**。topo 段内发生穿越时 Lk 变 ±2，这正是要观测的物理。

🔬 **换算全部复核通过**：`10.5 bp/turn × 0.34 nm/bp = 3.5700 nm`；
`Lk₀ = N·b/3.57 = 2500/3.57 = 700.28`；`σ_sc=0.03 → ΔLk = 21.01`；
`2.5/0.34 = 7.353 bp/bead`（与 `ff_nar2022.lam:11` 的 "7.3 bp" 自洽）。

两处 3% 量级的口径不自洽，**明写清楚免得不同脚本的数对不上**：
- `Lk₀` 里的 b 用名义 σ=2.5 nm，实际平均键长 0.975σ=2.438 nm → `Lk₀ = 677.9`。
  **约定：`Lk₀` 按名义 b = σ 定义。**
- `ff_nar2022.lam:11` 写 "N=1000 ~ 7.2 kbp"，按 7.353 bp/bead 应是 **7.35 kbp**（上游舍入）。

🔬 **Tw 的整数跳变是安全的**：`K(1−cos φ)` 是 2π 周期，φ=π 处势垒 = 2×40 = **80 k_BT**。
⚠️ 但**标定档要扫小 κ_t**，那时滑移是常态——`twist()` 必须显式做分支处理
（逐键要求 |Δφ| < π 并累加），否则 ⟨cos(α+γ)⟩ 看着正常、累积 Tw 全乱。

---

## 5. 要写的东西

### 5.1 先改的三处基础设施（v1 全漏了）

**(a) `driver` 要能"不放 topo 段"。** 🔬 主循环无条件在 t=0 放置软核段
（`driver.py:442-460`），`topo_placement="static"` 也只是"放一次不再动"，那 50 个 bead
仍是 type 4（A=2 k_BT，**可穿**）。于是 §6.2 的 Lk 守恒检验会跑在带可穿段的环上，
**Lk 本来就不守恒**，不报错，只会得出"扭转实现有问题"的错误结论。
→ `RunSpec` 加 `topo_placement: str | None`，为 `None` 时跳过全部放置/掷骰子/`topo_log`。

**(b) `driver` 要区分 `n_beads` 与 `n_atoms`。** 🔬 三处：
`lmp.get_natoms() != spec.n_beads`（4N 必然触发，硬失败）；
`_unwrapped_coords` 的 `.reshape(n_beads,3)`（抛 ValueError）；
**`ts.set_commands(beads, ...)` 用恒等映射 `atom_id = bead+1`**（`topo_segment.py:273`），
而 core 是 atom `4i+1` → **把 patch retype 成 type 4/5，不报错，物理全错**。
→ `RunSpec` 加 `atoms_per_bead: int = 1`（01 取默认值行为逐字不变），
`_unwrapped_coords` 返回 core 子集，两处 `set_commands` 显式传 `id_of_bead`。

**(c) `RunSpec` 要能把力场参数传进 `.lam`。** 🔬 `_setup_commands` 的 `variable` 列表是
**写死的五个**（Temp/tdamp/seedthermo/softA/softMem），而 §6.1 要扫 κ_b 和 κ_t。
→ 加 `ff_vars: dict[str, float] = field(default_factory=dict)`，逐条展开成
`variable <k> equal <v>`。01 传空字典，行为不变。

### 5.2 `datafile.py` 扩到 `molecular`

见 §3.3。**验收方式 v1 写错了**：🔬 `test_passage.py` **完全不 import `datafile`**
（只导 `topolock.passage`），跑 25/25 对 datafile 改动是**零覆盖**。
→ 先新增 `lib/tests/test_datafile.py`：对上游 `Eq.5_1.N1000.data` 和一个
`restart_frame_*.data`（如 `static_rep00/restart_frame_43000000.data`，那是真正由
`write_data` 产生的 golden）做 read→write 逐字节 diff + read→write→read→write 幂等检查。
**改造之前先把这个测试跑绿，才有"老路径没坏"的基线。**

### 5.3 `build_ring.py`（当前 62 行全 stub）

**签名要先补完整**，v1 的至少缺 8 个必需参数：`closed`、盒子尺寸、键长 b、臂长 a、
各 type 的 mass、四组 `n_*_types`、image flag 策略。
⚠️ `kappa_*` 属于力场（`.lam`），**不属于 data 文件**——`build_twistable_ring` 真正
需要的只有 `delta_lk`。

**产物落点**：由入口脚本在运行时生成到 `outfile/<batch>/`（与 `spec.json` 同级，
天然可复现且不进版本库）。⚠️ 不要放 `infile/`——`.gitignore` 只忽略 `*/outfile/*`，
N=1000 的 4N 原子 data 约 1–2 MB，若干个 ΔLk 就是十几 MB 进库。

### 5.4 `forcefield/` 两个新 `.lam` + `script/` 两个入口 + `analysis/` 三个脚本

- `setup_twistable.lam`：`atom_style molecular` + `atom_modify sort 0 0.0` + boundary + neighbor
- `ff_twistable.lam`：§3.2 那张表。**不碰 `ff_nar2022.lam`**
- `run_calibration.py`：N=200 **直链**，扫 κ_b / κ_t，`topo_placement=None`
- `run_lk_conservation.py`：N=1000 **闭环**，若干 ΔLk，`topo_placement=None`
- `bend_stats.py` / `twist_stats.py` / `lk_drift.py`

⚠️ 两个入口必须照 `run_baseline_repro.py` 的形态：`infile/*.yaml` + 未知 key 报错 +
`STAGE = "twist_calibration"`（**阶段名不是目录名**）+ `--dry-run`/`--jobs`/`--resume` +
`manifest.json`。`02-twist-calibration/infile/` 现在是空的。

---

## 6. 验收

### 6.1 对 Brackley 解析理论

> 🔬 **v1 把"拿到原文"设成硬门槛，其实不必。** 主要判据都是闭式的：
>
> ```
> 弯曲： ⟨cos β⟩ = coth κ̄_b − 1/κ̄_b            l_p = −b/ln⟨cos β⟩
> 扭转： ⟨cos(α+γ)⟩ = I₁(κ̄_t)/I₀(κ̄_t)          ξ_Tw = −b/ln(I₁/I₀) ≈ 2κ_t/k_BT
> ```
>
> 比 v1 给的退路 `l_p = κ_b·b`（一阶近似）强得多。真正非要原文不可的只有
> **κ_a 的归一化约定**和 **patch 布局**（§3.1 的 ❓）。

🔬 **ξ_Tw 有个因子 2，v1 没写期望值，正好会把"对了"读成"错了"**：
`C/k_BT = 100 nm` 与 ξ_Tw **不是同一个量**。κ̄_t = 40 → `I₁/I₀ = 0.987420` →
**ξ_Tw = 78.99 键 = 197 nm**，不是 100 nm。
⚠️ 也别把 `ξ_f`（原文 Eq. 22）当 ξ_Tw，那是另一个量，原文自己说它"measures both
bending and twisting"。

> ⚠️ 🔬 **κ̄_t = 40 超出原文验证范围**（原文 κ̄_b ∈ {5,15,25,35}，κ̄_t ∈ {5..30}，
> κ̄_a = 90 固定）。且原文所有点 κ̄_a/κ̄_t ≥ 3.0，本项目 90/40 = **2.25**。
> 原文已明说有限 κ̄_a 会让 ξ_Tw 比理论短，而这偏差恰恰不在原文展示的任何点上。
> → **扫描必须包含 κ̄_t = 30**（原文有数据点）。建议 {10, 20, 30, 40}。
>
> 参考：作者自己的 DNA 例子用 `cosine 20.0` + `polytorsion 70.0 30.0`，即 κ̄_b=20、
> κ̄_t=**30**（σ=2.5 nm 时相当于 C = 75 nm·k_BT，也在文献区间 75–110 内）。
> ⚠️ 超螺旋的 twist↔writhe 分配主要由 **C/A** 决定：计划文档引的 arXiv:2205.07735 是
> A=40/C=100（C/A=2.5），本项目是 l_p=50/C=100（C/A=2.0）。**混用两篇的数会静默改掉
> plectoneme 形态**，要在文档里留一句。

**κ_b 和 κ_t 的最终取值应当是标定的输出，不是输入。**

### 6.2 Lk 守恒——**别用 Tw + Wr**

🔬 Wr 那一半没问题（闭合折线的 Gauss 双重积分对折线是**精确**的，float64 累积舍入 ~10⁻¹⁰）。
**Tw 那一半有陷阱**：ψ_i 必须相对平行输运（Bishop）标架测量，用裸 dihedral 读数每根键
会带 O(β²) 的假扭转。κ̄_b=20 时 β_rms=0.316，单 dihedral 偏差 rms = 1.6×10⁻² rad
→ 1000 根键非相干累积 **≈ 0.08 turn**，**正好压在 v1 定的 0.1 阈值上**；相干的话超一个数量级。

**→ 改用 ribbon linking number**：把 `r_i` 和 `r_i + a·f̂_i` 当两条闭合曲线做
Klenin–Langowski 双曲线 Gauss 求和。结果是**严格整数**，一步判"有没有穿越"，
完全绕开 Tw 的离散化问题。Tw 和 Wr 单独算留给物理分析，用 `Tw = Lk − Wr` 交叉检验。

**判据改成"Lk 整数值全程不变"**，`|ΔLk| < 0.1` 这个数就没意义了（要么远小于它，
要么直接跳 ±2）。

🔬 另外：**LAMMPS dump 默认浮点格式是 `%g`，只有 6 位有效数字**。盒子尺度 ~100σ 时
绝对误差 ~10⁻⁴σ，累积 δWr ~ 3×10⁻³。够用但没富余 → 加 `dump_modify <id> format float %.12g`。

### 6.3 自检清单

| # | 检查 | 期望 | 抓什么 |
|---|---|---|---|
| 1 | `⟨û·b̂⟩` | **为正且接近 1** | 对齐项方向（§3.2）——两条硬验收都拦不住它 |
| 2 | `compute ke/rigid` ÷ (3/2)N_body | = T | 能量均分（平动） |
| 3 | `compute erotate/rigid` ÷ (3/2)N_body | = T | 能量均分（转动）。**N 是刚体数不是原子数**；⚠️ 别看 `thermo` 的 `temp` 列，它按原子 DOF 算，对刚体天然偏低 |
| 4 | `compute rigid/local inertiax/y/z` **第 0 步** | 全体一致 | image flag 错（§3.4 ④） |
| 5 | 刚体数 | = N_bead | mol ID 被归一化（§3.1） |
| 6 | `thermo` 的 `epair` | O(N) 而非 O(10⁴N) | patch 排除没生效（§3.4 ①） |
| 7 | `⟨cos ζ⟩` 反解有效 K | = 输入的 κ_a | **唯一能抓住 κ_a 归一化约定错误的检查**——κ_a 不在 §6.1 的扫描里 |
| 8 | 纯 NVE 的 `etotal` 漂移 | 可忽略 | 时间步长（§3.4 ③） |
| 9 | `Bad FENE bond` 崩溃率 | 0 | 同上 |
| 10 | `dihedral_harmonic` 的 `rasq≈0` 计数 | 0 | f̂ 与键共线导致力被静默清零（§3.2） |
| 11 | ΔLk=0 且扭转项全关时的 ⟨cos β⟩ | 与 01 同 κ_b 下一致 | 退化正确性 |

---

## 7. 算力

🔬 **实测基准**（本机单核，伸展无接触构型）：

| 体系 | 步/秒 |
|---|---|
| twistable N=1000（4000 原子） | **1965** |
| 1 原子/bead 参照 | 11962 |
| 比值 | **6.1×**（落在"5–10 倍"内） |

> ⚠️ **v1 的算力表有三处系统性低估**：
> 1. **dt 从 0.01 降到 0.005** → 单位**模拟时间**的成本是 **~12×** 而不是 6×。
>    表里的"10⁷ 步"必须标明 dt。
> 2. **漏了并发降额**：`docs/08` 实测 16 并发只剩 0.37×。
> 3. 上面两个数都是**伸展构型**（几乎无 pair 邻居），塌缩后更慢，是乐观下界。

| 档 | 体系 | 规模 | 备注 |
|---|---|---|---|
| 标定 | N=200 直链（800 原子） | κ_b × 4 值、κ_t × 4 值（含 30） | 便宜，先跑 |
| Lk 守恒 | N=1000 闭环（4000 原子） | 3–5 个 ΔLk | 主成本 |
| 敏感性 | **N=200**，比 ⟨cos β⟩ 与 ξ_b | κ_b = 5 vs 20 | ⚠️ v1 想在 N=1000 上比"弛豫时标"——01 在 K=5 下用了 10⁸ 步，给 10⁷ 步两组都还没动 |

**磁盘**：v1 说"远小于 01 的 849 MB"站不住。N=1000 的 4000 原子 dump 每帧约 240 KB，
10⁴ 步取样跑 10⁷ 步 = 1000 帧 = **240 MB/run**，3–5 个 ΔLk 合计 0.7–1.2 GB，与 01 同量级。

> ⚠️ **提交任何一批之前**：先 `nvidia-smi` / `free -g` / `uptime`（只读探测不用问），
> 再把「命令 + 副本数 + 并发数 + 预计内存 + 预计墙钟 + 磁盘」列出来**等用户确认**。
> 并发上限 16。**跑几小时以上一律带 `--resume`**（2026-08-11 机器重启打掉过 9 小时的批次）。
>
> ⚠️ 🔬 **续跑路径在刚体体系下没验过**：warm restart 走 `read_data` +
> `velocity all create ... rot yes`，按**原子**抽 Maxwell 分布，`fix rigid` 再投影到刚体
> DOF，投影后体温度低于设定值，冷启动瞬态比 01 明显。任务里要顺手验一次。

---

## 8. 任务清单

> ⚠️ v1 的任务表有两个结构性问题，已修：漏了 §5 描述的 5 个文件；
> **ΔLk 注入的正确性在整个表里从未被验证**——守恒检验对 Lk(0) 的取值**不敏感**，
> `Lk(t)=常数` 在注入值差因子 2、差符号、甚至恒等于 0 时同样成立。

| # | 任务 | 验收 |
|---|---|---|
| 1 | 查 JCP 出版版核对 **Eq.(31)/Fig 2(b) 的 ζ 约定**、**patch 布局是否对称化**、Fig 3/4 参数范围 | 数字 + 出处写进 `.lam` 注释 |
| 2 | 新增 `lib/tests/test_datafile.py`（golden = 上游 data + `restart_frame_*.data`） | 逐字节 diff + 幂等，**在改造前跑绿** |
| 3 | `datafile.py` 扩到 `molecular`（§3.3 四处） | 任务 2 的测试仍绿 |
| 4 | **`observables.py` 的 `writhe` / `linking_number`**（ribbon Gauss 双求和） | 平面圆 Wr=0；**圆 + 标架转 k 整圈 → Lk = k 整数，偏差 < 1e-6**；5₁ 环面结 Wr 接近已知值 |
| 5 | `driver`/`RunSpec` 三处基础设施（§5.1 a/b/c） | 01 的 `run_baseline_repro.py --dry-run` 输出不变 |
| 6 | `build_ring.build_plain_ring` | `contour_order()` 走通且 = 1..N；键长落在 0.86–1.20σ；平衡后 ⟨cos β⟩ 与上游构型在同 κ_b 下一致 |
| 7 | `build_ring.build_twistable_ring`（含 `closed=False`） | **硬断言**：`delta_lk ∈ {−21,−5,0,+5,+21}` 建出的构型，任务 4 的 `linking_number` 必须等于请求值（容差 <1e-6）；几何自检（键长、臂长、标架正交、image flag、mol ID） |
| 8 | `setup_twistable.lam` + `ff_twistable.lam` | 最小体系跑通，§6.3 的 1–11 全过 |
| 9 | FENE R₀=1.6 的链穿越势垒实测（§3.4 ⑤） | > 40 k_BT，否则改 R₀=1.5 |
| 10 | `run_calibration.py`（含 `--dry-run`）+ `bend_stats.py` / `twist_stats.py` | `--dry-run` 列出作业清单 |
| 11 | **报计划等确认** → 跑标定 | §6.1 闭式判据；ξ_Tw(κ̄_t=40) ≈ 79 键 |
| 12 | `observables.twist`（Bishop 标架 + 分支处理）+ `lk_drift.py` | 与任务 4 的 `Lk − Wr` 交叉检验 |
| 13 | `run_lk_conservation.py` | 含续跑验证（§7 的 ⚠️） |
| 14 | **报计划等确认** → 跑 Lk 守恒 | §6.2：Lk 整数值全程不变 |
| 15 | κ_b = 5 vs 20 敏感性（**N=200**） | 写进 `docs/08-下一步.md`，给 03/04 步数预算 |
| 16 | 更新 README 状态表、`docs/` | — |

**任务 11 和 14 之前必须停下来等确认。**

---

## 9. 不属于 02 的

- **不跑 topo 段**（§5.1 a）。02 验力场，穿越会破坏 Lk 守恒检验。
- 不加 confinement（那是 03）、不测 B_topo（那是 03/04）。
- **不做 Model 2（椭球）**。Model 1 够用。
- **不做开链**。ΔLk 只在闭合曲线上严格定义。
- **不碰 `ff_nar2022.lam`**。01 的复现依赖它逐字不变。

---

## 10. 做完之后

02 通过 → 03/04 可以并行推进。进 03/04 之前还有一件挡路的事，**动手前要给用户方案
并等确认**：把穿越检测搬进 `driver.py` 进程内（不做的话按 10 步取样落盘是
**1.6 TB/副本**）。

⚠️ 🔬 **但 §3.4 ② 的原子重排问题必须先解决**——`extract_atom` 的行序不稳定，
`frame_prev` 与 `frame_curr` 的第 k 行不是同一个 bead，穿越几何全是噪声。
这条同样要回查 01 已有代码。

另外 §2.2 的 ΔLk 符号若定成"跨零对称扫描"，04 的扫描表要相应加宽；
§2.3 的实验底物拓扑约束状态**必须在 04 出结论前查清**。
