# 02-twist-calibration —— 加扭转自由度

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **流水线位置**：01 → **`02`** → 03/04 → 05 → 06 ｜ 全景见[顶层 README](../README.md)
> **对应计划文档**：§2.2 可扭转 DNA 力场（MVP 第 1 项）　**前一步**：[`01-baseline-repro/`](../01-baseline-repro/)


> ## ⏸️ 暂缓（2026-08-12）
>
> **当前阶段不做超螺旋**，本步骤按用户决定暂停。
>
> 原因：查证被解释的实验（*Nat Commun* 16:7239，DOI 10.1038/s41467-025-62600-5）后发现，
> λDNA 底物两端各只挂**一个** biotin，单点锚定可自由旋转，**存不住超螺旋**；
> 论文还把 WT/EQ 的 8 倍差异归因于 **lump 尺寸**，并明说未观察到手性偏好。
> 详见 [`docs/07` 的 C4](../docs/07-与设计文档的出入.md)。
>
> **本目录的内容没有作废**：`plan.md` 已整合三路独立审核的技术修正（对齐项符号、
> κ_a 归一化、dt、原子重排、ribbon linking number 等），将来重启扭转分支时直接可用。
>
> **当前的下一步是 [`03-H1-density/`](../03-H1-density/)。**

---

**尚未开始。**

用 Brackley et al., *J. Chem. Phys.* 140:135103 (2014) 的 **Model 1**：
每个 DNA bead 展开成 core + 3 个 patch，`fix rigid/nve` 积分，
弯曲用 `angle cosine`、扭转用两个 `dihedral harmonic`、对齐再用一个 `angle cosine`。
**标准 LAMMPS 内置功能就够，不需要自定义代码。**

ΔLk 在**构建初始构型时以拓扑方式注入**，不改势函数。

## 两条硬验收（都对已发表基准）

1. N=200 直链扫 κ_b，复现原文 Fig 3(a)(b) 的 ⟨cos β⟩、ξ_b
   和 Fig 4 的 ⟨cos(α+γ)⟩、ξ_Tw，与解析理论曲线对齐。**便宜但不能跳** ——
   这是整个扭转实现唯一的硬校验。
2. 关掉 topo 段跑长程，**Lk 严格守恒、数值上不漂移**。

## 动手前必须澄清

- 持久长度映射：上游 σ=2.5 nm 且 l_p=5σ → 12.5 nm，而 dsDNA 是 50 nm；
  计划文档给 Level 1 的规格又是 σ=2 nm、κ≈25 k_BT。用哪一套？
- 超螺旋符号：ΔLk ≈ −0.6/step 是 SMC 单步瞬时扭转，与「condensin 净正超螺旋」
  不是同一测量语境，不能照搬。

细节见 `docs/03-物理模型.md` 第 4 节、`docs/07-与设计文档的出入.md`。
