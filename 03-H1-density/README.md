# 03-H1-density —— 实验 1 · 密度组（假说 H1）

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **流水线位置**：01 ✅ → ~~02~~ ⏸️ → **`03`** → 05 → 06 ｜ 全景见[顶层 README](../README.md)
> **对应计划文档**：三节 实验 1 · 压缩组　**前一步**：[`01-baseline-repro/`](../01-baseline-repro/)　**判读在**：[`08-analysis/`](../08-analysis/)

**代码已全部完成并经审查（2026-08-12），首个生产批次在跑。**
进度与实测数字见 [`CLAUDE.md`](CLAUDE.md)，任务清单见 [`plan.md`](plan.md) §8。

```bash
source ../tools/common.sh
"${LAMMPS_PY}"   script/run_h1_density.py --dry-run          # 默认读 infile/h1_density.yaml
"${LAMMPS_PY}"   script/run_h1_density.py --batch B-tier --replicas 2 \
                     --n-prod 8000000 --jobs 16 --resume
"${ANALYSIS_PY}" analysis/check_artifacts.py   --batch B-tier --no-knot
"${ANALYSIS_PY}" analysis/btopo_vs_density.py  --batch B-tier --type-timeout 300 \
                     --burn-in-scan 0 1000000 2000000 3000000
```

**先看 `check_artifacts.py` 的 `control_zero_passages`。** 那一条不过，
下面所有 B_topo 都不用看。

看 `B_topo` 之前先看 **`small_sample`** 那一列：高 φ 下体系几乎不回到无结态，
`P_create` 会退化成 2/2 = 1.000 这种"看着确定其实什么都没测到"的数，
而且 bootstrap 误差棒会被另一个巨大的分母压小一个数量级。

`--burn-in-scan` 是 [`plan.md`](plan.md) §4.2 要求的稳态检验：同一批缓存重算几个
burn-in，看结论是不是只在某个特定的截断窗口下成立。**结果里必须写明丢弃了多少步。**

⚠️ 判型在 φ≥0.10 就跑不动了（>90 s/帧），那些 run 会超时并被明确报出来 ——
不是脚本坏了，是链太缠了。见 [`CLAUDE.md`](CLAUDE.md) 的「判型在高密度下会崩」。

> 🔴 **2026-08-12 起本步骤的地位变了。** 原来它是"密度组 vs 扭转组"两条平行支路之一；
> 现在**不做超螺旋**（[`02`](../02-twist-calibration/) 暂缓，原扭转组已删除），
> 它成了**唯一在推的科学步骤**，并且要独自承担与实验对照的责任。
> 理由见 [`docs/07` 的 C4](../docs/07-与设计文档的出入.md)。

## 做什么

- 关扭转、无 CTD（本来就没实现）
- 闭环放进球形 confinement（`region sphere` + `fix wall/region`，纯排斥壁），
  扫半径 R，等价于扫填充分数 ρ
- **对称规则**（RandomJump 重定位）—— 这一条不能改，否则结论是循环论证
- 测 P_knot、N_pass、P_create、P_remove、**B_topo = P_create − P_remove**

## WT vs EQ 现在落在这里

论文对那个 8 倍差异的归因是**lump 尺寸**，不是超螺旋：

> *"An ATP hydrolysis-deficient mutant of condensin I forms **smaller lumps**,
> in which the probability of DNA knotting is markedly reduced."*
> —— *Nat Commun* 16:7239 (2025)

所以 WT 和 EQ 在模型里的区别就是**压实程度**：

| | 实验 | 模型 |
|---|---|---|
| WT | lump 更大、更致密 | confinement 半径 R 更小（ρ 更高） |
| EQ | lump 更小 | R 更大（ρ 更低） |

**这不需要额外机制**——它就是本步骤已有的扫描维度。
换句话说，`B_topo(ρ)` 这条曲线同时回答两件事：H1 成不成立，以及 WT/EQ 的差异能不能
由压实程度单独解释。**扫描范围要覆盖到能读出 8 倍打结概率差的那两个点。**

> ⚠️ 但别把"能拟合出 8 倍"当成 H1 被证实。ρ 是自由参数，两点拟一个比值总能做到。
> 有判别力的是**曲线形状**：`P_knot(ρ)` 的标度、以及 `B_topo(ρ)` 是不是真的随密度单调上升。

## 验收

1. **无 topo 段的对照跑必须给出 `B_topo = 0`。** 非零即为穿越检测器有假阳性。
2. `B_topo(ρ)` 的趋势可判读（单调 / 阈值 / 无关）。
3. 与实验硬指标对照：打结概率随外力单调下降、WT vs EQ 的差异量级。

⚠️ **不要拿 1/80 拓扑简化因子卡验收**——那是几何选择组（H2）的自检基准，
对称软核规则原则上产生不了持续的方向性简化。

## 前置依赖：全部就绪

| 依赖 | 状态 |
|---|---|
| `passage.py` | ✅ 64/64 自检；2026-08-12 加包围球粗筛，mode="any" 4.14 → 1.00 ms |
| **进程内穿越检测** | ✅ `RunSpec.passage_every`。按 10 步落盘是 1.6 TB/副本，所以只在进程内检测、只写事件 |
| 无 topo 段对照跑 | ✅ `RunSpec.topo_enabled` |
| 球形压缩 | ✅ `RunSpec.compress_steps`（上游构型 max\|r\| = 36.7σ，**装不进任何一个笼子**） |
| `observables.py` | ✅ `p_knot` / `passage_statistics`（B_topo + bootstrap），33/33 自检 |
| `build_ring.build_plain_ring` | ✅ 环面盘绕曲线，(m,1) 环面结恒为平凡结。当前批次仍用上游已平衡构型（选项 A），它留作稳态交叉检验 |

> ✅ **原子重排那条已经处理掉了**：坐标一律走 `gather_atoms`，它**按 atom id 返回**，
> 本来就不受空间重排影响；另外开检测时会发 `atom_modify sort 0 0.0` 做第二道保险
> （只在 `passage_every` 打开时发，所以 01 的浮点求和次序没被动）。
> 还有一道启动时的端到端自检 `_check_gather_order`：拿初始构型逐点比对，
> 把"第 k 行不是同一个 bead"这个失败模式钉死在启动时而不是留到结果里。

`B_topo` 为什么必须用而不能只看 `P_knot`：软核机制的穿越**尝试率本身就随密度上升**，
不除掉这一项，"密度促进打结"的结论里混着平凡效应。B_topo 的分母是穿越事件总数，
这一项被自动除掉。见 [`docs/07` 的 A2](../docs/07-与设计文档的出入.md)。

## 算力提醒

01 的实测：单核 4586 步/秒，**16 并发降到约 1700 步/秒/进程**。
confinement 会增加 pair 邻居数，比 01 更慢。
**提交前先 `nvidia-smi` / `free -g` 看负载，把命令、副本数、并发数、内存、墙钟、磁盘
列出来等用户确认。** 跑几小时以上一律带 `--resume`。
