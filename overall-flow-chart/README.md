# overall-flow-chart —— Level 1 全流程图

> ⚠️ **历史快照（2026-08-23）**：现有 `level1_pipeline.*` 仍记录 2026-08-14 以前按
> H1–H4 切分的旧路线，不是当前执行计划。当前权威顺序是
> `01 → 03 → 04 → 10 → 05 → 08 → 06 →（有系统性残差才启动 07）→ 09`；
> `10` 是独立 OpenMM + polychrom fine-grained prototype，不进入 LAMMPS `STAGE_DIRS`。
> 在图源重画并重新验收前，不要把本目录中的 PDF/PNG 用作当前进度图。

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](../CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

| 文件 | 说明 |
|---|---|
| `level1_pipeline.tex` | TikZ 源码，`standalone` 文档类，可直接 `\input{}` 进论文 |
| `level1_pipeline.pdf` | 矢量图，裁剪到内容边界 |
| `level1_pipeline.png` | 125 dpi 预览 |

## 怎么编译

```bash
source ~/opt/texlive/env.sh
xelatex -interaction=nonstopmode level1_pipeline.tex
pdftoppm -r 125 -png -singlefile level1_pipeline.pdf level1_pipeline
```

图较宽，放进论文时用 `figure*` 跨栏。

## 设计约束

制图时定的三条，改图时请保持：

1. **不用括号做解释。** 括号只允许出现在数学记号里，例如 `k_knot(ρ, τ_res)`。
2. **不出现成段文字。** 每个节点最多两行短标签，语义靠示意图和配色承担。
3. **状态靠线型 + 配色编码**，不靠文字说明。

## 图的结构

上层是步骤流水线，**01–08 全部画出，包括还没做的**：

```
01 基线复现 ─┐
             ├─▶ 实验 1 · 四个机制假说 ──▶ 07 ─┬─▶ 08 最终结果
02 扭转标定 ─┘     03 H1   05 H2              └─▶ k_knot ──▶ Level 2
                   04 H3   06 H4
```

下层是每个模拟步骤内部的数据流，末端的 `B_topo` 逐批次汇总回 07。

## 示意图清单

| 宏 | 画的是什么 | 用在 |
|---|---|---|
| `\iconDecay` | 三叶结 → 空心圆 | 01，拓扑弛豫 |
| `\iconCage` | 虚线球壳里的压实链 | 03，球形 confinement |
| `\iconTwist` | 两股交缠的正弦 | 02 / 04，超螺旋 |
| `\iconCross` | 两段链交叉并标夹角 | 05，几何选择性 |
| `\iconGrid` | 二维坐标 + 3×3 点阵 | 06，二维扫描 |
| `\iconPassage` | 自由链斜穿过软核段 | 数据流，strand passage |
| `\iconTrefoil` | 三叶结 | 数据流，结型判定 |
| `\iconExtrude` | 环 + 两个外推箭头 | Level 2，环挤出 |

三叶结分三段画，**后画的压住先画的**，靠绘制顺序造出上下压关系，不必手工挖洞。

## 四种状态

| 图例 | 含义 |
|---|---|
| 淡青绿实线 | 已完成 |
| 蓝色粗框 | 主线 |
| 灰色虚线 | 本阶段不做 |
| 米白点线 | 未启动 |

⚠️ **「本阶段不做」和「未启动」不是一回事。** 前者是拿到新证据后主动移出范围的
（实验底物两端单点锚定、存不住超螺旋，见 [`docs/07` C4](../docs/07-与设计文档的出入.md)），
方案文档保留可随时重启；后者从未纳入第一阶段（计划文档 §九 把 H2 列为后续扩展）。
**这个区别图里放不下，写论文时要在正文或图注补一句。**

## 改图时会踩的三个坑

1. ⚠️ **必须 `xelatex`，不能 `pdflatex`。** 图里有中文。
   `research-figure` 技能自带的 `scripts/compile_tikz.sh` 走 `pdflatex`，**对这份图用不了**。
2. ⚠️ **样式不能叫 `out`。** 那是 TikZ 保留键（路径的 `out=<角度>`），
   会报 `The key '/tikz/out' requires a value`。当前用的是 `outbox`。
3. ⚠️ **`fit=` 的值里有逗号坐标时必须加花括号**：`fit={(a)(b)(1.2,3.4)}`。
   不加会被 pgfkeys 按逗号切开，报 `No shape named '4' is known`。

字体用 `ctex` 的 `fontset=fandol`，随 TeX Live 装。
**不要改成 `ubuntu` 或 `windows`** —— 本机缺 `AR PL KaitiM GB`。
