# 步骤 04 中文科研简报

本目录沿用 `03-H1-density/outfile/report/` 的 LaTeX 版式，图形脚本复用 03 的同一
`setup_style(journal="general", lang="en")`、画布尺寸和导出流程；正文、图和数据表全部来自
步骤 04 的两条生产线：

- `CDT-explicit-particles-line/`：显式扩散 protein beads；
- `CDT-implicit-spring-line/`：driver-managed dynamic harmonic springs。

## 一键重建

从仓库任意目录运行：

```bash
source tools/common.sh
"${ANALYSIS_PY}" 04-exp2-ctd/outfile/report/make_figures.py
make -C 04-exp2-ctd/outfile/report
```

脚本从自身位置推导步骤目录，不依赖当前工作目录或仓库绝对路径。它只读取已经完成的 TSV，
不会启动 MD、判型或修改生产输出。

## 目录

```text
report/
├── main.tex                 正文
├── scireport.sty            与 03 相同的版式
├── make_figures.py          两幅图和两张汇总表的可重复生成脚本
├── figs/
│   ├── fig1_topology.pdf    固定终点 durable-knot 概率
│   └── fig2_compaction.pdf  replica-level 有效填充分数
├── tables/
│   ├── topology_endpoint.tsv
│   └── compaction_summary.tsv
├── Makefile
└── main.pdf                 编译产物
```

`make` 使用 XeLaTeX，并把 `main.pdf` 复制到上一级 `outfile/report.pdf`。中文字体使用 TeX
Live 自带的 `fontset=fandol`。图为矢量 PDF，字体以 TrueType 嵌入；PNG 与 grayscale PNG
仅供视觉复核，不被 LaTeX 引用。

## 图的数据口径

- Figure 1 读取两条线的 `periodic_topology_grid100k_summary.tsv`。终点定义为最后
  `persist=100000` 步在共同 `sample_every=100000` 网格上保持有结；误差棒为 Wilson 95% CI。
- Figure 2 读取两条线的 `compaction.tsv`，只保留 `topo_enabled=True` 的生产轨迹。每点是一条
  replica；实心 marker 为 median，误差棒显示 IQR，折线仅引导视线；共享 log y 轴保留两条线
  的数量级差异。隐式线的四个已采样 `N_bridge` 水平等距排列，刻度仍显示真实桥数。图内的
  标题、坐标、direct labels 和标注全部使用英文。
- 显式线 `N_prot=50` 只有 8 条探索副本；其余显式点 32 条。隐式线每格 16 条。图与正文均
  明示该样本量差异。

## 编译环境

```bash
source ~/opt/texlive/env.sh
latexmk -xelatex main.tex
```

必须使用 XeLaTeX；`pdflatex` 无法可靠处理中文。版面或宏需要调整时改 `scireport.sty`，科学
内容只改 `main.tex` 与 `make_figures.py`。
