# TopoLock

TopoLock 使用粗粒化 molecular dynamics 与拓扑追踪，研究 condensin I 和
topoisomerase IIα 如何在 DNA 上形成去蛋白后仍能保留的拓扑锁定结构。项目对应
*Nature Communications* 16:7239 (2025)。

核心假说是：**DNA compaction 与 topological locking 是两个可分离过程**。几何压实
提高 strand passage 的发生机会，但长期残留来自 knot 等拓扑状态，而不是单纯的桥联能量阱。

## 核心可观测量

净打结偏置定义为：

```text
B_topo = P_create - P_remove
P_create = n_create / passages starting unknotted
P_remove = n_remove / passages starting knotted
```

两个概率必须使用按起始拓扑状态分开的分母；共用分母会把结果变成接近零的计数恒等式。

当前 Level 1 模型使用 N=1000 的闭环 DNA、对称 soft-core strand-passage 规则和全局
knot typing。第一阶段不做超螺旋；WT/EQ 差异通过压实程度而不是 twist 建模。

## 流水线

| 目录 | 任务 | 状态 |
|---|---|---|
| `01-baseline-repro/` | 复现 NAR 2022 的 soft-core topo II 管线 | ✅ 完成；static/random 解结时标相差约 20 倍 |
| `02-twist-calibration/` | twistable DNA 标定 | ⏸️ 当前阶段暂缓 |
| `03-H1-density/` | 实验 1：扫描 DNA density，检验 H1 | ✅ 完成；`B_topo(phi)` 单调上升，零点约 `phi=0.007` |
| `04-exp2-ctd/` | 实验 2：CTD bridge 与 compaction | ✅ 两条模型线主批次和统一分析完成 |
| `05-exp3-conformation/` | 实验 3：固定浓度，改变 DNA 构型 | 待开展 |
| `06-exp4-mutants/` | 实验 4：WT、catalytic-dead、ΔCTD、EQ 对照 | 待开展 |
| `07-H2-rule/` | H2：geometry-selective passage rule | 待开展；需要新的判定与执行引擎 |
| `08-analysis/` | 跨实验机制判读与 knotting kernel 拟合 | 待开展 |
| `09-result/` | 最终图表与报告 | 待开展 |

步骤 04 同时维护两条模型线：

- `CDT-implicit-spring-line/`：用动态 harmonic springs 表示 bridge。
- `CDT-explicit-particles-line/`：用可扩散 protein beads 表示显式桥联粒子。

## 目录结构

```text
TopoLock/
├── 01-baseline-repro/ ... 09-result/   分阶段任务与结果
├── lib/topolock/                       共享模拟与分析库
├── lib/tests/                          纯计算自检
├── forcefield/                         LAMMPS force field
├── tools/                              环境、依赖与 portability 工具
├── external/                           第三方代码，不进入 Git
├── docs/                               模型与代码说明
└── TopoLock-Projecr-Plan.md             科学计划与实验规格
```

模拟步骤通常包含 `infile/`、`script/`、`analysis/` 和 `outfile/`。代码中的阶段路径统一由
`topolock.paths` 和 `tools/common.sh` 提供，不应写死项目绝对路径。

## 快速检查

```bash
source tools/common.sh

bash tools/setup_external.sh
bash tools/check_portability.sh

"${LAMMPS_PY}" lib/tests/test_passage.py
"${LAMMPS_PY}" lib/tests/test_ctd.py
"${ANALYSIS_PY}" lib/tests/test_observables.py
"${ANALYSIS_PY}" lib/tests/test_kmt.py
"${LAMMPS_PY}" lib/tests/test_brackley.py
```

各阶段的运行命令、参数和分析入口记录在对应目录的 `README.md` 与 `plan.md` 中。

## 输出与复现

- 每个 run 在 `outfile/<batch>/<tag>/` 下保存 `spec.json`、trajectory、topo log 和 checkpoint。
- `spec.json` 记录参数、seed 和运行环境；长任务支持 `--resume`。
- trajectory、restart、logs 和第三方源码不进入 Git；轻量 `report.md`、代码与配置进入 Git。
- 提交大量 CPU/GPU 任务前，应先报告命令、副本数、并发、内存和预计墙钟。

## 模型边界

- 当前模型是约 7.35 kbp 的闭环 DNA；实验使用线性 λDNA。
- 模型没有显式 condensin motor；confinement 或 CTD bridge 只表示压实结果或局部机制。
- 链的 persistence length 低于真实 dsDNA，因此 `phi` 与实验 lump 尺寸之间尚不能直接定量映射。
- H2 geometry-selective rule 与开链多闭合判型不在当前第一阶段范围内。

更详细的信息见 [`TopoLock-Projecr-Plan.md`](TopoLock-Projecr-Plan.md)、
[`docs/00-README.md`](docs/00-README.md) 和
[`docs/07-与设计文档的出入.md`](docs/07-与设计文档的出入.md)。
