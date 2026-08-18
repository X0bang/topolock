# 04-exp2-ctd —— 实验 2 · CTD 桥联

步骤 04 检验：在没有外加 confinement 时，CTD 桥联能否自行压实 DNA，并提高
topological locking 的概率。体系为 N=1000 的闭环 DNA；两条模型线共享同一 DNA
力场、topo II 软核段、strand-passage 规则和拓扑判据，只改变桥联的表示方法。

## 两条模型线

| | implicit spring 线 | explicit particles 线 |
|---|---|---|
| 目录 | `CDT-implicit-spring-line/` | `CDT-explicit-particles-line/` |
| 桥联 | driver 维护动态 harmonic springs；没有蛋白粒子 | 可扩散 protein beads 通过 LJ attraction 结合 DNA |
| 扫描轴 | `n_bridges × k_offs` | `n_prots`，固定 `eps_P` |
| 优点 | 桥数、价数和 residence time 可直接控制 | 有真实浓度轴，吸附与桥联由热运动涌现 |
| 局限 | 外部时钟驱动，不是 thermodynamic model | 各向同性粒子没有严格 valence cap |

两条线互为对照，不是谁替代谁。完整设计与参数依据见 [`plan.md`](plan.md)。

## 当前结果

- implicit spring `P1`：114/114 runs 完成，其中 112 条 topo-on 轨迹完成判型，另有
  2 条 topo-off 对照。当前 50–100 bridges 网格的 durable-knot probability 已接近饱和，
  尚未分辨出独立于 compaction 的 `k_off` 效应。
- explicit particles `B-transition`：`n_prots=0,10,20,30,40` 各 32 replicas 完成，
  `n_prots=50` 保留 8 replicas 的饱和参考。durable-knot probability 在 20–30 个
  particles 之间出现清楚的 crossover。
- 两条线均在无外壁条件下使 DNA 自发压实；所有 topo-off 对照均检出 0 次 passage，
  没有发现桥联或 protein 硬核制造检测器假阳性。

正式科研简报见 [`outfile/report.pdf`](outfile/report.pdf)，完整阶段记录见
[`outfile/report.md`](outfile/report.md)。

## 目录

```text
04-exp2-ctd/
├── CDT-implicit-spring-line/   implicit spring 的 infile/script/analysis/outfile
├── CDT-explicit-particles-line/ explicit particles 的 infile/script/analysis/outfile
├── analysis/                   两条线共享的分析实现
├── outfile/                    汇总报告与视频
├── paper/                      本步骤参考资料，不进入 Git
└── plan.md                     完整设计、探针、批次与结果记录
```

## 常用命令

```bash
source ../tools/common.sh

"${LAMMPS_PY}" ../lib/tests/test_ctd.py
"${LAMMPS_PY}" ../lib/tests/test_observables.py
bash ../tools/check_portability.sh

"${LAMMPS_PY}" CDT-implicit-spring-line/script/run_exp2_ctd.py --dry-run
"${LAMMPS_PY}" CDT-explicit-particles-line/script/run_brackley.py --dry-run

"${ANALYSIS_PY}" CDT-implicit-spring-line/analysis/compaction.py --batch P1
"${ANALYSIS_PY}" CDT-explicit-particles-line/analysis/compaction.py --batch B-transition
```

## 仍需注意

- 当前两条线完成的是生产级 pilot 与共同口径比较；扩大参数扫描前应先收窄网格。
- `ctd_k=10` 的屈服力约为实验值的 2–4 倍，不能写成“已按 1.5 pN 标定”。
- 模型中没有 condensin；这里研究的是 CTD bridge、DNA compaction 与拓扑终点之间的关系。
- 模拟为闭环 DNA，实验为受力的线性 λDNA；尚未建立严格的 observation model。
