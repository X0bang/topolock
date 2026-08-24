# CDT explicit-particles line

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../../README.md) 项目总览与状态｜[`AGENTS.md`](../../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

这条线使用会自由扩散的显式 protein beads。protein–DNA 的短程吸引使一个 protein
同时桥接空间上相邻、轮廓上分离的 DNA 段，多个 binder 通过
bridging-induced attraction（BIA）协同压实 DNA；没有外加 spherical confinement。

直接建模依据是《Nonspecific bridging-induced attraction drives clustering of
DNA-binding proteins and genome organization》，*PNAS* 110:E3605–E3611 (2013)，
[DOI 10.1073/pnas.1302950110](https://doi.org/10.1073/pnas.1302950110)。当前实现对应其
isotropic binder 模型，而不是 2020 年的 patchy rigid-body 模型。

目录：

- `infile/`：正式参数与三个 pilot 参数文件；
- `script/run_brackley.py`：显式粒子派发入口；
- `analysis/compaction.py`：共享压实分析的本线入口；
- `analysis/periodic_topology.py`：固定网格结型与 endpoint-resistant 分析；
- `matched-release/`：`N_prot=30` 的同起点 retain/binding-off/remove 因果干预；
- `outfile/`：B-pilot、B-down、B-periodic、B-transition 及探针结果；
- `outfile/report.md`：本线阶段结论和数据索引。

从项目根运行：

```bash
source tools/common.sh
"${LAMMPS_PY}" 04-exp2-ctd/CDT-explicit-particles-line/script/run_brackley.py --dry-run
"${ANALYSIS_PY}" 04-exp2-ctd/CDT-explicit-particles-line/analysis/compaction.py \
  --batch B-transition --burn-in 2000000 --no-plot
"${ANALYSIS_PY}" 04-exp2-ctd/CDT-explicit-particles-line/analysis/periodic_topology.py \
  --batch B-transition --persist 100000 --burn-in 2000000 --sample-every 100000
```
