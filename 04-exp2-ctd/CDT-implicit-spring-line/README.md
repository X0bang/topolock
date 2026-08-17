# CDT implicit-spring line

这条线没有 protein particles。Python driver 在特定 DNA bead 对之间动态创建和删除
`fix restrain bond` harmonic restraints，并显式记录每条桥的 identity、birth step、lifetime
和 hard valence cap。它比隐式平均场更接近“有限个桥”，但桥的 kinetics 由外部时钟驱动，
不是 thermodynamically consistent equilibrium model。

目录：

- `infile/exp2_ctd.yaml`：生产参数；
- `script/run_exp2_ctd.py`：隐式 spring 派发入口；
- `analysis/compaction.py`：共享压实分析的本线入口；
- `analysis/first_passage.py`：带 persistence 与 right-censoring 的首达分析；
- `analysis/ctd_knot_rate.py`：durable create/remove rate；
- `outfile/`：P-pilot、P1、探针和原阶段报告；
- `outfile/report.md`：本线阶段结论和数据索引。

从项目根运行：

```bash
source tools/common.sh
"${LAMMPS_PY}" 04-exp2-ctd/CDT-implicit-spring-line/script/run_exp2_ctd.py --dry-run
"${ANALYSIS_PY}" 04-exp2-ctd/CDT-implicit-spring-line/analysis/compaction.py \
  --batch P1 --burn-in 1000000 --no-plot
"${ANALYSIS_PY}" 04-exp2-ctd/CDT-implicit-spring-line/analysis/first_passage.py \
  --batch P1 --persist 1000
```
