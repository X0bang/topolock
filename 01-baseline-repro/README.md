# 01-baseline-repro —— 复现 NAR 2022

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **流水线位置**：`01` → 02 → 03/04 → 05 → 06 ｜ 全景见[顶层 README](../README.md)
> **对应计划文档**：无 —— 这一步是纯工程验证，计划文档里没有它


**零新物理。目的不是拿结果，是验证「MD 引擎 + 拓扑分析链路」本身可信。**
如果连已发表的东西都跑不出来，我们自己跑出来的任何新结果都不可解读。

- 体系：N=1000 nicked plasmid 闭环，无扭转
- 起点：上游自带的 5₁ 结平衡构型 `Eq.5_1.N1000.data`
- 力场：照抄上游 `1.Static/MASTERFILES/run.lam`，**一个参数不改**
- 观测：5₁ → 3₁ → unknot 的衰减序列

## 验收

结型衰减的**定性序列**与**弛豫时标量级**对上论文；`static` 明显慢于 `random`。
不要求数值精确复刻（原文用了 32 副本 × 3×10⁸ 步）。

## 跑法

两条路，等价，挑一条：

**A. 命令行**

```bash
source ../tools/common.sh
"${LAMMPS_PY}"   script/run_baseline_repro.py --dry-run          # 先看清单
"${LAMMPS_PY}"   script/run_baseline_repro.py --batch B-tier --n-prod 10000000 --replicas 4 --jobs 8
"${ANALYSIS_PY}" analysis/check_artifacts.py --batch B-tier      # 产物自检
"${ANALYSIS_PY}" analysis/knot_decay.py      --batch B-tier      # 出表 + 出图
```

**B. Notebook**（参数改在单元格里，图直接内嵌）

打开 `notebook/01-baseline-repro.ipynb`，kernel 选 **`Python 3.12 (md_analysis)`**。
物理参数在 Cell 2 的 `CFG`，规模（步数 / 副本数 / 并发）在 Cell 3。
MD 通过子进程用 `lammps` 环境跑，自由度与命令行完全一致。

> 正式派发副本属于「大量 CPU」任务，**提交前先报计划等确认**：
> 命令、副本数、并发数、预计内存、预计墙钟。实测单核 4586 步/秒，
> **但 16 并发时每进程只剩约 1700 步/秒**（16 个 LAMMPS 实例争内存带宽和 L3，
> 不是核不够）。估墙钟要用并发后的数，`--dry-run` 已按并发数插值修正。

被 kill 或断电了不用从头再来：加 `--resume` 接着跑（notebook 里是 Cell 3 的
`RESUME = True`），已跑满的 run 自动跳过。细节见 `plan.md` §5.5。

## 输出布局

一次提交 = 一个批次，产出落在 `outfile/<批次>/` 下（不给 `--batch` 就用时间戳）：

```
outfile/report.md                 结果报告（人写的）
outfile/{images,tables,scripts,report}/   跨批次的报告级产物
outfile/A-smoke/{manifest.json, config.yaml, knot_decay.png, static_rep00/, ...}
```

分析脚本不给 `--batch` 时取最新一批。批次目录是不同规模的产物**不互相污染**的唯一手段，
理由见 `plan.md` §5.1。

## 状态

**已通过（2026-08-11）。** C 档生产批次 `C-1e8x8`：10⁸ 步 × 8 副本 × 2 组 = 16 run，
16 并发，墙钟 9.0 h，0/16 失败。`check_artifacts.py` **162/162 全过**。

两条主判据都对上：

| 判据 | 结果 |
|---|---|
| 结型单调向简 5₁ → 3₁ → unknot | ✅ 两组都走这条路径，偶发反向跳变符合软核穿越可逆 |
| `static` 明显慢于 `random` | ✅ 中位半衰期 3.05×10⁷ vs 1.5×10⁶ 步，**约 20×**。8 个 static 副本有 1 个到 10⁸ 步仍未解开 |

`random` 组 2×10⁷ 步后基本全解开；`static` 组 5×10⁷ 步时还有 12.5% 停在 5₁。
方向与上游主结论一致（dynamic/facilitated binding 加速拓扑弛豫）。n=8，
`random` 的半衰期受 10⁶ 步取样间隔限制，只是上界。

产物在 `outfile/C-1e8x8/`（849 MB），图和表是同目录的 `knot_decay.{png,tsv}`。

**结论：MD 引擎 + 拓扑分析链路可信。** 下一步 `../02-twist-calibration/`，
动手前先澄清 `../docs/07` 的 C1（持久长度映射）和 C3（超螺旋符号）。
