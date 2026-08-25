# TopoLock

TopoLock 使用 coarse-grained molecular dynamics、loop extrusion prototype 与拓扑追踪，
研究 condensin 和 topoisomerase IIα 如何把 DNA compaction 转化为去蛋白后仍保留的
topological locking。项目对应 *Nature Communications* 16:7239 (2025)。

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

## 当前路线

当前执行顺序不是目录编号顺序：

```text
01 → 03 → 04 → 10 → 05 → 08 → 06 → [仅有系统性残差时启动 07] → 09
```

其中 01/03/04 已完成。10 已完成 environment lock、核心 package/CLI、Phase 0 CPU/software
sub-gates 与 Phase 2 motor/test 基线；Phase 0 `r7` 已在 CUDA 12.6 NVRTC preload 下通过
real-device gate（dependency lock 仍待从 12.9 重建）。Phase 1 的 `4×8M` fixed-end canonical
shape gate 与 `4×1 ns` FENE burn-in gate 已通过；但 `300 tau_R` exposure、physical time
mapping 与 Phase 3 safe-activation executor 尚未通过，因此 coupled simulation 未启动；
05/08/06 依次负责构型对照、跨模型集成与 prospective validation。06 除 mutant/control 外，
还必须包含两条硬预测：打结/锁定随**恒力**升高而下降，以及移除 condensin/CTD 后只有拓扑锁
能够保留。07 不是默认必跑步骤，只有主模型留下系统性、可重复的残差时才启动 H2 rule。

| 目录 | 任务 | 状态 |
|---|---|---|
| `01-baseline-repro/` | 复现 NAR 2022 soft-core TopoII pipeline | ✅ 完成；static/random 解结时标相差约 20 倍 |
| `02-twist-calibration/` | twistable DNA calibration | ⏸️ 暂缓；当前底物不支持以 supercoiling 解释主结果 |
| `03-H1-density/` | Level-1 sphere confinement / density scan | ✅ 完成；`B_topo(phi)` 单调上升，零点约 `phi=0.007` |
| `04-exp2-ctd/` | CTD bridge / binder 与 compaction | ✅ 完成；implicit/explicit 两线、主批次与统一分析均完成 |
| `10-open-chain-condensin-II/` | 相对更细但仍属 coarse-grained 的 open-chain human CII extrusion prototype | 🚧 tests `229 passed + 30 subtests`；Phase 0 real-device、Phase 1 equilibrium initialization 通过；300τ/safe-activation 未通过，coupled pilot 未启动 |
| `05-exp3-conformation/` | 固定控制量下的 geometry/conformation 对照 | 待推进 |
| `08-analysis/` | 跨步骤集成、主模型冻结与 residual analysis | 待推进 |
| `06-exp4-mutants/` | mutant/control、恒力与去蛋白 prospective validation | 待推进 |
| `07-H2-rule/` | geometry-selective passage rule | 条件性待命；仅系统性残差触发 |
| `09-result/` | 最终图表与报告 | 待推进 |

步骤 04 保留两条互为对照的模型线：

- `CDT-implicit-spring-line/`：driver-managed dynamic harmonic restraints；
- `CDT-explicit-particles-line/`：可扩散 Brackley-style explicit binder particles。

同口径分析显示 explicit line 保留了可解析的 concentration crossover，implicit line 当前参数区间
较快饱和；两者都保留，不能把 control axis 的数值直接互换。

## WT / EQ 的模型边界

`03-H1-density/` 的 `sphere_radius` / `phi` 是已经完成的 **Level-1 legacy proxy**，用于证明
conformational ensemble 可跨越拓扑阈值，不再作为集成主模型中 WT/EQ 的机制表示。

集成主模型以 condensin motor activity 区分两者：

- WT：active loop extrusion；
- EQ：frozen / zero-speed motor，并保留与 WT 相同的被动 clamp 对照语义。

这样 WT/EQ 差异来自 active contour feeding，而不是事后为两组指定不同的 spherical confinement。

## 两条计算工作线

- `01–07` 是现有 LAMMPS Level-1 工作线；阶段路径由 `topolock.paths.STAGE_DIRS` 与
  `tools/common.sh` 管理。
- `10-open-chain-condensin-II/` 是独立的 OpenMM + polychrom、相对现有模型分辨率更细但仍属 coarse-grained 的 open-chain
  prototype，拥有自己的 phase、environment、CLI/test 与 output contract，**不加入**现有
  LAMMPS `STAGE_DIRS`，也不要求修改 `paths.py` / `common.sh`。
- 原计划的 coarse Level 2（`0.2–1 kbp/bead`）仍是未来扩展；它与 10 的
  `5–20 bp/bead` prototype 不是同一尺度，也不能互相冒充。

## 步骤 10：新环境与使用方法

步骤 10 使用独立 Miniforge environment `topolock-polychrom`（Python 3.12、OpenMM 8.5.2、
polychrom commit `1e9ac0f7955c1158b86c98367869ffabe2a04938`），不复用 LAMMPS 环境：

```bash
cd 10-open-chain-condensin-II
~/miniforge3/bin/conda run -n topolock-polychrom python -m pytest -q
~/miniforge3/bin/conda run -n topolock-polychrom condensin-ii \
  calibrate-polymer --config 02-open-chain-polymer-calibration/infile/calibration.yaml --dry-run
~/miniforge3/bin/conda run -n topolock-polychrom condensin-ii \
  coupled-dry-run --config 04-coupled-pilot/infile/coupled_pilot.yaml
```

早期 6000-block Langevin runs 未收敛，已由 staged equilibrium workflow 取代。正式
`4×8M` shape audit（最慢 tangent `Rhat=1.00765`）与 `4×1 ns` FENE burn-in 均通过，后者
为 0 crossing/0 bond-limit violation。不过 `selected_tau_R` 与 `300 tau_R` exposure 仍未
建立，Phase 3 safe-activation executor 也缺失，因此没有启动 GPU coupled MD。详见
`10-open-chain-condensin-II/02-open-chain-polymer-calibration/analysis/report.md` 与
`10-open-chain-condensin-II/04-coupled-pilot/analysis/readiness-decision-20260825-r1.json`。
Phase 1 已支持 verified exact checkpoint/resume，续跑强制写新 child directory，父 run 不变。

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

各阶段的参数、运行命令和验收入口以对应目录的 `README.md` / `plan.md` 为准。长任务必须保存
config、seed、software/git provenance 与 checkpoint；提交大量 CPU/GPU 任务前，先报告资源、
并发和预计墙钟。

更详细的信息见 [`TopoLock-Projecr-Plan.md`](TopoLock-Projecr-Plan.md)、
[`目录与命名约定.md`](目录与命名约定.md)、[`docs/00-README.md`](docs/00-README.md) 和
[`10-open-chain-condensin-II/plan.md`](10-open-chain-condensin-II/plan.md)。
