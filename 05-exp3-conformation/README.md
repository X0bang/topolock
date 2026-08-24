# 05-exp3-conformation —— 实验 3 · 受控几何与动态 extrusion 构象

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **新版流水线位置**：[`03`](../03-H1-density/) + [`04`](../04-exp2-ctd/) → **`05a`**；
> [`10`](../10-open-chain-condensin-II/) 通过相应 phase gate → **`05b`**；两者共同把局部响应交给
> [`08-analysis/`](../08-analysis/)。

**状态：05a bounded pilot 已完成；05b adapter 已完成、real extraction blocked。** `05a` 已建立
静态受控几何基底、portable driver、checkpoint/resume、feature/hazard analysis 和 artifact audit；
`05b` 已冻结 schema、reader、strict alignment 与 synthetic tests。步骤 10 尚无合格的同-run coupled
polymer/LEF trajectory，因此没有 real 05b rows，也没有跨 run 拼接或伪造数据。正式结果见
[`outfile/report.md`](outfile/report.md)，自足执行计划见 [`plan.md`](plan.md)。

## 核心边界

这里所说的静态 “condensin ring” 只是一个**人为固定的大环/滑环几何对照**。它没有 ATP cycle、
没有 contour intake、没有 velocity、没有 processivity，也没有 motor state，**不能代表 condensin
马达，更不能用来回答 loop-extrusion kinetics**。动态 motor 构象只能来自步骤 10。

本步骤与 [`07-H2-rule/`](../07-H2-rule/) 的区别保持不变：05 改构象，07 才改 passage rule。
05 的结果若可由 symmetric rule 解释，就不构成启动 H2 的理由。

## 当前实测结果

[`pilot-v1`](outfile/pilot-v1/) 完成 27/27 runs：五个 families 各 4 个 topo-on replicas、每组
burn-in 后 exposure `10^6` steps，另含五个 topo-off controls 与两个 cadence sensitivities。
五组 raw `nu_pass` 为 `1.34e-4–1.54e-4 event/step`，topo-off 共 0 events；1000-step debounce
后为 `1.13e-4–1.36e-4`。但预注册 common-support matching 仅通过 6/16 pairs，故结果只冻结
rate scale 与工程接口，不支持独立 geometry effect。forced/mirrored 四个 paired differences 方向
不一致，也不支持 chirality preference。

[`resume-smoke-v2`](outfile/resume-smoke-v2/) 在 step 50,000 受控中断后从已验证 checkpoint
完成，2 trajectory parts 无重复 exposure，artifact audit 通过。same-seed cadence batch
[`cadence-paired-v1`](outfile/cadence-paired-v1/) 也通过，forced/mirrored rate ratios 分别为
`1.000` 与 `1.118`；它只诊断 sampling aliasing。

## 05a：静态受控几何基底

### 问题

在局部密度与可接触对数受控时，弯折、交叉角、手性和 loop/slip-link 布局是否改变局部
passage hazard？这一步提供可解释的 response surface，不把任何静态构型冒充主动马达。

### 输入

- 03 已验证的密度轴、symmetric-rule passage 检测与局部响应；
- 04 已完成的 CTD 参数与构象读出；
- 受控构型族：随机团、静态大环/slip-link、局部弯折、强制交叉、镜像交叉；
- 每个构型的 protocol、seed、约束强度与释放/弛豫窗口。

所有构型必须在匹配窗口内报告并尽量配平：

- 局部密度 `rho`；
- topo-competent contact 数 `N_c`；
- crossing angle `alpha`；
- 局部弯折角 `theta_G`；
- loop/slip-link 几何与 contour separation；
- `R_g`、填充分数和约束能量。

### 输出

05a 输出的是按构型窗口聚合的局部响应表，而不是一个直接的 knotting rate：

```text
geometry_id, rho, N_c, alpha, theta_G, loop_geometry,
ctd_state, exposure_time, n_pass, nu_pass, uncertainty, provenance
```

其中 `nu_pass` 是 local passage hazard；全局结型后果不在 05a 内参数化。

### 验收

1. 所有比较组的 `rho` 与 `N_c` 有预先定义的匹配 tolerance；超出者不进入“几何独立效应”比较。
2. 镜像/重复构型、seed 与约束释放窗口足以区分稳定趋势和初始化 artifact。
3. symmetric rule、检测 cadence 和 passage 执行在各组间完全一致。
4. 输出能在不读取原始轨迹的情况下由 08 重建 response surface，并保留完整 provenance。
5. 结论只写成“静态几何对局部 hazard 的影响”，不写成“condensin motor 的作用”。

## 05b：接收步骤 10 的动态 extrusion 构象

### 启动条件

只有步骤 10 按其 [`plan.md`](../10-open-chain-condensin-II/plan.md) 通过对应 phase gate 后才启动。
当前实盘有 Phase 1 polymer-only 和 Phase 2 motor-only archives，但 `04-coupled-pilot/outfile/`
仍不存在，CLI 仍只有 coupled dry-run。新 WLC calibration 的 persistence length 已接近目标，但
exposure 尚不足 production gate。尤其是，
10 的 v0 是 extrusion-only；软件完成度不能替代 crossing/topology gate，也不能提前提供 topology claim。

### 输入

从 10 接收时间对齐的数据流，而不是把 motor velocity 压成一个标量：

- `left(t)`、`right(t)`、`L_loop^1D(t)`、motor mode、pause/unbind/endpoint events；
- 3D polymer frames、slip-link anchor、loop/tail contour 与 2D projection observables；
- `rho(t)`、`N_c(t)`、`alpha(t)`、`theta_G(t)`；
- loop/slip-link geometry、constant-force 条件和 crossing-artifact audit；
- config、seed、software version、time mapping 与 checkpoint lineage。

### 输出

05b 把每条动态轨迹切成带 motor-state 标签的 exposure windows，输出与 05a 同 schema 的
time-resolved feature table，并额外保留：

```text
time, motor_mode, motor_speed, left, right, loop_length,
force_condition, rho, N_c, alpha, theta_G, loop_geometry, provenance
```

它不输出 `k_knot(v_LE)`，也不把 2D loop signature 当作拓扑。

### 验收

1. motor log、3D frame 与分析窗口严格时间对齐，resume 前后无断裂或重复。
2. active、frozen/zero-speed、bridge-only 和 motor-off 对照可区分。
3. one-sided/two-sided/mixed 的 arm-intake ground truth 在输出中保留，不被平均掉。
4. constant-force 与 curtain/endpoint geometry 分开编码，固定端点距离不能冒充 force scan。
5. 未通过 10 的 crossing gate 或 time-mapping gate 的数据必须显式降级，不能用于物理速率结论。

## 与 08 的唯一接口

05 只向 08 提供 `X(t) = {rho, N_c, alpha, theta_G, loop/slip-link geometry, CTD state}`
及其 exposure windows。08 用 03/05 的 local response 与 04 的 CTD 修正得到 `nu_pass(t)`，
再执行显式 passage 和全局 topology tracking。05 不直接预测 knot type、`P_create` 或
protease-resistant fraction。

接口已冻结为 [`topolock.conformation_features/v1`](infile/feature-contract-v1.json)。08 应读取
`features_v1.tsv`、`hazard_v1.tsv`、contract JSON 与 provenance，并先做 05a/05b common-support
audit。该接口不是已拟合的 topology kernel。

## 运行与验收命令

```bash
source ../tools/common.sh

# local unit + synthetic adapter tests
"${ANALYSIS_PY}" -m unittest discover -s tests -v

# validation / planning
"${LAMMPS_PY}" script/run_05a.py infile/05a_pilot.yaml --validate-only
"${LAMMPS_PY}" script/run_05a.py infile/05a_pilot.yaml --dry-run

# CPU Level-1 run；每 replica 单核，长任务必须 --resume
"${LAMMPS_PY}" script/run_05a.py infile/05a_pilot.yaml \
  --batch pilot-v1 --jobs 8 --resume

# analysis and fail-closed audits
"${ANALYSIS_PY}" analysis/extract_05a.py pilot-v1
"${ANALYSIS_PY}" analysis/matched_controls.py pilot-v1
"${ANALYSIS_PY}" analysis/check_artifacts.py pilot-v1
"${ANALYSIS_PY}" analysis/cadence_compare.py pilot-v1 cadence-paired-v1
"${ANALYSIS_PY}" analysis/extract_05b.py
"${ANALYSIS_PY}" analysis/check_markdown_links.py
```

`extract_05b.py` 默认只刷新 gate report；`--require-real` 在 gate 关闭时故意 nonzero exit。
real extraction 只接受同一 immutable run 内 config hashes、HDF5、events、manifest、production gate
和 resume lineage 全部通过的数据。

## 依赖状态

| 依赖 | 状态 |
|---|---|
| 03 symmetric-rule 密度响应 | ✅ 已有结果与分析接口 |
| 04 CTD 两条模型线 | ✅ **已完成**，正式结果见 [`outfile/report.md`](../04-exp2-ctd/outfile/report.md) |
| 05a 受控构型、pilot 与匹配协议 | ✅ completed；matched inference gate 仅 6/16 |
| 05b schema/reader/adapter/tests | ✅ completed |
| 10 dynamic extrusion coupled archive | ⛔ blocked；暂无合格同-run coupled output |
| 05b real extraction | ⛔ blocked by 10 gate |
| 08 integration contract | ✅ `topolock.conformation_features/v1` 已冻结 |

当前无 05 worker 运行。**下一步唯一优先任务**是持续复查 10；其 coupled-data gate 一旦开放，
立即执行 real 05b extraction，并在 08 拟合前完成 common-support audit。global knot outcome、
`k_knot(v_LE)` 与 topology claims 在 05 中均为 not started by design。
