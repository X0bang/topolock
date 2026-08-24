# 05 构象控制与动态特征桥接正式报告

> 冻结日期：2026-08-23。05a bounded pilot 已完成；05b reader/adapter 已完成，但 real-data extraction 因步骤 10 尚无合格 coupled archive 而 blocked。

## 结论摘要

05 已在不改变 symmetric passage rule 的前提下实现五个 static geometry families：`random_globule`、`static_loop`、`local_bend`、`forced_crossing` 和 `mirrored_crossing`。bounded pilot 的 27/27 runs 通过 artifact audit，五个 topo-off controls 共检出 0 次 passage。五组各有 4 个 independent replicas、合计 `10^6` production steps；结果足以冻结 rate scale、数据 contract 和工程链路，但 matched common-support coverage 只有 6/16，因此不足以声称 geometry 的独立因果效应。

05b 已冻结与 05a 共用的 [`feature contract`](../infile/feature-contract-v1.json)，并用 synthetic coupled fixtures 验证 strict alignment、resume replay、one-/two-sided/mixed ground truth 与 force protocol 编码。实盘 gate 仍关闭：步骤 10 当前没有同一 run 内同时包含 polymer frames、LEF states、motor events、共同 config hash 和 checkpoint lineage 的产物。没有跨 run 拼接或伪造数据。

## 实现与协议

- `script/run_05a.py`：strict config、portable paths、atomic manifest、per-run lock、part logs、checkpoint SHA256 sidecar 与 `--resume`。
- `script/geometry.py`：deterministic ring、uniform static topo gate、outcome-blind partner、portable LAMMPS restraint overlay 和 mirror metadata。
- `analysis/extract_05a.py`：逐 window physical features 与 independent-run hazard；只输出 local `nu_pass`。
- `analysis/matched_controls.py`：预注册 tolerance、exact Poisson CI、replica/block bootstrap、raw 与 1000-step debounce sensitivity。
- `analysis/phase10_reader.py` / `extract_05b.py`：fail-closed coupled reader、causal `md_block` alignment 和 live real-data gate。
- `analysis/check_artifacts.py`：hash、part continuity、topo types/events、control-zero、feature schema、mirror 与 resume audit。

主 pilot 使用 [`05a_pilot.yaml`](../infile/05a_pilot.yaml)：`N=256`、seed `505000–505003`、`50,000` compression + `50,000` equilibration + `300,000` production steps、`passage_every=10`。每个 family 的主分析 exposure 为 burn-in 后每 replica `250,000` steps。所有 geometry intervention 在 compression/equilibration/production 中保持；它们是受约束的 nonequilibrium controls，不是 equilibrium ensemble 或 condensin motor。

`mirrored_crossing` 反射初始 z 坐标并翻转 signed restraint，距离、gate、partner 与 base seed 保持一致。Langevin noise 只在 distribution 上具有 reflection symmetry，并非逐步反射的 pathwise noise；故镜像比较仅为 ensemble parity QC。

## 05a pilot 结果

主估计为 `sum(n_pass)/sum(exposure_steps)`，单位 `event/MD_step`。表中 CI 是 pooled exact 95% Poisson interval；bootstrap CI 见 [`family_hazard_v1.tsv`](pilot-v1/family_hazard_v1.tsv)。

| geometry | events | exposure | raw `nu_pass` | 95% Poisson CI | 1000-step debounce |
|---|---:|---:|---:|---:|---:|
| random globule | 134 | 1,000,000 | 1.34e-4 | [1.12e-4, 1.59e-4] | 1.16e-4 |
| static loop | 142 | 1,000,000 | 1.42e-4 | [1.20e-4, 1.67e-4] | 1.25e-4 |
| local bend | 138 | 1,000,000 | 1.38e-4 | [1.16e-4, 1.63e-4] | 1.13e-4 |
| forced crossing | 154 | 1,000,000 | 1.54e-4 | [1.31e-4, 1.80e-4] | 1.36e-4 |
| mirrored crossing | 147 | 1,000,000 | 1.47e-4 | [1.24e-4, 1.73e-4] | 1.32e-4 |

五组 CI 大量重叠。forced-minus-mirrored paired differences 在四个 blocks 中为 `+1.2e-5, +2.8e-5, -0.4e-5, -0.8e-5`，方向不一致，不能支持手性偏好。相对于 random reference，只有 6/16 对同时满足 `rho/N_c/alpha/theta_G/R_g` tolerance；其余 10 对保留在表中但标记 `match_pass=false`。因此本 pilot 的科学结论只限于：rate scale 可测、controls 和 contract 可用，尚不能把 family 间 raw rate 差异解释为独立 geometry effect。

同 seed cadence audit 使用 `passage_every=5` 重跑 forced/mirrored block 0。forced ratio 为 `1.000`，mirrored 为 `1.118`；两组均保持相同 seed、base geometry、gate 和 partner。该结果诊断 detector cadence aliasing，不是 geometry effect。

## Smoke、resume 与 provenance

- `smoke-v2`：12/12 通过；48 feature rows、24 hazard rows、6 raw passages、topo-off 为 0。
- `resume-smoke-v2`：在 step 50,000 checkpoint/restart/sidecar hashes 一致时终止 worker，再从该 checkpoint 完成到 step 150,000；2 trajectory parts、无重复 exposure、27 raw events，artifact audit 通过。
- `pilot-v1`：27/27 通过；675 feature rows、54 hazard rows、807 raw passages（含 controls/sensitivity），topo-off 为 0。
- `cadence-paired-v1`：2/2 通过；同 seed cadence invariants 全通过。

每个 run 保存 canonical resolved config hash、geometry/overlay hashes、`spec.json`、checkpoint sidecar、part logs、Python/platform、git commit 与 dirty-status snapshot。失败的 `smoke-v1`、`constraint-smoke-v1` 和 `resume-smoke-v1` 保留为 fail-closed 调试证据，不作为科学结果，也未覆盖或删除。

## 05b real-data gate

2026-08-23 23:09 的最后一次实盘审计仍为 `blocked`：步骤 10 的 `04-coupled-pilot/outfile/` 不存在；现有 9 个 Phase 1 polymer-only 与 4 个 Phase 2 motor-only archives，0 个同-run coupled candidate，且跨 phase config hashes 不同。reader 只接受同一 immutable run，要求：

1. polymer/LEF HDF5、motor events、resolved config、metadata、manifest 和 lineage 同 run；
2. config SHA256 全一致，manifest size/hash 全通过；
3. `md_block` strictly increasing，events 可 replay，resume duplicates 必须 identical；
4. frame 只 exact/causal join 到已提交 LEF state，不 nearest-neighbor、不跨目录；
5. `production_gate_evaluated=true` 且通过；未锚定物理时间时只用 simulation block。

当前 gate report 为 [`05b-gate-report.json`](05b-gate-report.json)。

## 复现命令

```bash
source ../tools/common.sh

"${ANALYSIS_PY}" -m unittest discover -s tests -v
"${LAMMPS_PY}" script/run_05a.py infile/05a_pilot.yaml --validate-only
"${LAMMPS_PY}" script/run_05a.py infile/05a_pilot.yaml --dry-run
"${LAMMPS_PY}" script/run_05a.py infile/05a_pilot.yaml --batch pilot-v1 --jobs 8 --resume

"${ANALYSIS_PY}" analysis/extract_05a.py pilot-v1
"${ANALYSIS_PY}" analysis/matched_controls.py pilot-v1
"${ANALYSIS_PY}" analysis/check_artifacts.py pilot-v1
"${ANALYSIS_PY}" analysis/cadence_compare.py pilot-v1 cadence-paired-v1
"${ANALYSIS_PY}" analysis/extract_05b.py
"${ANALYSIS_PY}" analysis/check_markdown_links.py
```

## 状态与交接

| 项目 | 状态 |
|---|---|
| 05 plan、portable config、five-family builder/driver | completed |
| tests、dry-run、smoke、resume/replay、bounded pilot | completed |
| 05a feature/hazard/matched-control analysis | completed；causal effect inference 未通过 common-support gate |
| 05b schema、reader、adapter、synthetic tests | completed |
| 05b real-data extraction | blocked by step 10 coupled-data gate |
| global knot outcome / `k_knot(v_LE)` | not started by design；属于 08 显式 topology 层 |

08 可消费的唯一 frozen interface 是 `topolock.conformation_features/v1` 的 `features_v1.tsv`、`hazard_v1.tsv`、contract JSON 和 provenance。它是 local passage evidence，不是 global knot kernel。

**下一步唯一优先任务：**持续检查步骤 10；一旦出现满足上述同-run gate 的 coupled archive，立即用 frozen reader 执行 05b real extraction，并在任何 08 拟合前做 05a/05b common-support audit。
