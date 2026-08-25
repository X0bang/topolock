# 08-analysis —— dynamic extrusion × local response × global topology integration layer

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **主数据流**：[`10`](../10-open-chain-condensin-II/) dynamic extrusion →
> [`05`](../05-exp3-conformation/) geometry features；[`03`](../03-H1-density/) local density response +
> [`04`](../04-exp2-ctd/) CTD response → **`08` local passage hazard + explicit global topology** →
> [`06`](../06-exp4-mutants/) / [`09`](../09-result/)。

**状态：integration framework v1 已实现；仅 synthetic contract/replay 验证，尚无 real integrated
scientific result。** 这里不是另一个 LAMMPS stage。10 最后文档化的 clean baseline 是
`207 passed + 30 subtests`（2026-08-23）；当前 dirty tree 未按该计数重验，不能把旧基线当成最新结果。
Phase 0 `r5` 的 CPU/software sub-gates 通过，但完整 gate 因无 visible CUDA device 仍失败。Phase 1
三个 WLC convergence replicas 共 6000 blocks，0 crossing、0 bond-limit violation，但慢模时标和副本
间不收敛，`selected_tau_blocks=null`；paired 10/5 fs pilot 只证明数值稳定，尚未通过 timestep-halving
gate；Phase 3 仍只有 planning dry-run。2026-08-24 新增的 fixed-end Metropolis crankshaft sampler、
numerical-safety/convergence audit source/tests 与 200 ps/500k audits 正在开发。最新 numerical-stress
audit 自报 pass，但 `no_crossing_300_tau_gate_evaluated=false` / `coupled_readiness=false`；500k r2
shape audit 的 `mean_adjacent_tangent_dot` 仍失败（Rhat 1.521、bulk ESS 9.307、tail ESS 32.16），同样
`coupled_readiness=false`。四个更长的 `3p5m` shape 目录只有 config/protocol/source snapshot，没有
summary、manifest 或 checkpoint；当前也没有对应运行进程，不能算完成 evidence。它们尚未被 10 的正式
gate/admission archive 接纳。没有同一 run/config 的 coupled
polymer+motor+local-feature bundle，因此 real admission 正确地 fail closed。

## 已实现接口

| 路径 | 接口 |
|---|---|
| [`schema/`](schema/) | feature、hazard、passage/timing event、provenance、topology、closure gate/evidence、stage-10 admission/time mapping 与 Phase-1 raw/convergence evidence，共 12 个 JSON Schema v1 |
| [`contracts.py`](script/topolock_integration/contracts.py) | 跨字段语义、units/category、CTD/force 互斥验证 |
| [`alignment.py`](script/topolock_integration/alignment.py) | explicit motor/CTD effective-block 对齐；resume overlap/gap/config/lineage 硬拒绝 |
| [`provenance.py`](script/topolock_integration/provenance.py) | typed roles、source tree、safe path、resume checkpoint/RNG SHA-256 验证 |
| [`hazard.py`](script/topolock_integration/hazard.py) | local `nu_pass`、parameter+feature uncertainty、marginal+joint OOD；cross-engine 默认拒绝 |
| [`integration.py`](script/topolock_integration/integration.py) | sealed trust、CTD state machine、counter RNG、source-bound execution receipt/event；real fit 默认拒绝 |
| [`topology.py`](script/topolock_integration/topology.py) | ring observer、live-provenance/source/state-bound three-closure gate、unavailable open-chain path |
| [`level1.py`](script/topolock_integration/level1.py) | 03/04 reference-only loaders 与 recorded ring replay hook |
| [`time_mapping.py`](script/topolock_integration/time_mapping.py) | nominal integrator-time contract；self-reported kinetic mapping 无条件拒绝 |
| [`openchain.py`](script/topolock_integration/openchain.py) | 10 config/polymer/HDF5/event/provenance/raw evidence audit、exact motor replay 与 external-trust admission |

所有 schema 使用独立 namespace；10 的 config schema v2 与 HDF5/event/metadata schema v1 不会被
误当成同一个版本。real motor event 必须显式提供 `event_effective_md_block`，不能由 `event_id` 或
update cadence 推测，因为 coupled protocol 可能包含 pre-equilibration/ramp offset。

## 唯一允许的数据链

```text
10 dynamic extrusion trajectory
    │
    ├── rho(t), N_c(t), alpha(t), theta_G(t)
    └── loop / slip-link geometry, motor state, force condition
                    │
                    ▼
03 density response + 05 static/dynamic geometry response + 04 CTD response
                    │
                    ▼
local passage hazard nu_pass(t)
                    │
                    ▼
explicit passage event/execution
                    │
                    ▼
explicit global topology tracking
                    │
                    ▼
durable topology, release/protease predictions, mutant comparison
```

`rho(t)` 是局部密度，`N_c(t)` 是 topo-competent contacts，`alpha(t)` 是 crossing angle，
`theta_G(t)` 是局部弯折/geometry angle；loop/slip-link geometry 必须保留 contour identity、
anchor、arm intake 和 motor mode，不能压缩成单一 `v_LE`。

## 主接口：只拟合 local passage hazard

08 的 Level-1 response interface 是：

```text
nu_pass(t) = f_local[rho(t), N_c(t), alpha(t), theta_G(t),
                     loop/slip-link geometry(t), CTD state(t)]
```

- 03 约束 density/contact exposure 的基础响应；
- 05a 约束静态、受控 geometry response；
- 05b 把 10 的动态 motor 构象投影到同一 feature schema；
- 04 提供 CTD bridge 对 local enrichment、residence 与构象的修正；
- 08 负责 time alignment、uncertainty propagation 和 marginal/joint out-of-domain rejection；v1
  不做未声明的 interpolation。`timestep × steps_per_block` 只产生
  `nominal_integrator_time`，**不能**授权 LAMMPS→OpenMM rate conversion。跨 engine rate 还需独立
  role-bound raw kinetic calibration、独立 configs/seeds、可重算 uncertainty 与 provenance。v1 尚未实现
  该 admission path，因此 caller-supplied boolean/digest 即使格式正确也无条件拒绝。

`nu_pass` 只回答“何时、何处尝试 passage”，不回答这次 passage 会造结还是解结。

## 明确禁止的捷径

### 禁止 `k_knot(v_LE)`

不得把 extrusion velocity 直接映射成 knotting rate，也不得写成：

```text
k_knot(v_LE) = nu_pass(v_LE) * P_create(v_LE)
```

相同 `v_LE` 可对应完全不同的密度、接触、弯折、loop geometry 与已有全局拓扑状态；直接映射会
把 motor dynamics、local passage exposure 和 global topology consequence 混成一个不可迁移参数。

### `P_create` 只作 validation/reference

03/04 的 `P_create`、`P_remove`、`B_topo` 与 rate 曲线可用于：

- 回放 Level-1 closed-ring 条件时的 regression；
- 检查显式 global tracker 的统计结果是否落在参考范围；
- 报告 symmetric-rule baseline 与 uncertainty。

它们**不能**作为运行时 transition probability lookup，不能替代 passage 后的全局 topology
更新，也不能被包装进交付给动态模型的 kernel。

## 显式 global topology tracking

每个候选 passage 必须记录发生前的全局状态、局部几何、执行操作和发生后的全局状态。执行器必须
返回 whole-chain state transition、覆盖 contour/operation/source/provenance 的 typed receipt；no-op
或 self-asserted transition 被拒绝。拓扑后果由完整 polymer state 重新判定或由经过验证的
topology-preserving/event update 维护；不能由局部特征猜测。

最小 event record（feature snapshot 与 model artifact 均有 immutable digest）：

```text
time basis, chain/contour identity, motor_state, ctd_state,
rho, N_c, alpha, theta_G, loop_geometry,
nu_pass + CI, counter RNG, executed operation, topology_before/after, provenance
```

closed ring 可继续使用既有双实现交叉验证与 KymoKnot bottom-up localization。open chain 则必须先
解决 closure uncertainty。

## open-chain topology gate

开链 topology 至少需要三种 closure methods 交叉验证：

1. direct bridging closure；
2. stochastic closure ensemble；
3. minimally interfering closure。

三种方法必须报告一致率、歧义帧比例、closure sensitivity 和对最终终点的影响。当前 KymoKnot CLI
只暴露一种可用 closure，步骤 10 的 v0 也只有 extrusion/crossing-artifact 目标，因此：

> **当前 open-chain v0 不作 topology claim。** 在三 closure、topology-preserving baseline 与
> explicit passage execution 全部过 gate 前，只能报告 loop/extrusion/geometry observables 和
> candidate passage hazard，不能报告 knot probability、knot type 或 protease-resistant topology。

## 集成产物

08 应输出四类 versioned artifacts：

| 产物 | 内容 | 消费方 |
|---|---|---|
| feature contract | 10/05 的 time-aligned `rho,N_c,alpha,theta_G,loop geometry` | response fitting |
| local hazard model | `nu_pass(t)`、uncertainty、domain mask、版本 | explicit passage engine |
| topology event stream | passage before/after global state 与 closure audit | 06、09 |
| validation report | Level-1 replay、held-out trajectories、force/protease protocols | 07 gate、09 |

所有模型必须区分 calibration 与 held-out validation；不得用同一批轨迹既拟合 local hazard 又宣称
动态集成预测成功。

## Synthetic dry-run 与测试

[`tests/fixtures/`](tests/fixtures/) 中的数据全部标记为 `data_class=synthetic`；hazard coefficients
只用于 exercise API，不是拟合结果。dry-run 使用仓内 bundled Level-1 小表，默认不依赖真实上游；
`P_create`、`P_remove`、`B_topo` 的返回对象都写明 `runtime_transition_allowed=false`。输出同时含
manifest、运行时代码/schema 与独立 verifier；复制 bundle 后可用 isolated Python 在不 import
repository 的条件下复核。为避免跨 Python libm/float 差异伪装成 bitwise reproducibility，bundle
明确锁定生成时 Python major.minor；不产生科学图或结论。

从仓库根目录运行：

```bash
source tools/common.sh
"${ANALYSIS_PY}" -m unittest discover -s 08-analysis/tests -v
TOPOLOCK_RUN_REAL_LEVEL1=1 "${ANALYSIS_PY}" 08-analysis/tests/test_level1.py -v
"${ANALYSIS_PY}" 08-analysis/script/validate_schemas.py
dry_dir="$(mktemp -d /tmp/topolock-08.XXXXXX)"
"${ANALYSIS_PY}" 08-analysis/script/dry_run.py --out "${dry_dir}/run"
"${ANALYSIS_PY}" -I -B "${dry_dir}/run/verify_dry_run_bundle.py"
bash tools/check_portability.sh
git diff --check -- 08-analysis
```

当前基线：**150 tests total：149 passed，1 个 real Level-1 optional test 默认 skip**；启用后 real 03 ring replay
为 **13/13 passed**。12 个 schema、4 条 fixture feature、4 条 generated event 与 resolved refs 通过；
synthetic uninterrupted/segmented seeded
replay 一致。summary 明确写
`scientific_result=false`、`real_data.admitted=false`、`topology.status=unavailable`。

## 上游接入 contract

- **10**：必须输出同一 coupled run/config 的 resolved + canonical semantic config、source manifest、
  versioned polymer contract、polymer/LEF HDF5、local features、motor events、event timing、metadata、
  `provenance.json`、manifest、typed Phase 0/1/3/time-mapping evidence 与 admission-gates；Phase 1
  还必须提供独立 C0 config、source snapshot、每 replica seed/raw diagnostics、convergence windows
  与可重算 summary；Phase 0 raw device receipt 和 Phase 3 每 block receipt/CCD/bond diagnostics 也必须
  可独立重算。所有 typed
  artifact roles、byte digests、run/config/source/chain identity 必须闭合。Phase 0/1/3、`>=300 tau_R`
  no-crossing、CCD cadence/sensitivity、activation safety 和 nominal integrator-time contract 全通过；
  若跨 engine 消费 hazard rate，另需 independent kinetic mapping。actual 17-column motor stream 必须按
  Stage 10 state machine 精确 replay，且 HDF5 必须包含末端 interval boundary。motor-only 与
  polymer-only archive 禁止拼接。Phase 1 的 stationarity/slow-mode gate 还必须通过跨 replica mean
  agreement。`contract_valid` 不等于 `admissible`：最终 admission 还必须绑定由 integration consumer
  提供的 external trust-policy digest、不可公开构造的 issuance seal 与未变化的 disk bytes；当前 10
  archives 均因缺失 gate/artifact 正确地被拒绝。passage RNG seed 归属于 integration executor
  provenance，不得注入 10 的已 admission provenance。
- **05**：按 feature v1 导出 `rho,N_c,alpha,theta_G`、candidate contour pair、loop geometry、
  uncertainty 与 calibration/held-out role；不得用 global `phi` 冒充 production local density。
- **06**：只消费冻结的 model/event/provenance artifacts；active/frozen、catalytic-dead、ΔCTD、
  constant-force 与 protein-removal 都保留 held-out 分组。ΔCTD 是 CTD off，不是 passage off。

## 验收

1. 10 motor event、05 feature window、04 CTD state 与 passage event 在同一时间轴上可重放。
2. `nu_pass` 对训练域外输入显式拒绝或标记，不静默外推。
3. Level-1 closed-ring replay 能复现 03/04 的参考统计，但运行时不读取 `P_create` 决定后果。
4. passage-off control 的全局 topology 严格不变；passage-on 的每个 topology change 可追溯到显式事件。
5. open-chain 三 closure gate 未通过时，所有 topology 字段标为 unavailable，不生成结论图。
6. constant-force 使用真实 force protocol；固定 endpoint separation 与 curtain field 另列 nuisance controls。
7. protease/removal prediction 从同一 pre-release state 分叉，关闭/移除 motor、TopoII/CTD 后继续显式追踪，
   区分几何释放与拓扑残留。

## 仍缺失的 gates

- 10 Phase 0 real-device CUDA、Phase 1 convergence/`>=300 tau_R` no-crossing 与 Phase 3 coupled pilot；
- LAMMPS→OpenMM local-hazard rate 的 independent kinetic calibration；
- 可从 whole-chain passage receipts/targets 确定性重建的 real hazard fitter 或独立 fit attestation；
- 05 real multivariate local feature output；
- explicit passage execution 对真实 whole-chain state 的实现与验证；
- direct bridging、stochastic infinity、minimally interfering 三 closure；
- topology-preserving open-chain baseline。

在最后三项全部通过前，open-chain topology record 只有 `status=unavailable`；不得输出 knot
probability/type 或 protease-resistant topology。crossing detector 的零事件也不能升级为 knot claim。

## 目录角色

08 不运行独立 replica，也不加入 `paths.STAGE_DIRS`。建议产物仍分为：

```text
08-analysis/
├── script/     feature alignment、hazard fitting、event integration、validation
└── outfile/    versioned contracts、模型、事件表与跨步骤报告（大文件不入 git）
```

步骤自己的原始轨迹与局部分析留在各自 `outfile/`；09 只接收 08 冻结、可追溯的结果。

## 下一步唯一优先任务

先在 10 完成四个独立、更长的 fixed-bond shape-sampler replicas，解决
`mean_adjacent_tangent_dot` 的 Rhat/ESS 并产出 immutable manifests；该 shape gate 通过前不得进入
staged FENE 或 Phase 3。随后才推进 cadence/timestep、`>=300 tau_R` Phase 1 no-crossing gate，并生成
同一 `config_sha256`、带
`event_effective_md_block` 的 Phase 3 coupled output。只有此后才实现 10→05→08 real adapter；
现在继续拟合或生成科学图都会越过 upstream gate。
