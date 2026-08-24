# 06-exp4-mutants —— 实验 4 · 四组机制性因子组合

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> **新版依赖**：[`04-exp2-ctd/`](../04-exp2-ctd/) +
> [`10-open-chain-condensin-II/`](../10-open-chain-condensin-II/) +
> [`05-exp3-conformation/`](../05-exp3-conformation/) +
> [`08-analysis/`](../08-analysis/) → **`06`** → [`09-result/`](../09-result/)

**状态（2026-08-23）：工程骨架已完成，production 未授权且 upstream gates 未满足。**
本步骤不再用球形 confinement 或软核参数去“拟态”突变体，而是把 motor、strand passage
与 CTD bridge 三个机制因子分别开关。四组共享同一 substrate、观测窗、力学条件和分析接口，
任何差异都必须能追溯到明确的生物机制开关。本目录当前只做 schema validation、synthetic
fixtures、deterministic expansion 和 dry-run；没有 simulation runner，也没有科学结果。

## 工程骨架

- [`plan.md`](plan.md) 是范围、contract、fail-closed gate 与 handoff 的完整规格；
- [`infile/base.yaml`](infile/base.yaml) 和 [`infile/conditions/`](infile/conditions/) 固定共享配置与
  四组 factor tuple；force、release、upstream contract 各有独立 versioned schema；
- [`script/skeleton.py`](script/skeleton.py) 严格校验配置和 upstream version/gate/hash/lineage，生成
  可重复 seed、matrix 与 provenance manifest；它不 import 或运行 LAMMPS/OpenMM/polychrom；
- [`tests/`](tests/) 覆盖 factor switches、invalid combinations、constant-force、matched release、
  missing/version-mismatched upstream、topology unavailable、seed determinism 和 manifest tamper；
- [`analysis/endpoint_schema.yaml`](analysis/endpoint_schema.yaml) 与
  [`analysis/report_skeleton.md`](analysis/report_skeleton.md) 分开 geometry、passage 和 topology；
  未通过 open-chain closure gate 时 topology 只能写 `unavailable` 和 null values。

Synthetic fixtures 必须显式传 `--allow-synthetic`；它们永久标记
`production_eligible=false`，即使结构和三闭合 gate 全部通过也不能授权 production。

## 因子定义

| 因子 | active 状态 | off / mutant 状态 | 来源 |
|---|---|---|---|
| condensin motor | active extrusion，保留 mode/velocity/processivity | frozen 或 zero-speed，保留 passive clamp 语义 | 10 |
| TopoII passage | symmetric-rule local hazard + 显式 passage | passage off；允许保留结合/定位但不得改变全局拓扑 | 03/05/08 |
| CTD bridge | 04 已测试并报告的 bridge number/strength 与 `ctd_k_off` 范围 | 主矩阵固定 `bridge off`、`ctd_k_off=null` | 04 |

ΔCTD 的 short-residence/weak-bridge 只允许作为独立标注的 residual-function sensitivity，
不得替代主臂、不得与四组 primary comparison 混合。

`topo_rate` 是 topo 段重定位/尝试相关参数，**不是 CTD bridge residence time**。ΔCTD 的
驻留变化必须由 `ctd_k_off` 表示；桥联能力由 bridge strength/number（或显式粒子线的对应
浓度/吸引参数）表示，禁止再用 `topo_rate` 代替。

## 四组机制矩阵

| 实验组 | condensin extrusion | TopoII passage | CTD bridge | 预期用途 |
|---|---|---|---|---|
| **WT + WT** | active | on | on | 完整协同基准：active extrusion + passage + CTD |
| **WT + catalytic-dead** | active | **off** | on | 保留压实/桥联、切断拓扑改变，检验“能凝聚 ≠ 能锁” |
| **WT + ΔCTD** | active | on | **off**；若做残余功能敏感性则用 short residence/weak bridge | 检验 CTD 对局部富集、维持和锁定概率的贡献 |
| **EQ + WT** | **frozen / zero-speed** | on | on | 保留 passive clamp、TopoII 与 CTD，单独拿掉主动 extrusion |

表中第一个名称指 condensin，第二个名称指 TopoIIα。`EQ + WT` 不能再写成“更大的
`sphere_radius`”：EQ 的机制定义是 ATP-hydrolysis-deficient motor，因此主实现必须是
frozen/zero-speed motor；lump 变小应作为模型输出或失败信号，而不是预先按进参数。

## `sphere_radius` 的降级地位

`sphere_radius` 只保留为 **legacy Level-1 proxy control**，用途限于：

- 与 03 的 closed-ring confinement 结果做回归或尺度对照；
- 检查机制模型是否只是在重演“人为调密度”；
- 做 sensitivity control，不能给四组命名、不能进入主结论。

任何主图或结论表都必须优先展示真实机制开关及由此涌现的 `rho(t)`、loop geometry 和
topology；不得通过为 WT/EQ/ΔCTD 分别挑选 `sphere_radius` 来获得目标排序。

## 输入与运行顺序

1. 04 已完成的 CTD 两条模型线提供 WT bridge 与 ΔCTD bridge-off/short-residence 参数范围；
2. 10 通过 phase gate 后提供 active 与 frozen/zero-speed extrusion trajectories；
3. 05 把这些轨迹转换为 `rho(t), N_c(t), alpha(t), theta_G(t)` 和 loop/slip-link geometry；
4. 08 计算 local passage hazard，执行 passage，并维护全局 topology；
5. 06 只组装四个预注册条件、运行匹配副本并比较终点，不在组间重新拟合参数。

当前 04 **已完成**。截至 2026-08-23 22:49+08:00 的最终只读审计，10 只有 CPU/software
sub-gate 有归档级 pass；3×2000-block WLC diagnostics 虽为 0 detected crossing/0 bond-limit
violation，relaxation audit 仍是 `selected_tau_blocks=null`、`production_gate_evaluated=false`。
Real-device CUDA、Phase 1 calibration/no-crossing、同一 protocol 的 active/frozen trajectories、
非零 constant-force coverage 和 Phase 3 coupled pilot 均未通过。05 已有 bounded 05a
smoke/resume，05b 仍 blocked；08 仍是 versioned validators 与 synthetic replay。相应接口冻结前，
06 不进入生产模拟。

步骤 10 的直接实验锚点是 **human condensin II**，而这里的 WT/EQ 对照用于解释论文中的
condensin I。跨 species/complex 的 motor 参数转移必须保留 uncertainty 与来源标签，不能把
human CII calibration 静默写成 condensin I 的已知参数。

## 输出

每组至少报告三类彼此分开的终点：

- geometry/compaction：`rho(t)`、`R_g`、loop size、arm intake、`N_c(t)`、CTD contacts、释放后弛豫；
- passage：event stream 与 passage count，可在 topology closure 不可用时独立报告；
- topology/locking：global topology trajectory、durable endpoint、去蛋白后残留。

同时保留 motor work、passage state、bridge state 和所有 config/seed provenance，使任一表型能回溯到
extrusion、passage 或 CTD，而不是回溯到一个含混的“压实参数”。

## 两条 prospective validation

- **constant-force**：在四组机制矩阵的代表条件上扫描恒力，预测 force 增大时 loop feeding、
  local hazard 与 durable locking 如何变化。endpoint tether geometry 和 curtain field 另作 nuisance
  controls，不能用固定端点距离冒充恒力。
- **protease/removal**：从同一 pre-release state 分叉 retain/remove/binding-off 条件，关闭后续 active
  extrusion 与 passage，并比较几何解聚和全局 topology 残留。只有 topology tracker 与 open-chain
  closure gate 合格后，才能把残留写成 topological locking prediction。

## 验收

1. 四组除机制开关外使用相同 substrate、force protocol、观测窗、replica policy 与分析版本。
2. WT+catalytic-dead 必须实现为 passage off，并验证几何响应仍可存在、全局 topology 不改变。
3. WT+ΔCTD 主臂必须是 `bridge off`、`ctd_k_off=null`；short-residence/weak-bridge 仅作
   residual-function sensitivity，且配置中不得以 `topo_rate` 代替。
4. EQ+WT 必须是 frozen/zero-speed motor；不能用预设低密度替代 motor-dead 机制。
5. 主分析给出四组的 geometry × topology 二维结论，而不只给一个 `P_knot` 排名。
6. constant-force 和 protease/removal protocol 使用匹配起点；固定端点距离不算恒力预测。
7. 若排序不符合实验，按 motor、passage、CTD 三因子定位残差，不通过调整 legacy
   `sphere_radius` 把排序“修”出来。

## 依赖状态

| 依赖 | 状态 |
|---|---|
| 04 CTD response 与参数边界 | ✅ **已完成** |
| 10 active/frozen extrusion | 🚧 CPU/software pass；WLC convergence insufficient；Phase 0/1/3、matched trajectories、nonzero force 与 contract 缺失 |
| 05 static/dynamic geometry features | 🚧 bounded 05a smoke/resume 已有；05b blocked，真实 feature contract 缺失 |
| 08 local hazard + global topology integration | 🚧 validators/synthetic replay 已有；真实 event/topology/closure contract 缺失 |

## Dry-run 与验证

从仓库根目录运行；这些命令只读取配置或生成 planning records，不启动 MD：

```bash
source tools/common.sh
"${ANALYSIS_PY}" -m unittest discover -s 06-exp4-mutants/tests -p 'test_*.py' -v

# 当前真实 upstream contract 缺失：打印 gate report；加此 flag 时预期 exit 2
"${ANALYSIS_PY}" 06-exp4-mutants/script/validate_schema.py --require-production-ready

# 默认 fail-closed 路径：使用一个尚不存在的新 output tag
"${ANALYSIS_PY}" 06-exp4-mutants/script/dry_run.py \
  --output outfile/dry-run-local-missing-001

# 正向 plumbing 测试：synthetic contract 仍不能授权 production
"${ANALYSIS_PY}" 06-exp4-mutants/script/dry_run.py \
  --output outfile/dry-run-local-synthetic-001 \
  --contracts-dir tests/fixtures/upstream_ready \
  --allow-synthetic

"${ANALYSIS_PY}" 06-exp4-mutants/script/verify_manifest.py \
  outfile/dry-run-local-synthetic-001
"${ANALYSIS_PY}" 06-exp4-mutants/analysis/validate_endpoints.py \
  06-exp4-mutants/tests/fixtures/endpoint_topology_unavailable.jsonl --schema-only
bash tools/check_portability.sh
git diff --check -- 06-exp4-mutants
```

输出目录必须是 `06-exp4-mutants/outfile/` 下尚不存在的新子目录；任何 pre-existing target
都会被拒绝，避免
静默覆盖。已验收的当前 artifacts 是
`outfile/dry-run-missing-upstream-v1/` 和 `outfile/dry-run-synthetic-v1/`；`outfile/` 受
`.gitignore` 管理，fresh checkout 需按上面的命令重建。两者均为 176 条 planning records、
`runs_md=false`、`production_authorized=false`，manifest 校验通过。

当前回归基线为 **77 tests passed**。Manifest 不只重算 file SHA-256：还会重建 plan、核对
matrix、resolved config、source snapshot、git provenance、job counts 和 gate/endpoint cross-reference。
Synthetic/override contract 永远是 test-only；每个 upstream envelope 还必须与唯一的
`contract_attestation` artifact 在 model、schema、gate、shared-invariant hash、force-protocol
hash/coverage 和 10→05→08 lineage 上一致。
任何 canonical gate 只要宣称 geometry、passage 或 topology 中任一 block available，manifest
verification 都会重新读取 live canonical contracts 并要求 exact report match。

两轮独立 review 与 remediation recheck 已完成：science reviewer 最终无 P0/P1/P2；engineering
reviewer 最终无 P0/P1，并批准 skeleton 完成。其 4 个 deferred P2（malformed artifact path 的
CLI error 包装、重复 list diagnostics、topology frame 单调性、future complete-plan endpoint audit）
不改变当前 fail-closed 判定，也不授权 production；应在接入真实 producer contracts 前处理。

## 未满足 gate 与 handoff

| Gate | 当前状态 | 06 需要的 contract |
|---|---|---|
| 10 trajectory | ❌ 缺失 | versioned active + frozen/zero-speed constant-force trajectory；Phase 0/1/3 与 no-crossing gates |
| 05 feature | ❌ 缺失 | versioned geometry feature table、time alignment、domain mask、active/frozen coverage |
| 08 passage/topology | ❌ 缺失 | symmetric hazard、explicit event stream、global topology state 与 provenance |
| open-chain topology | ❌ 未验收 | direct bridging、stochastic infinity、minimally interfering 三闭合一致性 gate |
| matched release parents | ❌ 未解析 | 每个 condition/replica 的 checkpoint/fork time 与 coordinate/motor/CTD/passage/topology/RNG state hashes |
| production authorization | ❌ 未授权 | 上述 gates 通过后仍需独立授权与资源/样本量计划 |

Endpoint provenance 对缺失 contract 必须写 `null`，不得伪造 placeholder hash；matched-release
还必须携带 checkpoint、fork time、coordinate/motor/CTD/passage/topology/RNG 的完整 parent
contract，并在同一 parent 的所有 branch 间逐字段一致。Geometry、passage 与 topology
availability 分别记录；topology endpoint 当前是
`unavailable`，不能写成 0、`false`、`nan` 或 proxy。下一步唯一
优先任务是先让 10 完成并冻结 Phase 1 sampling/no-crossing 与 real-device gate，再生成同 run、
同 config、matched active/frozen、包含 nonzero constant-force 的 Phase 3 bundle 和 canonical
stage10 contract；在此之前不要添加 06 production runner，也不要按预期排序调参。
