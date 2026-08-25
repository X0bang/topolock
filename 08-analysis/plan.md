# 08 integration framework plan

<!-- mandatory-reading:start -->
## Mandatory reading

任何 agent 在 planning、editing、running、reviewing 或 reporting 前，必须完整阅读：

1. [`../README.md`](../README.md)
2. [`../AGENTS.md`](../AGENTS.md)
3. [`../CLAUDE.md`](../CLAUDE.md)
4. [`../TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md)
5. [`../目录与命名约定.md`](../目录与命名约定.md)
6. [`../docs/07-与设计文档的出入.md`](../docs/07-与设计文档的出入.md)
7. [`../docs/08-下一步.md`](../docs/08-下一步.md)
8. 本目录 [`README.md`](README.md)
9. 03、04、05、06、07 的 README/plan/正式结果接口
10. 10 的 README、plan、AGENTS、schema、source 与实际 outputs

不得恢复旧 conversation 代替阅读；reviewer 也受此约束。
<!-- mandatory-reading:end -->

## Scope and scientific invariant

08 只实现 integration contract、验证和 replay，不运行大型 MD，也不把 synthetic fixture 当作科学结果。唯一允许的数据链是：

```text
10 dynamic extrusion
  -> rho(t), N_c(t), alpha(t), theta_G(t), loop geometry, motor state
  -> 03/05 local response + 04 CTD state
  -> local nu_pass(t)
  -> explicit passage execution
  -> explicit global topology update
```

禁止 `k_knot(v_LE)`、motor speed 直连 knotting、运行时读取 `P_create`、由 local geometry 猜 global topology。`P_create`、`P_remove`、`B_topo` 仅是 Level-1 reference。

## Deliverables and gates

- [x] 12 个 versioned JSON Schemas、resolved `$ref` 与 Python semantic validators
- [x] verified provenance roots、typed roles、source tree、safe paths 与 resume checkpoint/RNG continuity
- [x] motor/CTD effective-block alignment；real input 禁止由 `event_id` 猜时间
- [x] local `nu_pass`、parameter+feature uncertainty、marginal+joint domain mask、strict OOD rejection
- [x] nominal time contract；kinetic admission 保留为缺失 gate，self-reported evidence 无条件拒绝
- [x] immutable feature/model/trust binding、typed passage execution receipt 与 counter-based replay
- [x] ring tracker 与 source/state-bound、fail-closed open-chain topology interfaces
- [x] Level-1 recorded-ring hook；`P_create/P_remove/B_topo` 强制 reference-only
- [x] self-contained synthetic fixtures、150 tests total、schema check 与 isolated manifest verifier
- [ ] real coupled adapter：等待 10 同一 run/config 的 polymer+motor+feature artifacts
- [ ] open-chain topology：等待三 closure、topology-preserving baseline 与 explicit passage gate

## Upstream status (2026-08-24 audit)

03 与 04 只作为 frozen Level-1 regression/reference。05/06 尚无生产数据。10 最后文档化的 clean
baseline 为 `207 passed + 30 subtests`（2026-08-23），当前 dirty tree 未按该计数重验；Phase 0 `r5`
的 CPU/software archive 通过，完整 gate 因无 visible CUDA
device 失败。WLC initializer 之后已有 3 个 2000-block convergence replicas（合计 6000 blocks，
0 crossing、0 bond violation），但慢模和副本间不收敛，`selected_tau_blocks=null`。Phase 1
production/no-crossing 与 Phase 3 coupled pilot 均未通过；paired 10/5 fs pilot 尚未通过正式
timestep-halving gate。2026-08-24 新增 fixed-end Metropolis crankshaft equilibrium sampler、
numerical-safety/convergence audit source/tests、200 ps/500k audits 和 burn-in configs。最新
numerical-stress audit 虽自报 pass，但 300 tau 未评估且 coupled-readiness=false；500k r2 的
mean-adjacent-tangent observable 仍失败 Rhat/ESS gate，coupled-readiness=false。四个更长的
`3p5m` shape 目录尚无 summary/manifest/checkpoint 且无对应运行进程，不能算完成 evidence。均未产生
被正式 gate/admission archive 接纳的 scientific evidence。motor-only 与
polymer-only archive 禁止拼接。

## Verification record

在交付前重跑并把最终计数写回此处：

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

当前记录：`150 tests total (149 passed, 1 optional real replay skipped)`；optional real 03 ring replay 启用后 `13/13 OK`；
12 schemas、4 features、4 generated events、resolved refs 和 provenance hashes 通过。dry-run 固定 seed
得到 4 candidates/1 explicit passage，
uninterrupted 与 segmented replay 一致；所有产物标记 `synthetic` / `scientific_result=false`，
open-chain topology 为 `unavailable`。真实数据路径默认 fail closed。

## Review record

首轮独立 scientific-interface 与 schema/reproducibility review 共发现 8 个 P0 和多项 P1；第二轮
定向 review 又发现 nominal integrator time 被误当 kinetic mapping、self-attested Stage-10 gate、
no-op executor、closure observer/source、Phase-1/3 raw evidence 与 same-segment provenance 等 P0/P1。
又发现 attestation 可构造、kinetic mapping/real fit 可自报、closure/runtime executor 未绑定、CTD
residence jump、Phase-1 缺跨 replica convergence、executor/seed identity 与 dry-run runtime claim 等
P0/P1。已用 sealed/live-byte attestation、v1 unconditional rejection、gate-bound source identity、CTD
state machine、cross-replica gate 与 exact Python minor contract 修复。最终复审在交付前重跑；任何
剩余 P0/P1 必须修复后才可标记完成。后续 adversarial review 又检出 tracker mutable observer、
delete-then-reset source rebinding 与 direct-observe 未复验 live evidence；现已用 exact-class unbound
dispatch、不可删除 capability、由 frozen provenance role 每次派生 observer 及 whole-manifest live-byte
复验修复。第七轮独立 scientific 与 engineering 复审均确认无剩余 P0/P1/P2。

## Handoff priority

下一步唯一优先任务是：在 10 完成四个独立、更长的 fixed-bond shape-sampler replicas，解决
`mean_adjacent_tangent_dot` 的 Rhat/ESS 并产出 immutable manifests；该 shape gate 通过前不得进入
staged FENE 或 Phase 3。随后才推进 cadence/timestep、`>=300 tau_R` Phase 1 no-crossing、
real-device Phase 0 与 activation-safe Phase 3 coupled pilot。该 bundle 必须含 admission schema 要求的
同一 config/source/polymer/motor/feature/time artifacts；
之后 05 按 feature v1 导出局部几何与 uncertainty，08 才拟合/冻结 real hazard。06 只消费冻结的
model/event/provenance，保留 mutant、constant-force、deproteinization held-out split。
