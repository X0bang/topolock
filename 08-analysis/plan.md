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

- [x] 10 个 versioned JSON Schemas、resolved `$ref` 与 Python semantic validators
- [x] verified provenance roots、typed roles、source tree、safe paths 与 resume checkpoint/RNG continuity
- [x] motor/CTD effective-block alignment；real input 禁止由 `event_id` 猜时间
- [x] local `nu_pass`、parameter+feature uncertainty、domain mask、strict OOD rejection
- [x] provenance-bound LAMMPS/OpenMM physical-time conversion；无 mapping 时拒绝
- [x] immutable feature/model binding、explicit passage event 与 counter-based deterministic replay
- [x] ring tracker 与 evidence-backed/fail-closed open-chain topology interfaces
- [x] Level-1 recorded-ring hook；`P_create/P_remove/B_topo` 强制 reference-only
- [x] self-contained synthetic fixtures、89 unit tests、schema check 与 manifest-covered dry-run
- [ ] real coupled adapter：等待 10 同一 run/config 的 polymer+motor+feature artifacts
- [ ] open-chain topology：等待三 closure、topology-preserving baseline 与 explicit passage gate

## Upstream status (2026-08-23 audit)

03 与 04 只作为 frozen Level-1 regression/reference。05/06 尚无生产数据。10 当前为
`207 passed + 30 subtests`；Phase 0 `r5` 的 CPU/software archive 通过，完整 gate 因无 visible CUDA
device 失败。WLC initializer 之后已有 3 个 2000-block convergence replicas（合计 6000 blocks，
0 crossing、0 bond violation），但慢模和副本间不收敛，`selected_tau_blocks=null`。Phase 1
production/no-crossing 与 Phase 3 coupled pilot 均未通过；paired 10/5 fs pilot 尚未通过正式
timestep-halving gate。motor-only 与 polymer-only archive 禁止拼接。

## Verification record

在交付前重跑并把最终计数写回此处：

```bash
source tools/common.sh
"${ANALYSIS_PY}" -m unittest discover -s 08-analysis/tests -v
TOPOLOCK_RUN_REAL_LEVEL1=1 "${ANALYSIS_PY}" 08-analysis/tests/test_level1.py -v
"${ANALYSIS_PY}" 08-analysis/script/validate_schemas.py
dry_dir="$(mktemp -d /tmp/topolock-08.XXXXXX)"
"${ANALYSIS_PY}" 08-analysis/script/dry_run.py --out "${dry_dir}/run"
bash tools/check_portability.sh
git diff --check -- 08-analysis
```

当前记录：`89 tests OK (1 optional real replay skipped)`；optional real 03 ring replay 启用后 `13/13 OK`；
10 schemas、4 features、4 generated events、resolved refs 和 provenance hashes 通过。dry-run 固定 seed
得到 4 candidates/1 explicit passage，
uninterrupted 与 segmented replay 一致；所有产物标记 `synthetic` / `scientific_result=false`，
open-chain topology 为 `unavailable`。真实数据路径默认 fail closed。

## Review record

首轮独立 scientific-interface 与 schema/reproducibility review 共发现 8 个 P0 和多项 P1；已针对
stage-10 admission、data-class/provenance mixing、closure evidence、physical time、immutable event、
uncertainty、CTD/motor alignment、segmented replay、actual JSON Schema 与 self-contained dry-run 完成修复。
第二轮 review 在最终交付前重跑；任何剩余 P0/P1 必须修复后才可勾选完成。

## Handoff priority

下一步唯一优先任务是：在 10 完成 WLC slow-mode/replica convergence、cadence/timestep 与
`>=300 tau_R` Phase 1 no-crossing gate，再通过 real-device Phase 0 和 activation-safe Phase 3 coupled
pilot。该 bundle 必须含 admission schema 要求的同一 config/source/polymer/motor/feature/time artifacts；
之后 05 按 feature v1 导出局部几何与 uncertainty，08 才拟合/冻结 real hazard。06 只消费冻结的
model/event/provenance，保留 mutant、constant-force、deproteinization held-out split。
