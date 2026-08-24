# Stage 06 Comparison Report

> Status: template only. No production simulation or scientific conclusion is represented here.

## Frozen inputs

- Upstream model/version:
- Contract hashes for stages 10, 05, and 08:
- Config, plan, source-tree, and force-protocol hashes:
- Shared substrate, constant-force protocol, analysis window, persistence definition, and replica policy:
- Validation split and preregistration hash:

## Mechanism matrix

Report the four conditions in the fixed order `WT + WT`, `WT + catalytic-dead`, `WT + delta-CTD`, and `EQ + WT`. Show motor, passage, and CTD bridge states explicitly. Record any sensitivity arms separately from the primary matrix.

## Geometry and compaction

Report `rho(t)`, `R_g`, loop size, arm intake, `N_c(t)`, CTD contacts, extension, and release relaxation with replica-level uncertainty. Do not infer topology from compaction.

## Passage events

Report event-stream provenance and passage count independently of topology. An available passage block does not imply that an open-chain topology claim is available.

## Topology availability

Report the closure methods and disagreement audit. If the open-chain three-closure gate is unmet, write `status=unavailable` with `reason_code=open_chain_topology_gate_unmet`; do not insert zero, `false`, `nan`, or a proxy topology value.

## Constant-force validation

Show the preregistered pN grid and test the predicted decrease in loop intake, local compaction, and durable locking. Keep fixed endpoint distance and curtain field in nuisance-control panels.

## Matched release validation

Verify identical `parent_state_key`, checkpoint, coordinate, motor, CTD, passage, topology, and RNG-state hashes before comparing branches. Report `run_key` and `branch_id`; separate geometry relaxation from topology persistence and identify which branches prohibit new passage after the fork.

## Residuals and next gate

List held-out residuals without retuning condition-specific parameters. Stage 07 remains inactive unless the full mutant, force, and release validations leave a cross-replica systematic residual.
