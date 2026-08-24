# 06-exp4-mutants Engineering Plan

<!-- Mandatory reading -->
> **Mandatory reading — complete before planning, editing, running, reviewing, or reporting.**
> Read the five root documents in full: [project README](../README.md),
> [root AGENTS.md](../AGENTS.md), [CLAUDE.md](../CLAUDE.md),
> [TopoLock-Projecr-Plan.md](../TopoLock-Projecr-Plan.md), and
> [目录与命名约定.md](../目录与命名约定.md). Then read
> [docs/07-与设计文档的出入.md](../docs/07-与设计文档的出入.md),
> [docs/08-下一步.md](../docs/08-下一步.md), this stage's [README](README.md),
> the 04 [README](../04-exp2-ctd/README.md), [plan](../04-exp2-ctd/plan.md), and
> [report](../04-exp2-ctd/outfile/report.md), the 05 [README](../05-exp3-conformation/README.md),
> the 08 [README](../08-analysis/README.md), and the 10
> [README](../10-open-chain-condensin-II/README.md) and
> [plan](../10-open-chain-condensin-II/plan.md). For the current 10 config/output contracts,
> also inspect [config.py](../10-open-chain-condensin-II/src/condensin_ii/config.py),
> [hdf5io.py](../10-open-chain-condensin-II/src/condensin_ii/hdf5io.py),
> [provenance.py](../10-open-chain-condensin-II/src/condensin_ii/provenance.py), and
> [runner.py](../10-open-chain-condensin-II/src/condensin_ii/runner.py).
<!-- Mandatory reading -->

## Scope and completion boundary

This stage is a simulation-free engineering skeleton for the four held-out mutant/control
conditions. It validates schemas, expands a deterministic dry-run matrix, checks future
upstream contracts, and writes provenance manifests. It does **not** run MD, execute strand
passage, infer topology, tune mutant-specific parameters, or produce scientific conclusions.
No production entry point exists in this stage.

The skeleton is complete when all declarative inputs validate, missing real upstream inputs
fail closed, synthetic fixtures exercise every gate without authorizing production, all tests
and repository portability checks pass, and independent science/engineering reviewers have no
open P0/P1 findings.

## Preregistered mechanism matrix

The primary matrix is immutable:

| Condition | Motor | Passage | CTD bridge |
|---|---|---|---|
| `wt_wt` | `active_extrusion` | `on` | `on` |
| `wt_catalytic_dead` | `active_extrusion` | `off` | `on` |
| `wt_delta_ctd` | `active_extrusion` | `on` | `off` |
| `eq_wt` | `frozen_zero_speed` | `on` | `on` |

All four conditions inherit one substrate, upstream model version, force protocol, analysis
window, validation split, CTD realization, and replica policy from [base.yaml](infile/base.yaml).
Enabled CTD arms use `ctd_k_off` for residence. `topo_rate`, condition-specific tuning,
`sphere_radius`, H2 geometry selection, chirality preference, supercoiling, and direct
`k_knot` proxies are rejected. Barrier-high catalytic-dead and weak/short-residence ΔCTD are
future sensitivity arms only; they cannot enter the primary matrix.

The common CTD realization remains `upstream_frozen` until the integrated model freezes one
audited realization. The explicit-particle line is the preferred explanatory line; an implicit
spring realization may only be a clearly labelled mechanism/engineering sensitivity and must
never be mixed across primary groups.

## Declarative inputs

- [base.yaml](infile/base.yaml) owns shared invariants, dry-run mode, replicas, matrix order,
  and SHA-256-derived seed streams.
- [conditions/](infile/conditions/) contains exactly the four strict factor tuples.
- [force_protocol.yaml](infile/force_protocol.yaml) preregisters equal-and-opposite constant
  force in pN and the direction `locking_decreases_with_force`. Fixed endpoint distance and
  curtain field remain explicitly non-primary nuisance controls.
- [release_protocol.yaml](infile/release_protocol.yaml) defines matched forks: retain,
  motor-off, passage-off, CTD binding-off, CTD removal, fully inactivated, and protease-like.
  Branches are monotone actions relative to their parent's factors, so `retain` never re-enables
  catalytic-dead passage, ΔCTD bridge, or the EQ motor. Every branch must share the same parent
  state/checkpoint/time and coordinate, motor, CTD, passage, topology, and RNG state hashes.
- [upstream_requirements.yaml](infile/upstream_requirements.yaml) is the only stage-06
  declaration of upstream contract names, versions, schemas, gates, and future locations.
- [endpoint_schema.yaml](analysis/endpoint_schema.yaml) keeps geometry relaxation, passage
  events, and topology persistence as three separate availability blocks. An unmet open-chain
  topology gate is encoded as `unavailable` with null values, never as zero, `false`, `nan`,
  or a proxy; passage may remain independently available.

## Upstream contracts and production gates

Production requires three real, hash-verified contracts with model version
`integrated_symmetric_v1`:

1. `10-open-chain-condensin-II/outfile/contracts/extrusion_trajectory.json`: matched active
   and frozen/zero-speed trajectories; Phase 0/software, Phase 1 calibration/no-crossing,
   Phase 3 coupled, nonzero constant-force scan, endpoint-tether nuisance reporting, and
   curtain-force separation gates must pass.
2. `05-exp3-conformation/outfile/contracts/geometry_features.json`: versioned geometry feature
   table, time alignment, active/frozen coverage, domain masks, and provenance.
3. `08-analysis/outfile/contracts/passage_topology_integration.json`: frozen symmetric local
   hazard, explicit passage event stream, global topology state, and provenance. Open-chain
   claims additionally require direct bridging, `stochastic_infinity`, and minimally
   interfering closure to pass as three distinct methods.

These real artifacts do not yet exist at their declared locations. A missing contract,
version/model mismatch, failed gate, missing artifact, SHA-256 mismatch, non-production-eligible
contract, or incomplete closure set makes `production_contract_gate=fail`. Synthetic contracts
require an explicit `--allow-synthetic` flag and always remain `production_eligible=false`.
They test plumbing only and cannot satisfy the production gate.

Every contract must contain exactly one hash-verified JSON `contract_attestation` artifact. The
attestation and envelope must agree on producer/name/model, synthetic and production flags,
shared-invariant hash, full force-protocol hash and pN coverage, 10→05→08 input-contract lineage,
schema versions, and gates. Canonical paths must remain inside the repository; any explicit
`--contracts-dir` is permanently `override_test_only`, even if its documents claim to be real.

No stage-06 fallback may silently replace a missing trajectory, feature, passage event, or
topology state. In particular, the completed Level-1 ring/confinement results are controls,
not substitutes for open-chain mechanisms.

## Determinism, provenance, and outputs

Run keys are canonical strings over protocol, condition, force/branch, and zero-based replica.
Each named RNG stream is derived as `SHA256(policy, master_seed, run_key, stream)` and mapped to
the positive 31-bit range. Expansion aborts on any seed collision. Release branches have
independent post-fork streams but reference one identical `parent_state_key`; all required parent
hash fields remain null and execution-blocked until a real matched checkpoint is supplied.
Future matched-release endpoints must carry the complete checkpoint/time/coordinate/motor/CTD/
passage/topology/RNG parent contract, and a batch validator rejects any branch-level disagreement.
Missing upstream contract hashes are represented as null; invented placeholder hashes are invalid.

Dry-run output is confined to a new subdirectory of `outfile/`. It contains resolved config,
gate report, canonical plan, JSONL matrix, summary, and an artifact manifest with relative paths,
byte counts, SHA-256 hashes, git commit, dirty-state digest, source-tree hash, and resolved-config
hash. No pre-existing output directory is overwritten. Verification rebuilds the deterministic
plan from the resolved inputs and checks every cross-reference rather than trusting a coordinated
rehash. With the skeleton's four replicas, expansion contains 64 constant-force jobs
and 112 matched-release branches (176 planning records); this count is an engineering fixture,
not a production sample-size decision.

## Verification workflow

From the repository root:

```bash
source tools/common.sh
"${ANALYSIS_PY}" -m unittest discover -s 06-exp4-mutants/tests -p 'test_*.py' -v
"${ANALYSIS_PY}" 06-exp4-mutants/script/validate_schema.py --require-production-ready
"${ANALYSIS_PY}" 06-exp4-mutants/script/dry_run.py \
  --output outfile/dry-run-synthetic-v1 \
  --contracts-dir tests/fixtures/upstream_ready \
  --allow-synthetic
"${ANALYSIS_PY}" 06-exp4-mutants/script/verify_manifest.py outfile/dry-run-synthetic-v1
"${ANALYSIS_PY}" 06-exp4-mutants/analysis/validate_endpoints.py \
  06-exp4-mutants/tests/fixtures/endpoint_topology_unavailable.jsonl --schema-only
bash tools/check_portability.sh
git diff --check -- 06-exp4-mutants
```

The production-ready validation command is expected to exit `2` now. A zero exit before all
three real contracts exist and pass would be a P0 failure.

Current local regression baseline: **77 unit tests pass**. The checked-in endpoint fixture is
schema-only and explicitly unavailable; a future endpoint audit must also pass `--dry-run-dir`
to bind its run identity, seeds, config/plan/source hashes, contract hashes, and git state to one
verified dry-run context.

## Review and handoff gates

Before production is even proposed:

- science review must confirm factor identities, CTD residence semantics, constant-force
  interpretation, matched-release biology, geometry/topology separation, and absence of claims;
- engineering review must confirm strict schema/version/hash checks, deterministic expansion,
  seed uniqueness, containment/non-overwrite behavior, portable paths, and manifest verification;
- both reviews must be repeated after P0/P1 fixes; no P0/P1 may remain open;
- production still requires separate user authorization, resource inspection, a sample-size
  decision, resolved matched parent checkpoints, and all upstream gates above.

Round 1 independent reviews found no science P0. Their P0/P1 findings were fixed by making
contract overrides test-only, binding envelopes to payload attestations, rejecting duplicate
keys and boolean versions, separating passage from topology, completing release identity and
parent hashes, validating source/config/plan cross-references, and clarifying the ΔCTD primary
arm. Round 2 then exposed one P0 endpoint-context bypass and P1 gaps in event/topology separation,
nullable contract provenance, full matched-parent provenance, topology attestation, and semantic
gate-report verification. The remediation binds all three endpoint blocks to their verified
context, permits stage08 events while closure remains unavailable, recomputes gate aggregates,
validates typed topology content, and requires a live canonical recheck whenever any scientific
endpoint block becomes available. Independent reviewers must recheck the regenerated canonical
artifacts and leave no open P0/P1 before this plan is marked complete. That final recheck passed:
science reported no P0/P1/P2, engineering reported no P0/P1, and both approved skeleton completion
while keeping production blocked. Engineering deferred four P2 items to the real-contract phase:
clean CLI wrapping for malformed artifact-path types, duplicate-list diagnostics, strictly
increasing topology frames, and a future complete-plan endpoint collection mode.

## Final upstream audit snapshot

At 2026-08-23 22:49+08:00 all three canonical contract paths remained absent. Stage 10 has archived
CPU/software evidence, but its 3×2000-block WLC convergence audit reports
`selected_tau_blocks=null` and `production_gate_evaluated=false`; real-device Phase 0, Phase 1
calibration/no-crossing, Phase 3 coupled, matched active/frozen trajectories, and nonzero force
coverage are not passed. Stage 05 has bounded 05a smoke/resume evidence while 05b remains blocked.
Stage 08 has versioned validators and synthetic replay but no real passage/topology/closure evidence.

Before the canonical trio is signed, upstream owners must also resolve these interface risks:

- 05 currently emits contour-density `rho` in `nm^-2` on `MD_step`, while 08 expects dimensionless
  local volume fraction on `simulation_block`; this needs an explicit versioned adapter.
- 10 distinguishes semantic `config_sha256` from YAML-byte `canonical_config_sha256`, while the
  current 08 admission code expects equality.
- 10/05/08 disagree on bundle ownership for local features, manifest layout, and whether calibrated
  physical time is mandatory; no consumer may silently rearrange or downgrade these contracts.
- 10's `bridge_present` means the condensin clamp, not the stage-06 CTD bridge.

## Next priority

The single next priority is to make stage 10 pass and freeze Phase 1 sampling/no-crossing plus its
real-device gate, then publish a same-run, same-config matched active/frozen Phase 3 bundle with
nonzero constant force and the canonical stage-10 contract. Only then should 05/08 resolve their
adapter and publish the remaining contracts. Do not add a stage-06 production runner or tune the
four groups before that chain is real and independently audited.
