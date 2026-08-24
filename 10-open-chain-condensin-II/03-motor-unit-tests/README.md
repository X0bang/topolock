# Phase 2: Pure-Python motor tests

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../../README.md) 项目总览与状态｜[`AGENTS.md`](../../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

The 1D motor is deterministic and independent of OpenMM. It covers one-sided
left/right, two-sided odd-step remainder alternation, mixed residence-long mode
selection, endpoint guards, scheduled unbinding, canonical serialization, and
resume/replay validation.

```bash
conda run -n topolock-polychrom python -m pytest tests/test_motor.py -q
conda run -n topolock-polychrom condensin-ii motor-generate \
  --config 03-motor-unit-tests/infile/motor.yaml \
  --out 03-motor-unit-tests/outfile/<run-id>
```

`mixed_rep00-schema2-r1` is the current replayable archive. Its input and
resolved configs load under schema v2 with condition `E3`, and its metadata
records the exact polychrom commit, environment hashes, and a self-contained
source snapshot. Its 240 events and every manifest entry have been verified.
The older `mixed_rep00` is retained as a pre-schema-expansion historical run;
do not use it as current replay evidence.
