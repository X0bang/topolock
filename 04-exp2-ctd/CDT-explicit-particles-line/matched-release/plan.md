# 显式 CTD matched-release 完整方案

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../../../README.md) 项目总览与状态｜[`AGENTS.md`](../../../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../../../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../../../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../../../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> 版本：v1.1，2026-08-18
>
> 状态：实现、smoke test 与单起点 pilot 已完成；待扩展 4--8 个独立 starts
>
> 主参数：`N_prot=30, eps_P=3.5 k_BT, r_c=1.8σ`
>
> 主起点：`B-transition/M30_eps3.5_rep04/restart.4000000.lmp`

## 0. 一句话目的

从**完全相同的已压实 DNA 构象**分出 `retain`、`binding-off` 和 `remove` 三支，观察撤掉
CTD 桥联能力后 DNA 是否重新膨胀。这样把初态涨落排除掉，直接检验 CTD 对团块**维持**的
因果作用；它不直接检验 CTD 是否促进最初的 nucleation。

## 1. 为什么需要 matched release

已有独立 replica 已显示：`N_prot=30` 比 `N_prot=0` 更紧凑，且拓扑终点随蛋白数出现
cooperative crossover。但含 CTD 与无 CTD 轨迹来自不同随机初态，独立对照只能支持关联，
不能回答“同一个团块撤掉 CTD 后会不会散开”。matched release 把干预前的 DNA 坐标、速度、
protein 分布和历史都锁定为同一个 checkpoint，因而是更直接的 maintenance test。

## 2. 起点选择与排除项

### 2.1 pilot 主起点

使用：

```text
CDT-explicit-particles-line/outfile/B-transition/
  M30_eps3.5_rep04/restart.4000000.lmp
```

选择依据：

- 与现有显式 CTD 动画处于同一参数层：`N_prot=30, eps_P=3.5 k_BT`；
- step 4,000,000 的 `R_g=22.52σ`，明显低于无 CTD control 后段的
  `31.12±0.75σ`；
- step 3,900,000--4,000,000 的 11 个采样帧连续判为 `UN`；
- checkpoint 与 restart 成对存在，坐标、速度、atom types 和 protein positions 可精确继承。

该构象在最后 400,000 步的前后半均值差约 `−3.5%`，足以做首个 visual pilot，但不能冒充
多副本稳态结论。

### 2.2 不选 `M30_eps3.5_rep02`

`rep02` 更紧，但 step 4,000,000 已 knotted。若移除 CTD 后仍紧凑，无法区分是 CTD 仍有
作用、knot 自身锁住构象，还是释放时间不够。pilot 必须先用 unknot 起点隔离纯几何效应。

### 2.3 不以 `N_prot=300` 为主证据

`topooff_M300` 是检测器 stress control，远离正式 transition 的 20--30 crossover。它可作为
补充的 dramatic visual stress test，但不能替代 `N_prot=30` 的主实验。

## 3. 三个严格配对分支

| branch | protein 数 | protein--DNA 势 | protein 排除体积 | 作用 |
|---|---:|---|---|---|
| `retain` | 30 | 原吸引 LJ，`eps_P=3.5, r_c=1.8σ` | 保留 | matched positive control |
| `binding-off` | 30 | 改为纯 WCA，`r_c=2^(1/6)σ` | 保留 | 只撤掉桥联吸引，保留 atom 数与 sterics |
| `remove` | 0 | 不存在 | 删除 | 字面意义上的移除 CTD |

`retain` 与 `binding-off` 的 atom 数相同，最接近单变量势能干预；`remove` 更贴近实验中的
去蛋白处理，但删除粒子后 Langevin 随机流不再能保证逐原子严格同序。因此三支都要保留，
不能只做 `retain` vs `remove` 后把所有差异都归到 attraction。

## 4. restart 分叉与命令顺序

每个目标 run 先复制 source `checkpoint.json + restart.4000000.lmp`，绝不修改源目录。目标
checkpoint 把输出 part 复位，使新轨迹从目标目录的普通文件名开始；source step 保持
4,000,000，分析统一使用 `elapsed_step = step - 4,000,000`。

三个分支都按以下顺序初始化：

1. `read_restart` 精确恢复坐标、速度和 atom types；
2. include 原 `setup_nar2022.lam + ff_brackley2013.lam`；
3. 建立固定 ID 组：DNA=`id<=1000`，protein=`id>1000`；
4. 把 source 中遗留的 type 4/5 全部设回 type 1；
5. 设置 `topo_enabled=False`，整个 release 窗口不再重定位 soft segment；
6. 应用分支变换；
7. `run 0 pre yes` 重建 neighbor list 后再进入生产循环。

分支变换：

- `retain`：不改 protein pair potential；
- `binding-off`：将所有 `(*,6)` pair 重新指向 WCA 子势，再重发 `(6,6)` WCA；
- `remove`：删除 `id>1000` 的 atoms，显式使用 `compress no`，保证 DNA atom IDs 仍为
  1--1000，随后断言总 atom 数为 1000。

硬化 topo segment 是正确性条件，不是可选项：只把 `topo_enabled=False` 写进新 spec 并不会
自动消除 restart 中已有的 type 4 soft beads。

## 5. 代码落点与兼容策略

计划新增：

```text
matched-release/infile/matched_release.yaml
matched-release/script/run_matched_release.py
matched-release/analysis/analyze_matched_release.py
matched-release/analysis/make_matched_release_movie.py
```

为保持原有骨架，MD 仍由 `driver.run_simulation()` 的常驻 LAMMPS 主循环执行，不另写一套
积分器。对共享 `RunSpec/driver` 只增加两个默认无效的字段：

```text
resume_harden_topo = false
prot_release_mode = retain | binding_off | remove
```

默认值必须使 01、03、implicit line 和现有 Brackley 命令序列不变。变换仅允许发生在
checkpoint resume 且 `prot_n>0` 时；从头启动、frame hot-restart 或 implicit line 使用该
选项必须直接报错。`spec.json` 同时保留 source `prot_n=30` 和 release mode，避免把“原来有
30 个、随后删除”误写成普通 `prot_n=0` control。

## 6. pilot 运行参数

| 参数 | 值 |
|---|---:|
| source step | 4,000,000 |
| continuation | 2,000,000 steps |
| final absolute step | 6,000,000 |
| timestep | 0.01 |
| physical continuation | 20,000 LJ time units |
| chunk | 1,000 steps |
| DNA/protein dump | 每 2,000 steps |
| checkpoint | 每 200,000 steps |
| replicas | 1 matched start × 3 branches |
| concurrency | 3 个单核 workers |

`M30` 现存 log 的生产段约为 0.14--0.16 s/1000 steps；三支并发的纯 MD 预计约 5--10 分钟，
连同初始化、检查和 I/O 预留 10--20 分钟。每个 LAMMPS 实例低于 100 MB，三支总内存预计
低于 0.5 GB。提交前仍须实时检查共享机器负载。

`dump_every=2000` 给出约 1001 个 source frames，既足够分辨释放过程，也足够制作平滑的
三联动画；原始轨迹预计总计约 0.15--0.30 GB。

## 7. 输出布局与 provenance

```text
matched-release/outfile/MR30-rep04/
  retain/
  binding-off/
  remove/
  matched_release.tsv
  matched_release_summary.json
  matched_release_N30_overview.mp4
  matched_release_N30_overview_poster.png
```

每个 branch 必须保存：

- 新 `spec.json`；
- `release_source.json`：source run、checkpoint step、source restart SHA-256、Git commit；
- DNA trajectory；
- protein trajectory（`remove` 为 0 particles，可省略实体帧但 manifest 必须写 0）；
- restart/checkpoint；
- LAMMPS log。

## 8. 运行前技术验收

在正式 2e6-step pilot 前，先对三个分支各跑 2,000 步 smoke test，逐项断言：

1. 三支初始 DNA coordinates 的 `max|Δr|=0`；
2. `retain/binding-off` 初始 protein coordinates 的 `max|Δr|=0`；
3. atom 数分别为 1030、1030、1000；
4. 三支 type 4/5 bead 数均为 0；
5. DNA IDs 仍严格是 1--1000，bond/angle 数仍各为 1000；
6. `binding-off` 的 protein--DNA pair 在 `r>2^(1/6)σ` 时无吸引能；
7. `remove` 中不存在 type 6；
8. 三支 2,000 步均无 `Bad FENE bond`、lost atoms 或 NaN；
9. `topo_log` 没有移动事件，或 manifest 明确记录 release 阶段 topology disabled；
10. source 目录的 mtime 与 checksum 不变。

同时运行现有回归：

```bash
"${LAMMPS_PY}" lib/tests/test_brackley.py
"${LAMMPS_PY}" lib/tests/test_observables.py
bash tools/check_portability.sh
```

## 9. 主观测量和预注册判据

### 9.1 主读数

- `R_g(t)`；
- `phi_eff(t) = N/[8(√(5/3)R_g)^3]`；
- DNA--protein contacts 与每个 protein 接触的 contour-separated segment 数；
- `R_g` time integral/AUC；
- 首次进入无 CTD control 区间的 release time。

无 CTD `B-transition` ensemble 的当前参考为：`R_g` median 约 `30.40σ`，IQR
`[28.31, 33.77]σ`。预注册 operational release 定义为：

```text
R_g >= 28.31σ，并连续保持至少 50,000 steps。
```

阈值来自 control ensemble 的 Q1，不从 release 结果反向挑选。若 2e6 步内未跨阈值，记录为
right-censored，不把“没观察到”写成“不会释放”。

### 9.2 拓扑自检

source 与三个 endpoint 均用同一 knot-typing 口径复核。因为三支已硬化为全链 WCA，预期
始终保持 `UN`；若出现结型改变，优先判为实现错误或 PBC/判型 artifact，而不是物理结果。

### 9.3 稳态/时窗判据

- `retain` 最后 20% 窗口的 `R_g` 相对漂移应小于 5%；
- release branch 若跨阈值，至少还需 50,000 步确认 persistence；
- 若任一 release branch 在终点仍单调上升且未平台，自动延长 2e6 步，不更改阈值；
- 若三支都明显膨胀，首先判为 source 尚未稳定，而不是“CTD 无效”。

## 10. 结果解释矩阵

| 观察 | 解释 |
|---|---|
| `retain` 紧凑，`binding-off/remove` 均膨胀 | protein--DNA attraction 对维持团块必要，最清晰的支持 |
| `retain` 紧凑，`binding-off` 慢、`remove` 快 | attraction 是主因，protein sterics/拥挤延缓释放 |
| `retain/binding-off` 紧凑，只有 `remove` 膨胀 | 不能归因于桥联吸引；需检查排除体积、动力学困陷或 pair 重设 |
| 三支都膨胀 | 起点不是稳定团块，或 30 particles 在该历史下不能维持；pilot 失败但有信息 |
| 三支都紧凑 | 释放慢于时窗或存在长寿命构象记忆；先延长，不能立即宣称 CTD 不必要 |
| release 中结型改变 | 技术失败：全链硬核条件下不应发生 topology change |

单个 `rep04` 只提供机制演示和代码验收，不计算 p-value，也不声称 population-level causal
effect。

## 11. 三联动画规范

最终动画并排显示 `retain / binding-off / remove`，必须：

- 使用同一个 fixed PCA basis、同一个 union span 和同一时间轴；
- 不按 branch 单独 auto-zoom，防止把膨胀视觉上抵消；
- DNA 使用同一颜色和线宽；
- `retain/binding-off` 显示全部 protein particles，`remove` 明确为 0；
- CTD core 用红色，attraction range 仅在 `retain` 显示淡橙色；
- 状态栏只保留 branch、elapsed step、`R_g` 和 contacts；
- 使用真实正向 source frames，不插值、不倒放、不人工移动分子；
- 输出 1920×1080 H.264/yuv420p，并做 `ffprobe` frame count 与完整 decode QA。

动画只展示这个 matched start 的动态，定量结论仍由 time-series 和后续多起点统计承担。

## 12. pilot 之后的正式扩展

若 smoke test 和 `rep04` pilot 通过，正式阶段不重复使用同一条 trajectory 的多个时间点冒充
独立样本，而是新制备 4--8 个独立 `N_prot=30`、`topo_enabled=False` 的 compact starts。
这样每个起点构造上保持 unknot，再各自分成三支：

```text
4--8 starts × 3 branches = 12--24 runs
```

正式分析以 start 为 block 做 paired bootstrap，报告每个 start 的完整轨迹、release time、
删失状态和 branch difference；不把 1001 个时间帧当成 1001 个独立样本。

## 13. 停止条件与阶段结论

pilot 满足以下条件即可进入多起点阶段：

1. 三分支技术验收全部通过；
2. `retain` 在观察窗末段没有明显持续膨胀；
3. 至少一个 attraction-disabled 分支出现可解析的、方向一致的 `R_g` 上升，或得到明确的
   right-censored 结果并据此确定延长时窗；
4. 动画与表格使用相同 source frames，数值可以互相复核。

最终允许的安全结论是：“在该显式 binder 模型和给定制备历史下，撤掉 protein--DNA
attraction 是否使一个已形成、unknotted 的 DNA globule 膨胀。”它不能直接外推成实验中的
去蛋白酶时间尺度，也不能把 `N_prot=30` 换算成 30 个真实 topo IIα 分子或某个 pM 数值。
