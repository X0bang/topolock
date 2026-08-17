# CLAUDE.md

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](../CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

> 本文件是**步骤 04 专属**的补充。项目级架构、坑清单、机器约束在
> [`../CLAUDE.md`](../CLAUDE.md)，那份已自动加载，这里不重复。
> 上一步的交接在 [`../03-H1-density/CLAUDE.md`](../03-H1-density/CLAUDE.md)，**它必读** ——
> 04 的三个基准项直接来自 03 的批次。

## 这一步是干什么的

CTD 桥联和高浓度放在一起，是不是 **1+1 > 2**。计划文档用对数比值 `S_syn` 衡量，
写成 `B_topo` 的形式：

```
S_syn = B_topo(φ, ε_CTD) − [ B_topo(φ, 0) + B_topo(0, ε_CTD) − B_topo(0, 0) ]
```

四项里**两项已经有了**：`B_topo(φ, 0)` 和 `B_topo(0, 0)` 就是 03 的 C 档
（`../03-H1-density/outfile/C-fine/`）。04 真正要新跑的是带 `ε_CTD` 的两项。
⚠️ 但只有**步数、副本数、burn-in 窗口、判型预算全部对齐**时才能直接借用，
否则四项不可比，`S_syn` 是差之差，系统偏差不会自己抵消。

## 现状（2026-08-15）：**两条平行线，代码都已跑通**

> ⚠️ 上一版这里写"目录全空、一行代码都没有"。**已作废。**

| | restraint 线 | **Brackley 线**（2026-08-15 新开） |
|---|---|---|
| 入口 | `CDT-implicit-spring-line/script/run_exp2_ctd.py` + `CDT-implicit-spring-line/infile/exp2_ctd.yaml` | `CDT-explicit-particles-line/script/run_brackley.py` + `CDT-explicit-particles-line/infile/brackley.yaml` |
| 吸引从哪来 | driver 记账的 `fix restrain` 谐振子。**盒子里没有蛋白粒子** | 真的放 `prot_n` 个会扩散的蛋白珠，pair 势吸引 |
| 力场 | `../forcefield/ff_nar2022.lam` | `../forcefield/ff_brackley2013.lam` |
| 扫描轴 | `ctd.n_bridges` × `ctd.k_offs` | `prot.n_prots`（浓度轴），ε 固定 |
| 状态 | P1 完成（7 cells × 16 replicas） | B-transition 主网格完成（32 replicas/cell） |

两条线各自有独立 `infile/script/analysis/outfile`。`compaction.py` 的底层实现仍共享，
但必须从各线的 wrapper 进入，以保证 `paths.batch_dir()` 不会读到另一条线。
主轨迹用 `group dna` 只写 DNA，格式逐字相同。这是刻意的，别破坏它。

🔴 **两条线不能在同一个 run 里同时开**（`driver._validate` 会拦）。
要对照就跑两个批次。

📌 **[`plan.md`](plan.md)**：§0–§10 是 restraint 线的交接文档，
**§11 是 Brackley 线**（为什么另起一条、四条不严谨的对照表、代码支点、压实扫描结果）。
**要推进这一步先读它。**

## 🔴 动手之前先解决这四件事（都是实测的，不是推测）

CTD 桥联落到 LAMMPS 上最省事的路子是 `fix bond/create` + `fix bond/break`。
2026-08-14 在本机 LAMMPS 20250722（`lammps` 环境）上实测了一遍，**四条硬约束**：

1. **能力是有的。** `fix bond/create` / `bond/break` / `bond/create/angle` 全部
   `has_style` 为真，MC 包在。**`iparam` / `jparam` 的 `maxbond` 天生就是计划文档
   2.3 节要的价数上限 1–2**，不用自己写限制逻辑。实测 40 珠环 + `iparam 1 1
   jparam 1 1` → 稳定停在 16 座桥（32 个珠子各 1 键），价数没被突破。

2. 🔴 **`r_bind` 不能超过 pair cutoff，超了是硬 ERROR 不是警告。**

   ```
   ERROR: Fix bond/create cutoff is longer than pairwise cutoff
          (src/MC/fix_bond_create.cpp:250)
   ```

   本项目的 pair cutoff 是纯 WCA 的 **1.12246σ**，而计划文档 2.4 节的
   `r_Topo = 3–5 nm` 在 σ=2.5 nm 下是 **1.2–2σ** —— 直接撞线。
   实测可行的解法是 `hybrid/overlay` 里挂一个 `zero 2.0` 把 cutoff 撑开
   （`pair_coeff * * zero`），`r_bind = 1.8σ` 就能正常建桥。
   吞吐代价在 N=1000 稀疏构型上**测不出来**（6918 → 6949 步/秒），
   但 03 的笼子里数密度高一到两个量级，`neighbor bin` 的代价是 (2/1.12)³ ≈ 5.7 倍的
   邻居对，**必须在目标 φ 上重测**，别拿这个稀疏数字当结论。

3. 🔴 **`special_bonds fene` 就是 `lj/coul 0 1 1`，建一条桥等于把这一对的 pairwise 关掉。**
   FENE 自带一份 WCA 所以主链没事（见 `../forcefield/ff_nar2022.lam` 的注释），
   **但 `harmonic` 不带**。拿 harmonic 当桥 = 给被桥的那一对开了一条零排斥通道，
   正好是拓扑项目最不能容忍的假穿越源 —— 链可以从桥那儿直接穿过去，
   而 `passage.py` 会把它记成一次真事件。桥的 bond style 必须自带排斥，
   或者桥专用的 special 权重要单独处理。

4. 🔴 **`fix restrain` 不进 restart，而且静默消失。**（2026-08-14 真实 N=1000 体系实测）
   续跑后被桥的两珠 20000 步内从 1.34σ 飘到 **12.38σ**，无 ERROR 无 WARNING。
   `τ_res` 会被系统性低估（续跑越频繁越短）。桥的状态必须自己存进 `checkpoint.json`
   （含 `born_step`），`read_restart` 后逐条重发；`ctd_valence_max > 0` 时**禁用热重启**
   （桥在轨迹 dump 里没有足迹，反推不出来）。

5. 🔴 **`fix` / `unfix` 之后的下一条 `run` 必须 `pre yes`。**
   加桥后接 `pre no` → 桥**静默失效**；拆桥后接 `pre no` → **SIGSEGV 且无 LAMMPS 报错**。
   而 `driver` 主循环用的就是 `pre no`。现有结构碰巧满足（增删在 chunk 末尾，
   下个 cycle 的 `k==0` 是 `pre yes`），**但要写成断言**——`passage_every=10` 天然
   诱导人去"在子 run 边界上更精细地管桥"，那样每次都是 SIGSEGV。
   **附带后果：τ_res 的时间分辨率被钉死在 `chunk` = 10³ 步。**

6. **谐振子桥没有 cutoff，会拉爆 FENE。** 实测拉力 ~1140 ε/σ 就 `Bad FENE bond`。
   建桥/重发桥时断言 `2K(d−r0) < 300 ε/σ`。两条路径会撞线：续跑时重发已被拉开的旧桥、
   以及无笼子跑（01 形态链跨度 47σ）。

7. **候选搜索必须锚在 topo 段上。** 朴素 O(N²) 是 36.7 ms/次（白丢 **32%** 机时），
   锚定后（50×N）是 1.32 ms。`fix`+`unfix` 本身只要 0.027 ms，免费。

8. ✅ **`atom_modify map array` 逐位无影响**（实测：完整 03 形态 2000 帧×1000 珠
   全部 bitwise 相同，thermo 0/180 失配）。它只是把 molecular 体系本来就在用的
   map 选择显式写出来。

9. **存压实构型时 LAMMPS 自带的 `write_data` 会写 `Bond Coeffs`，重读必炸。**
   本项目的力场是在 `read_data` **之后**才 include 的（setup/ff 两半），
   所以重读时 `bond_style` 还没定义 → `Must define bond_style before Bond Coeffs`。
   解法：`read_data <file> nocoeff`（或 `write_data ... nocoeff`）。
   ⚠️ 这只影响 LAMMPS 自带的 `write_data`；项目自己的 `datafile.write_data()`
   不写 coeff 段，所以 01/03 的热重启路径**不受影响**。

10. 🔴 **桥联键会直接打死 `datafile.contour_order()`。**
   它要求 `n_bonds == n_atoms` **且每个珠子度数恰好为 2**，多一条桥就抛 ValueError，
   判型链路（KymoKnot 要沿链有序的坐标）全线失效。
   `passage.py` **不受影响** —— 它按珠子序号自己推键（`ring=True`），根本不读 LAMMPS
   的 bond 表。所以第一个必须做的设计决定是二选一：
   **(a) 桥不进同一套 bond topology**（driver 里自己管，或用别的机制表达吸引），
   **(b) `contour_order()` / `write_data` 路径学会按 bond type 过滤**。
   选 (b) 就是改公共库，会波及 01/03 的既有批次读取，要先跑
   `bash ../tools/check_portability.sh` 和两个测试。

## ✅ 端到端已跑通（2026-08-14）

`driver.run_simulation()` 带 `ctd_n_bridge=10` 跑了 2×10⁴ 步 + 续跑到 4×10⁴ 步：

| 查什么 | 结果 |
|---|---|
| 桥的建/断与日志 | ✅ 22 建 / 12 断，`ctd_log.tsv` + `ctd_summary.json` 齐全 |
| `checkpoint.json` 存桥 | ✅ 10 条，含 `born_step` |
| **续跑后桥真的被恢复了** | ✅ `fid` 从 `ctd24` 接着走（没退回 `ctd1`），且**断桥的最大寿命 33000 步 > 续跑点 20000 步** —— 这是 `born_step` 跨过续跑点活下来的直接证据 |
| part 文件拼接 | ✅ `ctd_log.part1.tsv`，`read_run_ctd_log` 拼出 80 条 |
| 判型链路没被破坏 | ✅ `contour_order()` 仍返回 1000 |

### ✅ 验收第一条已提前通过（10⁵ 步小算例，不用等生产批次）

| 条件 | 建桥 | 取样区间 | **检出穿越** |
|---|---|---|---|
| **topo 关 + 50 条桥** | 164 | 10000 | **0** ← 关键：桥联不制造假事件 |
| topo 关 + 无桥 | 0 | 10000 | **0** |
| topo 开 + 50 条桥 | 168 | 10000 | **19** ← 检测器确实在工作 |

第三行是必须一起跑的**反向对照** —— 只看到前两行的 0 而不验证检测器还活着，
那个 0 什么都不说明。生产批次仍要跑 `topooff_*` 那一档（`control.topo_off_replicas`），
这里只是提前排掉了"桥联制造假阳性"这个风险。

## `RunSpec` 要加什么、已经有什么

`../lib/topolock/driver.py` 的 `RunSpec` 是扁平 dataclass，序列化进 `spec.json`。

| 要什么 | 现状 |
|---|---|
| `τ_res` 驻留时间 | ✅ 已有 —— `topo_rate`（每周期成功跳跃概率），τ_res = `chunk` / `topo_rate` 步 |
| φ / confinement | ✅ 已有 —— `sphere_radius` + `compress_steps`（变半径 `wall/region` ramp） |
| 穿越检测 | ✅ 已有 —— `passage_every`（03 标定的生产值是 10）、`passage_min_sep`、`passage_frames_max` |
| 无 topo 段对照 | ✅ 已有 —— `topo_enabled=False` |
| `ε_CTD` / `k_on` / `k_off` / `r_bind` / 价数上限 | ✅ 已加 —— `ctd_*` 九个字段（restraint 线） |
| 显式蛋白 | ✅ 已加 —— `prot_n` / `prot_type` / `prot_eps` / `prot_cut` / `prot_eps_prep` / `prot_prep_steps`（Brackley 线） |

加字段时守住 01/03 的行为不变：**新字段取默认值时不能多发一条 LAMMPS 命令**
（03 加 `passage_every` 时就是这么做的，`run_baseline_repro.py --dry-run` 输出逐字未变）。
两批新字段都已按这条验过（`_setup_commands` / `_dump_commands` 逐条比对）。

### 🔴 显式蛋白的三条硬约定（错了不报错，几何静默错位）

1. **DNA 恒占 atom id `1..N`，蛋白占 `N+1..N+M`。** `gather_atoms` 按 id 升序返回，
   所以 `_unwrapped_coords` **取前 N 行**就是整条链 —— 穿越检测、topo 段、判型
   一行都不用改。**这条截断是"骨架流程不变"的全部支点。**
2. **`group dna id <= N` 必须用 id，不能用 `type 1 4 5`。** LAMMPS 的 `group` 是
   **一次性求值的静态成员表**，而 topo 段跑起来会不断把珠子在 1/4/5 之间改类型 ——
   用类型定组的话组成员冻在建组那一刻，之后 `set` 改类型也不会更新。
3. **`build_plain_ring` 的自检必须在加蛋白之前跑完。** `contour_order()` 要求
   `n_bonds == n_atoms` 且度数恒为 2，加完蛋白就永远过不了（蛋白无键、度数 0）。
   所以顺序只能是「建环 → 自检 → `add_proteins`」。

⚠️ 另加一条：**`pair_style` 是全局唯一命令，重发会清空所有 `pair_coeff`**，
所以"在 driver 里叠 `hybrid/overlay`"这条常规做法对加新 pair 子样式**不适用**。
`ff_brackley2013.lam` 是新建文件而不是 overlay，理由在它的抬头。

## 从 03 继承的三条，重犯一次就要重跑整批

1. **`B_topo` 的分母按起始态分，不能共用。** 共用分母时 `(n_create − n_remove)/n_pass`
   在稳态下**恒等于 0**（计数恒等式，与密度无关），会被误读成「无协同」。
   `observables.passage_statistics()` 已经实现了正确的两分母版本，直接用。
2. **二值 `B_topo` 的有效上限在 φ ≈ 0.03。** 再往上 `P_knot` 饱和到 1，
   体系不回无结态，`P_create` 没有分母。04 的 φ 轴要落在 03 已测出信号的
   [0.005, 0.03] 区间里，别为了「效应更明显」往高密度推。
3. **判型只能在子进程里做，且必须设 `RAYON_NUM_THREADS=1`。**
   pythonknot 的 rayon 默认吃满全部核心，实测把父进程飙到 128 线程 / 1631% CPU，
   把同机的 16 个 MD worker 挤掉。这是 13 人共享的机器。
   另外 Rust 后端会 `PanicException`（继承自 `BaseException`，`except Exception`
   拦不住），坏帧一律**丢弃而不是猜**。`../03-H1-density/analysis/btopo_vs_density.py`
   已经做对了，抄它。

## 建模约定：这三条写错了不报错，结果静默跑偏

- **不要退回模型 A（弥散平均场吸引）。** 已删。实验测得每个 lump 通常只含单个
  topo IIα 二聚体，单个二聚体维持不了弥散吸引场。只能是**显式动态桥联（模型 B），
  价数上限 1–2**。模型 C（核心 + CTD 尾链）是后期精细化选项，不优先。
- **lump 的 20 分钟持久性来自结这个拓扑锁，不来自桥联能量阱。** 任何靠调深 `ε_CTD`
  来维持结构的实现都跑偏了 —— CTD 只负责让 topo II 待得够久。
- **ΔCTD 突变体实现为 `τ_res`↓ + `ε_CTD`→0，不是 `k_pass = 0`。**

## 命令

四件套目前只有目录、没有脚本。已经能跑的只有公共部分：

```bash
source ../tools/common.sh                            # 设 PYTHONPATH，导出 LAMMPS_PY / ANALYSIS_PY
"${LAMMPS_PY}"   ../lib/tests/test_passage.py        # 64/64
"${LAMMPS_PY}"   ../lib/tests/test_observables.py    # 37/37
"${LAMMPS_PY}"   ../lib/tests/test_kmt.py
bash ../tools/check_portability.sh                   # 改完代码必跑
```

写 `CDT-implicit-spring-line/script/run_exp2_ctd.py` 时照 `../03-H1-density/script/run_h1_density.py` 的形状：
`--dry-run`（**默认先跑这个给用户看**）/ `--batch` / `--jobs` / `--replicas` /
`--n-prod` / `--resume`，`subprocess` 派发不要用 `multiprocessing` 的 fork，
输出根走 `paths.batch_dir("exp2_ctd", batch)`。阶段名是 **`exp2_ctd`**
（映射在 `paths.STAGE_DIRS` 和 `tools/common.sh` 的 `stage_dirname()`，两处必须一致）。

## 验收

- **无 topo 段的对照跑必须检出 0 次穿越** —— 这条自检跟着每一个步骤走，
  04 加了桥联之后**更要跑**：桥联是新的几何机制，它有没有制造假阳性穿越
  （见上面第 3 条）只能靠这条查出来。
  措辞注意：判据是「检出 0 次穿越」，不是「`B_topo = 0`」——
  `n_pass = 0` 时 `B_topo` 是 **nan**（`observables._empty_result` 特意如此）。
- **`S_syn ≈ 0` 是结果，不是失败。** 它说明密度与 CTD 独立叠加，
  同样能写进 `../08-analysis/`。有判别力的是符号和量级，不是「有没有效应」。
- 别把「能拟合出协同」当成结论 —— `ε_CTD` 是自由参数。报告里要写清哪些是拟合、哪些是预测。

## 依赖关系

- **上游**：03 的 φ 轴已出（C 档，2026-08-13），`S_syn` 的两个基准项来自它。
- **下游**：`../06-exp4-mutants/` 的**四组里只有 ΔCTD 组卡在 04**。
  另外三组不卡（WT+catalytic-dead 只需把 `topo_soft_A` 从 2 调到 20，
  EQ+WT 只需放大 `sphere_radius`）——**要做 06 不必等 04**。
- 判读在 `../08-analysis/`，那份 README 的 `ε_CTD` 一行现在标的是「🚧 CTD 未实现」，
  04 落地后要同步改。

## 算力

现在没有可提交的批次。将来提交前照项目约定办：先 `nvidia-smi` / `free -g` /
`uptime`（只读探测不用问），再把「命令 + 副本数 + 并发数 + 预计内存 + 预计墙钟 + 磁盘」
列出来**等用户确认**。并发上限默认 **24**（2026-08-15 用户改的，原为 16）。跑几小时以上一律带 `--resume`。

参考量级（03 实测）：加 confinement + 10 步穿越检测，1 并发约 2200 步/秒；
16 并发 × 8×10⁶ 步 × 16 run 的墙钟是 2.2 h、磁盘约 18 GB。
04 多了桥联，`zero` 撑开 cutoff 的代价还没在目标 φ 上测过，**估墙钟前先测**。

## 不属于 04 的

不做扭转 / 超螺旋（02 暂缓，理由见 [`../docs/07`](../docs/07-与设计文档的出入.md) C4）｜
不做几何选择性规则（H2，那是 `../07-H2-rule/`）｜不用 `topo_segment.max_density`
（它自带密度偏好，用它测协同是循环论证）｜不做开链｜不碰 `../forcefield/ff_nar2022.lam`
的既有行数（要加 pair style 就在 driver 里叠 `hybrid/overlay`，别改存档文件）。
