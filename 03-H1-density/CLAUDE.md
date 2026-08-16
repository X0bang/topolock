# CLAUDE.md

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](../CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

> 本文件是**步骤 03 专属**的补充。项目级架构、坑清单、机器约束在
> [`../CLAUDE.md`](../CLAUDE.md)，那份已自动加载，这里不重复。
> 上一步的交接在 [`../01-baseline-repro/CLAUDE.md`](../01-baseline-repro/CLAUDE.md)。

## 这一步是干什么的

**把闭环 DNA 压进不同大小的球里，扫半径，测每一次链段穿越平均净制造多少个结：**

```
B_topo = P_create − P_remove        分母 = 穿越事件总数（不是帧数，不是结型变化次数）
```

01 证明了工具链可信（零新物理）；**03 是第一次拿这套工具回答科学问题**——假说 H1：
光是"挤在一起"够不够让 topo II 更容易打结。

**2026-08-12 起 03 是当前唯一在推的科学步骤**（02/04 扭转支路暂缓），
并独自承担与实验对照的责任。WT vs EQ 的 8 倍差异用 **confinement 半径**建模
（EQ = lump 更小 = R 更大），落在本步骤已有的扫描维度上，不需要额外机制。

## 现状：代码完成并经审查，B 档生产批次已跑完并出结果（2026-08-13）

`plan.md` §8 的任务 1–7 全部完成。四件套齐了：

| 东西 | 状态 |
|---|---|
| `driver` 进程内穿越检测（`passage_every`） | ✅ 主循环切成子 run，只写事件不写轨迹 |
| `driver` 无 topo 段开关（`topo_enabled`） | ✅ 验收第一条的对照跑 |
| `driver` 球形压缩（`compress_steps`） | ✅ 变半径 `wall/region` ramp |
| `observables.p_knot` / `passage_statistics` | ✅ 配 `lib/tests/test_observables.py`（33/33） |
| `build_ring.build_plain_ring` | ✅ 环面盘绕曲线，构造上保证 unknot |
| `infile/h1_density.yaml` + `script/run_h1_density.py` | ✅ |
| `analysis/check_artifacts.py` + `analysis/btopo_vs_density.py` | ✅ |

**01 完全没受影响**：`run_baseline_repro.py --dry-run` 输出逐字不变，
`atom_modify sort 0 0.0` 只在 `passage_every` 打开时才发。

批次 `outfile/B-tier/`：6 个 φ × 2 副本 + 4 个对照 = 16 run × 8×10⁶ 步，16 并发，
墙钟 2.2 h，**0/16 失败**，`check_artifacts` 317/319。
**4 个对照跑全部 0 次穿越**，且无约束对照的 81/81 帧结型恒为 `5_1`（拓扑守恒）——
验收第一条以两条独立证据通过。

## 这一步的实测数字（都是量出来的，不是估的）

| 项 | 值 |
|---|---|
| 纯 MD，1 并发 | 7594 步/秒 |
| 加 confinement + 10 步检测，1 并发 | 约 2200 步/秒 |
| `detect_passages` mode="any" | 4.14 → **1.00 ms**（加了包围球粗筛之后） |
| `detect_passages` mode="all" | 54.0 → 19.0 ms |
| 子 run 切分开销（`run 10` × 100 vs `run 1000`） | 11%（7594 → 6776 步/秒） |
| 穿越事件率 @ φ=0.10 | 约 2.5×10⁻⁴ /步（8×10⁶ 步 ≈ 2000 事件/副本） |
| 压缩 36.7σ → R=13.57 | 10⁵ 步，105 秒，Rg 22.5 → 9.79 |

## 🔴 最重要的一条：`B_topo` 的两个分母

**共用一个分母的 `B_topo = (n_create − n_remove) / n_pass` 在稳态下恒等于 0。**
`n_create` 与 `n_remove` 是同一个二值过程的上穿与下穿次数，最多差 1 —— 计数恒等式，
与密度无关。B 档实测：φ=0.02 是 29 vs 29，φ=0.05 是 2 vs 2。

⚠️ **别把这个 0 读成「密度与打结无关」**（那是 `plan.md` §6.1 列的三种结果之一，
照共用分母实现每次都会得到它）。

主定义按**起始态**分母：

```
P_create = n_create / (起始于无结的穿越数)
P_remove = n_remove / (起始于有结的穿越数)
```

C 档（`outfile/C-fine/`，1.6×10⁷ 步 × 2 副本 × 7 个 φ，墙钟 4.5 h，0/16 失败）：

| φ | **B_topo** | P_knot | ⟨\|Wr\|⟩ | 事件/10⁶ 步 |
|---|---|---|---|---|
| 0（无约束） | **−0.169 ± 0.075** | 0.177 | 2.74 | 5.1 |
| 0.005 | **−0.052 ± 0.036** | 0.345 | 3.36 | 15.3 |
| 0.010 | **+0.145 ± 0.033** | 0.562 | 3.57 | 24.3 |
| 0.015 | **+0.297 ± 0.037** | 0.814 | 5.18 | 43.3 |
| 0.020 | **+0.402 ± 0.040** | 0.929 | 5.07 | 58.8 |
| 0.030 | **+0.743 ± 0.093** | 0.994 | 5.39 | 94.0 |
| 0.050 | 小样本（P_knot 饱和） | 1.000 | 6.92 | 195.0 |

**单调上升，零点在 φ ≈ 0.007** —— 低于它每次穿越净解结，高于它净打结。
无约束基准是**负的**（自由空间里 topo II 净解拓扑，与 01 一致），
**是 confinement 把符号翻过来的**。验收第二条通过。

⚠️ **二值 B_topo 的有效上限在 φ ≈ 0.03**：再往上 P_knot 饱和到 1，
体系不回无结态，`P_create` 没有分母。那不是判型能力的问题（KMT 之后判得动）。

完整结果见 [`plan.md` §12](plan.md)；定义问题见 [`docs/07` A13](../docs/07-与设计文档的出入.md)。

## 四个只有动手才会发现的坑（都踩过了）

1. **盒子大小直接决定吞吐。** `build_plain_ring` 第一版生成"一个平面大圆"，N=1000 时半径
   154σ，盒子被撑到 ±174σ，`neighbor bin` 的分箱数是上游 ±80 盒子的约 10 倍，
   **吞吐掉到 1/5.8**（7368 → 1260 步/秒），而且这个代价跟着整条生产轨迹走。
   现在生成的是环面盘绕曲线，外径 25σ，盒子 ±80 与上游一致。
2. **`fix wall/region ... side in` 见到球外的原子就直接 ERROR**，所以它只能"维持"
   已经装得下的构型，**不能用来压缩**。压缩靠 region 的半径用 equal-style 变量随
   `step` 收缩。`fix indent ... side out` 试过，K=50 直接把 FENE 键拉爆。
3. **LAMMPS 的 variable 里没有 `min()`**（报 "Invalid special function min()"）。
   钳位要写成布尔算术 `(step<Nc)*(step/Nc)+(step>=Nc)*1.0`。
4. **`bond_style fene` 自带一份 WCA**，`special_bonds fene` 关掉的是 pairwise 那份。
   生成构型时键长压到 0.55σ，那一项就是约 5×10³ k_BT，第一个时间步就炸。
   `build_plain_ring` 现在对键长上下界和非键最近距离都有硬自检。

## 🔴 判型在高密度下会崩：三个必须知道的事实

2026-08-13 在 B 档批次上实测，**判型代价随填充分数爆炸**（末帧，N=1000）：

| φ | 判型耗时/帧 | 结型 |
|---|---|---|
| 0（无约束） | 0.01 s | `UN` |
| 0.02 | 0.01 s | 4 次 Alexander 多项式 |
| 0.05 | 0.05 s | `9_22` |
| 0.10 | **3.56 s** | ≥17 次多项式 |
| 0.20 / 0.30 | **>90 s** | 判不出来 |

1. **科学后果**：φ 一高链就恒为打结态，`B_topo` 的"无结↔有结"定义**因构造而趋零**。
   那**不是**"密度与打结无关"。详见 [`docs/07` 的 A12](../docs/07-与设计文档的出入.md)。
   高密度区要换可观测量（结复杂度净变化），`observables.py` 目前只有二值版本。

2. **pythonknot 的 Rust 后端会 panic**（`non-exact polynomial division at degree 633`）。
   `PanicException` **继承自 BaseException**，`except Exception` 拦不住，一帧炸掉
   带走整个分析进程。`knots_pk._call_resilient` 用二分隔离坏帧标成 `PANIC`，
   下游一律**丢弃而不是猜**——猜成 unknot 会系统性抬高 P_remove。

3. ⚠️ **判型只能在子进程里做，父进程绝不自己算。**
   📌 **2026-08-15：这套逻辑已提取到 `lib/topolock/knot_typing.py`**（步骤 04 也要用）。
   `btopo_vs_density.py` 现在 `from topolock import knot_typing as kt` 再调，
   函数体逐字未改，子进程入口从"本脚本自己 `--type-run`"换成
   `python -m topolock.knot_typing --type-run <dir>`。
   **验证是硬的**：C-fine 与 B-tier 的 `btopo_{vs_phi,per_run}.tsv` 重跑后**逐字节相同**，
   且强制重判一个 run 后 `knot_labels.tsv` / `traj_labels.tsv` 也**逐字节相同**。
   顺带修掉一个既有 bug（`--force-retype` 静默半失效，见 `docs/07`）。 两个理由叠在一起：
   - 超时控制：`signal.alarm` 打断不了 Rust 调用，只能靠 `subprocess.run(timeout=)`；
   - **线程失控**：pythonknot 走 rayon 的默认线程数 = 全部核心。实测父进程一路飙到
     **128 线程 / 1631% CPU**，把同机在跑的 16 个 MD worker 直接挤掉。
     子进程里设 `RAYON_NUM_THREADS=1` 有效（实测 3 线程），`btopo_vs_density.py`
     已经这么做了。**这是 13 人共享的机器，别把这条改回去。**

## 续跑的一条硬约定：`# start_step` 锚点

`passage_log.part<k>.tsv` / `passage_frames.part<k>.tsv` 的头一行是 `# start_step <S>`，
**拼接时必须按它截断，不能按"新段的第一条数据"截断**。

理由：轨迹和 `topo_log` 每段都必然在接续步上有一条记录，所以拿第一条当分界是对的；
**穿越事件是稀疏的**，新段的第一个事件往往在接续点之后几百个区间，拿它当分界会把
**被放弃分支**在接续点之后记下的事件一起留下来——而那些正是 B_topo 的分子，污染是单向的。
`read_run_passage_log` / `read_run_passage_frames` 都已按锚点处理。

同理，`passage_summary` 是**按段写**的（`passage_summary.part<k>.json`），
读的时候一律走 `datafile.read_run_passage_summary()` 合并，别直接读不带后缀的那个。

## 先读哪份

| 文件 | 是什么 |
|---|---|
| **[`plan.md`](plan.md)** | **完整交接文档。要推进这一步读这一份就够** —— §1 B_topo 的两个分母 / §2.4 取样间隔标定 / §11 **B 档结果与 C 档设计建议** |
| [`README.md`](README.md) | 速查：做什么 + WT/EQ 映射 + 验收 |
| [`../docs/07-与设计文档的出入.md`](../docs/07-与设计文档的出入.md) | **A2 和 C4 必读**：A2 = 为什么必须测 B_topo 而不能只看 P_knot；C4 = 为什么不做超螺旋 |

## 命令

```bash
source ../tools/common.sh
"${LAMMPS_PY}"   ../lib/tests/test_passage.py       # 64/64
"${LAMMPS_PY}"   ../lib/tests/test_observables.py   # 37/37
bash ../tools/check_portability.sh                  # 改完代码必跑

"${LAMMPS_PY}"   script/run_h1_density.py --dry-run
"${LAMMPS_PY}"   script/run_h1_density.py --batch <名> --replicas 2 \
                     --n-prod 8000000 --jobs 16 --resume
"${ANALYSIS_PY}" analysis/check_artifacts.py  --batch <名> --no-knot
"${ANALYSIS_PY}" analysis/btopo_vs_density.py --batch <名> \
                     --type-budget 150 --type-timeout 240 \
                     --burn-in-scan 0 1000000 2000000 4000000
```

判型走**子进程 + 单帧计时 + 预算**（`--type-budget`）：先给一帧计时，再按预算反推
这个 run 能判多少帧；一帧就超预算的直接跳过并记录在缓存头里。
固定阈值不够用 —— 同一个 φ 在 1.5×10⁶ 步和 8×10⁶ 步的单帧代价差一个数量级。

## 写代码时最容易静默错掉的四条

1. **`placement` 只能用 `random`（对称规则）。** `topo_segment.max_density` 是实现了的，
   **别顺手用上**——那条规则自己就带密度偏好，用它测出 `B_topo > 0` 是循环论证。
2. **分母写成"结型变化次数"就把要除掉的平凡效应又乘回去了**；而共用一个分母
   又会让 B_topo 恒等于 0。正确做法见上面「两个分母」一节。
3. **结型与穿越不同频这件事已经解决了**（穿越 10 步、轨迹 10⁵ 步）：driver 只在
   **有事件的取样区间两端**各存一个构型，事后在分析环境判型。利用的是"闭环结型
   只可能在穿越时改变"这条硬性质，所以这些构型足以复原整条结型序列。
   判型没有进 driver 进程，两个 conda 环境的分工没被破坏。
4. **初始构型默认是 5₁ 打结态**（`Eq.5_1.N1000.data`）。统计要在退结瞬态之后取，
   用 `--burn-in-scan` 验证结论对截断窗口不敏感，**结果里写明丢弃了多少步**。
   `chain.init_config: null` 会现生成无结环，留作稳态交叉检验。

## 参数

confinement 扫描（φ = N/(8R³)，bead 直径 1σ）：无约束基准 ｜ φ=0.02→R=18.42 ｜ 0.05→13.57 ｜
0.10→10.77 ｜ 0.20→8.55 ｜ 0.30→7.47。**这是几何计算不是实测**——先试跑测 `R_g` 随 R 的变化，
确认哪一段才是"真的开始压缩"，并覆盖到能读出 8 倍打结概率差的那两个点。

其余全部与 01 一致、**不要改**：`ff_nar2022.lam` 逐字不变、topo 段 50 bead / softA=2.0 /
softMem=20.0 / window=`behind`、`nve` + `langevin 1.0 1.0 1.0`、`timestep 0.01`、
`seed = seed_base + replica_id`。

## 验收

**硬判据**：

1. **无 topo 段的对照跑必须检出 0 次穿越**——非零即检测器有假阳性。全步骤最重要的
   一条自检。（这条与已暂停的 H1/H3 对照结构无关，**不能一起砍掉**。）
   ✅ **B 档通过**：4 个对照跑各 8×10⁵ 个取样区间，全部 0 次；且无约束对照的
   81/81 帧结型恒为 `5_1`（全硬核链拓扑守恒）——检测器侧与物理侧两条独立证据。

   ⚠️ 措辞注意：判据是"**检出 0 次穿越**"，不是"B_topo = 0"。
   `n_pass = 0` 时 `B_topo` 是 **nan 而不是 0**（`observables._empty_result` 特意如此），
   否则对照跑会自动通过一个它根本没测的判据。
2. `B_topo(φ)` 趋势可判读：单调上升 / 有阈值 / 与密度无关。**三种都是结果**——测出 `B_topo ≈ 0`
   是有信息量的，它把假说空间压向 H2，届时再跟用户确认要不要开分支。
3. 与实验硬指标对照：WT/EQ 差异量级、打结概率随外力单调下降。

**便宜的自检**：无 confinement 组结果应与 01 的 `random` 组一致｜所有 bead 到球心距离全程 < R｜
`R_g` vs `R` 单调且大 R 端趋于自由链｜**穿越事件数随 φ 上升**（这正是要除掉的平凡效应，
看得到它才证明归一化是必要的）｜每次结型变化都有对应的检出穿越。

⚠️ **不要拿 1/80 拓扑简化因子卡验收**——那是几何选择组 H2 的基准。
⚠️ **别把"能拟合出 8 倍"当成 H1 被证实**——φ 是自由参数，两点拟一个比值总能做到。
有判别力的是曲线形状。报告里要写清哪些是拟合、哪些是预测。

## 算力

A / B 两档已完成。**C 档提交前仍要报计划等确认**
（2026-08-12 那次"6 小时完全自主"的授权只覆盖那一次）。

实测（16 并发，8×10⁶ 步 × 16 run）：**墙钟 2.2 h，0/16 失败**。
无约束约 1500 步/秒，φ=0.30 约 700 步/秒。压缩阶段 10⁵ 步全部一次成功。
磁盘：整批约 18 GB，其中 φ=0.30 的两个 run 各 2.3 GB 是"事件相邻构型"
（撞上 `frames_max=200000` 上限，截断步已记录）。

**C 档不能照抄原计划的"5–6 个 φ × 8 副本"**，B 档把它推翻了 ——
φ 网格要压到 [0, 0.03] 并加密，副本数要按 φ 反比分配。详见 [`plan.md` §11.4](plan.md)。

跑几小时以上一律带 `--resume`。

## 不属于 03 的

不做扭转 / 超螺旋（02、04 暂缓）｜不做 CTD 桥联（实验 2）｜不用 `max_density`（H2 的事）｜
不做开链｜不碰 `../forcefield/ff_nar2022.lam`。

做完之后：`../08-analysis/` 判读 → `../09-result/`。因 04 暂缓，05 原来"两组并排四选一"的
判读结构不适用了，**`08-analysis/README.md` 要相应重写**。
