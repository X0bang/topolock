# AGENTS.md

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`目录与命名约定.md`](目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

This file provides guidance to Codex (Codex.ai/code) when working with code in this repository.

## 仓库现状

粗粒化 MD + 拓扑蒙特卡洛，解释 *Nat Commun* 16:7239 (2025)：condensin I 与
topoisomerase IIα 协同在 DNA 上形成抗蛋白酶的 "lump"。

**当前进度：01、03、04 均已完成。** 04 的 implicit-spring / explicit-particles 两条模型线、
主批次、同口径统一分析和正式报告均已完成；explicit line 是后续主解释线，implicit line
保留为机制/工程对照。02 暂缓。05/06/07/08/09 按新路线待推进。10 已完成独立 environment
lock、核心 package/CLI、Phase 0 real-device gates 与 Phase 2 motor/test 基线（`229 passed +
30 subtests`）；Phase 1 的 G00/C0 equilibrium initialization 已验收，但 `300 tau_R` exposure
和 Phase 3 safe-activation 尚未验收，因此仍**不得写成 extrusion simulation 已完成**。既有 Level-1 共享模块**全部可用**
（`observables` / `build_ring` 已不再是 stub）。任何"跑一下试试"的请求，先查对应步骤报告。

**当前执行路线**（编号不重排）：

```text
01 → 03 → 04 → 10 → 05 → 08 → 06 → [仅有系统性残差时启动 07] → 09
```

06 必须包含 mutant/control、**恒力**和**去蛋白**两类 prospective validation。07 是 residual-
triggered fallback，不是默认必跑；只有 06 的 mutant、constant-force 与 protein-removal
held-out validation 完成后仍暴露跨副本稳定、不能由已建机制解释的系统性残差，才启动
geometry-selective H2 rule。

三份文档各管一摊，**别互相替代**：

| 文件 | 是什么 | 什么时候读 |
|---|---|---|
| `TopoLock-Projecr-Plan.md` | 科学计划书，**规格**（450 行中文） | 实现新物理之前。本文件的摘要是索引，不是规格 |
| `README.md` | 流水线全景 + 目录约定 | 认路 |
| `docs/00-README.md` | 代码讲解（8 篇） | 要动某个模块之前 |
| `01-baseline-repro/plan.md` | 步骤 01 的完整交接文档 | 要推进步骤 01 时，读这一份就够 |
| `04-exp2-ctd/outfile/report.md` | 04 两条模型线的主批次与统一分析 | 引用 CTD 结果或选主解释线之前 |
| `10-open-chain-condensin-II/{README.md,plan.md,AGENTS.md}` | 独立 open-chain prototype 的范围、phase gates 与工程约束 | 推进 10 之前必须读 |

**`docs/07-与设计文档的出入.md` 是重要的对账文件**：调研推翻了计划文档里的若干说法
（下面"外部依赖"一节列了最要紧的三条）。写代码时以 07 为准，不是以计划文档为准。

## 常用命令

```bash
source tools/common.sh            # 所有 bash 入口的第一行。设 PYTHONPATH，导出 LAMMPS_PY / ANALYSIS_PY / 各目录变量

bash tools/setup_external.sh      # 拉 external/ 两个仓库 + 编译 KymoKnot（单核几秒）
bash tools/check_portability.sh   # 可移植性 + 目录结构 + 阶段表三方一致性自检。改完代码必跑

"${LAMMPS_PY}"   lib/tests/test_passage.py     # 几何自检，纯 numpy，64/64，几秒
"${LAMMPS_PY}"   lib/tests/test_ctd.py         # CTD，30/30
"${ANALYSIS_PY}" lib/tests/test_observables.py # observables，51/51
"${ANALYSIS_PY}" lib/tests/test_kmt.py         # KMT，29/29
"${LAMMPS_PY}"   lib/tests/test_brackley.py    # explicit binder，56/56
"${ANALYSIS_PY}" <分析脚本>                     # 分析一律走这个环境（lammps 环境没有 scipy/matplotlib）

# 判型的双实现交叉验证。KymoKnot 侧直接读已有的 knot_series.tsv 不重算，零 CPU 成本
"${ANALYSIS_PY}" 01-baseline-repro/analysis/knot_crosscheck.py <批次名>
```

`lib/tests/` 的五个文件都是**手写断言脚本，不是 pytest**；直接用上面的对应 Python
environment 运行。2026-08-23 基线依次为 `64/64`、`30/30`、`51/51`、`29/29`、`56/56`。

**两个 conda 环境的分工**（`common.sh` 里可用 `TOPOLOCK_LAMMPS_ENV` / `TOPOLOCK_ANALYSIS_ENV` 覆盖）：

| 环境 | 用途 | 有什么 |
|---|---|---|
| `~/miniforge3/envs/lammps` | 跑 MD，`import lammps` 可用 | LAMMPS 20250722（ASPHERE/MC/RIGID/PLUGIN 全）。**没有 scipy** |
| `~/miniforge3/envs/md_analysis` | 跑分析 | numpy/scipy/pandas/matplotlib |

`lib/topolock/` 里的**纯计算层**（`paths` / `datafile` / `topo_segment` / `observables` /
`build_ring`）两个环境都能 import——它们不 `import lammps`、不起子进程。这条边界是刻意的，
别在这几个模块里引入 LAMMPS 依赖。

**不需要重新编译 LAMMPS。** 也不用 GPU、不用 MPI（理由见下）。

## 架构

### 阶段名 ↔ 目录名：代码里只写阶段名

映射集中在**两处**：Python 是 `topolock.paths.STAGE_DIRS`，Bash 是 `tools/common.sh`
的 `stage_dirname()`。`check_portability.sh` 会做三方比对（两张表一致 **且** 表里的目录
在磁盘上真实存在）。插入或重排步骤只改这两处。

```
baseline_repro → 01-baseline-repro     twist_calibration → 02-twist-calibration
h1_density     → 03-H1-density         exp2_ctd          → 04-exp2-ctd
exp3_conformation → 05-exp3-conformation  exp4_mutants   → 06-exp4-mutants
h2_rule        → 07-H2-rule
```

`08-analysis/` 和 `09-result/` 不进 LAMMPS 阶段表：前者是跨步骤分析，后者是最终交付，
在 `paths.py` 里各有独立常量（`CROSS_ANALYSIS_DIR` / `RESULT_DIR`）。

`10-open-chain-condensin-II/` 也不进阶段表，但原因不同：它是独立的 OpenMM + polychrom、
相对现有模型分辨率更细但仍属 coarse-grained 的 open-chain prototype，有自己的 phase、environment、CLI/test 与 output contract，
不是现有 LAMMPS driver 的一个 stage。**不要为 10 修改 `paths.py` 或 `tools/common.sh`。**
原 coarse Level 2（`0.2–1 kbp/bead`）仍是未来扩展，不能与 10 的 `5–20 bp/bead` 模型混称。

01–03 内部是 `infile / script / outfile / analysis` 四件套。04 因同时保留两种 CTD
模型，在 `CDT-implicit-spring-line/` 与 `CDT-explicit-particles-line/` 下各自再放一套
四件套；入口设置 `TOPOLOCK_STAGE_OUT` 防止串线，同时仍认 `TOPOLOCK_OUT`。

### 分层：`paths.py` 是全项目唯一的路径定义处

```
paths.py                      地基。改目录名不会挂，全靠它
   ├── 纯计算层（无 LAMMPS、无子进程，两个 conda 环境都能跑）
   │      datafile  topo_segment  build_ring  observables
   └── 外部进程封装层
          driver（常驻 LAMMPS 实例）    knots（KymoKnot 子进程）
                                        passage（消费轨迹，纯 numpy）
```

步骤脚本的固定 import 姿势（`<step>/script/xxx.py`，`parents[2]` 就是项目根）：

```python
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from topolock import paths
```

### 数据流

```
external/.../Eq.5_1.N1000.data  ─┐
forcefield/setup_nar2022.lam    ─┤→ driver.run_simulation(RunSpec, out_dir)
forcefield/ff_nar2022.lam       ─┘      常驻 LAMMPS 实例，主循环：
                                        run chunk → 掷骰子 → topo 段重定位 → 记事件
        ↓
<step>/outfile/<tag>/{spec.json, traj.lammpstrj, topo_log.tsv, log.lammps}
        ↓
knots.identify_trajectory()  → 结型序列       ┐
passage.detect_trajectory()  → 穿越事件序列   ┴→ observables → B_topo
```

**`driver` 用常驻 LAMMPS 实例，不走上游的 write_data→外部 C++→clear→read_data 循环**
（那样上游产生了 288 GB 日志）。topo 段重定位用 LAMMPS 的 `set` 命令在 Python 里完成。

**上游的 `fix topo2` 不移植**，决定性理由：它在 `init()` 里硬拒绝任何 dihedral/improper
style，而步骤 02 的 Brackley Model 1 扭转项**就是两个 dihedral harmonic**。

### 模块状态

| 模块 | 行数 | 状态 | 说明 |
|---|---|---|---|
| `paths.py` | 256 | ✅ | 全项目唯一路径定义处 |
| `datafile.py` | 1074 | ✅ | LAMMPS data 无损往返 + dump 读入 + 续跑 part 文件拼接 |
| `topo_segment.py` | 285 | ✅ | 选段 + 生成 `set` 命令 + 从类型反推 `loc` |
| `driver.py` | 897 | ✅ | 常驻 LAMMPS 实例主循环 + 断点续跑 |
| `knots.py` | 386 | ✅ | KymoKnot 子进程封装 |
| `knots_pk.py` | 372 | ✅ | pythonknot 封装 = **第二个独立判型实现** + 合成结因式分解。故意不复用 `knots.py` |
| `passage.py` | 548 | ✅ | 穿越事件几何检测（精确 CCD），64/64 自检。2026-08-12 加了包围球粗筛，mode="any" 4.14 → 1.00 ms |
| `observables.py` | 462 | ✅ | 2026-08-12 落地：`p_knot` / `passage_statistics`（B_topo + bootstrap）/ `writhe`。`twist` / `linking_number` 仍是 02/04 的事，明确抛异常 |
| `ctd.py` | 267 | ✅ | driver-managed implicit spring 桥联。`test_ctd.py` 30/30。⚠️ 桥的驻留时间是 `ctd_k_off`，**不是** `topo_rate` |
| `kmt.py` | 114 | ✅ | KMT 拓扑保持化简。φ≥0.05 判型跑得动的前提 |
| `build_ring.py` | 228 | ✅ | 2026-08-12 落地 `build_plain_ring`（环面盘绕曲线，构造上保证 unknot）。`build_twistable_ring` 属于暂缓的 02 |

步骤 01 的三个脚本都已跑通：`script/run_baseline_repro.py`（510）、
`analysis/knot_decay.py`（301）、`analysis/check_artifacts.py`（327）。

步骤 03 的生产扫描与分析已经完成；主要结果是对称规则下 `B_topo(φ)` 单调上升并在
`φ≈0.007` 变号。

步骤 04 已分为 `CDT-implicit-spring-line/` 与 `CDT-explicit-particles-line/`，两线的
pilot、主批次和统一分析均已完成；入口分别是
`04-exp2-ctd/CDT-implicit-spring-line/script/run_exp2_ctd.py` 与
`04-exp2-ctd/CDT-explicit-particles-line/script/run_brackley.py`。
同口径终点显示 implicit P1 的首个 bridge 档已接近饱和，explicit B-transition 在
`N_prot≈20–30` 保留可解析 crossover；剂量轴 `N_bridge` 与 `N_prot` 不能直接换算。
详见 `04-exp2-ctd/outfile/report.md`。02 暂缓；05/06/07/08/09 尚待按当前路线推进。

`driver.py` 为 03 新增的三个能力（01 取默认值时行为**逐字不变**）：
`passage_every`（进程内穿越检测，只写事件不写轨迹）、`topo_enabled`（无 topo 段对照跑）、
`compress_steps`（把链压进球形笼子 —— 上游构型 max|r| = 36.7σ，装不进任何一个笼子）。

## 建模上几个不可省的约定

计划文档里明确推翻过初版方案的地方，写代码时特别容易退回错误做法：

- **两级尺度不要混用**（文档九节）。Level 1（σ=2 nm，短片段）只用于标定 knotting kernel；
  Level 2（0.2–1 kbp/bead）跑长时程。Level 1 采样不到实验的 20 分钟时标。
- **kernel 只回答"什么时候该尝试一次 passage"，不回答"这次 passage 的拓扑后果"**
  （文档四节 + 5.5 节）。结型是全局拓扑量，不能由局部构象量参数化——穿越后的结型必须由
  全局拓扑追踪显式判定。让 kernel 直接输出结型是设计错误。
- **几何压实与拓扑锁定是两件可分离的事**（核心假说）。任何模块把"结构塌缩"和"打结"混为
  一谈就是错的。三个实验突变体正是分离证据：Y803F（能凝聚不能锁）、ΔCTD（不能凝聚）、
  condensin EQ（能锁但概率低约 8 倍）。
- 🔴 **~~扭转自由度不能省~~ —— 这条已于 2026-08-12 撤销，当前路线明确不以超螺旋解释主结果。**
  原理由是"省掉就分不了 WT/EQ、产生不了手性"，但查证被解释的实验后两条都不成立
  （见 [`docs/07`](docs/07-与设计文档的出入.md) C4）：底物两端各只挂**一个** biotin，
  单点锚定可自由旋转，**存不住超螺旋**；论文把 WT/EQ 差异归因于 **lump 尺寸**，
  并明说未观察到手性偏好。
  `03-H1-density/` 中用 `sphere_radius` / `φ` 表示 WT/EQ 尺寸差，只是已经完成的
  **Level-1 legacy proxy**，用于证明密度可跨越拓扑阈值。集成主模型不再把它当作 WT/EQ
  的机制实现：**WT = active extrusion；EQ = frozen / zero-speed motor**，被动 clamp 语义
  作为对照保留。这样差异来自 active contour feeding，而不是事后指定两个 confinement。
  扭转本身将来仍要做（它改变构象系综与 juxtaposition 几何），但**理由要换，且不是现在**。
- **CTD 不用弥散 DNA–DNA 平均场吸引（原模型 A 已删）。** 04 已完成两条可审计模型线：
  driver-managed implicit springs 是非平衡、强制价数的机制对照；Brackley-style explicit
  particles 提供 thermodynamic concentration axis，作为后续主解释线。后者目前仍是 generic
  isotropic binders，未与 catalytic core tether 成完整 topo IIα，也没有严格 valence cap；
  不得把 `N_prot` 直接映射成 pM 或把它说成完整 CTD 分子模型。
- **lump 的 20 分钟持久性来自结这个拓扑锁，不来自桥联能量阱。** 靠调深 ε_CTD 维持结构的
  实现都跑偏了。ΔCTD 突变体实现为 τ_res↓、ε_CTD→0，**不是 k_pass=0**。
- **拉伸用恒力，不是固定端点距离**（2.6）。基准 0.07±0.02 pN，高值 1.2±0.33 pN。
- **超螺旋符号需要核对，不能照搬。** ΔLk ≈ −0.6/step 测的是单步瞬时扭转，与 condensin
  净正超螺旋的经典结论不是同一测量语境。
- **一旦对开链作 topology claim，结型判定必须跨至少三种闭合方案交叉验证**，结核定位用
  bottom-up 而非 top-down
  （八节）。⚠️ 但 KymoKnot 的 CLI **只暴露了最小干扰闭合一种**（`-c` 被解析了但分派代码
  是注释掉的），三闭合交叉验证用 CLI 做不到。现有 Level 1 全用 ring，不受影响；10 的 v0
  明确是 extrusion-only、不作 knot/TopoII claim。进入 10 的未来 TopoLock coupling 前必须解决。

## 强制的对照结构

- **主路线先用 symmetric passage rule。** 03/04/05/08 不得预置角度、手性或 hooked-
  juxtaposition 偏好；这样 geometry/CTD/extrusion 的作用才可归因。
- `03-H1-density/` 内部必须保留 passage-off 对照：应检出 0 次 passage，此时 `B_topo`
  是 `nan`，不是 0。这是 detector false-positive 自检。
- **H2 不是并行必跑臂。** 只有 10+05+08 的 symmetric model 冻结、且 06 的 mutant、
  constant-force、protein-removal held-out validation 完成后，仍留下跨副本稳定、方向一致且
  不能由 density/geometry/CTD 解释的 residual，才启动 07 的 geometry-selective rules。
- `1/80` topology simplification factor 只用于 07 启动后的 H2 self-check，不能卡 01–06。

H3/H4 与 active supercoiling 路线已经撤销；它们只可出现在明确标为历史的对账记录里。

## 外部依赖：只读复用

`external/` 由 `tools/setup_external.sh` 拉取，**被 gitignore，改了会在下次 setup 时静默
消失**。需要改上游行为，在 `lib/topolock/` 里包一层。

| 来源 | 用途 |
|---|---|
| `topo2-lammps-implementation`（NAR 50:4659, 2022） | topo II 软核段实现 + N=1000 的 3_1/5_1 平衡构型 |
| `KymoKnot`（EPJ E 41:72, 2018） | 结型识别与结区定位。**结区定位以它为准**（bottom-up） |
| `pythonknot`（组内，pip 装进分析环境） | **第二个独立判型实现**，交叉验证用。见下 |
| Brackley et al., JCP 140:135103 (2014) | 可扭转链 Model 1 的力场形式，**不需要代码** |

### pythonknot：判型的第二判据

`pip install pythonknot==${PYTHONKNOT_VERSION}`（版本钉在 `common.sh`），
`tools/setup_external.sh` 会自动装并自检。只装分析环境；`knots_pk` 的 import 是软失败，
lammps 环境没有它照常跑。

**为什么值得并存**：两者独立到骨子里——不同语言、Alexander 两点求值 vs 完整多项式、
893 条数对表 vs 251 条多项式表、最小干扰闭合 vs 凸包闭合、bottom-up vs top-down 二分。
所以"两边逐帧一致"是有信息量的，不是同一算法跑两遍。实测 `C-1e8x8` 批次
**1616 帧 100% 一致**（`01-baseline-repro/analysis/knot_crosscheck.py`）。
而且它快约 **10³ 倍**（1.0 ms/帧 vs KymoKnot 打结帧 5.1 s），第二判据几乎不要钱。

⚠️ **一致 ≠ 正确**：两者都基于 Alexander 不变量，共享同一批盲区（手性、
Alexander 等价的不同结型）。手性仍然只能用结区平均 writhe 的符号做代理量。

⚠️ **`knot_size` 是 top-down 二分**，与文档八节要求的 bottom-up 相反，源码里还留着
一段补救 top-down 已知失效的补丁。**结区定位的生产结论一律以 KymoKnot 为准。**

⚠️ **Rust 后端源码不公开**（上游 `.gitmodules` 指向作者机器上的本地路径，
`clone --recursive` 必挂），仓库里那份 C++ 源码已不参与构建、**行为与 Rust 版不同**
（C++ 未命中返回空串，Rust 返回多项式）。只能装预编译 wheel，**版本必须钉死并记进结果**。
源码留档在 `~/src/pythonknot-src`。仓库没有 LICENSE。

### ⚠️ 计划文档在这三处是错的

1. **计划文档 2.4 / 2.5 / 九节都写「PNAS 116:8149 (2019) 开源代码可直接复用」——不存在。**
   该文只说 "simulations performed in LAMMPS"，补充材料只有视频。真正公开的是同组后续
   NAR 2022 的仓库。
2. **上游的穿越机制跟计划文档 2.4 节设计的判据不是一回事。** 它不做逐对距离/夹角判定，
   而是把 topo 结合段换成另一种原子类型、对该类型用 `pair_style soft` 代替 WCA。
   这**相当于**规则一（对称），正是实验 1 要的那条。*保留意见*：软核规则的穿越尝试率隐含
   依赖局部密度与构型，跟"固定常数 p₀"严格说不等同，解读结论时要记住。
3. **可扭转链不需要自定义 LAMMPS 代码。** Brackley Model 1 原文明确写标准内置功能即可
   （`fix rigid` + `angle` + `dihedral`）。只有 Model 2（椭球）才需要自定义 angle style。

计划文档原先提到的 polychrom coarse Level 2 仍是未来范围；当前新建的
`10-open-chain-condensin-II/` 虽也使用 OpenMM + polychrom，却是独立的、相对更细但仍属 coarse-grained 的
open-chain prototype，不承接 Level-1 kernel，也不代表原 coarse Level 2 已经实现。

## 踩过的坑（写错了不报错，结果静默错掉）

1. **`type 5` 不是"topo 段边界"，是"topo 刚离开的段"**——一次跳跃的记忆（A=20 k_BT，
   挡住穿回去）。字段名是 `soft_mem` 不是 `soft_edge`。
2. **穿越主通道是 (1,4) 不是 (4,4)**：穿过去的是自由 DNA。实测 r=0.5σ 时
   `E(1-4)=E(4-4)=2.34`、`E(4-5)=E(1-5)=23.41` k_BT、`E(1-1)=16129`。
3. **`pair_coeff` 的 `*` 只展开上三角**（`for j = MAX(jlo,i)`），所以 `* 4` 从不触及
   (4,5)——(4,5) 的高势垒完全来自 `* 5`。两行集合不相交，顺序无关；真正的风险是**漏写
   `* 5`**，那样 (4,5) 静默退回 LJ 硬核。
4. **topo 重定位三步顺序不能颠倒**：`5→1`，然后 `4→5`，然后 `新段→4`。反了记忆机制失效。
5. **KymoKnot 会把合成结误标成素结**（3_1#3_1 报成 8_20）。行列式数值本身是对的——
   **下游统计一律以 `(adet1, adet2)` 数值对为准，不用字符串标签**。
   ✅ **现在有解了**：pythonknot 查表未命中时会把 **Alexander 多项式原样吐出来**，
   而合成结的 Δ 就是各分量之积，必然未命中。`knots_pk.factor_composite()` 拿多项式
   分解回素结组合。⚠️ 分解**不唯一**（3_1#5_1 的多项式同时等于 Δ(3_1)·Δ(10_132)，
   因为 10_132 与 5_1 的 Alexander 多项式相同），返回的是候选集，最终判读要结合体系背景。
6. **KymoKnot 的 `-m` 必须设 200**：默认 1000 会分配 1.75 GB 且与链长无关，
   31 GB 的共享机上多开几路就打死。`knots.py` 的 `DEFAULT_MEMLEN` 已带。
7. **KymoKnot 区分不了左右手三叶结**（Alexander 行列式对两者相同）。手性只能用结区平均
   writhe 的符号做代理量，不是严格不变量，结果里必须标注。
8. **喂 KymoKnot 的坐标必须 unwrapped**，且必须**沿链顺序**（不一定等于 atom id 顺序）。
   折叠坐标会造出跨盒子假 bond，拓扑全错。
9. **上游漏调 `srand`**，64 个副本 topo 位置完全相同——那是 bug，不要照抄。本项目用
   `seed_base + replica_id`。
10. **上游 `0.InitialConfigurations/` 下只有 `Eq.5_1.N1000.data` 是 N=1000**，其余
    `Equilibrated.*` 全是 N=2000（上游 README 自己写错了）。没有 N=1000 的 3_1 构型。
11. **`setup_external.sh` 里 qhull 打印的 `QH6075 qhull input error` 不要紧**，是 qhull
    自己 Makefile 的冒烟测试，前缀 `-` 让 make 忽略了。

## 当前路线与完成边界

> 🔴 **当前主线不做超螺旋归因。** `02-twist-calibration/` 保留并暂缓；未来重启时，
> 必须用新的科学理由，不能恢复已经被实验边界推翻的 ΔLk 叙事。

已完成的证据链是：

```text
01 baseline → 03 Level-1 density threshold → 04 CTD implicit/explicit comparison
```

下一段按以下顺序推进，**不要按目录编号自行重排工作**：

```text
10 open-chain active extrusion
  → 05 conformation/geometry controls
  → 08 cross-model integration + freeze main model
  → 06 mutant/control + constant-force + deproteinization predictions
  → 07 only if systematic residuals remain
  → 09 final figures/report
```

模型边界：

- 03 的 `sphere_radius` / `φ` 是已完成的 Level-1 legacy proxy，不再承担集成 WT/EQ 机制；
- 集成主模型中 WT 用 active extrusion，EQ 用 frozen / zero-speed motor；
- 10 的 v0 只验证 extrusion 与 3D/2D loop-growth response，不加入 TopoII、CTD、knot typing；
- 05/08 负责在预先规定的对照下连接 Level-1 与 open-chain evidence，不能悄悄重调已冻结参数；
- 06 的硬指标包括 WT/EQ、catalytic-dead、ΔCTD，打结/锁定随恒力升高而下降，以及移除
  condensin/CTD 后只有拓扑锁保留；
- 07 只有在上述主模型留下跨副本稳定、方向一致的 residual 时才获准启动；
- 原 coarse Level 2、几何选择性 H2、连环/writhe 联合追踪与完整 open-chain topology
  coupling 仍属后续扩展，不能因 10 已建目录就宣称完成。

## 工作约定（用户明确要求，优先级高于技术细节）

- **提交需要 GPU 或大量 CPU 的任务前，先跟用户说，等确认再跑。** 包括 MD 模拟、参数扫描、
  批量分析、大型编译。先跑 `nvidia-smi` / `free -g` 看当前占用（只读探测不用问），
  再给出计划：命令、副本数、并发数、预计内存和墙钟。并发上限默认 **24**（2026-08-15 用户改的，原为 16）。
- **所有脚本必须可移植。** 目录改名或整体搬移后必须原样可用。路径一律从脚本自身位置推导
  （Python 走 `topolock.paths`，Bash 走 `tools/common.sh`），**禁止出现
  `/home/boyue/project/topoLock-*` 这类字面量**——目录名带日期版本号，改名是常态。
  改完跑 `bash tools/check_portability.sh`。
  （`docs/` 和 `AGENTS.md` 里讨论绝对路径是正当的，该检查只扫 `.py/.sh/.lam/.yaml`。）
- **可重跑**：每次运行把 config、seed、代码版本写进输出目录（`driver` 的 `spec.json` 已做）。

## 本机运行环境要点

全局 `~/.Codex/AGENTS.md` 有完整机器约束，这里只提与本项目直接相关的：

- **Level 1 全程 CPU，不用 GPU 也不用 MPI。** N ~ 10³ bead 的珠簧链，GPU kernel 启动开销
  远大于计算；副本之间天然并行，**单核跑一个副本才是对的形态**。跨核并行单个体系没有收益。
- **吞吐随并发下降，估墙钟别用单核数**：单核 4586 步/秒，**16 并发只剩约 1700 步/秒/进程**
  （16 个 LAMMPS 实例争内存带宽和 L3，不是核不够）。按 16 并发算：10⁷ 步 = 1.6 h，
  10⁸ 步 = 16 h/副本。`run_baseline_repro.py --dry-run` 已按并发数插值，直接看它的估计。
  单个 LAMMPS 实例内存 < 100 MB，KymoKnot 带 `-m 200` 是 75 MB/进程。
- **跑几个小时以上的批次一律加 `--resume`。** `driver` 每 `dump_every` 步存一次
  LAMMPS restart + numpy RNG 状态，没有 checkpoint 就从轨迹末帧热重启。续跑段写成
  `traj.part1.lammpstrj` 这类新文件而**不追加**（被 kill 的 run 可能停在半帧上），
  读取用 `datafile.read_run_trajectory()` 自动拼接。2026-08-11 机器在连续 167 天后重启，
  把跑了 9 小时的批次全打掉过一次。
- **分析可能比 MD 还贵**：KymoKnot 打结帧约 5.1 s/帧，unknot 帧 0.015 s/帧。dump 越密不是
  越好。`knots.identify_frames(max_stride=50)` 有 5× 加速（结区边界差约 1%），
  `-1` 有 42× 但结区定位明显失真——只在"仅需结型"时用，且要先实测比对。
- **线程数上限按 32 取，不要照抄 `nproc` 的 64**（Threadripper 3970X 32 物理核 + SMT2）。
- 这是 13 人共享的机器，31 GB 内存，根分区只剩约 571 GB。开并发前先看 `nvidia-smi` / `free -g`。
- 若将来真要上 GPU：**必须用自编译的 `~/opt/lammps-gpu`**，conda-forge 的
  `lammps=*=cuda*` 在 2080 Ti 上跑不了（kernel 只编了 Maxwell，Kokkos 架构检查硬失败）。
- 上一条只约束 LAMMPS。10 使用独立 OpenMM + polychrom 环境，按其 Phase 0 先 benchmark
  CPU/CUDA；`N≈2.4k–9.7k` 可能 GPU underfill，不能预设 GPU 更快，也不能复用 Level-1
  `LAMMPS_PY` / `ANALYSIS_PY` 的依赖边界替代 10 自己的 environment lock。
- 步骤 10 的环境是 `~/miniforge3/envs/topolock-polychrom`。推荐始终用
  `~/miniforge3/bin/conda run -n topolock-polychrom <command>`；当前基线为
  `229 passed, 30 subtests passed`。Phase 0 `r7` 已在 CUDA 12.6 NVRTC preload 下通过
  real-device gate；locked CUDA 12.9 直接运行仍会触发 unsupported PTX，不能漏掉 preload。
  Phase 1 的 `4×8M` fixed-end shape gate 与 `4×1 ns` FENE burn-in gate 已通过；这只验收
  equilibrium initialization。physical relaxation time 尚未选择，不能把 0 crossing 写成
  `300 tau_R` gate pass。
  双端 tether 的 relaxation 以 chord-relative Q1–Q3/Rg 审计，禁止用 end-to-end ACF。
  Phase 3 dry-run 还显示立即激活 E2 slip-link 约 `105451 kBT`，runtime executor 未实现
  pre-equilibration→capture recheck→stiffness ramp 前禁止 coupled MD。
  Phase 1 长 run 已支持 exact binary checkpoint/resume（含 integrator RNG 与 CCD continuity）；
  `--resume-from` 必须配 parent run 外的新 `--out`，禁止修改 parent。portable XML 不保证 RNG exactness。

## 文献引用规范

采用"题目 + 期刊 + 年份"格式，**不列作者姓名**。标题未核实的如实标注"标题未能核实原文"。
跨语境引用（如把转录场景的结论类比迁移到 condensin 体系）必须在正文保留语境说明。
