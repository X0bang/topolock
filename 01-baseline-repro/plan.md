# 01-baseline-repro 实施方案

<!-- Agent 必读 -->
> **Agent 接手前必须先读根目录背景文档**（不得只看本目录）：
> [`README.md`](../README.md) 项目总览与状态｜[`AGENTS.md`](../AGENTS.md) 当前工程约束｜[`CLAUDE.md`](../CLAUDE.md) 跨 Agent 背景｜[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学计划｜[`目录与命名约定.md`](../目录与命名约定.md) 路径、命名与权威顺序。
> 必须在 planning、editing、running、reviewing 或 reporting 前读完；冲突按权威顺序和最新实测/正式报告处理。
<!-- Agent 必读 -->

> 这份文件是**给接手推进这一步的人的完整交接**：背景、现状、
> 要写什么、怎么验收、有哪些坑、以及哪些事必须先问用户。
>
> 读完这份就能动手，不必先通读 `docs/`。需要深挖时各节都给了指路。
>
> 相关：[本步骤 README](README.md)（速查）｜[顶层 README](../README.md)（流水线全景）｜
> [`docs/08-下一步.md`](../docs/08-下一步.md)（路线图与算力）｜
> [`docs/06-第三方代码.md`](../docs/06-第三方代码.md)（上游细节）｜
> [`docs/07-与设计文档的出入.md`](../docs/07-与设计文档的出入.md)（已推翻的假设）

---

> ## ✅ 这一步已于 2026-08-11 完成
>
> 下面的"要写什么 / 任务清单"是**当时的施工方案，现在全部做完了**，保留是为了留下
> 设计取舍的记录。要看结论直接跳 [§5.4 验收判据](#54-验收判据)。
>
> 生产批次 `outfile/C-1e8x8/`：10⁸ 步 × 8 副本 × 2 组 = 16 run，16 并发，
> 墙钟 9.0 h，0/16 失败，`check_artifacts.py` 162/162 全过。两条主判据都对上：
> 结型单调向简 5₁ → 3₁ → unknot；`static` 中位半衰期 3.05×10⁷ 步 vs `random` 1.5×10⁶ 步，
> **约 19×**。**结论：链路可信。**

---

## 0. 一句话

**用上游已发表的体系、上游的力场参数、上游的初始构型，跑出上游报告过的现象，
以此证明我们这套「MD 引擎 + 拓扑分析」链路本身是可信的。零新物理。**

---

## 1. 背景

### 1.1 这个项目在做什么（为什么会有 01 这一步）

TopoLock 要用粗粒化 MD + 拓扑蒙特卡洛解释一篇单分子实验（*Nat Commun* 16:7239,
2025）：condensin I 与 topoisomerase IIα 协同在 DNA 上形成抗蛋白酶的 "lump"。
核心假说是**几何压实与拓扑锁定（打结）是两件可分离的事**，要在四个机制假说
（H1 密度 / H2 几何选择 / H3 扭转 / H4 组合）之间做判别。

判别的核心测量量是

    B_topo = P_create − P_remove        （每次链段穿越平均净制造多少个结）

这是一个**很小的统计偏置**：它是两个条件概率相减，误差会放大，而且分母是
"穿越事件总数"而不是帧数。要相信这样一个量，前提是整条链路——MD 积分、
topo 段的软核穿越机制、结型判定——每一环都没有静默错误。

**所以有了 01。** 它不产生任何科学结论，它的产出是一句话："链路可信 / 不可信"。
如果连别人已发表的东西都跑不出来，我们后面 03/04 跑出的 B_topo 就不可解读。

> 这一步在计划文档 `TopoLock-Projecr-Plan.md` 里**没有对应章节**——它是纯工程验证，
> 是实施时补进来的。别去文档里找它的规格。

### 1.2 要复现的是谁

> *Dynamic and facilitated binding of topoisomerase accelerates topological relaxation*
> **Nucleic Acids Research** 50(8):4659–4668 (2022)
> 代码：`git.ecdf.ed.ac.uk/ygutier2/topo2-lammps-implementation`
> （已在 `external/topo2-lammps-implementation/`，由 `tools/setup_external.sh` 拉取）

体系：一条 7.2 kbp 的**无扭转（nicked）质粒**，做成 1000 个 bead 的闭环，
σ = 2.5 nm ≈ 7.3 bp，FENE 键，`angle_style cosine` K = 5.0（即 l_p = 5σ）。
topo II 结合的那 50 个 bead（≈360 bp）换成另一种原子类型，对它用**软核势**
代替 WCA，于是链段能以 ~exp(−ΔE) 的概率互穿。

他们的结论：topo II 的结合**越动态、越被密度促进**，拓扑弛豫越快
（Static 最慢 < RandomJump < JumpToMaxDens 最快）。

### 1.3 "允许穿越"是怎么做出来的（整个项目最反直觉的一处设计）

DNA 不能穿过 DNA——除非有 topo II 把它剪开。在 MD 里这件事用**换势函数**实现，
不是用什么碰撞检测：

```
pair_style  hybrid lj/cut 1.12246 soft 1.12246
pair_coeff  * * lj/cut 1.0 1.0 1.12246     # 自由 DNA：WCA，r→0 时 E 发散，穿不过去
pair_coeff  * 4 soft ${softA}   1.12246    # softA = 2.0
pair_coeff  * 5 soft ${softMem} 1.12246    # softMem = 20.0
```

`pair_style soft` 的 E = A[1 + cos(πr/r_c)]，r→0 时收敛到 **2A**（有限！）。
所以 A = 2 k_BT 的段，穿越势垒只有 4 k_BT，热涨落就能翻过去。

三种原子类型的语义（读上游 C++ 源码确认的，**跟直觉不一样**）：

| type | 含义 | 势 | 能不能被穿 |
|---|---|---|---|
| 1 | 自由 DNA | WCA（硬） | 不能（r=0.5σ 时 E(1-1)=16129） |
| 4 | topo II **当前占据**的段 | soft A=2 | **能**（E(1-4)=2.34） |
| 5 | topo II **刚刚离开**的段 | soft A=20 | 实际不能（E(4-5)=23.41） |

- **type 5 不是"段边界"**，它是**一次跳跃的记忆**：topo 跳走后旧段先变 5，
  直到**下一次**成功跳跃才恢复成 1。防止刚穿完立刻穿回去。
- **穿越主通道是 (1,4)** ——自由 DNA 穿过 topo 抓住的那段，不是 (4,4)。
  这一点直接决定了 `passage.py` 该检测哪些键对（见 [07 的 A11](../docs/07-与设计文档的出入.md)）。
- 这条规则**不带角度、弯折、手性偏好**，即计划文档 2.4 节的「规则一：随机近接规则」,
  正是后面实验 1 强制要求的**对称规则**。选它作起点不是妥协，是正好合适。

> ⚠️ **`*` 通配符只展开上三角。** LAMMPS `Pair::coeff` 的内层循环是
> `for (j = MAX(jlo,i); j <= jhi; j++)`，所以 `* 4` 只写 (1,4)(2,4)(3,4)(4,4)，
> **从不触及 (4,5)**；(4,5) 的高势垒完全来自 `* 5` 那一行。两行集合互不相交，
> 先后顺序无关。真正的风险是**漏写 `* 5`**——那样 (4,5) 退回 LJ 硬核，
> 数值上仍挡得住，但机制与设计不符，而且不报错。

### 1.4 topo 段怎么挪：两种策略，01 都要跑

| 策略 | 做法 | 生物学图景 |
|---|---|---|
| `static` | t=0 随机选一处，**之后永不移动** | topo II 抓上去就不松手 |
| `random` | 每 `chunk` 步掷一次骰子，以概率 `rate` 跳到沿链**随机**新位置 | 自由扩散、随机结合 |

（上游还有第三种 `max_density`，跳到密度最高处，对应假说 H1。
`topo_segment.py` 已经实现，但 **01 不跑它**——它引入了对密度的偏好，
不属于"零新物理"的复现基线。）

重定位的三步**顺序不能颠倒**（`topo_segment.set_commands()` 已经实现对了）：

```
1. 所有 type 5 -> type 1     抹掉上上次的记忆
2. 所有 type 4 -> type 5     这次离开的段变成记忆
3. 新段        -> type 4
```

先做 2 再做 1 会把刚写进去的 5 立刻抹掉，记忆机制静默失效。

---

## 2. 现状盘点：什么能跑，什么缺

### 2.1 已经跑通并验证过的（✅）

端到端链路做过冒烟测试，实测结果：

| 项 | 结果 |
|---|---|
| 速度（单核） | **4586 步/秒**（N=1000，无 confinement） |
| 速度（16 并发） | **约 1700 步/秒/进程** ← 争内存带宽和 L3，不是核不够 |
| 末帧原子类型分布 | `{1: 900, 4: 50, 5: 50}` ← 恰好一个 topo 段 + 一个记忆段，retype 正确 |
| 首帧键长 | 0.875–1.139 σ（盒子 160σ，确认 unwrapped 坐标解对了） |
| 结型判定 | 5 帧全部判成 `5_1`（adet = (5, 31)），与初始构型一致 |
| 产物 | `spec.json` / `traj.lammpstrj` / `topo_log.tsv` / `log.lammps` 齐全 |

涉及的模块：

- `lib/topolock/paths.py` —— 全项目唯一的路径定义处
- `lib/topolock/datafile.py` —— LAMMPS data/dump 读写
- `lib/topolock/topo_segment.py` —— 选段 + 生成 `set` 命令
- `lib/topolock/driver.py` —— 常驻 LAMMPS 实例，主循环 run→掷骰子→挪段→run
- `lib/topolock/knots.py` —— KymoKnot 子进程封装
- `lib/topolock/passage.py` —— 穿越事件检测（01 不是必需，见 §5.6）
- `forcefield/setup_nar2022.lam` + `ff_nar2022.lam` —— 力场，照抄上游，一个参数没改
- `external/` 两个仓库已 clone，KymoKnot 三个 `.x` 已编译

### 2.2 缺的（🚧）—— 这就是本步骤要写的东西 ✅ **都已写完**

| 文件 | 状态 |
|---|---|
| `script/run_baseline_repro.py` | ✅ 写完并跑完生产批次 |
| `analysis/knot_decay.py` | ✅ 写完并跑通 |
| `analysis/check_artifacts.py` | ✅ 施工中补加的第三个脚本，162/162 |

`driver` 后来又加了**断点续跑**（§5.7）——不在原方案里，是被机器重启逼出来的。

**注意：`observables.py` 和 `build_ring.py` 虽然也是 stub，但 01 不需要它们。**
01 只看结型序列，不算 B_topo（那是 03/04 的事），也不自己建链（直接用上游构型）。

> `docs/08-下一步.md` §7 说"最要紧的一件事是把穿越检测搬进 driver 进程内"——
> **那件事不挡 01**。它挡的是 03/04（要算 B_topo 就要按 10 步间隔检测，
> 落盘是 1.6 TB/副本）。01 的结型分析用 10⁵ 步的稀疏 dump，磁盘完全够。

---

## 3. 体系与参数（全部已定，不要改）

配置文件：[`infile/baseline_repro.yaml`](infile/baseline_repro.yaml)，
它自己的注释里有完整的字段→`RunSpec` 映射表，写 loader 前先读一遍。

| 项 | 值 | 出处 |
|---|---|---|
| 初始构型 | `Eq.5_1.N1000.data`（5₁ 环面结，N=1000） | 上游 `0.InitialConfigurations/` |
| bead 数 | 1000 | 同上 |
| 力场 | FENE(30, 1.6, 1.0, 1.0) + `special_bonds fene` | `forcefield/ff_nar2022.lam` |
| 弯曲 | `angle_style cosine` K=5.0 | 同上 |
| pair | `hybrid lj/cut 1.12246 soft 1.12246` | 同上 |
| topo 段长 | 50 bead ≈ 360 bp | `topo_seg_len` |
| 软核势垒 | softA = 2.0，softMem = 20.0 k_BT | `topo_soft_A` / `topo_soft_mem` |
| 窗口 | `behind`，段落在锚点之前 `[loc−L, loc−1]` | 上游 Static/RandomJump 的约定 |
| 掷骰子 | 每 `chunk` = 1000 步，概率 `rate` = 0.1 → 平均每 10⁴ 步挪一次 | 上游 `rate=0.1` |
| 积分 | `nve` + `langevin 1.0 1.0 1.0`，`timestep 0.01` | 上游 |
| 平衡 | `n_equil = 0`（直接用已平衡构型） | — |
| placements | `[static, random]` 两组都跑 | 对照的全部意义 |
| 种子 | `seed_base = 20260809`，每副本 `seed_base + replica_id` | — |

**`n_prod` 和 `replicas` 是唯二待定的**，见 §6。上游是 5×10⁸ 步 × 64 副本，
本机跑不起（30 小时/副本）。

> ⚠️ **01 阶段一个参数都不要改。** 改了就不叫复现。特别是 `angle_coeff 5.0`——
> 上游注释里写着 "#20 sigma for realistic DNA"，即他们自己也知道 l_p = 5σ = 12.5 nm
> 比真实 dsDNA 的 50 nm 软 4 倍，但**生产跑用的就是 5.0**。这个映射矛盾记在
> [07 的 C1](../docs/07-与设计文档的出入.md)，是 **02 动手前要澄清的事，不是 01 的事**。

---

## 4. 数据流

```
external/.../Eq.5_1.N1000.data          上游平衡构型（只读）
        │
        │  ┌── forcefield/setup_nar2022.lam   （read_data 之前）
        ├──┤
        │  └── forcefield/ff_nar2022.lam      （read_data 之后）
        ▼
  driver.run_simulation(RunSpec, out_dir)     ← 常驻 LAMMPS 实例
        │      每周期：run 1000 → 掷骰子 → topo_segment.set_commands() → 记事件
        ▼
  outfile/<tag>/traj.lammpstrj   （id type xu yu zu，已 unwrapped，已 sort id）
  outfile/<tag>/topo_log.tsv     （每周期的 topo 段位置与是否移动）
  outfile/<tag>/spec.json        （完整规格 + 环境，可重跑）
        │
        ▼
  analysis/knot_decay.py
        │  datafile.read_dump() → 每帧 (1000,3) → knots.identify_trajectory()
        ▼
  <tag>/knot_series.tsv              逐帧：frame, step, adet1, adet2, label
  table/knot_decay.tsv               逐帧结型占比
  table/first_unknot.tsv             逐副本首次解结时间
  images/knot_decay.png              a 逐副本状态光栅 + b 首次解结时间
```

**关键：`driver.py` 里 dump 的是 `xu yu zu`（unwrapped）**，所以分析侧不用碰
image flag。KymoKnot 里没有任何 PBC 处理，喂折叠过的坐标会造出跨盒子的假 bond，
拓扑结果全错——这是最容易犯且最难发现的一类错。

---

## 5. 要写的东西

### 5.1 `script/run_baseline_repro.py` —— 派发器

**职责**：读 YAML → 展开成 N 个 `RunSpec` → 并发派发 → 收集清单。就这些。
不要在这里塞分析逻辑。

**YAML → RunSpec 不是一一对应**（YAML 是嵌套的、描述**一组** run；
`RunSpec` 是扁平 dataclass、描述**一次** run）。**不能 `RunSpec(**yaml)`。**
完整映射表写在 YAML 自己的注释里，照着实现，并且：

- `chain.init_config` 只是文件名 → `data_file = paths.TOPO2_INIT_DIR / 它`
- `topo.placements` 是**列表**，是要展开的维度：每个取值 × 每个副本 = 一个 run
- `tag = f"{placement}_rep{i:02d}"`，`seed = seed_base + i`
- 校验 `chain.model == "plain"`，不匹配就报错退出（01 不用可扭转链）
- **遇到 YAML 里不认识的 key 要报错**，不要静默忽略——静默忽略意味着改了参数
  却没生效，而且不报错

**输出布局**：

```
01-baseline-repro/outfile/
├── report.md                 结果报告（人写的，唯一进版本库的产出）
├── A-smoke/                  ← 一次提交 = 一个批次
│   ├── manifest.json         本批次清单：config 快照 + 每个 run 的 tag/seed/状态/耗时
│   ├── table/                批次级派生物按类型分目录（paths.BATCH_SUBDIRS）
│   ├── images/
│   ├── log/
│   ├── static_rep00/         spec.json  traj.lammpstrj  topo_log.tsv  log.lammps
│   └── random_rep00/
└── 20260810-1900/            ← 不给 --batch 时按时间戳命名
    ├── manifest.json
    ├── static_rep00/ … rep03/
    └── random_rep00/ … rep03/
```

输出根一律走 `paths.outfile_dir("baseline_repro")`——它认 `TOPOLOCK_OUT`
环境变量，可以把几十 GB 的产物挪到别的盘而不改代码。批次目录由
`paths.batch_dir(stage, batch)` 拼；分析脚本不给 `--batch` 时取
`paths.latest_batch(stage)`（按 mtime 最新的一批）。

**为什么套一层批次，而不是给每个 run 的名字加时间戳**（后者是想当然的做法）：
`--resume` 靠"目录名相同"认已完成的 run，名字每次都变就永远匹配不上；更糟的是
分析脚本扫的是所有含 `spec.json` 的目录，加时间戳只让旧产物**留下来而不是分开**，
于是 10⁶ 步和 10⁷ 步的轨迹会被平均进同一张图，长度不齐还会被静默截断——不报错，
结果是错的。所以 `--resume` 现在**要求同时给 `--batch`**，不给直接报错退出。

**并发形态**：**单核 × N 副本，用 `subprocess` 派发，每个副本一个独立解释器进程。**

- 不要用 `multiprocessing` 的 fork：LAMMPS 的 Python 模块在 fork 出来的子进程里
  初始化 MPI 是有风险的。脚本自身带一个 `--worker <tag>` 模式，父进程用
  `subprocess.Popen([sys.executable, __file__, "--worker", ...])` 拉起，
  顺带每个副本一份干净的 stdout/stderr。
- **不用 MPI**：单个 N=10³ 的体系跨核并行没有收益。
- **全程不用 GPU**：这个规模 kernel 启动开销远大于计算。

**必须有的 CLI**：

| 选项 | 用途 |
|---|---|
| `--dry-run` | 只打印将要提交的作业清单（tag / seed / 步数 / 预计墙钟），不执行。**默认先跑这个给用户看** |
| `--batch NAME` | 批次名，产出落在 `outfile/<NAME>/`。不给则按时间戳生成 |
| `--jobs N` | 并发上限，默认取 `TOPOLOCK_MAX_JOBS`（16） |
| `--n-prod N` / `--replicas N` | 覆盖 YAML，用于试跑。实际值仍会写进 `spec.json`，可复现性不受影响 |
| `--resume` | 跳过 `spec.json` 已存在且 `topo_log.tsv` 行数完整的 run。**必须同时给 `--batch`** |

### 5.2 `analysis/knot_decay.py` —— 结型衰减曲线

**跑在 `md_analysis` 环境**（要 matplotlib；`lammps` 环境里连 scipy 都没有）。
`knots.py` 和 `datafile.py` 都是纯计算/子进程封装，两个环境都能 import。

流程：

1. `datafile.read_dump()` 读 `traj.lammpstrj`，每帧取 `(1000, 3)` 的 `xu yu zu`。
2. **断言一次 contour order**：用 `datafile.contour_order()` 确认沿 bond 走一圈
   恰好是 atom id 1..N。上游那个文件满足，**但这不是 LAMMPS data 文件的普遍性质**
   （它的 Atoms 段本身就不是按 id 排的）。喂给 KymoKnot 的点必须是沿链顺序。
3. `knots.identify_trajectory(frames, chunk_size=200, memlen=200, seed=固定值)`。
   传**不重复**的 1000 个 bead，闭合点由 `knots.py` 自动补。
4. 逐帧写 `knot_series_<tag>.tsv`：`frame  step  adet1  adet2  label`。
5. 汇总：把同一 placement 的副本在同一时间点上平均，得 P(5₁)、P(3₁)、P(unknot)
   随步数的曲线，两组叠一张图。

> ⚠️ **统计一律以 `(adet1, adet2)` 数值对为准，不要只用字符串标签。**
> KymoKnot 的查表会把合成结误标成素结（3₁#3₁ → 报成 8_20）。
> 本阶段关心的 unknot (1,1) / 3₁ (3,7) / 5₁ (5,31) 都在安全范围，
> 但**看到 8_x / 10_x 要意识到它可能是低阶合成结**。

> ⚠️ **`-m 200` 不能省。** KymoKnot 默认 `-m 1000` 会分配 **1.75 GB**，
> 且与链长无关。31 GB 的 13 人共享机上开 16 路就是 28 GB，会把机器打死。
> `knots.py` 的 `DEFAULT_MEMLEN=200` 已经带上了，但**任何手敲的调试命令也要带**。

### 5.3 分析比 MD 还贵，这决定了 dump 间隔

KymoKnot 实测（单核，N=1000）：**打结帧 ~5.1 s/帧**，unknot 帧 ~0.015 s/帧。

所以 dump 越密不是越好——1000 帧的打结轨迹要 85 分钟分析，比 MD 本身还久。

**两个杠杆**（`knots.identify_frames` 的 `max_stride` 参数，即 KymoKnot 的 `-s`）：

| `max_stride` | 相对默认 | 结区定位 |
|---|---|---|
| 默认（N/50） | 1× | 准 |
| `50` | **5× 快** | 边界差约 1% |
| `-1` | **42× 快** | **明显失真** |

**01 只需要结型，不需要结区定位**，所以 `-s -1` 原则上是合法的 42 倍加速。
但别直接上——**试跑时用同一批帧对比 `-s -1` 与默认的结型序列是否逐帧一致**，
一致再切过去，并把这个对比记进 `analysis/`。定位失真会不会连带影响判型，
没有实测过，不要假设。

### 5.4 验收判据

**主判据**（这两条对上就算通过）：

1. **结型衰减的定性序列**：5₁ → 3₁ → unknot。允许偶发的反向跳变
   （软核穿越是可逆的），但趋势必须单调向简。
2. **`static` 明显慢于 `random`**：弛豫半衰期方向对即可。这是上游的主结论之一。

**不要求数值精确复刻**——上游用了 64 副本 × 5×10⁸ 步，我们跑不到那个采样量。

#### 实际结果（批次 `outfile/C-1e8x8/`，2026-08-11）✅ **两条都对上**

10⁸ 步 × 8 副本 × 2 组 = 16 run，16 并发，墙钟 9.0 h，0/16 失败。

| 步数 | `random` 仍打结 | `static` 仍打结 |
|---|---|---|
| 0 | 1.000（全 5₁） | 1.000（全 5₁） |
| 10⁷ | 0.250 | 0.750（5₁ 还剩 0.375） |
| 2×10⁷ | 0.000 | 0.500 |
| 5×10⁷ | 0.000 | 0.375（5₁ 还剩 0.125） |
| 10⁸ | 0.125 | 0.125 |

**中位半衰期：`random` 1.5×10⁶ 步，`static` 3.05×10⁷ 步，约 20×。**
> ⚠️ **口径**：这里的半衰期是"首次判为 unknot 的步数"的**中位数**（`knot_decay.py` 算的就是它）。
> 8 个 `static` 副本里有 **1 个到 10⁸ 步仍未解开**（右删失），所以真实中位数只会更大。
> 换口径数值会变（第 5 小值 4.2×10⁷、均值 4.1×10⁷），但**比值稳定在 19–21×**。
> 原始数据：`01-baseline-repro/outfile/tables/first_unknot.csv`


两组都走 5₁ → 3₁ → unknot，没有跳过 3₁ 直达 unknot 的情况。末段出现的
unknot → 3₁ 反向跳变（`random` 在 7×10⁷ 和 10⁸ 步各一次）符合软核穿越可逆的预期，
不违反判据。

注意 `random` 的半衰期是**上界**——第一个取样点（10⁶ 步）就已经过半，
真实值被 `dump_every` 的分辨率挡住了，只知道 ≤10⁶。要测准得单独跑一小批
密取样的，但方向已经足够判定，没有必要。

数据在 `table/knot_decay.tsv` 与 `table/first_unknot.tsv`，图是 `images/knot_decay.png`。

**辅助自检**（便宜，顺手都做了，任一条不过就是链路有问题）：

| 检查 | 期望 |
|---|---|
| 首帧结型 | 必须是 5₁，即 `(adet1, adet2) == (5, 31)` |
| 原子类型分布 | `|type 4| == seg_len` 恒成立；`|type 5| == seg_len − |上一段 ∩ 当前段|`（见下） |
| `topo_log.tsv` 的 `moved` 次数 | ≈ `n_cycles × rate`，按二项分布检验（`static` 组必须恒为 0） |
| 键长 | 全程在 FENE 合理范围内（约 0.8–1.2 σ），无爆链 |
| 副本独立性 | 不同副本的 topo 位置序列必须不同（上游 Static 那组因为漏调 `srand`，64 个副本位置全同——**那是 bug，别复制**） |

> ⚠️ **`|type 5|` 不是恒等于 `seg_len`。** 本文档早先版本写的"首次跳跃后恒为
> `{1:900, 4:50, 5:50}`"是**过强**的，2026-08-09 的 A 档冒烟已实测推翻。
> `set_commands(recycle=True)` 的三步是 `5→1`、`4→5`、`新段→4`，所以新段与上一段
> **重叠**的那几个 bead 刚被写成 5 又被改回 4：
>
>     |type 5| = seg_len − |上一段 ∩ 当前段|
>
> 随机落点下两段重叠的概率约 `(2L−1)/N ≈ 10%`（N=1000, L=50），也就是**约十帧
> 里会破一次**。实测 `random_rep00` 的 21 帧里第 20 帧是 `{1:906, 4:50, 5:44}`，
> 对应最后两段 `[886,935]` 与 `[842,891]` 重叠 6 个 bead。
> `analysis/check_artifacts.py` 已改成逐帧从 `topo_log.tsv` 反算应有的重叠再比对
> ——这比固定值**更强**，它同时验证了 retype 三步的顺序和落点记录的自洽性。

### 5.5 明确不做的

- **不测 B_topo**——那是 03/04 的事，需要 `observables.py`（还是 stub）
  和进程内穿越检测（还没写）。
- **不加 confinement**（`sphere_radius: null`）。
- **不跑 `max_density` 策略**——它引入密度偏好，不属于"零新物理"。
- **不拿 1/80 拓扑简化因子卡验收**。那是**几何选择组（H2）**的自检基准；
  对称软核规则原则上产生不了持续的方向性简化。见
  [07 的 B4](../docs/07-与设计文档的出入.md)。
- **不加 N=1000 的 3₁ 对照**——上游没有这个构型（只有 5₁ 是 N=1000，
  其余 `Equilibrated.*` 全是 N=2000，上游 README 那里写错了）。要做得自己平衡。

### 5.6 可选加分项：顺手验一次 `passage.py`

不是 01 的验收内容，但**成本极低、价值很高**：结型每变化一次，
`passage.py` 必须能检出对应的穿越事件。标定时在正控体系上验过
（结型变化 6/6 都有对应检出，0 违反；全硬核对照跑 400 个帧对检出 0 假阳性），
在真实复现轨迹上再验一次能提前暴露 03/04 的问题。

代价：需要一小段高频取样（10 步间隔），只对一个副本的一小段窗口做即可，
**不要对整条生产轨迹开 10 步 dump**（那是 1.6 TB/副本）。

**这一条最后没做**——C 档跑完两条主判据就已经通过，加分项不挡结论。留给 03/04 前做，
那时 `passage.py` 是关键路径，验它的收益比现在大。

### 5.7 断点续跑（原方案里没有，是被机器重启逼出来的）

2026-08-11 机器在连续 167 天后重启，把跑了 9 小时、进度 47% 的 C 档批次全打掉了。
不是代码问题，但暴露了一个真实风险：**几小时以上的批次没有任何抗中断能力**。
于是补了续跑，`--resume`（notebook 里 `RESUME = True`）。

**两条恢复路径**：

| 路径 | 触发条件 | 精度 |
|---|---|---|
| 精确 | 有 `checkpoint.json` + `restart.<step>.lmp` | LAMMPS 全状态 + numpy RNG 状态一起恢复 |
| 热重启 | 只剩轨迹 | 从末帧坐标重建 data 文件，速度按 Maxwell 重抽，`reset_timestep` |

checkpoint 每 `dump_every` 步写一次，写的顺序是**先 `write_restart` → 再原子替换
`checkpoint.json` → 最后删旧 restart**，任何时刻被 kill 都留下一对自洽的文件。

几处不显然但必须这么做的：

- **续跑段写成新文件（`traj.part1.lammpstrj`）而不追加。** 被 kill 的 run 可能停在
  半帧上，往后接就是脏数据。读取端 `datafile.read_run_trajectory()` 按 part 顺序
  拼接并丢掉重叠帧。
- **热重启要知道 topo 段现在在哪**，但被打掉那批连 `topo_log.tsv` 都没有
  （当时是跑完才写）。所以加了 `topo_segment.infer_loc()`，从末帧的 type-4 bead
  集合反推 `loc`（环上找唯一的头尾断点）。顺带把 topo_log 改成边跑边写。
- **续跑以各 run 自己的 `spec.json` 为准，不是 YAML 的当前内容。** 否则改过 YAML
  再续跑，一条轨迹前后半段参数不同还不报错。只有命令行显式给的 `--n-prod` /
  `--dump-every` 能覆盖——那正是"把跑短了的批次接长"的用法。
- **LAMMPS 的 restart 不保存 `fix langevin` 的 RNG 状态**，续跑时那条噪声流必然从头
  开始。所以热浴种子按 part 偏移（`seed + 10⁶ × part`），免得两段用同一串噪声。
  part 0 不变，从头跑的行为跟以前一模一样。

C 档最后就是靠热重启路径接上跑完的（那批没有 checkpoint），16 个 run 全部成功。

---

## 6. 算力：三档方案，**提交前必须报计划等用户确认**

**吞吐随并发下降**：单核 4586 步/秒，**16 并发只剩约 1700 步/秒/进程**
（16 个 LAMMPS 实例争内存带宽和 L3，不是核不够）。下表已按各档实际用的并发数算，
`--dry-run` 里的估计也是这么插值的。

| 档 | 步数/副本 | 副本数 | 并发 | 总墙钟 | 磁盘 | 目的 |
|---|---|---|---|---|---|---|
| **A 冒烟** | 10⁶ | 2 placement × 1 | 2 | ~4 min | ~10 MB | 验证派发脚本、产物齐全、分析链路跑通 |
| **B 试跑** | 10⁷ | 2 × 2 = 4 | 8 | ~1 h | ~80 MB | 看衰减有没有起步，据此定 C 档的步数 |
| **C 生产** | 10⁸ | 2 × 8 = 16 | 16 | **9.0 h（实测）** | 849 MB | 出验收结论 |

**建议按 A → B → C 走，C 档的步数等 B 的结果出来再定。**
盲目照抄上游的 5×10⁸ 是 82 小时/副本，16 个副本占满 16 个核跑三天半——
这台机器 13 个人共用，不值得在还没验证派发脚本的时候就压上去。

**实际走的路**：A 档（10⁶ × 2）通过后直接上 C 档 10⁸ × 8，跳过了 B。
事后看 10⁸ 选得刚好——`static` 组在 5×10⁷ 步还有 37.5% 打结，再短就分不出两组的差别；
再长则边际收益很低，因为 `random` 组在 2×10⁷ 步就已经全解开。

策略上**缩短单条轨迹 + 增加副本数比跑一条超长轨迹划算**——我们要的是统计量。

**资源占用**：

- 内存：单个 LAMMPS 实例（N=1000）< 100 MB；KymoKnot 带 `-m 200` 是 75 MB/进程。
  16 路并发合计 < 3 GB，对 31 GB 没压力。
- 磁盘：`dump_every = 10⁵` 时约 30 MB / 5×10⁷ 步 / 副本。根目录只剩 **571 GB**，
  C 档最坏（5×10⁸ × 16）约 5 GB，够。
- 分析侧：见 §5.3，**打结帧 5.1 s/帧**，可能跟 MD 本身一个量级，别忘了算进去。

> ⚠️ **这是 13 人共享的机器**（32 物理核 / 31 GB / 2 张 2080 Ti，boyue 无 sudo）。
> 提交任何一档之前：
> 1. 先跑 `nvidia-smi` / `free -g` / `uptime` 看当前负载（只读探测，不用问）；
> 2. 把「命令 + 副本数 + 并发数 + 预计内存 + 预计墙钟 + 磁盘」列出来**等用户确认**；
> 3. 并发上限默认 16，留一半核给别人。
>
> **`nproc` 报 64 但物理核只有 32**，剩下是 SMT。对打满 SIMD 的数值负载开满是
> 负收益不是持平（GROMACS 实测 32 线程 36.2 ns/day，64 线程掉到 18.4）。

---

## 7. 硬约束（违反会返工，不是风格问题）

1. **提交需要 GPU 或大量 CPU 的任务前，先报计划等用户确认。** 见 §6。
2. **所有脚本必须可移植。** 项目目录名带日期版本号（改名是常态），
   **禁止出现任何绝对路径字面量或项目目录名**。
   - Python：`from topolock import paths`，路径全从那里取。
     脚本自己只写 `sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))`。
   - Bash：`source tools/common.sh`。
   - 改完跑 `bash tools/check_portability.sh` 自检，必须全绿。
3. **`external/` 只读。** 它被 gitignore，由 `tools/setup_external.sh` 重新拉取，
   你的修改会静默消失。要改上游行为，在 `lib/topolock/` 里包一层。
4. **不改 `forcefield/*.lam` 的任何参数。** 改了就不叫复现。
5. **改代码前先说方案。** 多文件改动、重构、会改变现有行为的修改，
   先给计划等确认；单点小修复可以直接做。
6. **装包或改系统前先问。** `pip install` / `conda install` / 改环境变量都要问。
   只读探测命令不用问。
7. **用中文回复，技术术语保留英文原样**（函数名、库名、参数名、报错、命令、路径）。

**环境**：

```bash
source tools/common.sh          # 设好 PYTHONPATH，导出 LAMMPS_PY / ANALYSIS_PY
"${LAMMPS_PY}"   ...            # ~/miniforge3/envs/lammps      跑 MD
"${ANALYSIS_PY}" ...            # ~/miniforge3/envs/md_analysis 跑分析（有 scipy/matplotlib）
```

---

## 8. 已知的坑（清单）

写代码时对照一遍，这些都是**写错了不报错、结果静默错掉**的地方。

| # | 坑 | 后果 |
|---|---|---|
| 1 | 喂给 KymoKnot 的坐标必须 **unwrapped** | 造出跨盒子假 bond，拓扑全错。driver dump 的是 `xu yu zu`，已经对了，别自己改成 `x y z` |
| 2 | KymoKnot 输入必须**沿链顺序**，不是 atom id 顺序 | 上游文件恰好两者一致，但这不是普遍性质。分析脚本应断言一次 |
| 3 | ring 的结区 **允许 `start > end`**（跨接缝） | 假设 `start < end` 是最常见的解析错误。`KnotResult.bead_indices()` 已处理 |
| 4 | 结型统计用 `(adet1, adet2)` 不用 label | 合成结会被误标成素结 |
| 5 | KymoKnot 的 `-m` 必须设 200 | 默认 1000 是 1.75 GB/进程 |
| 6 | KymoKnot 的文件名必须是**最后一个参数**，输出不走 stdout | `knots.py` 已封装，别绕过它直接调 |
| 7 | KymoKnot 的 PRNG 流**跨帧连续** | 改 `chunk_size` 会让结区边界抖动几个 bead（结型不变）。chunk_size 要跟结果一起记录 |
| 8 | topo 重定位三步顺序不能颠倒 | 记忆机制静默失效，`topo_segment.py` 已实现对了 |
| 9 | `pair_coeff * 5` 那行不能漏 | (4,5) 退回 LJ 硬核，机制与设计不符，不报错 |
| 10 | `special_bonds fene` 不能漏 | FENE 自带 WCA，不关 1-2 pairwise 会重复计一次排斥 |
| 11 | 上游 `1.Static` 漏调 `srand()`，64 副本 topo 位置全同 | **那是 bug，不要复制**。我们用 numpy `Generator` 每副本独立播种 |
| 12 | `make` 时的 `QH6075 qhull input error` | **不要紧**，是 qhull 自己 Makefile 的冒烟测试，前缀 `-` 让 make 忽略了 |

---

## 9. 任务清单 ✅ **全部完成**

| # | 任务 | 结果 |
|---|---|---|
| 1 | 写 YAML loader（展平 + 展开 placements × replicas） | ✅ |
| 2 | 写 subprocess 派发 + `manifest.json` | ✅ |
| 3 | 校验 A 档产物：四件套齐全、类型分布、首帧结型 | ✅ 做成了 `analysis/check_artifacts.py`（原方案没这个脚本） |
| 4 | 写 `analysis/knot_decay.py` | ✅ |
| 5 | 标定 `max_stride` | ✅ |
| 6 | **报计划等确认** → 跑 B 档试跑 | 跳过，A 通过后直接上 C（见 §6） |
| 7 | 据 B 定 C 档步数，**再报一次计划等确认** → 跑生产 | ✅ `C-1e8x8`，10⁸ × 8 × 2 组 |
| 8 | 出验收结论：两条主判据 + 五条自检 | ✅ 两条主判据都对上，自检 162/162 |
| 9 | 更新 `README.md` 的状态、`docs/08-下一步.md` 的盘点 | ✅ |
| — | **加断点续跑**（计划外，见 §5.7） | ✅ 机器重启打掉一次批次后补的 |

**任务 6 和 7 之前必须停下来等用户确认，不要自作主张提交。**

---

## 10. 做完之后

**01 已于 2026-08-11 通过 → 链路可信 → 下一步是 02-twist-calibration**（加扭转自由度）。
但 02 动手前有两件事要先澄清（都在
[07 的 C 节](../docs/07-与设计文档的出入.md)）：

- **C1 持久长度映射**：上游 l_p = 5σ = 12.5 nm vs 真实 dsDNA 50 nm vs
  计划文档给 Level 1 定的 σ=2 nm / κ≈25 k_BT——三套对不上，要查 NAR 2022 的
  Methods 确认，并决定我们后续用哪一套。
- **C3 超螺旋符号**：ΔLk ≈ −0.6/step 测的是单步瞬时扭转，与 condensin
  净正超螺旋的经典结论不是同一测量语境，不能照搬。

另外，03/04 真正的拦路虎是**把穿越检测搬进 `driver.py` 进程内**
（接口现成：`detect_passages(frame_prev, frame_curr, ...)` 收两个 `(N,3)` 数组，
坐标从 `lmp.numpy.extract_atom("x")` 直接拿，不落盘）。
那是**会改变现有行为的改动，动手前要给用户方案并等确认**。
