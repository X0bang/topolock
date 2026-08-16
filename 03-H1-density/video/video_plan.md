# 步骤 03 的模拟动画 —— 实施计划

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](../../CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

> 目标：把 `03-H1-density` 的结果做成可播放的动画。三段独立成片，也能连起来看。
> 本文件是**实施规格**，写完先派 subagent 审核，通过后照此执行。
> 科学结论以 [`../plan.md`](../plan.md) §12 与 [`../CLAUDE.md`](../CLAUDE.md) 为准，本文件不重复。

---

## 0. 一句话

三段：**压缩**（设定）→ **一次穿越的特写**（机制）→ **密度三宫格**（结论）。
渲染用系统 PyMOL，数据来自三个新的短 run（总计约 8 分钟 CPU），
现有 `C-fine` 批次提供起始构型与侧栏曲线。

---

## 1. 为什么不能直接用现有轨迹

`C-fine` 的 `traj.lammpstrj` 是 `dump_every = 100000`，1.6×10⁷ 步只有 161 帧。
实测相邻两帧（φ=0.03，已做 Kabsch 刚体对齐，排除整体平移转动）：

| 指标 | φ=0（Rinf） | φ=0.015（R=20.27） | φ=0.03（R=16.09） |
|---|---|---|---|
| 每 bead 平均位移 / R_g | 35% | 67% | **73%** |
| 相邻帧键向量相关系数 | +0.18 | +0.15 | **+0.14** |
| 帧间隔内 topo 段重定位次数 | — | — | **10.2** |
| 帧间隔内发生的穿越次数 | — | — | **9.4** |

键向量相关系数接近 0 表示取向已经完全重排。把这 161 帧连起来播放是 161 个
独立构型在闪，看不出连续运动，而 C 这一段唯一要传达的就是过程。

当时存这么稀是对的：按 10 步一帧落盘，实测 31.6 KB/帧 × 1.6×10⁶ 帧 =
**51 GB/run**，16 个 run 810 GB，根分区只剩 750 GB。需要 10 步分辨率的穿越检测
当时在 driver 进程内做，只把事件和事件邻帧落盘。

**结论**：动画要专门跑短 run。成本见 §7。

---

## 2. 目录与命名

沿用步骤 03 已有的四件套（`video/` 由用户建好时就是这个形状）：

```
video/
├── video_plan.md          本文件
├── infile/
│   └── video.yaml         三段的参数，唯一的参数来源
├── script/
│   ├── prepare_seeds.py   从 C-fine 末帧生成三个起始构型
│   └── run_video_md.py    派发三段的 MD
├── analysis/
│   ├── traj_to_pdb.py     Trajectory -> 逐帧 PDB（带 CONECT）
│   ├── render_pymol.py    PyMOL 渲染 PNG 序列（被下面那个调用）
│   ├── compose.py         叠 HUD / 拼宫格 / 出 GIF
│   └── make_clips.py      顶层入口，串起上面三步
└── outfile/
    ├── seeds/             生成的起始 data 文件
    ├── A-compress/        MD 输出
    ├── B-passage/
    ├── C-density-{phi0,phi015,phi030}/
    ├── frames/<clip>/     PNG 序列（主素材，保留）
    └── clips/             最终 GIF
```

路径一律从脚本自身位置推导（`parents[3]` = 项目根），
禁止出现 `/home/boyue/project/topoLock-*` 字面量。改完跑 `bash ../../tools/check_portability.sh`。

---

## 3. 三段的规格

所有段共用步骤 03 的力场与参数（`ff_nar2022.lam` 逐字不变、topo 段 50 bead、
softA=2.0、softMem=20.0、window=behind、rate=0.1、`nve`+`langevin 1.0 1.0 1.0`、
`timestep 0.01`、`chunk 1000`）。只有起点、时长、取样间隔三项不同。

### A · 压缩

| 项 | 值 |
|---|---|
| 起始构型 | 上游 `Eq.5_1.N1000.data`（唯一从头来的一段） |
| `sphere_radius` | 16.09（φ=0.03，与 C 最密那格一致，两段可以接起来） |
| `compress_steps` | 100000 |
| `compress_dump_every` | 250 → **401 帧**（步 0 也写一帧） |
| `n_equil` / `n_prod` | 0 / **1000**（见下） |
| `dump_every` | 1000 |
| `passage_every` | 关（压缩期不统计） |
| `checkpoint_every` | 显式给 10⁶（见 §7 注） |

画面：半透明球壳从 r₀=37.73 收到 16.09，链被推实。侧栏两条实时曲线 R(t) 与 R_g(t)。
401 帧 @ 25 fps = 16 秒。

**`n_prod` 取 1000 而不是 0。** 实测 `n_prod=0` 不抛异常，但一次 `run` 都不发时
LAMMPS 根本不创建 dump 文件（`Dump::init()` 由 run setup 触发），
`outfile/A-compress/traj.lammpstrj` 不存在，后续任何 `read_run_trajectory()` /
`check_artifacts` / `--resume` 都会当成"什么都没跑"。跑一个周期代价 0.15 秒，
换来一条合法的 2 帧轨迹和一次 checkpoint。A 段的画面素材全在
`traj_compress.lammpstrj` 里，不受影响。

⚠️ **A 段的链上没有 topo 段，全是 type 1。** driver 的顺序是
`_compress` → `n_equil` → `reset_timestep 0` → **然后才**首次放置 topo 段，
所以 `traj_compress.lammpstrj` 的 `type` 列全是 1，画面是一整条灰链。
这不是 bug，叙事上也更顺（先压实，再引入 topo II）。**不要为此调整 driver 的顺序**，
那会动到 01/03 已验收的代码路径。§5 的橙/深红配色只对 B/C 生效。

⚠️ 压缩阶段原本**不写轨迹**，这是 `driver.py` 刻意的设计（dump 必须挂在
`reset_timestep 0` 之后，否则续跑拼接会把压缩段的帧当成"被放弃的分支"丢掉）。
新增字段见 §4.1，**已实现并验证**。

### B · 一次穿越的特写

| 项 | 值 |
|---|---|
| 起始构型 | `C-fine/topo_R16.09_rep00` 末帧（步 1.6×10⁷），原子类型重置为 1 |
| `sphere_radius` / `compress_steps` | 16.09 / 0（已经在笼子里，不需要压） |
| `n_equil` | 5000（见 §6 第 5 条：热重启构型没有速度） |
| `n_prod` | 100000 |
| `dump_every` | **10**（与 `passage_every` 对齐，帧与检测区间一一对应） |
| `passage_every` | 10 |
| 预期事件数 | 94/10⁶ 步 × 10⁵ = **约 9 次** |

落盘：10000 帧 × 31.6 KB = **316 MB**，剪完窗口即删原始 dump。

渲染：从 `passage_log.tsv` 里挑一次事件，取该事件 `step_curr` 前后各 200 帧
（±2000 步）。镜头只保留事件涉及的 bead i、j 及其沿链 ±30 个邻居，其余隐藏，
笼子不画。topo 软核段（type 4）橙、记忆段（type 5）深红、自由 DNA（type 1）灰。
约 400 帧 @ 12 fps = 33 秒（慢放）。

挑事件的判据（脚本自动，人工复核一次）：
1. 事件前后 200 帧内该 run 没有第二次穿越（画面干净）；
2. 事件发生时 bead i、j 的连线与镜头轴夹角 > 30°（正对着看什么都看不见）；
3. 优先取 `sign` 相同、只出现一次的孤立事件（成对出现的 ±1 是同一次穿越来回抖）；
4. 🔴 **窗口内 `topo_log.tsv` 的 `moved` 必须全为 0。**
   `topo_rate=0.1`、`chunk=1000`，±2000 步 = 4 个周期，
   窗口内至少跳一次的概率 1−0.9⁴ ≈ 34%。跳跃发生时橙色段整体瞬移到别处、
   旧段同时变深红，画面上像是"链自己在变色"，把"一次穿越"的叙事彻底搅乱。
   `topo_log` 逐周期一行，判定零成本；100 个周期里合格候选很多。

### C · 密度三宫格

| 项 | 值 |
|---|---|
| 三格 | φ=0（Rinf）、φ=0.015（R=20.27）、φ=0.03（R=16.09） |
| 起始构型 | 各自 `C-fine/topo_*_rep00` 末帧，类型重置为 1 |
| `compress_steps` | 0 |
| `n_equil` | 5000 |
| `n_prod` | 300000 |
| `dump_every` | 500 → **600 帧** |
| `passage_every` | 10（驱动计数器） |

600 帧 @ 25 fps = 24 秒。每格下方挂累计穿越计数与当前结型标签，
右侧一条 `B_topo(φ)` 曲线（来自完整的 `C-fine` 批次，**不是**这一小段算的）
上有三个游标标出这三格。

预期计数（按 `C-fine` 实测事件率外推 3×10⁵ 步）：φ=0 约 1.5 次、
φ=0.015 约 13 次、φ=0.03 约 28 次。三格的计数器涨速差异本身就是要展示的东西。

⚠️ **三格相机缩放必须锁成同一个值**（以 σ 为单位的固定视野，取最松那格的尺度）。
让每格自动适配画面会把密度差异缩掉，而那是这一段唯一的信息。

结型标签：600 帧 × 3 = 1800 次判型。KMT 化简之后 φ≤0.03 约 0.05–0.2 s/帧，
约 5 分钟。**必须走子进程并设 `RAYON_NUM_THREADS=1`**（`btopo_vs_density.py` 已有
这个模式，直接复用）。

### D · 结区高亮（可选，做完 A/B/C 有余力再说）

把 KMT 化简后剩下的骨架叠在完整链上，绕 y 轴转一圈 180 帧。不涉及时间演化。

---

## 4. 要改的代码

### 4.1 `lib/topolock/driver.py`：新增 `compress_dump_every` ✅ 已实现并验证

```python
compress_dump_every: int = 0     # >0 时压缩阶段单独写一份轨迹，仅供做动画用
```

落地时相对初稿的四处修正（都来自审核）：

1. **dump 必须挂在"已经装得下"的早退分支之后。** `_compress` 开头有一个
   `r_start < r1 - margin` 的早退分支，那里**一次 `run` 都不发** ——
   dump 若挂在它之前，永远不会 undump，也一帧都写不出来。
2. **`undump` 放在 extra 循环之后，且必须在 `_compress` 返回之前。**
   ramp 跑完还有最多 10 轮补 margin 的 `run`，那几轮也要进画面。
   而 cdump 若活到调用方的 `reset_timestep 0`，步数一倒退，
   `traj_compress.lammpstrj` 里就出现两段步号重叠的帧，读的时候静默错帧。
3. **`_compress` 加 `out_dir` 位置参数**，调用点在 `run_simulation` 里，
   该作用域本来就有 `out_dir`。
4. **`compress.json` 增记 `r0` / `margin` / `dump_every`。**
   ramp 是 `r(t) = r0 + (r1−r0)·clamp(t/Nc)`，而 `r0 = r_start + 1.0` 那个 `+1.0`
   原先只写在代码里。侧栏画 R(t) 时若自己重写一遍，这个常数一改曲线就与真实壁面
   静默错开（球壳差 1σ，肉眼无感）。

文件名常量 `COMPRESS_TRAJ_FILE = "traj_compress.lammpstrj"` 放在 `datafile.py` 里
`TRAJ_FILE` 旁边，**刻意不进 part 序列**：它的时间步是压缩阶段自己的，跟
`reset_timestep 0` 之后的生产轨迹不在同一条时间轴上，混进去会被 `_concat_parts`
当成"被放弃的分支"。读它用 `read_dump()`，不要用 `read_run_trajectory()`。

**回归验证（已跑）**：`test_passage` 64/64、`test_observables` 37/37、`test_kmt` 29/29、
01 与 03 的 `--dry-run` 均正常、`check_portability.sh` 全绿。
冒烟跑 `compress_steps=20000, compress_dump_every=500` 得到 41 帧
（步 0,500,…,20000，无重复），`compress.json` 的 `r_final=15.103` 与末帧
`max|r|=15.103` 一致，生产轨迹独立的 2 帧不受污染。

⚠️ 一处措辞收紧：默认 0 时**不发任何 LAMMPS 命令**，01 的 `--dry-run` 输出逐字不变；
但 `spec.json` 会多一个字段（`to_json` 走 `asdict`）。已跑完的批次不受影响，
对 01 用 `--resume` 重跑时那个文件会被重写。**"逐字不变"只适用于 dry-run 和
LAMMPS 命令流，不适用于 `spec.json`。**

### 4.2 PyMOL 的调用方式

`/usr/bin/pymol` 的 wrapper 会去 PATH 里找 python，撞上 miniforge 直接挂
（`ModuleNotFoundError: No module named 'pymol'`）。可用的调法（实测 PyMOL 2.5.0）：

```
env -u PYTHONHOME -u PYTHONPATH PATH=/usr/bin:/bin /usr/bin/python3 -m pymol -cq <script.py>
```

`-u PYTHONPATH` 是无成本的保险：`common.sh` 会把 `<project>/lib` 塞进 `PYTHONPATH`，
目前不会遮蔽 pymol 的任何模块，但没理由留着这个耦合。

**放在哪**：默认值定义在 `topolock/paths.py`（读 `TOPOLOCK_PYMOL_CMD` 覆盖），
`common.sh` 里那行留给 bash 入口。理由是本项目 Python 侧读环境变量的既有约定就是
`paths.py` 读 `TOPOLOCK_*` 并自带默认值（`TOPOLOCK_OUT` 就是这么做的），
而 `LAMMPS_PY` / `ANALYSIS_PY` 只被 bash 消费，那个先例在这里不适用。

**Python 侧怎么用**：它是**带空格的命令串**，必须 `shlex.split()` 成 list 喂
`subprocess.run(argv + [...], shell=False)`。**绝不能 `shell=True`** ——
会把 `env PATH=...` 交给 shell 再解析一层，还平白引入注入面。

~~硬编码进 Python 脚本会被 `check_portability.sh` 抓出来~~ ——
**这个理由是假的，已核实**。该脚本只扫三条正则：`/home/[a-z]`、`topoLock-v[0-9]`、
`/(data|scratch|mnt|work)/`。`/usr/bin/python3` 一条都不命中。
加这个变量的正当理由是"换机器或换 PyMOL 安装位置时可覆盖"，
不要依赖一个不存在的保护。

**不改任何其他库模块。** `passage.py` / `observables.py` / `kmt.py` / `knots*.py`
本次一行不动。

---

## 5. 渲染管线

```
traj.lammpstrj
   │  datafile.read_run_trajectory()
   ▼
逐帧 PDB（含 CONECT，1000 键）        analysis/traj_to_pdb.py
   │  PYMOL_CMD -cq render_pymol.py
   ▼
PNG 序列 1200×900（主素材，保留）      analysis/render_pymol.py
   │  PIL 叠 HUD / 拼宫格；matplotlib 画侧栏曲线
   ▼
合成 PNG 序列                          analysis/compose.py
   │  convert -delay N -layers Optimize
   ▼
GIF（600×450，交付）                   outfile/clips/
```

### 已实测的性能

PyMOL `ray` 1200×900、1000 个 bead、`antialias 2`：**0.19 s/帧**。
600 帧单核 2 分钟。渲染不是瓶颈，参数不满意随时重来。

### 表现形式

- 珠子 `sphere_scale 0.28` + `stick_radius 0.18`，读作一根链而不是一串实心球
  （`sphere_scale 0.5` 时珠子直径正好 1σ 互相贴住，缠结处糊成一坨）
- 配色：type 1 灰（`grey70`）、type 4 橙（`orange`）、type 5 深红（`firebrick`）
- 笼子：`pseudoatom` + `alter vdw=R` + `sphere_transparency 0.85`
- 相机每帧转 0.3°。自遮挡严重的缠结构型不转起来读不出立体结构
- `bg_color white` + `ray_opaque_background 1` + `ray_shadows off`

### 输出格式

这台机器上**没有 ffmpeg**（系统、miniforge、`~/opt` 都搜过），所以：

- **主素材是 PNG 序列**，全分辨率保留在 `outfile/frames/`；
- **交付 GIF**，用现成的 ImageMagick 6.9.10，`-layers Optimize` 压过；
- 想要 MP4 的话，`mamba install -c conda-forge ffmpeg` 装进 `md_analysis` 环境
  （约 100 MB，不碰系统），PNG 序列还在，10 秒就能转出来。
  **装包要用户同意，本次不装。**

GIF 的已知缺点：256 色调色板会让半透明球壳出现色带。所以笼子用细线框
（`cmd.set("sphere_mode", ...)` 或干脆画一圈赤道线）比大面积半透明更耐调色板。
先按半透明做，出片后看色带严重程度再决定要不要换。

---

## 6. 陷阱清单

每一条都会**静默出错**（不报错，只是画面是错的），实施时逐条对照。

1. **PyMOL 会按距离自动成键。** bead 间距 0.97σ，而非键最近接触 0.85σ 比键还近，
   自动成键会**恰好在我们要展示的那些接触处**画出假键，看起来像链自己粘住了。
   必须 `cmd.set("connect_mode", 1)`（只认 CONECT）。已验证：1000 个 bead 全部
   只带正确的环状键（`count_atoms("bound_to")` = 1000）。

2. **坐标必须 unwrapped。** dump 写的是 `xu yu zu`，已经是 unwrapped。
   若误用 `x y z`，跨盒子的键会横穿整个画面。这跟喂 KymoKnot 的那条坑是同一条。

3. **bead 顺序必须沿链。** `dump_modify traj sort id` 已在 driver 里，
   且 01–03 全程 atom id 顺序 = 沿链顺序。CONECT 按 `i -> i+1`、末尾 `N -> 1` 写。
   写 PDB 前断言 `max(bond_length) < 1.6σ`，顺序错了这一条必然炸。

4. **PDB 坐标是定宽 `%8.3f`**，|x| 必须 < 9999。本项目 |r| < 40，安全。
   原子数 1000 也远低于 99999 上限。

5. **热重启构型没有速度。** `data_from_frame()` 显式把 velocities 置 None，
   而 driver 只在 `state.kind == "frame"` 时才发 `velocity all create`。
   本计划走的是"生成 data 文件 + 正常启动"，**不走 resume 路径**，所以速度是 0，
   会有约 t_damp = 1.0（100 步）的冷启动瞬态。**用 `n_equil = 5000` 吃掉它**，
   dump 挂在 `reset_timestep 0` 之后，瞬态不会进画面。

6. **起始构型的原子类型要重置为 1。** 末帧带着当时的 type 4/5，而 driver 的
   `state=None` 路径会调 `ts.set_commands(..., recycle=False)` —— 已核实那条路径
   **只发 `set atom lo*hi type 4` 一条命令，不清理旧的 4/5**。
   链上于是多出一段软核段和一段 20 k_BT 段。
   影响窗口是 `n_equil` 全程加生产的前两个周期：下一个周期 `recycle=True` 会发
   `set type 5 → 1`、`set type 4 → 5`，残留段两个周期内被吸收掉。
   **不是"永远软"，但 B 段总共才 10⁵ 步、约 9 次事件，这 2% 仍然该消掉。**
   另一个后果更硬：残留的 type 4 会让 `_plan_resume` 的段回读数出 100 个 bead
   而不是 50 个，将来对这些 run 用 `--resume` 直接抛异常。
   所以 `prepare_seeds.py` 必须显式 `types[:] = 1`。

6b. 🔴 **重置类型有反作用：可能第一个时间步就炸。** 那些末帧是在
   `pair_style soft`（A=2 k_BT）下产生的，topo 段可以深度互穿；改成 type 1 之后
   同一对距离要按硬核 WCA 算，而 `E(1-1) @ r=0.5σ = 16129 k_BT`。
   在 `topo_R16.09_rep00` 的全部 161 帧上实测最近非键接触距离：
   最小 0.475σ，`< 0.95σ` 的帧占 **66.5%**，`< 0.80σ` 占 **24.8%**。
   初速度又是 0（第 5 条），能量全部转成一次爆发式加速 ——
   轻则链"抽一下"（**静默**，画面看着只像热涨落偏大），重则 `Bad FENE bond`。

   本次选的三个末帧恰好干净（`topo_R16.09_rep00` 末帧最近非键 0.998σ，
   另两个无 < 1.0σ 的非键对），**但那是运气，不能当设计**。
   `prepare_seeds.py` 必须带硬断言：排除沿环相邻对之后，最近非键接触 ≥ 0.95σ，
   不满足就沿轨迹往前回退一帧重试（有 161 帧可选）。cKDTree 全部 161 帧不到 1 秒。

7. ✅ **`n_prod = 0` 已实测**：不抛异常，但**根本不创建 dump 文件**
   （一次 `run` 都不发时 `Dump::init()` 不被触发）。初稿写的"会立刻写一帧"是错的。
   A 段改用 `n_prod = 1000`，理由见 §3 A。

7b. **`checkpoint_every` 要显式给大值。** 默认跟 `dump_every` 走
   （`ck_every = spec.dump_every if checkpoint_every is None`），而判据是
   `step % ck_every == 0`、`step` 恒为 `chunk=1000` 的倍数 ——
   B 段 `dump_every=10` 会**每个周期都命中**，100 次 `write_restart` +
   100 次 json 原子替换 + 100 次 `glob` 删旧文件；C 段 300 次。
   不影响正确性，纯属无谓 I/O，而这是 13 人共享的盘。
   这几个 run 几分钟就完，本来也不需要断点，传 `checkpoint_every=10**6` 即可。

8. **三宫格的相机缩放必须锁死**（§3 C 已述）。

9. **判型只能在子进程里做，并设 `RAYON_NUM_THREADS=1`。** pythonknot 的 rayon
   默认开满全部核心，实测父进程飙到 128 线程 / 1631% CPU。这是 13 人共享的机器。

10. **`pythonknot` 会 panic 且继承自 `BaseException`**，`except Exception` 拦不住。
    复用 `knots_pk._call_resilient` 的隔离逻辑，判不出来的帧标 `?` 而不是猜 unknot。

11. **`convert` 一次吃 600 张 1200×900 的 PNG 会占很多内存**（每张解开约 4 MB，
    全部载入约 2.4 GB）。分批或先用 `-scale 50%` 降到 600×450 再合成。
    31 GB 是 13 个人共享的。

12. **B 段的 316 MB 原始 dump 剪完就删**，只留剪出来的窗口和 PNG。

---

## 7. 执行步骤与算力

| # | 步骤 | 命令 | 并发 | 墙钟 | 磁盘 |
|---|---|---|---|---|---|
| 1 | ✅ 改 `driver.py` + `datafile.py` | 已完成 | — | — | — |
| 2 | ✅ 回归：三个自检全过、两个 dry-run 正常、可移植性全绿 | 已完成 | 1 | 2 min | — |
| 3 | ✅ 冒烟：`compress_steps=20000, compress_dump_every=500` → 41 帧 | 已完成 | 1 | 1 min | 5 MB |
| 4 | 正式跑 A | `run_video_md.py --clip A` | 1 | 2 min | 18 MB |
| 5 | 生成 B/C 的起始构型 | `prepare_seeds.py` | 1 | 10 s | 1 MB |
| 6 | 正式跑 B + C（4 个 run） | `run_video_md.py --clip BC --jobs 4` | **4** | 5 min | 380 MB |
| 7 | 判型（C 的 1800 帧） | `make_clips.py --stage type` | 4 | 5 min | 1 MB |
| 8 | 渲染 PNG（约 1800 帧） | `make_clips.py --stage render` | 4 | 3 min | 900 MB |
| 9 | 合成 + GIF | `make_clips.py --stage compose` | 2 | 5 min | 100 MB |

峰值 **4 个进程**、内存 < 3 GB、总墙钟约 25 分钟、中间产物峰值约 1.4 GB
（跑完删 B 的原始 dump，留下约 1 GB 的 PNG 主素材）。

当前机器负载 0.21，可用内存 26 GB，两张 GPU 全空。这个量级不占用别人的资源。
**不用 GPU**（N=10³ 珠簧链，kernel 启动开销远大于计算），**不用 MPI**。

---

## 8. 验收自检

跑完逐条核对，任何一条不过就停下来查，不要出片。

**物理侧**

0. 🔴 每个 seed 构型排除沿环相邻对之后的最近非键接触 **≥ 0.95σ**（见 §6.6b）。
   这一条不过就不许开跑 —— 过不了的表现是画面里链"抽一下"，静默。
1. A 段末帧的 `max|r| < 16.09`，且 `compress.json` 的 `r_final` 与之一致。
2. B、C 段所有帧的 `max|r| < R`（φ=0 那格跳过）。
3. C 段三格的累计穿越数排序为 φ=0 < φ=0.015 < φ=0.03，且量级与
   `C-fine` 实测事件率（5.1 / 43.3 / 94.0 每 10⁶ 步）相符，容差 ±50%
   （单个短 run 的泊松涨落，3×10⁵ 步下 φ=0 只有约 1.5 次期望值）。
4. B 段挑中的那次事件，在 `passage_log.tsv` 里确实只有一条记录。

**几何/渲染侧**

5. PDB 里每帧的最大键长 < 1.6σ（顺序错了必然超）。
6. PyMOL 载入后 `count_atoms("bound_to")` = 1000（自动成键关掉了）。
7. 三宫格三格的相机缩放参数逐字相同。
8. 抽查 5 帧渲染结果与同帧的 matplotlib 简易散点图叠合，确认没有镜像或轴交换。

**一致性**

9. C 段侧栏那条 `B_topo(φ)` 曲线的数值与 `outfile/C-fine/btopo_vs_phi.tsv`
   逐位一致（它必须来自完整批次，不能被这一小段重算覆盖）。
10. `bash ../../tools/check_portability.sh` 通过。
11. 01 的 `run_baseline_repro.py --dry-run` 输出与改代码之前逐字相同。

---

## 9. 明确不做

- 不装任何包（ffmpeg 要用户同意，本次只出 GIF + PNG）
- 不碰 `../forcefield/ff_nar2022.lam`
- 不重跑生产批次，不覆盖 `outfile/C-fine/` 里的任何东西
- 不改 `passage.py` / `observables.py` / `kmt.py` / `knots*.py`
- 动画里不出现任何 `C-fine` 之外的新科学结论；画面只是已有结果的可视化
