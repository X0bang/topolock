# CLAUDE.md

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](../CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

> 本文件是**步骤 01 专属**的补充。项目级的架构、坑清单、机器约束在
> [`../CLAUDE.md`](../CLAUDE.md)，那份已自动加载，这里不重复。

## 这一步是干什么的

**零新物理。** 用上游已发表的体系、上游的力场参数、上游的初始构型，跑出上游报告过的现象，
以此证明「MD 引擎 + 拓扑分析」链路本身可信。产出是一句话：链路可信 / 不可信。

复现对象：*Dynamic and facilitated binding of topoisomerase accelerates topological
relaxation*，**Nucleic Acids Research** 50(8):4659 (2022)。

> 这一步在 `TopoLock-Projecr-Plan.md` 里**没有对应章节**——它是实施时补进来的纯工程验证，
> 别去计划文档里找它的规格。

## 先读哪份

| 文件 | 是什么 |
|---|---|
| **[`plan.md`](plan.md)** | **完整交接文档（479 行）。要推进这一步，读这一份就够，不必先通读 `../docs/`** |
| [`README.md`](README.md) | 速查：一句话说明 + 跑法 + 验收 |
| [`infile/baseline_repro.yaml`](infile/baseline_repro.yaml) | 参数。**它自己的注释里有完整的字段 → `RunSpec` 映射表**，写 loader 前必读 |

## 命令

```bash
source ../tools/common.sh     # 设 PYTHONPATH，导出 LAMMPS_PY / ANALYSIS_PY

"${LAMMPS_PY}"   script/run_baseline_repro.py --dry-run          # 默认读 infile/baseline_repro.yaml
"${LAMMPS_PY}"   script/run_baseline_repro.py --batch B-tier --n-prod 10000000 --replicas 4 --jobs 8
"${ANALYSIS_PY}" analysis/check_artifacts.py --batch B-tier
"${ANALYSIS_PY}" analysis/knot_decay.py      --batch B-tier      # 分析必须用这个环境，lammps 环境没有 matplotlib
```

脚本从自身位置推导项目根，**任意 cwd 都能跑**，不必先 cd 到本目录。

## `notebook/01-baseline-repro.ipynb`

跟命令行等价的另一个入口，**参数与实验设计的自由度完全相同**（用户明确要求的）。
kernel 用 `md_analysis`。物理逻辑**不搬进 notebook** —— 埋进 notebook 的代码没法被
`check_portability.sh` 扫、没法 diff、没法被别的步骤 import。notebook 只做
「填参数 → 写 config → 起子进程 → 贴图」，MD 和分析仍由 `.py` 完成。

- 参数在第 3 个 cell（`CFG`），以 `infile/baseline_repro.yaml` 为默认值再逐条覆写。
  **先 load 再覆写**，这样 YAML 新增字段时 notebook 不改也不会因缺字段报错。
- 每个批次把自己的 config 写进 `outfile/<批次>/config.yaml`，**不改 `infile/` 里那份**
  （那是上游参数的存档）。
- 两个环境用子进程分别调，不用 `!` 魔法 —— `!` 走 shell 的 PATH，在哪个 conda 环境里靠碰运气。
- **notebook 带执行输出入库是有意的**（是给人看的工作示例）。所以
  `check_portability.sh` 对 `.ipynb` 只扫 **code cell 的 source**，不扫 outputs
  也不扫 markdown；改那段检查时别退回成全文 grep，会因为输出里的绝对路径永远红。

## 现状：这一步已经做完了 ✅

三个脚本（`script/run_baseline_repro.py` / `analysis/check_artifacts.py` /
`analysis/knot_decay.py`）都已写完跑通，底层 6 个模块（`paths` / `datafile` /
`topo_segment` / `driver` / `knots` / `passage`）也都跑通。

**2026-08-11 的 C 档生产批次通过验收**（见下面「验收」一节）。产物在 `outfile/C-1e8x8/`。

所以现在收到"跑一下 01"的请求，先确认对方要的是什么：**重跑一遍**（9 小时，除非有理由
否则没必要），还是**看已有结果**（`outfile/C-1e8x8/knot_decay.{png,tsv}` 直接可读）。

**`observables.py` 和 `build_ring.py` 虽然也是 stub，但 01 不需要它们**——01 只看结型序列，
不算 B_topo（那是 03/04 的事），也不自己建链（直接用上游构型）。
同理，`docs/08` 说的"把穿越检测搬进 driver 进程内"**不挡 01**，它挡的是 03/04。

## 参数：一个都不要改

全部已定，见 `plan.md` §3。改了就不叫复现。两个例外是 `n_prod` 和 `replicas`（见下面算力）。

特别是 `angle_coeff 5.0`——上游注释写着 "#20 sigma for realistic DNA"，即他们自己也知道
l_p = 5σ = 12.5 nm 比真实 dsDNA 的 50 nm 软 4 倍，但**生产跑用的就是 5.0**。
这个映射矛盾是 **02 动手前要澄清的事，不是 01 的事**（`../docs/07` 的 C1）。

同样不要改 `../forcefield/*.lam` 的任何一行。

## 写 `run_baseline_repro.py` 时的四条

1. **YAML → `RunSpec` 不是一一对应，不能 `RunSpec(**yaml)`。** YAML 是嵌套的、描述**一组** run；
   `RunSpec` 是扁平 dataclass、描述**一次** run。loader 要做「展平 + 加前缀 + 笛卡尔积展开」。
2. **遇到 YAML 里不认识的 key 要报错**，不要静默忽略——静默忽略意味着改了参数却没生效，且不报错。
3. **用 `subprocess` 派发，不要用 `multiprocessing` 的 fork**：LAMMPS 的 Python 模块在 fork 出来的
   子进程里初始化 MPI 有风险。脚本自带 `--worker <tag>` 模式，父进程
   `subprocess.Popen([sys.executable, __file__, "--worker", ...])` 拉起。
4. **输出根走 `paths.batch_dir("baseline_repro", batch)`**（底下是 `outfile_dir`，认 `TOPOLOCK_OUT`）。
   布局：`outfile/<批次>/manifest.json` + `outfile/<批次>/<placement>_rep<NN>/`，
   `tag = f"{placement}_rep{i:02d}"`，`seed = seed_base + i`。
   **一次提交 = 一个批次**，不给 `--batch` 就按时间戳命名。批次名由父进程生成一次再经
   `--batch` 传给 worker——worker 自己生成会因跨分钟而写进不同目录。

必须有的 CLI：`--dry-run`（**默认先跑这个给用户看**）、`--batch`、`--jobs`、
`--n-prod` / `--replicas`（试跑覆盖）、`--resume`（要求同时给 `--batch`，理由见 `plan.md` §5.1）。

## 写 `knot_decay.py` 时的两条

1. **先断言一次 contour order**：用 `datafile.contour_order()` 确认沿 bond 走一圈恰好是 atom id 1..N。
   上游那个文件满足，**但这不是 LAMMPS data 文件的普遍性质**。喂 KymoKnot 的点必须沿链顺序。
2. **`max_stride` 要标定再用**：01 只需要结型、不需要结区定位，所以 `-s -1`（42× 加速）原则上合法。
   但**先用同一批帧对比 `-s -1` 与默认的结型序列是否逐帧一致**，一致再切，并把对比记进 `analysis/`。
   定位失真会不会连带影响判型没实测过，不要假设。

算力预算：KymoKnot **打结帧 ~5.1 s/帧**，unknot 帧 ~0.015 s/帧。1000 帧打结轨迹要 85 分钟，
**比 MD 本身还久**——dump 越密不是越好。

## 验收

**主判据**（这两条对上就算通过）：

1. 结型衰减的**定性序列** 5₁ → 3₁ → unknot。允许偶发反向跳变（软核穿越可逆），趋势须单调向简。
2. **`static` 明显慢于 `random`**，弛豫半衰期方向对即可。这是上游主结论之一。

**不要求数值精确复刻**——上游 64 副本 × 5×10⁸ 步，本机跑不到那个采样量。

**已于 2026-08-11 通过**，批次 `outfile/C-1e8x8/`（10⁸ 步 × 8 副本 × 2 组，16 并发，
墙钟 9.0 h，0/16 失败）。结型两组都走 5₁ → 3₁ → unknot；中位半衰期 `static` 3.05×10⁷ 步
vs `random` ≤10⁶ 步，**约 19×**。`random` 那个是上界（第一个取样点就已过半）。
`check_artifacts.py` 162/162。详见 `plan.md` §5.4。

**辅助自检**已实现为 `analysis/check_artifacts.py`，跑完一批就跑一次（不带参数即全查）。

其中类型分布那条**曾经写错过，别再写回去**：`|type 5|` **不是**恒等于 `seg_len`。
`set_commands(recycle=True)` 的三步是 `5→1`、`4→5`、`新段→4`，新段与上一段重叠的 bead
刚被写成 5 又被改回 4，所以 `|type 5| = seg_len − |上一段 ∩ 当前段|`，随机落点下
约 `(2L−1)/N ≈ 10%` 的帧会小于 `seg_len`。恒成立的只有 `|type 4| == seg_len`。
现在的实现是逐帧从 `topo_log.tsv` 反算应有的重叠再比对，比固定值更强。详见 `plan.md` §5.4。

## 明确不做的

不测 B_topo ｜ 不加 confinement（`sphere_radius: null`）｜ 不跑 `max_density` 策略（它引入密度偏好，
不属于零新物理）｜ **不拿 1/80 拓扑简化因子卡验收**（那是几何选择组 H2 的基准，对称软核规则产生不了
持续的方向性简化）｜ 不加 N=1000 的 3₁ 对照（上游没有这个构型，要做得自己平衡）。

## 算力：A → B → C 三档，6/7 两步必须停下来等确认

**吞吐随并发下降，估墙钟别用单核数**：单核 4586 步/秒，**16 并发只剩约 1700 步/秒/进程**
（争内存带宽和 L3，不是核不够）。`--dry-run` 已按并发数插值，直接看它给的估计。

| 档 | 步数/副本 | 副本数 | 并发 | 总墙钟 | 磁盘 | 目的 |
|---|---|---|---|---|---|---|
| **A 冒烟** | 10⁶ | 2 | 2 | ~4 min | ~10 MB | 验证派发脚本、产物齐全、分析链路跑通 |
| **B 试跑** | 10⁷ | 4 | 8 | ~1 h | ~80 MB | 看衰减有没有起步，据此定 C 档步数 |
| **C 生产** | 10⁸ | 16 | 16 | 9.0 h（实测） | 849 MB | 出验收结论 |

C 档实际跑的是 10⁸ × 8 副本 × 2 组，跳过了 B。事后看步数选得刚好——`static` 在 5×10⁷ 步
还有 37.5% 打结，再短分不出两组差别；再长边际收益很低（`random` 在 2×10⁷ 步已全解开）。
策略上**缩短单条轨迹 + 增加副本数**比跑一条超长轨迹划算——要的是统计量。

内存：LAMMPS 实例 < 100 MB/副本，KymoKnot 带 `-m 200` 是 75 MB/进程，16 路合计 < 3 GB。

**跑几个小时以上的批次一律加 `--resume`**（notebook 里 `RESUME = True`）。每 `dump_every`
步存一次 LAMMPS restart + numpy RNG 状态，没 checkpoint 就从轨迹末帧热重启。续跑段写成
`traj.part1.lammpstrj` 这类新文件而**不追加**（被 kill 的 run 可能停在半帧上），读取用
`datafile.read_run_trajectory()` 拼接。设计细节和几个坑见 `plan.md` §5.7。

> 提交 B 档和 C 档之前：先 `nvidia-smi` / `free -g` / `uptime` 看负载（只读探测不用问），
> 再把「命令 + 副本数 + 并发数 + 预计内存 + 预计墙钟 + 磁盘」列出来**等用户确认**。
> A 档冒烟 4 分钟 2 个核，属于小量，可以直接跑。

## 可选加分项

顺手在真实复现轨迹上再验一次 `passage.py`：结型每变化一次，必须能检出对应的穿越事件。
标定时在正控体系上验过（结型变化 6/6 有对应检出，全硬核对照 400 帧对 0 假阳性），
在这里再验一次能提前暴露 03/04 的问题。

代价：需要一小段 10 步间隔的高频取样，**只对一个副本的一小段窗口做**——
不要对整条生产轨迹开 10 步 dump，那是 1.6 TB/副本。

## 做完之后

**01 已通过（2026-08-11），链路可信，收尾也做完了**（`../README.md` 的状态表、
`../docs/08-下一步.md` 的盘点、`plan.md` 的结果都已更新）。

下一步 `02-twist-calibration`。但 02 动手前要先澄清 `../docs/07` 的
C1（持久长度映射：上游 5σ vs 真实 50 nm vs 计划文档的 σ=2 nm/κ≈25 k_BT，三套对不上）
和 C3（超螺旋符号）。
