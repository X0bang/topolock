# 04-exp2-ctd 阶段性报告

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](../../CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

**日期**：2026-08-17　**状态**：implicit-spring 的 `P1` 与 explicit-particles 的
`B-transition` 均已完成；两条线已物理分目录

> 🔵 **2026-08-15 下午起，04 有两条平行线。** 本报告的第 1–5 节写的是
> **restraint 线**（`fix restrain` 谐振子桥）。第 6 节那条方法学局限催生了
> 第二条线 —— **Brackley 线**（显式桥联蛋白），已跑通，见 **[§9](#9-brackley-线显式桥联蛋白2026-08-15-新开)**。
> 两条线跑同一套骨架、只换"吸引从哪来"，**互为对照，不是谁替代谁**。

> **目录索引**：implicit spring 的输入、入口、分析和数据统一位于
> [`CDT-implicit-spring-line/`](../CDT-implicit-spring-line/)；explicit particles 统一位于
> [`CDT-explicit-particles-line/`](../CDT-explicit-particles-line/)。本报告保留跨线对账，
> 每条线自己的阶段摘要分别见其 `outfile/report.md`。
**方案文档**：[`../plan.md`](../plan.md)（v0.4，含全部否定结果与重做方案）
**工程约定**：[`../CLAUDE.md`](../CLAUDE.md)（十条实测的 LAMMPS 约束）

> 📌 本文件是 `outfile/` 下**唯一进版本库**的东西（`.gitignore` 的
> `!*/outfile/report.md`）。轨迹与批次产物不进，因为它们由 `spec.json` 的参数 + seed
> 完全可重跑。**本报告里的每个数字都直接写出，不依赖那些产物存活。**

---

## 0. 一段话总结

把 topo IIα 的 CTD 建成**动态桥联**，让它**自己**把无结 DNA 环压实（**不加外壁**），
然后测在这个自发压实的团里 strand passage 的打结动力学，与步骤 03 的**均匀压缩**
在**同一 φ_eff** 下对照。

代码全部完成并通过回归；跑了 9 组探针与 1 个真实批次（`P-pilot`，14 run / 36.3 min / 0 失败）。
**四条科学观察成立，其中两条是模型自发给出、未经拟合的**；
**三条否定结果**（含两次失败的参数标定）已如实记录；
**一条方法学局限**（第 6 节）足以要求下调其中两条观察的措辞强度。

---

## 1. 体系与实现

### 1.1 v0.3 形态（2026-08-14 用户拍板）

```
N 个「只桥联、不催化」的 bridger（每个价数 2 = 一条桥）
     +  1 个催化 topo 段（软核段，负责 strand passage，与 01/03 逐字相同）
     +  **无外加 confinement** —— φ 是测量量，不是输入
```

**为什么不是"单个二聚体"**：单个二聚体（价数 1–2）压不动 1000 珠的链。
*Nat Commun* 16:7239 (2025) 的 lump 里做压实的是 **condensin 的环挤出**，本模型没有 condensin。
标定目标因此换成 **Wu et al.**（bioRxiv 2024.10.15.618281）：topo IIα 单独、无 ATP、
在 ≤100 pM 触发聚合物塌缩，Hill n = 10。这个拆分对上两条实验事实：
lump 形成**依赖 CTD 但不依赖催化活性**、压实**不需要 ATP**。

### 1.2 桥的实现方式（🔴 与文献不同，见第 6 节）

**不是显式蛋白粒子，也不是隐式平均场吸引**，而是由 Python 主循环在 cycle 边界上
增删的 **`fix restrain bond`**（两个特定 DNA 珠之间的谐振子约束）。
每条桥有独立身份（fix ID）、出生时刻、寿命；一个珠子最多进一条桥（价数上限）。

选它的三条理由（全部实测，2026-08-14）：

| | 真 bond（`fix bond/create`）的问题 |
|---|---|
| 1 | cutoff **不能超过 pair cutoff**（本项目 1.12246σ），而 r_bind 要 1.2–2σ → 硬 ERROR |
| 2 | `special_bonds fene` = `lj/coul 0 1 1`，建 bond 会**关掉这一对的 pairwise** → 给拓扑体系开一条零排斥的假穿越通道 |
| 3 | 真 bond 让 `datafile.contour_order()` 抛 ValueError（要求 n_bonds == n_atoms 且每珠度数 2）→ 判型链路全线失效 |

`fix restrain` 三条都避开：不进 bond topology（`bonds` 计数全程 1000）、
不排除 pairwise（被桥的一对停在 0.965σ、`E_pair` 均值 2.61 kT、200/200 帧非零）。

### 1.3 生产时序

```
build_plain_ring（无结环）
  → n_equil = 5×10⁵ 步   自由弛豫（无桥、无 topo 段，拓扑守恒）
  → 制备 200 条桥 × 1.5×10⁶ 步   把链压实
  → 只拆多余的，其余**交棒**给生产段（born_step 记负数）
  → reset_timestep 0，放 topo 段
  → 生产段：每 10 步查一次穿越，每 chunk=1000 步增删桥
```

---

## 2. 代码交付物

| 文件 | 行数 | 说明 |
|---|---|---|
| `lib/topolock/ctd.py` | 约 300 | 纯计算层（不 import lammps）。cell-list 候选搜索 + `BridgeSet` 账本 |
| `lib/tests/test_ctd.py` | 约 200 | **30/30**，两个环境都过 |
| `lib/topolock/knot_typing.py` | 352 | 2026-08-15 从 03 提取（见 §5.9） |
| `lib/topolock/driver.py` | +约 90 | 9 个 `ctd_*` 字段、cycle 边界增删、续跑存桥、制备协议 |
| `lib/topolock/datafile.py` | +约 35 | `read_run_ctd_log()`，按 `# start_step` 锚点拼接 |
| `lib/topolock/observables.py` | +约 150 | `state_timeline` / `knot_rates`（速率版可观测量） |
| `04-exp2-ctd/CDT-implicit-spring-line/script/run_exp2_ctd.py` | 约 660 | 派发器。322 run（改网格后） |
| `04-exp2-ctd/CDT-implicit-spring-line/infile/exp2_ctd.yaml` | — | 参数，含全部取值依据 |
| `04-exp2-ctd/analysis/compaction.py` | 约 220 | `φ_eff` 测量 + 桥的实测 τ_res |
| `04-exp2-ctd/analysis/knot_rate.py` | 约 300 | 速率版 `k_create`（消费 03 的数据） |
| `04-exp2-ctd/CDT-implicit-spring-line/analysis/first_passage.py` | 约 260 | 首达 + 右删失 + Kaplan–Meier |

**回归状态**：`test_ctd` 30/30、`test_observables` 51/51、`test_passage` 64/64、
`test_kmt` 29/29（分析环境）、`check_portability.sh` 绿；
`ctd_n_bridge=0` 时 01/03 的命令序列**逐字不变**（01 十条、03 十一条，实测比对）。

---

## 3. ✅ 通过的自检（判对错的，不是取数的）

### 3.1 🔴 验收第一条：桥联不制造假穿越

**两次独立验证**：

| 条件 | 建桥 | 取样区间 | **检出穿越** | 来源 |
|---|---|---|---|---|
| topo 关 + 50 条桥 | 164 | 10 000 | **0** | 10⁵ 步小算例 |
| topo 关 + 无桥 | 0 | 10 000 | **0** | 同上 |
| topo 开 + 50 条桥 | 168 | 10 000 | **19** | 同上（反向对照） |
| topo 关 + 100 条桥 | — | 生产参数 | **0** | `P-pilot` 两个 run |
| topo 开 + 75/100 条桥 | — | 生产参数 | **679–1038** | `P-pilot` 十二个 run |

**第三行是必须一起跑的反向对照** —— 只看到 0 而不验证检测器还活着，那个 0 什么都不说明。

⚠️ 措辞：判据是"**检出 0 次穿越**"，不是"`B_topo = 0`"。`n_pass = 0` 时 `B_topo` 是
**nan** 而非 0（`observables._empty_result` 特意如此），否则对照跑会自动通过一个它没测的判据。

### 3.2 τ_res 受控

设定 `k_off = 0.02` → 名义 τ_res = `chunk/k_off` = 5×10⁴ 步。
`P-pilot` 十二个 run 实测 **47 523–49 741 步**，比值 **0.96–0.99**。
`k_off` 的时钟按设计工作，桥没有因候选耗尽而被饿着。

### 3.3 续跑不丢桥

`fix restrain` **不进 restart**（实测续跑后被桥两珠 20 000 步内从 1.34σ 飘到 12.38σ，
无 ERROR 无 WARNING）。已实现 checkpoint 存桥 + 重发。
**验证**：续跑后 fid 从 `ctd24` 接着走（未退回 `ctd1`），且断桥最大寿命 **33 000 步 >
续跑点 20 000 步** —— `born_step` 跨过续跑点活下来的直接证据。
`ctd_n_bridge > 0` 时**热重启路径直接抛异常**（桥在 dump 里无足迹，救不回来）。

### 3.4 `φ_eff` 与 03 同尺

`φ_eff = N / (8·(√(5/3)·R_g)³)`。**验证**：均匀实心球 R=13.57 给出 **0.05003**，
与 03 的 `φ = N/(8R³) = 0.05002` 一致。**两把尺一样，数才能对比。**

---

## 4. ⭐ 科学观察（四条）

### 4.1 桥联自己压得动，量程覆盖 03 的全部有效区间

`probe_compact.py`，N=1000 真实体系，各 3×10⁶ 步，从上游 `Eq.5_1` 构型起跑：

| N_bridge | 0 | 25 | 50 | 100 |
|---|---|---|---|---|
| R_g | 25.49 | 19.11 | 15.53 | **13.29** |
| **φ_eff** | 0.0035 | 0.0083 | 0.0155 | **0.0248** |
| MD 开销 | — | +2.7% | +5.8% | +11% |

φ_eff 落在 **[0.0035, 0.025]**，正是 03 测出 `B_topo` 变号（φ≈0.007）、
`k_create` 跨 362× 的那一段。

### 4.2 🔴 体系双稳，两个相落在 03 的拓扑阈值**两侧**

`probe_hyst.py`：同一 `N_bridge` 从两个方向逼近（up = 自由伸展态直接开桥；
down = 先用 200 条桥强压 1.5×10⁶ 步再降到目标），各保持 2×10⁶ 步。

| N_bridge | up 的 R_g | down 的 R_g | 差 | up 的 φ_eff | down 的 φ_eff | 03 在 down 那个 φ 上的 `B_topo` |
|---|---|---|---|---|---|---|
| 25 | 23.12 | 21.19 | 1.93 | 0.0047 | 0.0061 | −0.052（净解结） |
| 50 | 28.71 | 20.43 | **8.28** | 0.0025 | 0.0068 | −0.052 |
| 75 | 29.12 | **15.43** | **13.69** | 0.0024 | **0.0158** | **+0.297（净打结）** |

**伸展相全部落在变号点 φ≈0.007 以下，压实相跨过它。**
自发成核阈值实测在 **75–100 条桥**之间（N=100 从 t=0 起 10⁶–2.5×10⁶ 步内自发塌缩，
N≤75 在同样窗口不塌）。

**含义**：CTD 的桥联**自己**就能把体系推过拓扑阈值，不需要 condensin 投喂 ——
这是 04 相对 03 的独立贡献（03 是用外力把 φ 按上去）。
⚠️ 但见 §6.2：这条的"相变"表述要降级。

### 4.3 ✅ 催化不影响成团 —— 复现实验的 `Y803F` 表型

同参数、只切 `topo_enabled`（N=100、K=10、制备 200×1.5×10⁶、生产 10⁶ 步）：

```
topo OFF （零个软核珠）  R_g 14.0 → 16.1   (+14.8%)
topo ON  （50 个软核珠） R_g 14.0 → 15.9   (+13.9%)
```

两条轨迹几乎重合。**实验（E1）说 lump 形成依赖 CTD、不依赖催化活性
（`Y803F` 催化死却照样成团）；模型自发复现了这个分离，没有为此调过参数。**

顺带排除一个看似合理的机制（结型 ↔ 链尺寸耦合 → "净解结让团胀开"）：
① 04 从**无结初态**起跑，一开始没有结可解；② pilot 的 φ_eff ≈ 0.016–0.020 在
03 的变号点**之上**，那里是净打结、预期收缩；③ 实测开关催化无差别。**三条一致排除。**

另有一条静态证据：压实态的**总 pair 能量只有 0.03 kT** —— φ_eff ≈ 0.02 意味着
珠子只占 2% 体积，**几乎没有硬核接触**，所以把 5% 的珠子变软本就不可能有影响。

### 4.4 维持阈值：**75–100 条桥，且不随 K 变**

`probe_hold.py`：从已制备的压实构型出发，保持 N 条桥、**无外力**跑 2×10⁶ 步，
判据看前半段 → 后半段的漂移（不看末值）。2 个 K × 6 个 N × 4 种子 = 48 arm。

| N | K=3.5 的 R_g | 漂移 | φ_eff | K=10 的 R_g | 漂移 | φ_eff | 判读 |
|---|---|---|---|---|---|---|---|
| 25 | 20.91 | **+12.3%** | 0.0064 | 20.89 | **+19.9%** | 0.0064 | ❌ 都松 |
| 50 | 18.77 | **+9.3%** | 0.0088 | 17.80 | **+16.6%** | 0.0103 | ❌ 都松 |
| **75** | **15.33** | **−0.5%** | **0.0161** | **14.99** | **+0.8%** | **0.0172** | ✅ **都稳** |
| **100** | **14.54** | **−4.7%** | **0.0189** | **12.89** | **−2.4%** | **0.0271** | ✅ **都稳** |
| 150 | 11.48 | −13.1% | 0.0384 | 12.01 | −4.8% | 0.0335 | ⚠️ 只 K=10 稳 |
| 200 | 11.35 | −15.8% | 0.0398 | 10.47 | −13.7% | 0.0506 | ✅ 都还在压 |

**四条结论**：
1. 维持阈值在 50 与 75 之间，**不随 K 变**（6 行里 5 行两个 K 同判读）
2. 两个 K 共同的稳定窗口是 **N = 75 与 100**
3. 🔴 **同 N 不同 K 压出的密度不同**：N=100 时 K=3.5 给 0.0189、K=10 给 0.0271，**差 43%**
   → **K 稳健性对照必须按 `φ_eff` 配对，不能按 `N` 配对**，否则得出"结论依赖 K"的假象
4. **N=200 两个 K 都不能用**（仍在继续致密化）—— "压得更紧"≠"适合做生产"

---

## 5. 批次与探针的原始结果

### 5.1 `P-pilot`（第一个真实批次，2026-08-15）

命令：`--batch P-pilot --n-bridges 0,75,100 --k-offs 0.02 --replicas 4 --n-prod 2000000 --jobs 14`
→ **14 run / 14 并发 / 36.3 min / 0 失败**。

压实测量（`analysis/compaction.py --batch P-pilot`）：

| 档 | R_g | φ_eff | 副本 |
|---|---|---|---|
| nb0（自由链基准） | **25.90** | 0.0033 | 4 |
| nb75 | 14.33 | 0.0197 | 4 |
| nb100 | 15.51 | 0.0163 | 4 |

⚠️ **nb100 未比 nb75 更紧** —— 因为这一批用的是**旧代码**（制备结束把桥全拆），
生产段整段都在重新压实（见 §5.2）。**这批的 φ_eff 不可引用。**

### 5.2 🔴 `P-pilot` 抓出的设计缺陷（已修）

生产段的 R_g 轨迹：

```
nb0          21.4 → 27.0    漂移  −0.1%   ✅ 稳
nb75  rep00  14.2 → 14.5    漂移  −6.6%
nb100 rep03  18.9 → 12.3    漂移 −23.7%   ❌ 整段都在重新压实
topooff      19.8 → 13.1    漂移 −23.1%   ❌ 同上
```

**根因**：制备段收尾时把**所有**制备用的桥 `unfix` 掉，让生产段重建。
拆到重建之间的**零桥窗口**让团胀开（制备结束约 R_g 10.5 → 生产起点 15–21），
生产段又得从头压回去 —— 而压实是成核受限的慢过程。
**用一个干净的 `born_step` 换来主测量段全是瞬态，账算反了。**

**修法**（已落地）：只拆多余的，其余用新增的 `BridgeSet.adopt()` 交棒，
`born_step` 换算到生产时间轴、**允许为负**。验证：生产段起点从 15–21 降到 **14.0**，
断桥最大寿命 395 000 步（远超生产段长度，证明确实继承了制备期出生的桥）。

### 5.3 路径对拍（修复后，4 个种子，N=100/K=10，生产 2×10⁶ 步）

| seed | 前半 R_g | 后半 R_g | 漂移 |
|---|---|---|---|
| 1 | 12.59 | 14.17 | +12.6% |
| 2 | 14.80 | 14.18 | −4.2% |
| 3 | 15.70 | 16.80 | +7.0% |
| 4 | 15.07 | 13.15 | −12.8% |

**四种子平均漂移 +0.65%（基本为零）→ 生产路径确实在稳态**，
单种子 ±13% 是涨落。平台 **R_g = 14.58（φ_eff ≈ 0.019）**，
与维持阈值扫描的 12.89 差 13%，落在种子散布（13.2–16.8）之内 → **两条路径一致**。
先前那个 +27.8% 是 **n=1 的坏运气**。

### 5.4 ❌ b7 抗张力标定（三次，全部未定 K）

要对上的实验值：Wu et al. 说压实抗张力可达 **1.5 pN**。
换算：σ=2.5 nm → 1 ε/σ = 1.646 pN，**1.5 pN = 0.911 ε/σ**。
⚠️ 环被两点拉开时力由**两条并联链股**分担，施加力 = 2 × 每股张力。

**第一次**（单种子、6×10⁵ 步、取末值）：R_g 随张力**不单调**（2.96 pN 比 1.50 pN 还紧），
无结论。根因：`f=0` 那档自己就从 14.5 飘到 16.9，**没稳**。

**第二次**（4 种子 + 先制备 + 恒力下弛豫 10⁶ 步再采样 + 换用 `R_g,⊥`）：

| 每股张力 | 0 | 0.74 pN | 1.50 pN | 2.96 pN | 5.92 pN |
|---|---|---|---|---|---|
| R_g,⊥ | 13.25±0.63 | 13.69±0.71 | 14.24±2.10 | 12.27±1.47 | **9.33±0.79** |
| 相对 f=0 | — | +0.5σ | +0.5σ | −0.6σ | **−3.9σ** |

🔴 **判读方向我一开始写反了**：紧致球各向同性，`R_g,⊥ ≈ √(2/3)·R_g` **很大**；
被拉成沿 x 的线时 y,z 铺展趋近 0，**很小**。**所以有张力下「下降」才是团散开。**
按正确方向读：0.74 与 1.50 pN 撼不动，2.96 pN 开始松，5.92 pN 显著散开。
→ **模型屈服力 3–6 pN，实验 1.5 pN，偏硬 2–4 倍。**

**第三次**（二维扫 K × 张力，4 个 K × 3 个张力 × 4 种子 = 48 arm）：

| K | R_g⊥(0) | R_g⊥(1.5 pN) | R_g⊥(2.96 pN) | rho(1.5) | rho(2.96) |
|---|---|---|---|---|---|
| 2 | 13.51±0.5 | 12.65±0.9 | 11.42±1.2 | 0.94 | 0.85 |
| 3.5 | 14.97±1.8 | 14.03±1.8 | 12.66±1.1 | 0.94 | 0.85 |
| 6 | 15.10±1.8 | 11.70±0.8 | 10.25±0.3 | 0.78 | 0.68 |
| 10 | 13.25±0.6 | 14.24±2.1 | 12.27±1.5 | 1.08 | 0.93 |

🔴 **`rho` 随 K 不单调**（0.94/0.94/0.78/1.08），最软的 K=2 反而比 K=6 更抗拉 ——
**物理上说不通，噪声主导**（rho 误差约 ±0.15–0.2，四值互在 1–1.5σ 内）。
根因同前两次：**保持 50 条桥时体系仍在弛豫**（这一轮正是靠它发现了 §4.4 的维持阈值）。

**结论**：`ctd_k = 10` 的状态是「**已知偏硬 2–4 倍、具体取值未定**」。
报告与论文中**不得写成"已按 1.5 pN 标定"**。

### 5.5 塌缩不是必然发生的：初始构型决定成不成核

同样 50 条桥、同样 3×10⁶ 步：

| 起点 | 起始 R_g | 末 R_g | 塌了吗 |
|---|---|---|---|
| 上游 `Eq.5_1`（已平衡、打 5₁ 结） | 22.4 | **15.53** | ✅ |
| `build_plain_ring`（环面盘绕曲线） | 20.1 | 20.79 | ❌ |

**原因不用跑 MD 就能查**：数 `r_bind=1.5σ` 内、沿链间隔 >10 的非局部接触对 ——
`build_plain_ring` 的环面构型是 **0 个**，上游构型 4 个。
**规则结构各匝间距大于 r_bind，桥根本没法成核**，而 BIA 是正反馈机制。

**这不是设计错误，是探针没复现 driver 的流程**：driver 是"生成环 → `n_equil` 期间
**没有桥**自由弛豫 → 生产阶段才开桥"。自由弛豫把规则结构打散：

```
步(1e5)    1     2     3     4     5     6
R_g      24.2  25.9  25.8  23.6  22.1  22.0    ← 2e5 步到自由链平台
可成桥接触  0     5    17     2    20    12    ← 3e5 步后稳定有 10-20 个
```

→ **`n_equil = 5×10⁵` 足够**（我一度按"塌缩时间"给到 5×10⁶，那是把生产阶段该干的事
算进了平衡阶段，会把批次墙钟从 4 h 顶到 13.7 h）。

✅ **自由弛豫不破坏无结态**：driver 是 `run n_equil` → `reset_timestep 0` → 然后才放
topo 段，弛豫全程链上只有 type 1（硬核 WCA），拓扑守恒。
直接证据是 03 的 `topo_enabled=False` 对照跑 **81/81 帧结型恒为 5_1**。

### 5.6 04a：速率版可观测量（零 MD 机时，消费 03 的数据）

主可观测量从**稳态概率**换成**速率**的理由（`docs/07` C5）：实验读出的是"固定时间窗内
曾经打结的分子占比"，是个**时间**量；而在 03 的同一批数据上，`k_create` 跨 **362×**、
稳态 `P_knot` 只跨 **7×**。

`k_create = (unknot→knotted 转变次数) / (处于无结态的总步数)`，对
`03-H1-density/outfile/C-fine/` 重算（**三条清洗缺一不可**：排除标签被抽样的 φ=0.05
两个 run、加持久性阈值 δ、做 burn-in 扫描）：

| φ | 0 | 0.005 | 0.010 | 0.015 | 0.020 | 0.030 |
|---|---|---|---|---|---|---|
| k_create（δ=0） | 0.27 | 1.80 | 6.32 | 13.82 | 32.60 | 67.87 |
| **k_create（δ=10³）** | **0.12** | **0.90** | **3.62** | **5.56** | **16.52** | **42.01** |
| k_create（δ=10³，burn=4×10⁶） | 0.14 | 0.76 | 4.50 | 7.92 | 15.38 | 49.10 |
| P_knot（稳态） | 0.14 | 0.35 | 0.56 | 0.81 | 0.93 | 0.99 |

幂律拟合 **`k_create ∝ φ^2.12`**。跨度 **362×** vs `P_knot` 的 **7×**。

⚠️ **24–57% 的 unknot→knot 转变活不过 1000 步**，绝大多数是**同一对 bead 在 10–60 步内
反向穿回来**的抖动。**剔除率随 φ 变**（φ=0 是 57%、φ=0.03 是 24%），
所以不去抖会污染密度依赖本身。

**与实验的对照方式**：**不反解靶值**。实验给的是同一协议下的
`(P_WT, P_EQ) = (0.82, 0.10)`；反解出的 `k_WT/k_EQ ≈ 15.9` **不可用** ——
EQ 的 10.1% 低于催化死对照 `Y803F` 的 **15.15%** 非拓扑本底，比值无上界；
二项 95% CI 已是 [6.9, 42.8]；单指数模型形式也不成立（多步串联有 lag，
Erlang-2 给 5.8、Erlang-3 给 4.0）。

### 5.7 与实验的定量对账（Source Data 逐点重算）

`Nat Commun` 16:7239 的 `Fig6.xlsx`：

| 量 | WT | EQ | 比 |
|---|---|---|---|
| lump 的 **DNA 含量**（Fig 6f） | 29.25 ± 4.82 kb (n=21) | 20.02 ± 6.87 kb (n=15) | **1.46×** |
| 抗蛋白酶（Fig 6g） | **81.7%** | **10.1%** | **8.09×** |
| 形成速率（Fig 6e） | 0.72 kbp/s | 0.19 | 3.8× |
| lump 存活时长（Fig 6c） | 17.7±2.9 min (n=31) | 17.3±2.8 (n=14) | ⚠️ **87% 右删失，不可用** |

**1.46× 的尺寸差解释不了 8.09× 的打结差**：按 `k ∝ φ^2.12`，1.46× 只值 **2.23×**；
若 lump 是等密度 globule（V ∝ N），φ 比就是 **1.00**、速率比 **1.00×**。
→ **密度这一个轴不够**，这正是 04 存在的理由。
⚠️ 观测窗是**约 200 秒**（Fig 3 的时间轴），不是 20 分钟 —— 后者是 Fig 6c 的 lump 存活上限。

### 5.8 时间标度

⚠️ **项目文档明确规定不能硬乘**（`docs/03`：要靠"跟实验对同一个可观测量"标定）。
下面是**量级估计**：按布朗标定（`t_damp=1τ`、m=1、kT=1 → D = 1 σ²/τ；
珠半径 1.25 nm、水 1 mPa·s）→ D = 1.75×10⁻¹⁰ m²/s → **1 τ ≈ 36 ns，1 步 ≈ 0.36 ns**。

| | 步数 | 名义时间 |
|---|---|---|
| Pilot 生产段 | 2×10⁶ | ≈ 0.7 ms |
| 单个 run 全程 | 4×10⁶ | ≈ 1.4 ms |

**与实验差 5 个数量级**（观测窗约 200 s）。这是已知且写进计划的 ——
Level 1 的用途是标定 kernel，不是直接跑到实验时标。

### 5.9 判型逻辑从 03 提取（用户单次授权）

`type_run` / `knot_labels` / `traj_labels` / `type_one` / `frame_cost` 提取到
`lib/topolock/knot_typing.py`（352 行，函数体逐字未改）；
`03-H1-density/analysis/btopo_vs_density.py` 636 → 447 行，改 5 处
（加 import、7 处调用加前缀、子进程入口改 `python -m topolock.knot_typing`、
`--type-run` 分支搬走、预算从改模块全局量换成显式传参）。

**三重验证**：C-fine 与 B-tier 的 `btopo_{vs_phi,per_run}.tsv` **逐字节相同**；
**强制重判**一个 run（真正走新 worker）后 `knot_labels.tsv` / `traj_labels.tsv`
**也逐字节相同**。

**顺带修掉一个既有 bug**：`traj_labels` 里 `got` 只在 `cache.exists() and not force`
分支赋值，父进程分支无条件引用 → `--force-retype` 一直是**静默半失效**的
（`UnboundLocalError` 被 `analyse_run` 的异常处理吃掉，表现成"没有 traj 标签"，
后果是重算时 `P_knot` 静默缺失）。已确认是原文就有的，已修，记进 `docs/07`。

### 5.10 吞吐实测

| 并发 | 单进程步/秒 | 总吞吐 |
|---|---|---|
| 1 | 4586（纯 MD 7594） | — |
| 16 | 约 1084 | 17 300 |
| **24** | **约 850** | 20 400（**只高 18%**） |

⚠️ **`run_exp2_ctd.py` 的 dry-run 估时曲线只有 1 并发与 16 并发两个实测点，
24 并发处会高估吞吐**。提交前把 `(24, 850)` 补进 `_THROUGHPUT`。

---

## 6. 🔴 方法学局限（必须与结果一起引用）

### 6.1 桥的实现没有文献先例，且不满足细致平衡

三种做法的对比：

| | 蛋白粒子 | "吸引"是什么 | 价数 | 热力学自洽 | 参数可借 |
|---|---|---|---|---|---|
| 隐式平均场（模型 A，已删） | 无 | DNA 珠之间的吸引 pair 势 | **无上限** | ✅ | ✅ |
| 显式粒子（文献做法） | 有，会扩散 | 蛋白珠–DNA 珠 pair 势 | ✅ patch 数 | ✅ | ✅ |
| **本实现** | **无** | 两个特定珠之间的谐振子约束，逐条有身份/寿命 | ✅ 硬上限 | **❌** | **❌** |

**具体不严谨在四处**：

1. **没有热力学自洽性**。桥由**外部时钟**（`k_on`/`k_off`）驱动，**与构型能量无关**，
   所以桥的系综在构造上就是**非平衡**的，背后没有可推出它的自由能。
2. **违反 Bell 定律**。被拉紧的桥（能量高）与松弛的桥断裂速率**相同**；
   真实的键在受力下断得更快。**这直接影响 §5.4 的抗张力标定** ——
   测的是一个不满足力–寿命关系的对象。
3. **配对是我们挑的**（`r_bind` 内均匀随机），不是物理相遇决定的。可作为"对称规则"
   辩护，但它是**假设**而非推论。
4. **没有蛋白浓度轴**。`N_bridge` 是强加的，不从 [蛋白] 涌现 ——
   **Wu et al. 的 78 pM 在本模型里没有对应物**。

**因此借不到文献标定好的参数**：Brackley 的 `ε_P`（k_BT）与本实现的 `K`（k_BT/σ²）
**量纲不同**，无法换算。这正是 §5.4 折腾三轮仍未定 K 的根本原因。

### 6.2 由此必须下调措辞的两条

| 原表述 | 应改为 |
|---|---|
| "双稳 + 滞后是对 Hill n=10 的**预测性复现**，说明是**一级相变**" | "**观察到双稳与滞后**；但体系非平衡、`N` 被强加，**"相变"没有热力学基础**，可能是**动力学假象**。机制待定" |
| "自发成核阈值 75–100 条桥 ≈ `[topo IIα]_c = 78 pM`" | **删除这个类比**。模型里没有浓度轴，无从对应 |

### 6.3 受影响较小的结论

- §3.1 验收第一条 —— 纯几何检验，不依赖桥的热力学
- §4.3 催化不影响成团 —— 开关对照，两边同样非平衡，**差值**有意义
- **04 的核心问题**（同 φ_eff 下桥联压实 vs 均匀压缩的打结动力学）——
  只要构象系综合理，桥的来源次要

### 6.4 其它体系层面的保留

- 本项目是**闭合环 + Lk 严格守恒**，实验是**线性链 + 自由旋转端**，长度差 6.6×
- 持久长度差 4 倍（模型 `l_p = 5σ = 12.5 nm` vs 真实 dsDNA 50 nm，`docs/07` C1）
- lump 只吞掉链的一部分（实验 WT 60% / EQ 41%），链外还挂着长自由臂；模型是整条环
- 实验的"抗蛋白酶"是**力学**读数，不是判型；且带 **15% 非拓扑本底**（Y803F）

---

## 7. 图怎么画、数据在哪

所有探针已按模型归档到
[`CDT-implicit-spring-line/outfile/probes/`](../CDT-implicit-spring-line/outfile/probes/) 与
[`CDT-explicit-particles-line/outfile/probes/`](../CDT-explicit-particles-line/outfile/probes/)。
⚠️ `outfile/` 除本报告外都被 gitignore，但文件在磁盘上；
**本报告第 4、5 节的数字已全部写出，不依赖它们存活**。

| 图 | 画什么 | 数据 | 怎么画 |
|---|---|---|---|
| **F1** 压实曲线 | `φ_eff` vs `N_bridge` | `probes/probe_compact.log` `.json` | 折线 + 误差棒；横轴 `N_bridge`，纵轴 `φ_eff`；**加一条水平带标出 03 测过的 φ 区间 [0.005, 0.03]**。`analysis/compaction.py` 的 `--no-plot` 去掉即自动出图 |
| **F2** 🔴 滞后回线 | `R_g` vs `N_bridge`，**两条支** | `probes/hyst_{25,50,75}.log`，字段 `==> up/down` | 两条折线（up 空心、down 实心）+ 竖直虚线标维持阈值；**再加一条水平线标 03 的 `B_topo` 变号点对应的 φ_eff ≈ 0.007**，让"两相分居阈值两侧"一眼可见。**这是最有说服力的一张** |
| **F3** 维持阈值 | 漂移% vs `N_bridge`，两个 K | `probes/hold.log`（`HOLD\tK\tN\tseed\t前半\t后半\t漂移\t轨迹`） | 折线；**±5% 画成灰带**；带内 = 稳态可用。第 8 列是完整 R_g 轨迹，可做插图 |
| **F4** 抗张力 | `R_g,⊥` vs 张力(pN)，四个 K | `probes/arms.log`（第二次）、`probes/Kscan.log`（第三次，`ARM\tK\tseed\t张力\tR_g\tR_g⊥\t活桥`） | 折线 + SEM；**竖线标 1.5 pN**。⚠️ 必须在图注写明"下降 = 团散开"，方向反直觉 |
| **F5** 速率 vs 密度 | `k_create` vs `φ`，对比 `P_knot` | `03-H1-density/outfile/C-fine/knot_rate.tsv` | **双纵轴或双子图**：左 `k_create`（对数轴，跨 362×），右 `P_knot`（线性，跨 7×）。这张图的全部说服力在于**两条曲线的跨度对比** |
| **F6** 首达曲线 | `P_res(t)` Kaplan–Meier | 待生产批次；`CDT-implicit-spring-line/analysis/first_passage.py` 自动出 | 阶梯图，按 `(N_bridge, k_off)` 分组；纵轴 0–1。**这是与实验直接可比的那张**（对应抗蛋白酶比例） |
| **F7** 催化对照 | `R_g` 时间序列，topo on/off | `probes/topo_effect.log` | 两条重合的曲线；**重合本身就是结论**，图注要点明这复现了 `Y803F` 表型 |
| **F8** 生产段稳态 | `R_g` 时间序列，4 个种子 | `probes/path.log`（第 6 字段是完整轨迹） | 四条细线 + 粗均值线；标注"四种子平均漂移 +0.65%" |

**批次产物**（不进版本库，可由 `spec.json` + seed 重跑）：

| 路径 | 内容 |
|---|---|
| `04-exp2-ctd/CDT-implicit-spring-line/outfile/P-pilot/` | 14 个 run 的完整产物 + `compaction.tsv` |
| `04-exp2-ctd/CDT-implicit-spring-line/outfile/P-pilot/*/spec.json` | 每个 run 的完整参数 + 环境 |
| `04-exp2-ctd/CDT-implicit-spring-line/outfile/P-pilot/*/ctd_log.tsv` | 桥的建/断事件（step, action, fid, i, j, age） |
| `03-H1-density/outfile/C-fine/knot_rate.{tsv,png}` | 04a 的产出（速率 vs 密度） |
| `04-exp2-ctd/paper/` | 8 篇文献 PDF + NC 2025 的 Supplementary 与 16 个 Source Data xlsx |

---

## 8. 未解决 / 下一步

| # | 事项 | 状态 |
|---|---|---|
| 1 | **`ctd_k` 未定** | 已知偏硬 2–4 倍。三次标定均未定值。⚠️ 受 §6.1 第 2 条影响，标定本身的物理意义存疑 |
| 2 | **`n_prod`** | ✅ 已由 pilot 定为 **4×10⁶**，见 §9.1；正式 `P1` 已完成 |
| 3 | **首达分析** | ✅ `P1` 的 112 个生产副本全部判型，Kaplan–Meier 与 rate 分析见 §9.4–9.5 |

## 9. 2026-08-16 更新：`n_prod` 已定，restraint 正式批次已完成

### 9.1 Pilot 如何定出生产长度

`P-pilot` 在持久性窗口 `persist=1000` 步下给出：`N_bridge=75` 与 100 的持久首达
中位数分别约 `1.49e4` 与 `1.30e4` 步，4/4 副本均在 2e6 步内首达；无桥对照则
有 2/4 在 2e6 步内仍未首达，带删失的指数汇总量约 `tau=2.05e6` 步。由于分布
明显非指数，指数值只用来估算观测窗，不作为物理模型。最终采用
**`n_prod=4e6` 步**：桥联组远长于其首达尺度，同时把无桥组的预期删失从约 38%
降至约 14%；正式分析仍保留实际右删失并使用 Kaplan–Meier。

持久性扫描表明 `persist=1000` 已进入平台：75 桥的中位数由 `persist=0` 的 7535
变为 14890，在 `persist=10000` 时为 15430；100 桥相应为 5900、13045、13045。
因此不做持久性过滤会把短暂的来回穿越误算为“打结”。

### 9.2 `P1` 完成状态

- 参数：`N_bridge=[0,50,75,100]`，`k_off=[0.2,0.02]`，每格 16 副本；另有 2 个
  `N_bridge=100, k_off=0.02` 的 topo-off 自检。
- 总量：114 runs，最大并发 24，`n_prod=4e6`。
- 结果：**114/114 成功，0 failed，实际墙钟 11.3 h**。
- 两个 topo-off run 的 passages 都是 **0**；说明 restraint 和压实态本身没有绕过
  WCA/检测器制造假阳性。
- 原始数据：`CDT-implicit-spring-line/outfile/P1/<tag>/`；完成日志：`CDT-implicit-spring-line/outfile/probes/P1.log`；每个 run 的
  `spec.json`、`traj.lammpstrj`、`passage_log.tsv`、`ctd_log.tsv`、
  `passage_frames.f32` 与 `restart.4000000.lmp` 均已落盘。

dry-run 曾估计约 6.4 h，而实测为 11.3 h。差异说明此前把单 worker 吞吐外推到
24 并发过于乐观；以后排期应优先使用本批实测墙钟，不能继续沿用 6.4 h。

`P1` 的 compaction、knot typing、first-passage 与 knot-rate 后处理正在随后执行；
结果会追加到本节，而不是覆盖原始阶段记录。

### 9.3 `P1` 压实度与驻留时间控制（burn-in = 1e6）

| `N_bridge` | `k_off` | 副本 | mean `R_g` | `φ_eff` | 实测/名义 `tau_res` |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.2 | 16 | 30.76 | 0.0020 | — |
| 50 | 0.02 | 16 | 17.26 | 0.0113 | 1.02 |
| 50 | 0.2 | 16 | 15.35 | 0.0161 | 1.00 |
| 75 | 0.02 | 16 | 13.94 | 0.0214 | 1.01 |
| 75 | 0.2 | 16 | 13.41 | 0.0241 | 1.00 |
| 100 | 0.02 | 16 | 12.95 | 0.0267 | 1.01 |
| 100 | 0.2 | 16 | 11.37 | 0.0395 | 1.00 |

这张表给出两个阶段结论。第一，桥联在没有外加 spherical confinement 的情况下
确实自行产生了从稀链到高密 globule 的连续跨度；除 `100/0.2` 稍高外，主要格点
覆盖了步骤 03 实测的 `φ≈0.005–0.03` 区间。第二，`tau_res` 的实测/名义比为
1.00–1.02，说明 restart、bridge carry-over 和断开时钟没有把主轴弄丢。

数据位于 `CDT-implicit-spring-line/outfile/P1/compaction.tsv`，逐 run 输出与命令记录位于
`CDT-implicit-spring-line/outfile/probes/P1_compaction.log`。计算定义为
`φ_eff=N/[8(sqrt(5/3)R_g)^3]`。绘图时应以 `(N_bridge,k_off)` 分组，在横轴放
`N_bridge`、纵轴放 `φ_eff`，显示 16 个独立副本散点和组均值/置信区间，不能只画
均值折线，因为相同格点的 compaction dispersion 是结果的一部分。

分析时还发现并修复了一个聚合 bug：两个 topo-off run 原本会被混入
`N_bridge=100,k_off=0.02`，令该格显示 18 个副本。现在逐 run 表仍保留 topo-off
用于核对压实度，但生产格点汇总明确排除它们。

### 9.4 持久首达与 Kaplan–Meier 结果

全部 112 个生产 run 的 313,949 个 passage-adjacent frames 已完成 knot typing，
无 timeout。`persist=1000` 步时：

| `N_bridge` | `k_off` | 首达/16 | KM median `t_first` | 指数 `tau`（仅汇总） | CV |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.2 | 7/16 | **未达到** | 6,808,944 | 0.50 |
| 50 | 0.02 | 16/16 | 16,510 | 20,286 | 0.63 |
| 50 | 0.2 | 16/16 | 14,060 | 12,614 | 0.70 |
| 75 | 0.02 | 16/16 | 17,400 | 22,486 | 0.89 |
| 75 | 0.2 | 16/16 | 12,600 | 14,766 | 0.68 |
| 100 | 0.02 | 16/16 | 17,440 | 21,872 | 0.75 |
| 100 | 0.2 | 16/16 | 6,800 | 9,547 | 1.04 |

在固定窗口 20k 步时，各格阳性数依次为 0/16、11/16、12/16、8/16、13/16、
8/16、15/16；50k 步时所有有桥格达到 15–16/16，而无桥仍为 0/16。到 4e6
步无桥也只有 7/16，因此其 KM 生存曲线仍高于 0.5，**KM median 不存在**。

分析时修复了一个右删失口径错误：旧表把“已首达的 7 个无桥副本”的普通中位数
1.31e6 错叫成总体中位数。现在中位数由 Kaplan–Meier 曲线首次达到 `S<=0.5`
定义；同时 tied events/censoring 按时刻成组处理，结果不再依赖输入顺序。

`persist` 仍是重要的 operational definition：从 1000 提到 10000 步时，有桥格
KM median 可增加约 1–2 倍。因此主文必须展示 `δ=0/1000/10000` 敏感性，不能把
1000 当作天然常数。数据：`CDT-implicit-spring-line/outfile/P1/first_passage.tsv`；日志：
`CDT-implicit-spring-line/outfile/probes/P1_first_passage.log`。正式图应运行不带 `--no-plot` 的
`CDT-implicit-spring-line/analysis/first_passage.py`，绘制 `P_res(t)=1-S(t)` 阶梯曲线并标出删失。

### 9.5 knot creation/removal rate：当前 restraint 模型没有给出独立的长驻留收益

新增 `CDT-implicit-spring-line/analysis/ctd_knot_rate.py`，专门按步骤 04 的 `(N_bridge,k_off)` 轴汇总；
原 `knot_rate.py` 继续只处理步骤 03 的 `φ` 轴，避免静默混轴。计数先跨副本 pooling
再除以 dwell time，并以副本 bootstrap 给出 95% CI：

| `N_bridge` | `k_off` | `k_create/10^6`（95% CI） | `k_remove/10^6` |
|---:|---:|---:|---:|
| 0 | 0.2 | 0.175 [0.075, 0.290] | 2.282 |
| 50 | 0.02 | 31.517 [26.612, 38.232] | 4.292 |
| 50 | 0.2 | 56.033 [48.705, 67.207] | 3.176 |
| 75 | 0.02 | 50.001 [41.295, 63.799] | 1.880 |
| 75 | 0.2 | 70.078 [56.519, 96.410] | 0.811 |
| 100 | 0.02 | 50.880 [39.475, 66.262] | 0.815 |
| 100 | 0.2 | 121.107 [86.491, 174.469] | 0.251 |

桥联相对无桥把 `k_create` 提高约 180–690 倍，并随着压实增强显著降低
`k_remove`。但在固定桥数下，**短驻留** `k_off=0.2` 反而比长驻留 0.02 快：
50/75/100 桥分别为 1.78×、1.40×、2.38×。这不是预期的“长驻留增加同一处反复
尝试”。更重要的是，短驻留格的 `φ_eff` 也更高；用步骤 03 的
`k_create∝φ^2.49` 预测，仅密度差就应给 2.42×、1.34×、2.65×，与观测比值非常
接近。**所以 P1 没有检测到独立于 compaction 的 residence-time 增益。**

这条结论只否定当前 restraint 实现中的独立 `tau_res` 效应，不等于否定真实 CTD。
当前桥由外部时钟随机拆建，短寿命桥更快探索新的 bead pairs，可能更容易退火进致密
状态；它不服从 Bell's law，也没有 thermodynamic concentration axis。正因为如此，
Brackley 显式粒子线必须继续，它是区分“真实显式吸附动力学”与“driver-managed
重排伪效应”的必要对照。

`persist=10000` 会把绝对 rate 降低约 2–3 倍，但短驻留更快的方向不变。数据：
`CDT-implicit-spring-line/outfile/P1/ctd_knot_rate.tsv`；日志：`CDT-implicit-spring-line/outfile/probes/P1_knot_rate.log`。
| 4 | ~~是否改用显式粒子~~ | ✅ **已做**，作为**第二条平行线**而不是替换。见 [§9](#9-brackley-线显式桥联蛋白2026-08-15-新开)。走 Brackley **2013 的各向同性版**而不是 2020 patchy 刚体（后者要换整套积分路径，不该和"显式化"捆在一起做） |
| 5 | `_THROUGHPUT` 补 (24, 850) | 未做。当前 dry-run 在 24 并发处高估 |
| 6 | 结型 ↔ 链尺寸耦合的直接检验 | ✅ **已做，否定**（`probe_rg_at_knot.py`，零机时）。瞬时版**问法本身是错的**（事件帧只隔 10 步，R_g 弛豫时标 10⁴–10⁵ 步，差四个量级）；平衡版符号与预言相反但只有 2 条 run 够格。🔴 **副产物才是重点**：14 条 run 里只有 2 条同时见过有结与无结态，其余全程一个态 —— `P_create` 的分母不存在。详见 `../plan.md` §11.8 |
| 7 | 第三个稳定压实点 | 两个 K 共同可用的只有 N=75、100。想要第三个需在 100–150 之间再扫一轮 |

**生产批次形态**（`--dry-run` 已验）：322 run = 288 生产 + 32 无桥对照 + 2 topo-off 自检，
并发 24，dry-run 报 4.2 h，**按实测 850 步/秒重算约 5 h**。

### 9.6 Brackley 显式线当前运行（2026-08-16）

`B-pilot` 证明原先从无制备 up branch 选择的 `M=150–250` 在正式 down-branch
制备后会过度压实。因此现已提交 `B-down`：`eps_P=3.5`、
`eps_prep=6.0` 持续 `1e6` steps、`N_prot=[50,75,100,125,150]`、每点 4 副本、
`n_prod=2e6`，共 20 runs/20 并发。配置固化在
`CDT-explicit-particles-line/infile/brackley_down_pilot.yaml`，数据写入 `CDT-explicit-particles-line/outfile/B-down/`。

本轮不是正式科学比较，而是 production-grid calibration。验收顺序为：先检查
`|R_g drift|<=5%`，再要求 `phi_eff` 落入步骤 03 已验证的 0.005–0.03 区间，最后
检查同一 `N_prot` 的 4 个副本是否分裂成稀/密两相。未通过前不会扩大到 32 副本。

#### `B-down` 结果

20/20 runs 成功，实际墙钟 28.0 min。burn-in 1e6 后：

| `N_prot` | 副本 | mean `R_g` | group `φ_eff` | 满足逐 run `|drift|≤5%` |
|---:|---:|---:|---:|---:|
| 50 | 4 | 18.41 | 0.0093 | 1/4 |
| 75 | 4 | 16.95 | 0.0119 | 0/4 |
| 100 | 4 | 16.70 | 0.0125 | 3/4 |
| 125 | 4 | 12.66 | 0.0287 | 1/4 |
| 150 | 4 | 11.31 | 0.0401 | 1/4 |

密度上，50–100 是候选窗口；125 的部分副本已超过 0.037，150 组均超过 0.03。
时间上，2e6 尚不足以给出稳定格点，副本既有继续收缩也有回胀，表明体系在双稳区
发生慢交换或尚未弛豫。因此暂不把 YAML 正式网格改成这些值。

passages 数从 M50 的 0.29–0.42M 上升到 M150 的 1.08–1.27M。检查确认：
DNA–DNA WCA 仍在；`gather_atoms` 只截取 id 1–1000 的 DNA；topo-off 是 0；
M50/M100 的事件分别分布在约 14k/24k 个 bead pairs，不是单 pair 高频抖动。
当前最可能的物理解释是显式 binders 在 soft catalytic segment 周围维持了大量
juxtaposition，产生反复 strand passage。由于 frame 数接近存储上限，本 pilot
只用于 compaction calibration，不做完整 knot-rate。

必须强调模型边界：当前显式线是“一个 catalytic segment + 多个自由 Brackley
binders”，而非“多个带 CTD 的完整 topo IIα 粒子”。它解决了 restraint 的
thermodynamic consistency 与浓度轴问题，却尚未把 binder 与 catalytic core
tether 成同一分子；所以百万 passages 不能直接解释成真实 topo IIα turnover。

数据：`CDT-explicit-particles-line/outfile/B-down/compaction.tsv`、`CDT-explicit-particles-line/outfile/probes/B-down_compaction.log`，
逐 run passage 数据在 `CDT-explicit-particles-line/outfile/B-down/<tag>/passage_log.tsv`。

#### 存储约束与 periodic pilot

`B-down` 总计占 36 GB，单 run 的 `passage_frames.f32` 为 1.8–2.2 GB；若把
32 副本、4e6 步正式批次照此展开，预计将达到数百 GB。由于百万级 recrossing
还会让 event-level first passage 立即饱和，这既是工程存储墙，也是统计口径问题。

已提交 `B-periodic`：保持显式蛋白、down-branch 制备、soft topo relocation 与
4e6 生产段不变，仅关闭被动 passage recorder，改为每 1e4 步保存一次 DNA snapshot。
格点为 M=50/75/100，各 4 副本，共 12 runs/12 并发。配置：
`CDT-explicit-particles-line/infile/brackley_periodic_pilot.yaml`；输出：`CDT-explicit-particles-line/outfile/B-periodic/`。该批次将回答
两件事：4e6 是否足以稳定 compaction，以及 bounded periodic sampling 是否足以
定义可复现的 `P_knot(t)` 与持久状态。

`B-periodic` 12/12 MD 成功，墙钟 18.4 min，总数据仅 188 MB。后 2e6 步的组均
`phi_eff` 为 M50=0.0067、M75=0.0142、M100=0.0251，但 M100 有一条副本进入
`phi=0.0647` 过密相。该过密副本单核判型 26 min 仍未结束，故只终止其分析进程，
MD 数据完整保留；其余 11 条均完成 401 个 periodic snapshots 判型。

拓扑响应已饱和：M50 4/4、M75 4/4、M100 3/3 最终持续有结，后半程 knotted
occupancy 为 99.5–100%。以连续 100k 步仍有结作为 periodic persistence 判据，
M50 首达 30k–190k，M75 为 10k–20k，M100 为 20k–50k。故 M=50–100 不能用于
解析浓度响应斜率，下一轮必须下移到 M=0–50，寻找 0→1 transition。

已提交 `B-transition`：M=[0,10,20,30,40,50]，每点 8 副本，保持同一
down-branch、periodic-10k、`n_prod=4e6` 协议；48 runs/24 并发。配置在
`CDT-explicit-particles-line/infile/brackley_transition_pilot.yaml`。本轮的决策量是每个浓度的 durable-knot
阳性比例和 compaction 相分数，而不是百万 passage 的逐事件 rate。

`B-transition` 现已 48/48 MD 完成，0 hard error；48/48 periodic trajectories
完成 knot typing。burn-in=2e6 后，M=0/10/20/30/40/50 的组均 `phi_eff` 分别为
0.0021/0.0025/0.0032/0.0035/0.0042/0.0049，形成平滑的低密度浓度轴且没有过密
判型墙。批次总数据 721 MB。中途发生过重复 dispatcher 导致 checkpoint 竞态；停止
全部重复 worker 后逐 run 审计，所有未完成 checkpoint 均与 restart 23/23 配对，最终
由唯一 transient user unit 完成，完整的 48 个终态均存在。

### 9.7 `B-transition` periodic topology：转变位于 M=10–30

新增 `CDT-explicit-particles-line/analysis/periodic_topology.py`，把 periodic snapshots 上的拓扑读出固定为三个
互不混淆的 operational observables：

1. `ever_durable`：第一次出现 knotted，且随后 `persist=100000` 步内每个已采样
   snapshot 都保持 knotted；之后仍允许解结。因此它是带时间分辨率限制的首达量。
2. `endpoint_resistant`：在生产终点前连续 `100000` 步的所有 snapshot 都是 knotted。
   这是当前最接近固定时刻 protease-resistant fraction 的**主终点**。
3. `late_occupancy`：丢弃前 `2e6` 步后，periodic snapshots 中 knotted 的比例。
   它描述后半程占据率，不等同于首达概率或 event-level rate。

脚本额外修正了一个统计边界：当 horizon 小于 `persist`、或窗口没有覆盖完整的
`[T-persist,T]` 时必须判为 unavailable/negative，不能因为当前看到一个 knotted
snapshot 就提前记阳性。4 个合成边界测试全部通过。

| `N_prot=M` | n | `ever_durable` | `endpoint_resistant` | Wilson 95% CI | mean late occupancy | median observed first durable |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 8 | 2/8 | 1/8 = 0.125 | [0.02, 0.47] | 0.011 | 2.605e6 |
| 10 | 8 | 6/8 | 0/8 = 0.000 | [0.00, 0.32] | 0.136 | 1.075e6 |
| 20 | 8 | 8/8 | 5/8 = 0.625 | [0.31, 0.86] | 0.750 | 5.25e5 |
| 30 | 8 | 8/8 | 7/8 = 0.875 | [0.53, 0.98] | 0.942 | 2.35e5 |
| 40 | 8 | 8/8 | 8/8 = 1.000 | [0.68, 1.00] | 0.978 | 5.5e4 |
| 50 | 8 | 8/8 | 8/8 = 1.000 | [0.68, 1.00] | 0.997 | 7.5e4 |

结论是浓度响应转变落在 **M=10–30**，M≥40 已接近饱和；这与 compaction 的平滑
增大同时出现，但当前 8 副本的 CI 很宽，M=0 的 1/8 与 M=10 的 0/8 也完全在抽样
误差内，不能解读成低浓度非单调。值得注意的是 M=20/30 的主终点 0.625/0.875 已
跨过实验约 0.10→0.82 的范围，但这只说明模型产生了可解析的 concentration response，
**不能**把某个 M 直接标成 EQ/WT：M 是盒中 generic binder 数，当前模型也还没有
把 binder 与 catalytic core tether 成完整 topo IIα。

原始输出：`CDT-explicit-particles-line/outfile/B-transition/periodic_topology_runs.tsv`（逐副本）、
`periodic_topology_summary.tsv`（格点汇总）和 `periodic_p_res.tsv`（随时间的主终点
曲线）。正式图应画：横轴 M、纵轴 `endpoint_resistant`，显示单个格点的 Wilson CI；
另画 `periodic_p_res.tsv` 的阶梯/点线时间曲线。不要把分类浓度点用平滑曲线连接成
已经证实的 Hill law；拟合只能在副本扩充后作为描述性模型，并报告不确定度。

#### 副本扩充与并发实测

同一 `B-transition` batch 已按相同 seed 规则把 M=0/10/20/30/40 扩到 32 副本，
`--resume` 会保留并跳过原有 8 个，只新增 120 runs；M50 已饱和，不再浪费副本。
首次按并发上限 24 启动时，生产 loop 实测约 1.16 s/1000 steps，即约
862 steps/s/worker。24 路虽然核数未超限，但内存带宽/L3 竞争令总吞吐低于此前
12 路 `B-periodic`，因此在 checkpoint 边界停止并改成 **12 并发续跑**。停止时已有
109 个全批次目录到达终点，16 个运行中 checkpoint 均有效（0.23e6–3.83e6）；
续跑未改 seed、力场、制备或生产协议。派发日志：
`CDT-explicit-particles-line/outfile/probes/B-transition_expand.log` 与 `B-transition_expand12.log`。

#### 32 副本正式结果（2026-08-17）

扩充批次 160/160（M=0/10/20/30/40 各 32）完成，0 hard error；M50 保留 pilot
的 8 个副本。12 并发续跑段实际墙钟 55.8 min，后半程新启动的 M30/M40 完整 run
约 12–14 min/条，证实 12 并发的总吞吐远优于 24 并发。新增 120 条 periodic
trajectory 全部完成 pythonknot+KMT 判型，0 timeout，每条 401 个 snapshot。

以主判据 `persist=1e5`（终点前连续 10 个 10k 间隔都为 knotted）汇总：

| M | n | `ever_durable` | `endpoint_resistant` | Wilson 95% CI | late occupancy | `phi_eff(mean R_g)` |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 32 | 6/32 | 2/32 = 0.0625 | [0.02, 0.20] | 0.012 | 0.00194 |
| 10 | 32 | 24/32 | 2/32 = 0.0625 | [0.02, 0.20] | 0.132 | 0.00237 |
| 20 | 32 | 32/32 | 15/32 = 0.4688 | [0.31, 0.64] | 0.667 | 0.00291 |
| 30 | 32 | 32/32 | 27/32 = 0.8438 | [0.68, 0.93] | 0.887 | 0.00332 |
| 40 | 32 | 32/32 | 30/32 = 0.9375 | [0.80, 0.98] | 0.975 | 0.00413 |
| 50 | 8 | 8/8 | 8/8 = 1.000 | [0.68, 1.00] | 0.997 | 0.00491 |

正式副本消除了 pilot 中 M0=1/8、M10=0/8 看似非单调的抽样噪声。转变中心仍在
M=20–30，且 M10 出现了一个有机制含义的分离：24/32 曾形成持续至少 1e5 步的结，
但只有 2/32 在终点仍保持；低浓度主要产生**短命拓扑锁**。M30/40 则把“形成过”
转成了高概率的“终点仍在”。

主判据下 M10=6.25% 与实验 EQ≈10.1%、M30=84.4% 与 WT≈81.7% 落在同一概率范围。
这是积极的**范围覆盖**，但不是浓度标定或无参数拟合：M 是盒内 generic binder 数，
没有 pM 映射；`persist=1e5` 也没有实验秒数映射；当前 binder 仍未与 catalytic core
tether 成完整 topo IIα。尤其不能把 M10/M30 直接重命名为 EQ/WT。

持久性敏感性扫描进一步划清了这条边界：

| M | endpoint, `persist=1e5` | `persist=5e5` | `persist=1e6` |
|---:|---:|---:|---:|
| 0 | 2/32 | 0/32 | 0/32 |
| 10 | 2/32 | 0/32 | 0/32 |
| 20 | 15/32 | 7/32 | 2/32 |
| 30 | 27/32 | 13/32 | 9/32 |
| 40 | 30/32 | 27/32 | 19/32 |
| 50 | 8/8 | 8/8 | 8/8 |

无论阈值如何，响应都随 M 单调上升，故“显式 binder 产生浓度依赖的拓扑锁定”是
稳健结论；阈值越严，转变向更高 M 平移，故“哪两个 M 恰好等于实验 10%/82%”不是
稳健结论。未来若要做定量实验映射，必须先标定 MD time 和 protease-readout 对应的
persistence window，而不是在三张表里挑最像实验的一列。

扩充后的全局 compaction 也保持平滑：M=0/10/20/30/40 的 `phi_eff(mean R_g)` 为
0.00194/0.00237/0.00291/0.00332/0.00413。不过逐 run `|R_g drift|≤5%` 只有
13/32、12/32、16/32、9/32、12/32，说明 4e6 窗口仍含慢构象涨落。因此这里报告的是
严格相同 protocol 下的 fixed-time endpoint，而不是宣称每个副本已达到热力学平衡。

数据：主结果 `CDT-explicit-particles-line/outfile/B-transition/periodic_topology_{runs,summary}.tsv` 与
`periodic_topology_p_res.tsv`；敏感性结果前缀为 `periodic_topology_p500k_*` 和
`periodic_topology_p1m_*`；compaction 为 `compaction.tsv`。脚本现在把 `persist`、
`burn_in`、`dense_threshold` 写进每张表，并支持 `--output-prefix`，避免敏感性扫描
静默覆盖主结果。

建议作图分三 panel：A，M–`endpoint_resistant` 点图，画 Wilson CI，不连成已证实的
Hill law；B，三种 persist 用位置错开的点/线显示转变平移；C，M–late occupancy，叠加
每副本散点。可另以 `periodic_topology_p_res.tsv` 画时间×M heatmap。所有图必须在图注
注明 snapshot 间隔 1e4、生产窗 4e6，以及“snapshot 间的短转变不可见”。

### 9.8 两条线的同口径比较：explicit 线保留了可解析的浓度转变

restraint `P1` 的原生 periodic 间隔是 1e5，Brackley 是 1e4。直接比较同名的
`persist=1e5` 会让前者只检查 2 个 snapshot、后者检查 11 个，严苛度并不相同。
因此 `periodic_topology.py` 新增 `--sample-every`，将 Brackley 下采样至 1e5；两边
统一用 `n_prod=4e6`、burn-in=2e6、snapshot=1e5、persist=1e5。脚本也改为先从
每条 run 的 `run_axes()` 判定模型线，兼容旧 P1 manifest 没有 `line` 字段，并自动
排除没有科学统计意义的 topo-off run。

| 模型 | 控制量 | endpoint resistant（同一 1e5 网格） |
|---|---|---|
| restraint | 0 bridges | 1/16 = 0.063 |
| restraint | 50, k_off=0.02 / 0.2 | 16/16 / 15/16 |
| restraint | 75, k_off=0.02 / 0.2 | 15/16 / 16/16 |
| restraint | 100, k_off=0.02 / 0.2 | 16/16 / 16/16 |
| Brackley explicit | M=0/10/20/30/40 | 2/32, 2/32, 17/32, 29/32, 32/32 |

两条线的无桥背景一致（约 6%），说明相同 DNA/topo 骨架没有发生不可控漂移。差别是
restraint 的第一档 50 条强制桥就把终点推到 94–100%，后续桥数和 `k_off` 全在饱和区；
explicit 线则保留 M20 的中间态并在 M20–30 给出可解析转变。这不证明 restraint
在数学上“错”，而是证明当前 P1 参数化无法解析 dose response：它同时强制桥数、
硬价数与外部拆建时钟，且其 `phi_eff=0.011–0.040` 远高于 explicit 转变区约
0.002–0.004。显式粒子的 concentration axis 因而更适合作为后续主解释线；restraint
保留为机制/工程对照。

同口径数据分别在
`CDT-implicit-spring-line/outfile/P1/periodic_topology_grid100k_{runs,summary,p_res}.tsv` 与
`CDT-explicit-particles-line/outfile/B-transition/periodic_topology_grid100k_{runs,summary,p_res}.tsv`。

---

## 10. 两条模型线的目录隔离与路径验收（2026-08-17）

步骤 04 已按模型拆为：

- `CDT-implicit-spring-line/{infile,script,analysis,outfile}`（约 21 GB 结果）；
- `CDT-explicit-particles-line/{infile,script,analysis,outfile}`（约 53 GB 结果）。

数据采用移动而非复制。两条入口在 import `topolock.paths` 前设置各自的
`TOPOLOCK_STAGE_OUT`；若用户设置 `TOPOLOCK_OUT`，则分别落到
`$TOPOLOCK_OUT/04-exp2-ctd/<line>/<batch>`。纯调度函数已从两条入口抽到
`lib/topolock/dispatch_utils.py`，显式线不再 import 隐式线的脚本。共享 compaction
实现保留在步骤根，但每条线通过自己的 wrapper 设置输出根后再调用。

路径验收：

- 从 `/tmp` 启动两条派发器的默认 YAML dry-run 均成功，输出分别解析到各自 line；
- 设置外部 `TOPOLOCK_OUT=/tmp/topolock-path-audit` 时，两线仍保持隔离；
- 三个 explicit probe 与十四个 implicit probe 的项目根定位均改为迁移后的
  `Path(__file__).resolve().parents[4]`，没有绝对项目路径；
- P1 的 `ctd_knot_rate.py` / `first_passage.py` 和 B-transition 的
  `periodic_topology.py` 已在新路径上实际重跑并写回各自目录；
- Markdown 本地链接审计为 0 个缺失；`check_portability.sh` 通过；
  `test_ctd.py` 30/30、`test_brackley.py` 46/46、`test_observables.py` 51/51。

迁移前各 `manifest.json` 中仅用于展示的旧 `out_dir` 字符串也已更新；checkpoint 的
restart 文件保存为 run 内相对 basename，本次移动不破坏 resume。派发器续跑时仍按当前
目录重新构造 `data_file/setup_include/ff_include`，不会采用旧 `spec.json` 的 layout 字段。
作图时两种模型不能共用横轴数值（`N_bridge` 不是 `N_prot`）；应做上下两个 panel，
共享 y 轴与判据说明，而不是把 50 bridges 与 50 proteins 当作同一个剂量点。

---

## 11. 正式科研简报与显式 CTD 动画（2026-08-17）

### 11.1 04 正式报告

参照 `03-H1-density/outfile/report/` 的 XeLaTeX 版式完成了 04 的 3 页 A4 科研简报：

- 最终 PDF：[`report.pdf`](report.pdf)；
- 正文与重建说明：[`report/main.tex`](report/main.tex)、[`report/README.md`](report/README.md)；
- 可重复作图脚本：[`report/make_figures.py`](report/make_figures.py)；
- 两幅矢量图：`fig1_topology.pdf`（共同终点判据）与 `fig2_compaction.pdf`
  （replica-level `phi_eff`）；
- 图中精确数字：`report/tables/topology_endpoint.tsv` 与 `compaction_summary.tsv`。

图 1 在共同 `n_prod=4e6`、burn-in=2e6、sample/persist=1e5 口径下对照两条线：explicit
在 `N_prot=20–30` 出现可解析的 cooperative crossover；implicit 的 50–100 bridges
已落在 94–100% 饱和区。图 2 显示两条线都在**无外加 confinement**下自行压实 DNA，
同时把全部 replica 原始点与 median/IQR 展开，避免均值柱掩盖分布。根据独立审图意见，
Figure 2 改用共享 log y 轴，raw replicas 降低视觉权重，summary marker/line 提高视觉权重；
两图均删除长箭头和 legend box，改用简短 direct labels。隐式线的四个已采样桥数使用等距
categorical positions，刻度仍显示真实 `N_bridge`，避免无桥对照造成半幅无信息空洞。

`make_figures.py` 从自身位置解析两条线，不含项目绝对路径；两幅图继续复用步骤 03 的
`setup_style(journal="general", lang="en")`、7.0×2.9 inch 画布、默认色序、panel label 与
PDF/SVG/PNG 导出流程；03 作为 house style，而不机械约束 04 的 plot grammar。图内文字全部为
英文。最终导出的 PDF 已人工复核无缺字、裁切或刻度重叠，
字体均嵌入。XeLaTeX 最终编译为 3 页，0 overfull/underfull，
`main.pdf` 与上级 `report.pdf` 逐字相同。

### 11.2 一颗显式 binder 捕获多个 DNA 片段的全链动画

统计生产轨迹的 `dump_every=1e4` 足够做 endpoint，但不足以稳定追踪接触身份。为此新增
[`run_video_trajectory.py`](../CDT-explicit-particles-line/script/run_video_trajectory.py)：从
`B-transition/M30_eps3.5_rep02` 的 step 4,000,000 checkpoint 精确续跑 200,000 步，只把
dump cadence 改为 200；坐标、速度、atom types、topo segment、RNG state 与全部物理参数
都继承原 run。dense 轨迹独立写到 `V-movie/M30_eps3.5_rep02_dense`，不修改正式结果。

[`make_ctd_capture_movies.py`](../CDT-explicit-particles-line/analysis/make_ctd_capture_movies.py)
在 30 个 particles × 1001 帧上自动筛选两个真实 transition，最终交付只保留完整
1000-bead ring 的固定总观，不保留特写：

- [`explicit_ctd_capture_overview.mp4`](video/explicit_ctd_capture_overview.mp4)：particle #1005，
  step 4,121,000–4,150,800；捕获前 50/50 帧仅接触 1 个 segment，捕获后 95/100 帧接触
  ≥2 个 segments；150 帧、7.50 s。
- [`explicit_ctd_multisegment_overview.mp4`](video/explicit_ctd_multisegment_overview.mp4)：
  particle #1023，step 4,176,600–4,199,800；捕获前 44/44 帧仅接触 1 个 segment，捕获后
  69/73 帧接触 ≥3 个 segments，post median=4、max=5；117 帧以 12 fps 播放，共 9.75 s。

因此“同一 CTD 是否会吸引三段以上”的答案是肯定的；这里的“段”均为同一条 ring 上
contour-separated regions，不是独立 DNA molecules。整条 dense trajectory 的单粒子瞬时
segment count 最大为 9，这也反映当前 isotropic binder 没有严格 valence cap。

双段版用橙色、multi-segment 版用红色实心球表示 tracked CTD core；淡橙色透明球表示
`r<1.8σ` attraction zone。彩色粗线是
固定 contour identities，淡灰细线是完整 ring，其他全部显式 CTD-like particles 以较小的
浅橙色实心球显示。保留 tracked CTD、attraction zone、other particles 图例以及底部的
phase、timestep、bound segments；只删除标题/文件名、`segment separation`、
“two contour-separated DNA segments”和“enlarged beads are inside the attraction range”。
右下角为真实 `10σ` scale bar。多段版把 tracked CTD core 改成红色，并把状态栏简化为
`bound segments N`；其他 particles 仍是浅橙色。两支视频均为 1920×1080、
H.264/yuv420p，逐帧正向播放，无插值或人工移动坐标；`ffprobe` 帧数与完整解码
均通过。详细事件、重建命令和 QA 见 [`video/README.md`](video/README.md)。

### 11.3 无 CTD 对照与 matched release 的推荐起点

新增的 [`explicit_no_ctd_overview.mp4`](video/explicit_no_ctd_overview.mp4) 直接使用已有
`B-transition/ctrl_M0_eps3.5_rep22`，没有运行新 MD。自动选择的稳定窗口为 step
2,810,000--4,000,000，共 120 个真实连续帧；`R_g=31.12±0.75σ`、相对线性漂移
`−0.81%`，每帧严格是 1000 个 DNA beads、0 个 explicit CTD particles。成品为固定
camera 的完整 ring 总观，1920×1080、H.264/yuv420p、12 fps、10.0 s；无插值或重复帧，
`ffprobe` 计数与完整解码通过。可重复入口为
[`make_no_ctd_animation.py`](../CDT-explicit-particles-line/analysis/make_no_ctd_animation.py)，
选择排名与 QA 在 [`explicit_no_ctd_overview.json`](video/explicit_no_ctd_overview.json)。

独立无 CTD control 与含 CTD 视频起点不同，因而只提供直观对照，不能单独证明因果。
更严格的下一步是从同一 condensed restart 分叉。首个 visual pilot 推荐
`B-transition/M30_eps3.5_rep04/restart.4000000.lmp`：它与显式视频同处
`N_prot=30, eps_P=3.5 k_BT`，endpoint `R_g=22.52σ`，且 step 3.90e6--4.00e6 的 11 个
采样帧连续为 `UN`。不选更紧的 `rep02`，因为其 endpoint 已经 knotted，释放后即使不膨胀也
无法区分是 CTD 维持还是 knot locking。

matched release 至少设 `retain CTD` 与 `remove CTD` 两支，可增加“保留 particles 但把
protein--DNA attraction 改为纯 WCA”的 `binding-off` 支。所有分支在分叉时都应把现存
soft catalytic segment 恢复为普通 DNA，并关闭后续 strand passage。读数为 `R_g(t)`、
`phi_eff(t)`、contacts 和回到无 CTD control 区间的时间；相同 camera 并排动画用于展示。
这检验 CTD 对**团块维持**的必要性，而不是 nucleation。单一 checkpoint 只作 pilot，正式
统计需 4--8 个独立、unknotted、已压实的 matched starts。

### 11.4 N_prot=30 matched-release pilot：从建议到实测

上述 matched experiment 已在
[`CDT-explicit-particles-line/matched-release/`](../CDT-explicit-particles-line/matched-release/)
落地。三支从同一个 `M30_eps3.5_rep04` step 4,000,000 restart 分叉，三份 DNA 起始坐标
逐位相同，并统一硬化已有 soft topo segment、关闭后续 strand passage：

| branch | 干预 | release time | late `R_g` | endpoint contacts |
|---|---|---:|---:|---:|
| `retain` | 30 particles，attraction ON | right-censored | 25.56σ | 338 |
| `binding_off` | 保留 30 particles，仅 WCA | 5.50e5 steps | 30.63σ | 0 |
| `remove` | 删除 30 particles | 1.184e6 steps | 29.53σ | 0 |

release 定义预先固定为 `R_g>=28.31σ` 持续 50,000 steps，阈值来自独立 `N_prot=0`
control ensemble 的 Q1。首个 2e6-step 窗口因三支 late drift 都超过 5% 而按方案自动延长，
最终总 release 窗为 4e6 steps、每支 2,001 个真实帧。三支起点和终点均为 `UN`，故观察到的
膨胀不是新 strand passage 或 knot locking 造成的。

这个单起点 pilot 给出积极且更强的因果证据：同一已压实构象在保留显式 attraction 时维持
较紧，关闭 attraction 或删除 particles 后均回到 control-like 疏松范围；两种撤除方式结果
接近，说明主要效应来自 attraction，而非 protein 排除体积。它回答 maintenance necessity，
不回答 nucleation；正式群体结论仍需 4--8 个独立 starts。完整审计、数据位置和作图说明见
[`matched-release/outfile/report.md`](../CDT-explicit-particles-line/matched-release/outfile/report.md)。
