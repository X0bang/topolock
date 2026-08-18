# N_prot=30 matched-release 阶段报告

## 2026-08-18：实现与 smoke test

目标是从同一个 `M30_eps3.5_rep04` step 4,000,000 checkpoint 分出 `retain`、
`binding_off` 和 `remove` 三支，检验显式 CTD-like particles 对已形成团块的维持是否必要。
source restart SHA-256 为：

```text
183c74dc2526f03a31020dd21c0223e1c6ca460fcae27a081cf38de5c4452e9c
```

共享 driver 新增两个默认无效字段：`resume_harden_topo` 与 `prot_release_mode`。默认配置的
Brackley 自检已从 46 项扩展并通过到 **56/56**；`observables` 仍为 **51/51**，portability
检查通过。`binding_off` 初版只重新分配 type-6 pair，LAMMPS 正确拒绝了没有任何 pair 使用的
第二个 `lj/cut` hybrid 子样式：

```text
ERROR: Pair hybrid sub-style lj/cut is not used
```

修正为完整重建 `WCA + soft` pair table 后通过；该失败发生在 `run 0`，没有进入生产 MD。

随后三支各运行 2,000 steps，结果：

| branch | atom 数 | DNA type 4/5 | topo moved | 状态 |
|---|---:|---:|---:|---|
| `retain` | 1030 | 0/0 | 0 | ✅ |
| `binding_off` | 1030 | 0/0 | 0 | ✅ |
| `remove` | 1000 | 0/0 | 0 | ✅ |

额外逐位验收：

- 三支 step 4,000,000 的 DNA coordinates：`max|Δr|=0`；
- `retain` 与 `binding_off` 的 30 个 protein coordinates：`max|Δr|=0`；
- 三支 DNA IDs/轨迹均为 1000 beads、type 1；
- `remove` 明确删除 30 atoms 且使用 `compress no`；
- 三支 source restart checksum 完全相同；
- 无 `Bad FENE bond`、NaN、lost atoms 或其他 LAMMPS error。

smoke 数据位于 `MR30-rep04-smoke/`。该目录是技术验收，不进入科学统计。下一步按预注册方案
运行三支各 2,000,000 steps 的 `MR30-rep04/` pilot。

## 2026-08-18：首个 2,000,000-step release 窗口

三支均从 step 4,000,000 跑到 6,000,000，3/3 成功，实际墙钟 283.8 s。主结果：

| branch | `R_g(0)` | `R_g(end)` | late mean | late drift | release elapsed | endpoint contacts |
|---|---:|---:|---:|---:|---:|---:|
| `retain` | 22.52 | 26.56 | 25.28 | +11.9% | censored | 358 |
| `binding_off` | 22.52 | 26.55 | 25.29 | +12.6% | 550,000 | 0 |
| `remove` | 22.52 | 31.93 | 31.11 | +10.6% | 1,184,000 | 0 |

这里的 operational release 是 `R_g>=28.31σ` 持续至少 50,000 steps。`remove` 已明显回到
无 CTD control 区间；`binding_off` 曾跨过阈值但之后回落，说明单条链有显著构象波动。
`retain` 始终未跨阈值，且 28/30 proteins 仍结合、endpoint 有 358 个 DNA--protein contacts，
但它本身也在持续膨胀。AUC 顺序为 `retain < binding_off < remove`，方向与 CTD 维持压实一致，
但三支最后 20% 的漂移均超过预注册的 5% 平台判据，因此这仍是 transient，不能作为最终
maintenance 结论。

按 `plan.md` 的自动延长规则，三支将从现有 checkpoint 继续到 step 8,000,000，即 release
总时长 4,000,000 steps。续跑的 transform audit 使用 part 文件名，保留首次分叉时的原始
atom-count/type 证据，不覆盖。

## 2026-08-18：自动延长后的 4,000,000-step 最终 pilot

三支各追加 2,000,000 steps，从 step 6,000,000 续跑至 8,000,000；3/3 正常结束，追加
窗口墙钟 283.5 s。合并 `traj.lammpstrj` 与 `traj.part1.lammpstrj` 后，每支均有 2,001 个
真实采样帧，覆盖相同的 step 4,000,000--8,000,000。未做时间插值。最终定量结果为：

| branch | `R_g(0)` | `R_g(end)` | late mean ± SD | late drift | release elapsed | endpoint contacts | bound proteins |
|---|---:|---:|---:|---:|---:|---:|---:|
| `retain` | 22.52 | 26.67 | 25.56 ± 1.37 | +9.7% | right-censored | 338 | 27/30 |
| `binding_off` | 22.52 | 31.91 | 30.63 ± 1.10 | +9.2% | 550,000 | 0 | 0/30 |
| `remove` | 22.52 | 27.80 | 29.53 ± 1.00 | −7.1% | 1,184,000 | 0 | 0/0 |

`binding_off` 的 30 个 particles 仍在体系内，但 protein--DNA pair 已改成纯 WCA，因此
contact/bound count 归零；`remove` 则在分叉点直接删除 30 个 particles。两者都进入预注册的
无 CTD control 区间（`R_g>=28.31σ` 持续 50,000 steps），而 `retain` 全程未进入。积分
`AUC[R_g]` 同样给出 `retain < binding_off < remove`：分别为 9.52e7、1.11e8、1.15e8
`σ·steps`。这说明差异主要来自 protein--DNA attraction，而不是 type-6 particles 的排除
体积；删除 particles 并不是得到膨胀的必要条件。

拓扑 endpoint 由独立判型检查：三支在 release 起点和终点均为 `UN`。因此本 pilot 中的
膨胀不是新 strand passage 或残留 knot 所致。三支的 `topo_log` 均无 relocation，且分叉
audit 记录 DNA type 4/5 均为 0；release 阶段是全硬核、topology-off 条件。

### 结论边界

这是**积极且具因果指向的 matched pilot**：同一个已压实、unknotted 构象，在保留吸引时
维持较紧，在撤掉吸引时回到 control-like 疏松区间。它检验的是 CTD 对已形成团块的
maintenance，不是 nucleation。由于只有 1 个 matched start，且最后 20% 的相对漂移仍为
7--10%，当前只能作为机制 proof-of-principle，不能给出 population-level effect size。
正式统计需按 `plan.md` 扩展至至少 4--8 个独立、unknotted、已压实的 starts，并以 start
为 block 做 paired bootstrap。

### 数据与复现入口

- 原始三支轨迹：`outfile/MR30-rep04/{retain,binding_off,remove}/traj*.lammpstrj`；
- 分叉审计：各 branch 的 `resume_transform.json` 与 `resume_transform.part1.json`；
- 合并逐帧表：`outfile/MR30-rep04/matched_release.tsv`；
- 汇总与阈值：`outfile/MR30-rep04/matched_release_summary.json`；
- endpoint 判型：`outfile/MR30-rep04/endpoint_knot_labels.json`；
- 调度入口：`script/run_matched_release.py`；
- 定量分析：`analysis/analyze_matched_release.py`；
- 固定尺度三联动画：`analysis/make_matched_release_movie.py` 与
  `analysis/render_matched_release_pymol.py`。

本次 MD 的两条生产命令为：

```bash
source tools/common.sh
"${LAMMPS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/matched-release/script/run_matched_release.py \
  --overwrite
"${LAMMPS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/matched-release/script/run_matched_release.py \
  --extra-steps 4000000
```

第二条的 `4000000` 是**从 source step 4,000,000 起算的总 release 长度**，不是再追加
4,000,000；现有 target checkpoint 位于 6,000,000 时，它只继续到 8,000,000。

推荐正式作图：横轴使用 release elapsed steps，纵轴画三支 `R_g(t)`，添加固定水平线
`28.31σ`；用颜色区分 branch，并在首次满足 50,000-step persistence 的位置画 marker。
第二 panel 画 contacts/bound proteins，显示 `binding_off` 在分叉后立即归零、`retain` 持续
维持约 27--28 个 bound particles。不要将这一个 start 画成带误差棒的群体均值。

### 三联动画

`matched_release_N30_overview.mp4` 同步展示三个分支的完整 ring，总长 20.1 s。201 帧均来自
真实轨迹（source index 每 10 帧取 1 帧），没有插值或重复；相机 basis 和空间尺度全程固定。
三幅图分别独立渲染后无缩放拼接，所以不会因 3:1 超宽 3D scene 留下大面积纵向空白。
protein 只在显示层映射到 DNA 质心最近的 periodic image。红球表示显式 particles；淡橙色
透明球只在 `retain` 中表示 `r_c=1.8σ` attraction range；`binding_off` 保留红球但没有
attraction halo，`remove` 没有 protein。成品与 poster/manifest 位于步骤根
`outfile/video/`；manifest 记录 1920×1080、H.264/yuv420p、201 帧、10 fps，并要求
`ffprobe` 帧数一致和全片零错误解码。
