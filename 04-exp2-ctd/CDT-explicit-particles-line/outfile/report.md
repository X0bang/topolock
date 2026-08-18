# Explicit-particles line：阶段结果

## 状态

该路线已经成功跑通“建链 → 显式 protein 扩散与吸附 → DNA 自发压实 → topo soft segment
催化 → 周期判型 → endpoint-resistant probability”的完整骨架。这里的“成功”指模型实现、
对照和预期的协同性现象均成立；尚不代表参数已经唯一标定到实验浓度。

## 当前主结果

`B-transition` 使用 `eps_P=3.5 k_BT`、32 replicas/cell、`n_prod=4e6`，并在
`dump_every=1e5`、`persist=1e5` 的共同观测网格上统计固定终点的 durable knot：

| N_prot | endpoint resistant | 比例 |
|---:|---:|---:|
| 0 | 2/32 | 0.0625 |
| 10 | 2/32 | 0.0625 |
| 20 | 17/32 | 0.5313 |
| 30 | 29/32 | 0.9063 |
| 40 | 32/32 | 1.0000 |

结果显示清晰的 cooperative crossover：低 protein 数与无 protein 对照接近，20–30 个
protein 之间出现陡升。这与 BIA 的定性预期一致。`topo-off` 对照用于确认硬核体系不会产生
检测器假穿越；它不能被无 protein 对照替代。

## 数据在哪里

- 主表：`B-transition/periodic_topology_grid100k_summary.tsv`
- 每个 replica 的判定：`B-transition/periodic_topology_grid100k_runs.tsv`
- `P_res(t)`：`B-transition/periodic_topology_grid100k_p_res.tsv`
- 压实轨迹摘要：`B-transition/compaction.tsv`
- 起始方向/滞后探针：`B-down/compaction.tsv`
- 原始 run：`B-transition/M*_eps*_rep*/`

## 建议作图

1. 横轴 `N_prot`、纵轴 `p_endpoint`，画 Wilson 95% CI；主数据来自 summary 表的
   `p_endpoint_lo/hi`。不要画仅有均值的柱状图。
2. 横轴 `N_prot`、纵轴 `phi_eff` 或 `R_g`，每个 replica 画散点并叠加 median/IQR，数据来自
   `compaction.tsv`。与第 1 图上下对齐可直接显示“压实阈值”和“拓扑终点”是否共定位。
3. 用 `periodic_topology_grid100k_p_res.tsv` 画 Kaplan–Meier 风格的 `P_res(t)` step curves；
   明确注明这是周期采样的 operational first-passage，不是逐事件 rate。

## 局限

当前各向同性 protein bead 没有严格 valence cap，一个 binder 可同时接触多个 DNA 段；
`N_prot` 也还没有映射到实验的 pM。结果支持“显式 BIA 能产生协同性压实并改变拓扑终点”，
但不能把 20–30 的模拟阈值直接等同于实验的 78 pM。

## 显式 binder 全链动画（2026-08-18 重做）

为避免 `dump_every=10000` 的统计轨迹在视觉上造成 contact identity 跳变，新增
`script/run_video_trajectory.py`：从 `B-transition/M30_eps3.5_rep02` 的 4e6-step checkpoint
精确续跑 2e5 步，只把 dump cadence 改为 200，物理参数与 RNG state 均继承。dense 轨迹位于
`outfile/V-movie/M30_eps3.5_rep02_dense/`，共 1001 帧。

`analysis/make_ctd_capture_movies.py` 在全部 particle/window 上自动筛选真实 transition，最终
只交付完整 ring 的固定总观，不保留特写。`explicit_ctd_capture_overview.mp4` 选中 particle
#1005：捕获前 50/50 帧仅 1 个 segment，捕获后 95/100 帧 ≥2 个 segments。新增的
`explicit_ctd_multisegment_overview.mp4` 选中 particle #1023：捕获前 44/44 帧仅 1 个
segment，捕获后 69/73 帧 ≥3 个，post median=4、max=5；整条 dense trajectory 的单粒子
瞬时最大值为 9。

两支视频都显示完整 1000-bead ring；双段版用橙色、multi-segment 版用红色实心球标出
tracked CTD core，淡橙色透明球为 `r<1.8σ` attraction zone。彩色粗线是同一 ring 上固定的
contour-separated regions，其余全部显式
CTD-like particles 用较小的浅橙色实心球显示。覆盖文字保留 tracked CTD、attraction zone、
other particles 图例以及 phase、timestep、bound segments；删除标题/文件名、segment
separation 和两条 contour/contact 解释句。右下角保留 `10σ` scale bar。成品分别为
150 帧/7.50 s 与 117 帧/9.75 s；多段版 tracked CTD core 为红色、状态栏直接显示
`bound segments N`。两者均为 1920×1080、
H.264/yuv420p，完整解码和逐帧 QA 均通过。生成脚本、manifest 与重建命令见步骤根
`outfile/video/README.md`。

这些视频显示模型中真实发生的接触形成，但不单独承担 attraction 因果或群体频率结论；
概率与压实结论仍来自完整 replica 集合。

## 无 CTD 动画与 matched-release 设计（2026-08-18）

新增 `analysis/make_no_ctd_animation.py` 与 `analysis/render_no_ctd_pymol.py`，从已有的 32 条
`B-transition/ctrl_M0_eps3.5_rep*` 中自动选择完整且稳定的后段。选中的
`ctrl_M0_eps3.5_rep22` 在 step 2.81e6--4.00e6 的 120 帧中
`R_g=31.12±0.75σ`、相对线性漂移 `−0.81%`；每帧严格包含 1000 个 DNA beads 和 0 个
CTD particles。输出
[`explicit_no_ctd_overview.mp4`](../../outfile/video/explicit_no_ctd_overview.mp4) 为固定
camera 的全链总观，
1920×1080、H.264/yuv420p、12 fps、10.0 s，无插值或复制帧；120 帧计数与完整解码通过。

这支动画是**独立 control**，不是 matched causal test。下一步建议从
`B-transition/M30_eps3.5_rep04/restart.4000000.lmp` 做 matched release：该构象与现有视频
同为 `N_prot=30, eps_P=3.5 k_BT`，endpoint `R_g=22.52σ`，且 step 3.90e6--4.00e6 的
11 个采样帧连续为 `UN`。主分支为 `retain CTD` 与 `remove CTD`，可增加保留粒子但关闭
protein--DNA attraction 的 `binding-off` 分支；三者都应硬化现存 soft topo segment 并关闭
后续 strand passage。选择 unknot 是为了避免 topological lock 掩盖释放后的膨胀。
该 checkpoint 适合第一支 visual pilot，正式统计仍需 4--8 个独立 matched starts。

## N_prot=30 matched-release pilot（2026-08-18）

上述建议已经落地到 [`matched-release/`](../matched-release/)。三支从同一个
`M30_eps3.5_rep04` step 4,000,000 checkpoint 分叉，DNA 初始坐标逐位相同：

- `retain`：保留 30 个 particles 与 `eps_P=3.5 k_BT` attraction；
- `binding_off`：保留 particles，但 protein--DNA pair 改为纯 WCA；
- `remove`：删除全部 30 个 particles，且 `compress no` 保留 DNA IDs。

三支均把 source soft topo segment 硬化并关闭后续 strand passage。按预注册规则先跑
2e6 steps，因 late drift 超过 5% 自动追加至 release 总长 4e6 steps。`binding_off` 与
`remove` 分别在 5.50e5 和 1.184e6 steps 后进入无 CTD control 区间；`retain` 到终点仍未
进入。最终 late `R_g` 分别为 25.56、30.63、29.53σ，endpoint contacts 分别为 338、0、0。
三支起点与终点均判为 `UN`，排除了残留 knot 维持团块这一混杂。

因此，这个单起点 pilot 支持：**显式 CTD-like attraction 对该已形成团块的维持是必要的；
type-6 粒子的排除体积不是主要原因。** 该结论是 matched mechanistic proof-of-principle，
不是群体 effect size；正式推断仍需 4--8 个独立 starts。完整数字、原始数据路径、画图方法和
审计证据见 [`matched-release/outfile/report.md`](../matched-release/outfile/report.md)。
