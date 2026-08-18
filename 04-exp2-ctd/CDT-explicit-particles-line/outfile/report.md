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

## 显式 binder 动画（2026-08-17 重做）

为避免 `dump_every=10000` 的统计轨迹在视觉上造成 contact identity 跳变，新增
`script/run_video_trajectory.py`：从 `B-transition/M30_eps3.5_rep02` 的 4e6-step checkpoint
精确续跑 2e5 步，只把 dump cadence 改为 200，物理参数与 RNG state 均继承。dense 轨迹位于
`outfile/V-movie/M30_eps3.5_rep02_dense/`，共 1001 帧。

`analysis/make_ctd_animation.py` 在全部 protein/window 上自动筛选事件，选中 particle #1023
的 200 帧窗口（step 4132600–4172400）：每帧同时接触 3–6 个 contour-separated segments，
contact-set 相邻 Jaccard 中位 0.806。新版用 `analysis/render_ctd_movie_pymol.py` 输出固定
orthographic camera、固定 contour colors、显式 CTD sphere、`1.8σ` attraction shell，并把
作用球内的 DNA beads 放大；按反馈删除标题栏，只保留机制图例。最终为
1920×1080、20 fps、200 帧、10 s。七项自动 QA 全部
通过，交付物和可重复命令见步骤根 `outfile/video/README.md`。

这段视频的科学表述限于“一个代表性的显式 binder 同时接触多个 contour-separated DNA
segments”。它显示模型中真实发生的持续接触，不单独承担 attraction 因果或群体频率结论。

为进一步显示桥联的形成过程，2026-08-18 新增两份同时间轴视频。自动筛选得到 particle
#1005 的真实 `1→2 segments` 事件：step 4121000 时第二段最近距离为 2.65σ、两段中心相距
7.33σ；step 4131000 第二段跨入 `r<1.8σ`（1.42σ）；step 4150800 仍保持双段接触，
两段中心距降至 2.57σ。捕获前 50/50 帧不超过一个 segment，捕获后 95/100 帧同时接触两个。

`outfile/video/explicit_ctd_capture_closeup.mp4` 只显示两段 DNA 与被跟踪粒子；
`explicit_ctd_capture_overview.mp4` 显示完整 ring 与全部显式 particles。两者使用相同 150 个
正向 source frames，没有倒放、插值或人为移动分子坐标。生成脚本为
`analysis/make_ctd_capture_movies.py` 与 `analysis/render_ctd_capture_pymol.py`，完整 QA 和重建
命令见步骤根 `outfile/video/README.md`。
