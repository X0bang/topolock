# 显式 CTD-like particle：全链捕获动画

本目录只保留**完整 1000-bead ring 的总观视频**。所有彩色区域都是同一条环状 DNA 上沿
contour 彼此远隔的片段，不是多条独立 DNA 分子；相机使用固定 basis 和固定视野，不跟随
particle、不逐帧旋转或缩放。

## 画面编码

- 被跟踪的显式 CTD-like particle core：双段版为橙色，多段版为醒目的红色；
- 淡橙色半透明球：该 particle 的真实 attraction zone，半径 `r_c=1.8σ`；
- 蓝、绿、紫、青、粉色粗线：固定 contour identities；
- 淡灰细线：完整 DNA ring 的其余部分；
- 浅橙色实心球：其他全部显式 CTD-like particles；它们略缩小以免遮住 DNA，只有被跟踪的
  particle 显示淡橙色 attraction zone；
- 彩色放大 beads：该帧真实满足 `r<1.8σ` 的接触 beads；
- 左上角保留 tracked CTD、attraction zone 与其他显式 CTD particles 的简洁图例；
- 左下角保留 `before/capture/after`、timestep、`bound segments`，右下角为真实 `10σ`
  scale bar。

没有标题、文件名或 `segment separation`，亦没有
“two contour-separated DNA segments”或“enlarged beads are inside the attraction range”等
文字覆盖。

## 数据来源

统计轨迹的 `dump_every=10000` 足以计算 endpoint/compaction，但不足以连续追踪一颗
particle。为此
[`run_video_trajectory.py`](../../CDT-explicit-particles-line/script/run_video_trajectory.py)
从正式 replica `B-transition/M30_eps3.5_rep02` 的 step 4,000,000 checkpoint 精确续跑
200,000 步，只把 dump cadence 改为 200。坐标、速度、atom types、topo segment、RNG state、
`N_prot=30`、`eps_P=3.5 k_BT` 与 `r_c=1.8σ` 均继承原 run。dense 轨迹独立写在
`CDT-explicit-particles-line/outfile/V-movie/M30_eps3.5_rep02_dense/`，不修改正式结果。

## 两个真实事件

[`make_ctd_capture_movies.py`](../../CDT-explicit-particles-line/analysis/make_ctd_capture_movies.py)
扫描 30 个 particles × 1001 帧，按捕获前后的 segment count 自动筛选两个正向时间事件：

| 文件 | particle | 时间窗 | 捕获前 | 捕获后 | 视频 |
|---|---:|---:|---:|---:|---:|
| `explicit_ctd_capture_overview.mp4` | #1005 | 4,121,000–4,150,800 | 50/50 帧仅 1 段 | 95/100 帧 ≥2 段 | 150 帧，7.50 s |
| `explicit_ctd_multisegment_overview.mp4` | #1023 | 4,176,600–4,199,800 | 44/44 帧仅 1 段 | 69/73 帧 ≥3 段；median=4，max=5 | 117 帧，9.75 s |

第二支直接回答“同一 CTD 能否吸引三段以上”：**能**。在这段真实 trajectory 中，同一
particle 从单段接触转为同时接触 3–5 个 contour-separated segments。放宽到整条 dense
trajectory，单粒子瞬时 segment count 的全局最大值为 9。由于当前模型是 isotropic binder、
没有严格 valence cap，多段接触正是该显式模型允许的行为。

两支视频都严格使用连续 source frames 正向播放，没有倒放、时间插值或人为移动分子坐标。
`explicit_ctd_capture.json` 保存自动选择结果、fixed contour anchors、逐帧最近距离、编码参数
和 QA。

## 重建

```bash
source tools/common.sh

# 只检查 multi-segment 视频的三个关键预览帧
"${ANALYSIS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/analysis/make_ctd_capture_movies.py \
  --event multisegment --preview

# 生成两支 1920x1080 正式视频、poster 与 manifest
"${ANALYSIS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/analysis/make_ctd_capture_movies.py \
  --event multisegment
```

PyMOL headless 入口是
[`render_ctd_capture_pymol.py`](../../CDT-explicit-particles-line/analysis/render_ctd_capture_pymol.py)。
wrapper 会隔离 conda 的 `PYTHONHOME/PYTHONPATH`，调用系统 PyMOL，无需新增 package。

## QA 与科学表述边界

两支成品均为 H.264、1920×1080、`yuv420p`；双段版为 20 fps/150 帧，多段版为
12 fps/117 帧；`ffprobe` 均逐帧读回，
并已用 `ffmpeg -f null` 完整解码。逐帧 QA 确认：时间严格递增、每帧包含完整 DNA、camera
basis/span 固定、tracked core 与淡橙色 attraction zone 分层，并且四项指定文字均未出现。

安全图注为：**Representative explicit particle capturing multiple contour-separated regions of
one circular DNA chain.** 这两支视频展示模型中真实发生的接触形成，不单独估计 attraction
strength、事件频率或因果效应；概率、压实与拓扑结论仍以完整 replica 集合为准。
