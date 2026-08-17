# 显式 CTD-like binder 动画

本目录展示显式粒子线中，同一个扩散 binder 在真实 MD 轨迹里持续接触多个、沿 DNA
contour 彼此分离的片段。新版不是旧版的样式微调：它重新生成了高时间分辨率轨迹，自动筛选
连续事件，并改用 PyMOL 3D ray tracing。

## 数据与事件

统计生产轨迹的 `dump_every=10000` 足以做 endpoint/compaction，但相邻帧太稀，不适合显示
单颗 binder 的连续运动。因此
[`run_video_trajectory.py`](../../CDT-explicit-particles-line/script/run_video_trajectory.py)
从正式 replica
`CDT-explicit-particles-line/outfile/B-transition/M30_eps3.5_rep02/` 的
`step=4000000` checkpoint 精确续跑：

- 继承坐标、速度、atom types、topo segment 与 RNG state；
- `N_prot=30`、`eps_P=3.5 k_BT`、`r_c=1.8σ` 等物理参数完全不变；
- 只把 dump cadence 改为 200 步，并额外运行 200000 步；
- 独立输出到 `CDT-explicit-particles-line/outfile/V-movie/M30_eps3.5_rep02_dense/`，不修改
  正式生产目录。

[`make_ctd_animation.py`](../../CDT-explicit-particles-line/analysis/make_ctd_animation.py)
在 30 个 protein × 1001 帧上自动扫描 200 帧窗口，优先选择持续 multi-segment contact 且
相邻 contact set 连续的事件。最终选中 particle `#1023`、step `4132600–4172400`：

| 检查量 | 结果 |
|---|---:|
| 动画帧数 / 时长 | 200 帧 / 10.0 s |
| 同时接触的 contour segments | min/median/max = 3/4/6 |
| `r<1.8σ` 的 DNA beads | min/median/max = 8/24/34 |
| 相邻帧 contact-set Jaccard | median = 0.806 |
| multi-segment contact 占比 | 200/200 = 100% |

## 画面含义

- 中央橙色大球：持续跟踪的同一颗显式 binder；
- 半透明浅橙球壳：生产势的 attraction cutoff，半径 `1.8σ`；
- 蓝、绿、紫、橙 DNA tubes：四个固定 contour identities，颜色不会逐帧重排；
- 淡灰 DNA：局部环境，不承担 segment identity；
- 淡橙小球：局部其他显式 protein particles；
- 紫色虚线：该帧确实满足 `r<1.8σ` 的 binder–DNA contacts；
- 右上角：whole-chain context，显示整条 1000-bead ring 与全部 protein particles；
- 右下角：真实 `2σ` scale bar。

局部画面逐帧平移跟随 particle `#1023`，但不旋转、不缩放；whole-chain inset 每帧只去除
DNA 质心平移，用于保留全局构象语境。相机投影、contour 颜色和显示窗口全程固定。

## 重建

从统计 replica 生成 dense visualisation trajectory：

```bash
source tools/common.sh
"${LAMMPS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/script/run_video_trajectory.py --overwrite
```

先渲染单帧预览，再渲染正式视频：

```bash
"${ANALYSIS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/analysis/make_ctd_animation.py --preview
"${ANALYSIS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/analysis/make_ctd_animation.py
```

PyMOL 入口为
[`render_ctd_movie_pymol.py`](../../CDT-explicit-particles-line/analysis/render_ctd_movie_pymol.py)。
它使用系统 PyMOL；wrapper 会隔离 conda 的 `PYTHONHOME/PYTHONPATH`，不需要安装新包。

## 交付物与 QA

- `explicit_ctd_M30_eps3.5_rep02.mp4`：H.264，1920×1080，20 fps，200 帧，`yuv420p`；
- `explicit_ctd_M30_eps3.5_rep02.gif`：与 MP4 同源的轻量预览；
- `explicit_ctd_M30_eps3.5_rep02_poster.png`：代表帧；
- `explicit_ctd_M30_eps3.5_rep02.json`：source、事件、固定 contour anchors、camera 与 QA；
- `explicit_ctd_M30_eps3.5_rep02_preview.png`：单帧布局预览（工作产物，不进 Git）。

manifest 的七项自动 QA 全部通过：连续 multi-segment contact、Jaccard ≥0.6、固定颜色、
contact line 距离判据、CTD 屏幕位置、1080p 与 `yuv420p`。`ffprobe` 实测编码后仍为 200 帧。

## 科学表述边界

安全图注是：**Representative explicit binder simultaneously contacting multiple
contour-separated DNA segments.** 动画直接展示的是已实现 pair potential 下的一段持续接触
几何；它不是 matched-control movie，也不单独估计 attraction strength 或事件频率。概率、
压实与拓扑结论仍以完整 replica 集合为准。
