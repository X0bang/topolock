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
- 蓝、绿、紫 DNA tubes：三个固定 contour identities，颜色不会逐帧重排；
- 淡灰 DNA：局部环境，不承担 segment identity；
- 淡橙小球：局部其他显式 protein particles；
- 彩色大 beads：该帧确实位于 `r<1.8σ` 作用球内、正在受吸引的 DNA beads；
- 右下角：真实 `2σ` scale bar。

视频不加标题栏，只保留左上角的机制图例。局部画面逐帧平移跟随 particle `#1023`，
但不旋转、不缩放。相机投影、contour 颜色和
显示窗口全程固定；因此画面中的 DNA 运动是它相对同一 binder 的真实运动。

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
放大 bead 的距离判据、CTD 屏幕位置、1080p 与 `yuv420p`。`ffprobe` 实测编码后仍为 200 帧。

## 科学表述边界

安全图注是：**Representative explicit binder simultaneously contacting multiple
contour-separated DNA segments.** 动画直接展示的是已实现 pair potential 下的一段持续接触
几何；它不是 matched-control movie，也不单独估计 attraction strength 或事件频率。概率、
压实与拓扑结论仍以完整 replica 集合为准。

## “分开 → 捕获”的真实事件与总观（2026-08-18）

持续桥联版从一开始就已有多段 DNA 位于作用球内，适合解释“桥联态是什么”，但不能直观看到
桥如何形成。为回答这个问题，新增
[`make_ctd_capture_movies.py`](../../CDT-explicit-particles-line/analysis/make_ctd_capture_movies.py)
和 [`render_ctd_capture_pymol.py`](../../CDT-explicit-particles-line/analysis/render_ctd_capture_pymol.py)，
从同一 dense trajectory 自动寻找真实的 `1 segment → ≥2 segments` 事件。

最终选中 particle `#1005`：

| 时刻 | 物理状态 |
|---|---|
| step 4121000 | 蓝段已接触；绿段在作用球外，第二段最近距离 `2.65σ`；两段中心相距 `7.33σ` |
| step 4131000 | 绿段进入 `r<1.8σ`；第二段最近距离降至 `1.42σ`，接触数变为 `2/2` |
| step 4150800 | 两段仍共同被 удерж住；绿段最近距离 `1.16σ`，两段中心相距 `2.57σ` |

这是 150 个连续 source frames 的正向时间过程，没有倒放、插值或人工移动坐标。捕获前的
50 帧全部不超过一个接触 segment；捕获后的 100 帧中 95% 同时接触两个 segments。

两份视频共享相同粒子、相同事件和相同时间轴：

- `explicit_ctd_capture_closeup.mp4`：只显示蓝、绿两段与 particle #1005。相机跟随粒子
  平移，便于直接观察绿段如何进入透明 attraction shell；
- `explicit_ctd_capture_overview.mp4`：显示完整 1000-bead ring、全部显式 particles，并在
  全链中高亮同一蓝/绿两段和 particle #1005；
- 两者均为 1920×1080、20 fps、150 帧、7.5 s、H.264/yuv420p；
- 两张 `_poster.png` 给出捕获后的代表帧；`explicit_ctd_capture.json` 保存事件选择、几何量、
  编码信息和六项 QA。

重建：

```bash
source tools/common.sh
"${ANALYSIS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/analysis/make_ctd_capture_movies.py --preview
"${ANALYSIS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/analysis/make_ctd_capture_movies.py
```

视频底部将过程分为 `before capture`、`capture`、`after capture`，同时显示 `bound segments
1/2 → 2/2` 与两段中心距离。安全结论是：**同一显式粒子先 удерж住一段 DNA，随后第二个
contour-separated segment 进入 attraction range，并形成持续的双段接触。**
