# 显式 CTD-like binder 动画

本目录展示显式粒子线中，同一个扩散 binder 同时接触多个、沿 DNA 轮廓彼此分离的片段。

默认动画来自 cooperative crossover 区间的：

```text
CDT-explicit-particles-line/outfile/B-transition/M30_eps3.5_rep02/
```

画面含义：

- 灰线：整条 1000-bead DNA ring；
- 半透明橙点：其余显式 protein beads；
- 红色星号：持续跟踪的同一个 binder；
- 彩色 DNA beads：当前位于该 binder 的 attraction cutoff `r < 1.8σ` 内、并按 DNA
  contour 分组的片段；
- 黄色线：binder 到每个接触片段中最近 bead 的连线。

protein 与 DNA 的周期像已用 minimum-image convention 对齐到 DNA 质心附近，避免 unwrapped
轨迹中同一个接触被画到盒子另一侧。彩色片段在每帧按几何接触重新计算，因此动画展示的是
真实接触的形成、维持和交换，不是预先指定的 bonds。

## 重建

```bash
source tools/common.sh
"${ANALYSIS_PY}" \
  04-exp2-ctd/CDT-explicit-particles-line/analysis/make_ctd_animation.py
```

生成脚本会同时输出：

- `.mp4`：H.264/yuv420p 主视频；
- `.gif`：与 MP4 同帧的预览动画；
- `_poster.png`：接触片段数最多的一帧；
- `.json`：source run、跟踪的 particle ID、窗口、contact cutoff 和接触统计。

`movie_preflight` 对源轨迹的检查结果为：相邻帧内部距离相关系数 `r=0.957`，最大键长
`1.18σ`，因此 `dump_every=10000` 的生产轨迹足够连续，可以直接用于动画。视频使用
`md_analysis/bin/ffmpeg` 编码，不额外安装任何系统或 conda 包；脚本用 `ffprobe` 复核最终
MP4 帧数与源帧数一致。

动画采用固定相机和固定首帧质心偏移，不会逐帧居中抹掉真实的整体扩散。这是生产轨迹的
真实可视化，但单条 replica 不承担统计结论；概率和压实统计仍以正式报告的完整副本集为准。
