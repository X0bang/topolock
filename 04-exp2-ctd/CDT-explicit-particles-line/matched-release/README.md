# N_prot=30 matched release

本目录用于检验显式 CTD-like particles 对**已形成 DNA 团块的维持是否必要**。它不是新的
浓度扫描，也不覆盖 `B-transition/`：三个分支从同一个 condensed checkpoint 出发，只改变
CTD 的保留方式。

完整、预注册式方案见 [`plan.md`](plan.md)。目录保持本项目的四件套骨架：

- `infile/`：参数文件；
- `script/`：checkpoint 分叉和 MD 派发；
- `analysis/`：paired time-series、release time 与动画；
- `outfile/`：本实验产物，默认不进入 Git。

当前状态：restart 分叉与 2,000-step smoke test 均已通过；三支正式 pilot 已按预注册规则从
2,000,000 steps 自动延长至 **4,000,000 steps**。`binding_off` 与 `remove` 分别在释放后
550,000 和 1,184,000 steps 进入无 CTD control 区间，`retain` 到终点仍为 right-censored。
固定尺度三联动画已输出为
[`matched_release_N30_overview.mp4`](../../outfile/video/matched_release_N30_overview.mp4)。
详细结果、数据位置与结论边界见 [`outfile/report.md`](outfile/report.md)。
