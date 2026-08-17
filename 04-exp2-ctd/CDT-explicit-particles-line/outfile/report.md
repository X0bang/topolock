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
