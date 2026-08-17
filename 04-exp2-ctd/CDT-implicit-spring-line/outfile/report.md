# Implicit-spring line：阶段结果

## 状态

该路线已经跑通完整全链路，并证明有限数目的动态 harmonic bridges 能在无外加 confinement
条件下维持压实 globule；topo-off 对照为 0 passage，topo-on 则产生大量 passage，说明检测器
和催化开关工作正常。

## 当前主结果

`P1` 在共同 `dump_every=1e5`、`persist=1e5` 网格上的 endpoint-resistant probability：

| N_bridge | k_off | endpoint resistant |
|---:|---:|---:|
| 0 | 0.2 | 1/16 |
| 50 | 0.02 | 16/16 |
| 50 | 0.2 | 15/16 |
| 75 | 0.02 | 15/16 |
| 75 | 0.2 | 16/16 |
| 100 | 0.02 | 16/16 |
| 100 | 0.2 | 16/16 |

测得 bridge lifetime 与名义值吻合：例如 `k_off=0.02` 的 nominal `tau_res=5e4` steps，
各格实测约 `4.9e4–5.3e4`；`k_off=0.2` 的 nominal `5e3` steps，实测约 `5.0e3`。
压实随 `N_bridge` 增强，但当前网格的拓扑响应几乎饱和，因此它适合证明机制可行，尚不适合
精确拟合实验 0.10→0.82 的概率跨度。

## 数据在哪里

- endpoint 共同网格：`P1/periodic_topology_grid100k_summary.tsv`
- compaction 与 lifetime：`P1/compaction.tsv`
- durable rate：`P1/ctd_knot_rate.tsv`
- first passage：`P1/first_passage.tsv`
- 小 pilot：`P-pilot/`
- 实现探针与日志：`probes/`

## 建议作图

1. `N_bridge × k_off` 二维点图或 tile plot，颜色编码 `p_endpoint`，格内标注 `k/n`；不要用
   rainbow colormap。
2. `R_g`/`phi_eff` 按 `N_bridge` 分组画 replica-level scatter + median/IQR，并用 shape 区分
   `k_off`。
3. `tau_res_measured / tau_res_nominal` 画 parity plot，附 `y=x`，验证 kinetics 实现。
4. `first_passage.tsv` 画带 right-censoring 的 `P_res(t)`；不同 persistence window 要分面展示。

## 方法学边界

这是 driver-managed implicit spring，不是 explicit protein，也不是 equilibrium mean-field。
桥的生成/断裂由外部 `k_on/k_off` 规则驱动，断裂率不依赖拉伸能量，缺少 protein
concentration axis。因此本线适合做受控机制实验和 residence-time sensitivity，不应把
`N_bridge` 直接换算成 pM，也不应把观察到的 hysteresis 宣称为严格 thermodynamic phase transition。
