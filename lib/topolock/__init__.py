"""topolock —— TopoLock 项目 Level 1 的建模与模拟代码。

Level 1 的目标（本阶段）：在闭环 ring DNA 上，用**对称**的 strand passage 规则
测量净打结偏置 B_topo，分别考察密度（压缩组）和超螺旋（扭转组）的独立贡献，
即项目计划文档三节的「实验 1」。

模块划分（8 个，按依赖由下至上）：
    paths          全项目唯一的路径定义处
    datafile       LAMMPS data 文件（atom_style angle）的无损往返读写，以及
                   dump 轨迹的读入（read_dump -> Trajectory）
    build_ring     生成闭环 ring 的 LAMMPS data 文件（plain 无扭转 / twistable
                   patchy-bead 可扭转，后者可指定 ΔLk）
    topo_segment   topo II 结合段的选取与重定位（Static / RandomJump）
    driver         LAMMPS Python 驱动：分段 run + topo 段重定位 + 轨迹/事件记录
    passage        strand passage 事件的几何检测（全案唯一无现成代码的部分）
    knots          KymoKnot 封装：帧坐标 -> 结型 + 结区定位
    observables    P_knot / P_create / P_remove / B_topo，以及 Tw, Wr, Lk
"""

__version__ = "0.0.0"
