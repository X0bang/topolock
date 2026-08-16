# lib —— 共享 Python 包

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](../CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

> 全景见[顶层 README](../README.md)　模块级讲解见 [`docs/02-整体架构.md`](../docs/02-整体架构.md)、
> [`docs/04-模块详解-模拟侧.md`](../docs/04-模块详解-模拟侧.md)、[`docs/05-模块详解-分析侧.md`](../docs/05-模块详解-分析侧.md)

这里的代码**不属于任何一个执行步骤**，被 01–06 共用。

```
lib/
├── topolock/   Python 包。paths.py 是全项目唯一的路径定义处
└── tests/      不需要 LAMMPS 的自检（test_passage.py，25 条几何用例）
```

其余共享物件在同级的兄弟目录：`../forcefield/`（LAMMPS 力场模板）、
`../external/`（第三方代码）、`../tools/`（setup 与自检脚本）。

## 九个模块

按依赖分层，上层被下层用，**没有反向依赖**：

| 层 | 模块 | 干什么 | 状态 |
|---|---|---|---|
| 地基 | `paths.py` | 全项目唯一的路径定义处 | ✅ |
| 纯计算 | `datafile.py` | LAMMPS data / dump 文件的读写 | ✅ |
| 纯计算 | `topo_segment.py` | 选 topo 段，生成 `set` 命令（Static / RandomJump） | ✅ |
| 纯计算 | `observables.py` | P_knot / B_topo / Tw·Wr·Lk | 🚧 stub |
| 纯计算 | `build_ring.py` | 生成初始闭环构型 | 🚧 stub |
| 外部封装 | `driver.py` | 起 LAMMPS 实例，主循环 run→跳→run→跳 | ✅ |
| 外部封装 | `knots.py` | 起 KymoKnot 子进程，解析输出。**结区定位以它为准**（bottom-up） | ✅ |
| 外部封装 | `knots_pk.py` | pythonknot 封装 = **第二个独立判型实现**，故意不复用 `knots.py`（共用代码路径会让「两边一致」失去信息量）+ 合成结因式分解。可选依赖，import 软失败 | ✅ |
| 轨迹后处理 | `passage.py` | 穿越事件检测。**全案唯一必须自研的算法** | ✅ |

**纯计算层不 `import lammps`、不起任何子进程**，所以在 `lammps` 和 `md_analysis`
两个 conda 环境里都能跑，也能脱离 MD 单独测。这条边界是刻意维持的，别打破。

## import 方式

包名 `topolock` 是合法标识符，把 `lib/` 加进 `sys.path` 即可：

```python
# 步骤目录下的脚本（<step>/script/xxx.py），parents[2] = 项目根
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from topolock import paths
```

bash 侧 `source tools/common.sh` 会自动设好 `PYTHONPATH`。

## 跑自检

```bash
~/miniforge3/envs/lammps/bin/python lib/tests/test_passage.py   # 25/25
bash tools/check_portability.sh                                 # 路径 + 目录结构
```

`test_passage.py` 只覆盖**几何判据**（答案已知的最小构型）。真实轨迹上的两项检验
（零假阳性、与结型变化自洽）要跑 MD，见 [`docs/05-模块详解-分析侧.md`](../docs/05-模块详解-分析侧.md)。

## 两条纪律

- **`../external/` 里的东西不要改。** 它由 `tools/setup_external.sh` 重新拉取，
  你的修改会静默消失。需要改上游行为，在 `topolock/` 里包一层。
- **不允许写死绝对路径或项目目录名。** 项目目录带日期版本号，改名是常态。
  Python 走 `topolock.paths`，bash 走 `tools/common.sh`，两者都从脚本自身位置推导。
