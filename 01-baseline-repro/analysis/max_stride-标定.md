# `max_stride`（KymoKnot `-s`）标定记录

<!-- 背景导航 -->
> **不熟悉这个项目？先读这三份**：[`TopoLock-Projecr-Plan.md`](../../TopoLock-Projecr-Plan.md) 科学问题与实验设计｜[`CLAUDE.md`](../../CLAUDE.md) 工程约定与踩过的坑｜[`目录与命名约定.md`](../../目录与命名约定.md) 目录结构与命名规则
<!-- 背景导航 -->

plan.md §5.3 要求：`-s -1` 快约 42 倍，但结区定位明显失真。01 只要结型不要定位，
所以原则上能用——但"定位失真会不会连带影响**判型**"没人测过，切过去之前必须自己比一次。

重跑这个对比：

```bash
source tools/common.sh
"$ANALYSIS_PY" 01-baseline-repro/analysis/knot_decay.py --compare-stride
```

## 2026-08-09（A 档冒烟产物）

对 `static_rep00` + `random_rep00` 各 21 帧，用同一组
`chunk_size=200, seed=12345, memlen=200`，比较默认 stride（N/50 = 20）与 `-s -1`
的逐帧 `(adet1, adet2)`：

| run | 帧数 | 结型序列是否逐帧一致 |
|---|---|---|
| `random_rep00` | 21 | 一致 |
| `static_rep00` | 21 | 一致 |

**42/42 帧一致，0 处分歧。**

## 结论与它的边界

**能用**：只需要结型的分析（01 的主判据就是）可以切 `-s -1`。

**不能推广到的场景**，因为这 42 帧没有覆盖：

- 这批帧的结型只有 5₁ / 3₁ / unknot 三种，都是**松散伸展**的构型
  （无 confinement、无 condensin 挤压）。plan.md 八节警告的
  "压缩成致密团时多种闭合方案会明显分歧" 在这里根本没被触发。
- 一旦 02 之后加了 confinement 或挤压，**必须重新标定**，不要直接沿用这条结论。
- 需要**结区定位**（bottom-up 的 start/end/length）时一律不能用 `-s -1`，
  这一点上游本来就说明了，本次对比也没有检验定位精度——只比了结型。

`knot_decay.py` 的默认值仍是 `max_stride=None`（用程序自己的 N/50）。
要用加速就显式加 `--max-stride -1`，别把它做成默认——默认值一变，
下次有人在致密体系上跑就会静默踩坑。
