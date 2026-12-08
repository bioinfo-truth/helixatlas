# Fragment 推断引擎的无噪声端到端验收

开发种子 11191 通过后冻结。留出种子为 11201–11204，均为新生成的随机合成序列。

| 实现 | SHA-256 |
| --- | --- |
| `fragment_joint_flow.py` | `6a569bd74b51ce7df67b9567588564c1dc8b7f0559d0c1be2774bfa12b958732` |
| `fragment_exact_depth.py` | `574787b88041165fb9d406e182db78b63001fd19009a9192be0cd8b80d17cd6c` |
| `fragment_pipeline.py` | `0c18fcc2f8d360ba1a6b97f2be6386f3c7cf6e047880fb086ea1f81391e624d4` |
| `fragment_engine_end_to_end.py` | `87d9d73264781cec80dd352aa0da4e48a504ea322b0c230a4e050cf59aa18353` |

## 多 seed 和 genome/copy

两处 seed 定义有已知相对顺序及方向的局部窗口。各窗口的 flow 采样独立且完整，输入给出正整数的单 copy 校准 flow 和每个 genome 在窗口内的 copy 容量。由原始 paired reads 发现局部分叉、定位每个分子、统计其覆盖的完整局部状态。对于跨窗口片段，若左右端分别精确匹配局部状态的原始 read 锚点，则其可行联合放置要求同一个 genome 同时解释这两份观测。bridge 序列仍为未知。互不区分的 genome/copy 组合全部保留，观察等价的相同 copy 向量汇总 abundance 权重。无校准时返回 genome/copy 未解，同时报告局部结果。

- 单 copy marker flow 为 1 时，两种各为 1 的局部状态 flow 由一个 genome 的两个 copy 解释。
- marker flow 为 2、每窗口至多一个 copy 时，两种各为 1 的状态需要两个 genome。两个窗口有两种相位解释，跨窗口的实测 paired linkage 将其收缩为一种。
- marker flow 为 2、每窗口允许两个 copy 时，两种各为 2 的状态存在一个 genome 和两个 genome 的等价解释。验收按每一单位 marker flow 枚举 copy 向量，独立核对全体解释。
- 重放分子不增加 flow，未定位片段保持未解，共享 flow 所有权和核验预算分别测试异常回报。

## 原始 reads 深度与结构

输入是真正的原始合成 paired reads，提供 seed 序列而无需提供分叉坐标。重复分子持有独立 ID，等价原始序列可以共用轨迹识别。优化仅在每组的一个与两个独立成员试探都给出同一个唯一放置时成立；有重复区备选则报告放置未解。保留各组真实成员 ID。

- 固定四个位点和 32 个稀疏分支分子，输入 2 千、2 万和 20 万个原始双端分子。两条局部路径须保持，重叠核验和交界求解工作量须相同。分别记录原始分子登记与识别阶段的用时。
- 固定 2 千个原始双端分子，把同一分子跨越的连锁位点数提高到 1、4、8 和 12。前三级通过，12 位点在预设的 20 万次交界预算下返回资源未解。观察两种条件下工作量的变化。

这一验收覆盖校准无噪声模型、有界同向坐标，以及局部唯一放置时的深度优化。通用跨坐标 frame 的定位、未知采样强度下的 copy 与 genome 识别，以及真实样本性能需要独立验证。

```shell
.venv/bin/python -m scripts.fragment_engine_end_to_end > results/fragment_engine_end_to_end.json
```
