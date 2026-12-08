# 生产路线图第 2 阶段 PE150 联合推断验收

预试种子为 13391，留出种子为 13401–13404。序列均由随机字母生成，双端各 150 bp。局部校准、insert 范围和读段质量由实验给定。算法从一个或多个 seed 与混合 read 池发现局部放置。

## 证据和判定

- 所有窗口共用同一物理 ID 登记表。每份分子的多个布局共享容量，布局保留窗口来源。固定父布局作证的候选可共享字面核验。需要条件依赖的窗口使用原有精确核验；未证实的全局依赖保留未解。
- 在共同坐标下，对布局、同一分子的跨区等位要求、marker／区域数量区间和 copy 模型一起判定可行性。flow 检查使用保留下来的布局：局部的最少路径输出供审计，联合模型按最少 genome 数排序，同时保留全部可行的 copy 解释。
- 每个留出种子冻结三类条件。单来源多 copy（丰度单位固定为 1）须恢复该 copy 模型；在单 copy 容量下，两种局部等位均有支持时须排除单 genome；两类解释观察等价时须同时保留。每个小例用已知序列逐端字面匹配，再逐分子枚举、独立核对所有可行 genome 组态。
- 双来源对照加一个能跨区的 A–A 双端分子，固定计量输入。应排除交叉接法，继续保留真实相容接法。交换种子、读段顺序及重放同一物理 ID，推断结果须一致。
- 固定 copy 上限为 2，设计 1∶3 的合成计数对照。检查单 genome 候选是否被校准计数否决，并保留一份其预测区间与观察范围分离的见证。类别包含计数区间、片段不相容、联合容量不可行以及可行四种结果。
- 单 seed 的 JSON 入口及两个均通过独立证明的压缩窗口须得到相同模型。检查缺校准、求解预算和计量池重现 seed ID 时均保留未解。检查质量模式的完整高质量输入回放。
- 固定同一组校准通道与重叠结构，将具有 marker 和重复区两种计量角色的分子群做成 2 千、2 万及 20 万三个档。四个独立计量通道成比例增加，统一调节曝光以保持同一剂量模型。每档验证半数／半数可行和多用一份物理分子的请求不可行。报告分项耗时、重叠核验、坐标操作及联合求解操作，并另外报告整池分子数。

## 冻结与复现

| 源码 | SHA-256 |
| --- | --- |
| `scripts/fragment_joint_pe150_validation.py` | `ff9c8fc4b9257a817e19abcb5f849a990537b9fdfd313118f3b223d28cdb22bb` |
| `scripts/fragment_multi_seed.py` | `70fa8bfc1d0c6992949dc9c7ff72aa7b72cd54eddbe139ae0acfff0f501a9424` |
| `scripts/fragment_occurrence.py` | `4ddeff1ade952297292fd9d1b757e822685c2701f1401ec0077c1856e69d1ece` |
| `scripts/fragment_sampled_flow.py` | `90e1e7457f58769d62dbd3ade073fd177053a76f761b9616d84a4bad7ee73609` |
| `scripts/fragment_sampled_pipeline.py` | `5b1393a7e089e5fd8738beb27a213aea728603c8ee4853d2f864cec6074fe05c` |
| `scripts/fragment_quality_flow.py` | `f46a556d1dfccac3f7cd3eade7d8730937b57f66f6bbf4b6bcbd4a7f556bb9f8` |
| `scripts/fragment_joint_roles.py` | `f94355f30b4137a6b115157b023ab23f2b86ec1d710f04325de4a45606f1e2dd` |

```shell
.venv/bin/python -m scripts.fragment_joint_pe150_validation > results/fragment_joint_pe150.json
```
