# 理想环境下的 HelixAtlas 主线验收

本文件记录原 2 × 40 bp 冻结方案。表中的哈希对应原冻结时的源码。当前默认规格为 PE150，见[PE150 验收方案](fragment-ideal-pe150-protocol.md)。

开发种子 12491 通过后冻结。六个留出种子为 12501–12506。

| 文件 | SHA-256 |
| --- | --- |
| `scripts/fragment_multi_seed.py` | `6e8a0ee9058f93fe2e9b6f141d4a15e7256d65b465fd65d40a87ebb9a047cabb` |
| `scripts/fragment_joint_roles.py` | `8597fb84aa5adeb362771f3593ec87b3117878d3632f4b6ff74240e0d066d7bc` |
| `scripts/fragment_ideal_pipeline.py` | `4a6f80a8264f1f022c6b348de43a46c02aac73f2cbc1846d11559c1826ca14f8` |
| `scripts/fragment_ideal_validation.py` | `b58d24b09b032545964f1dd9357a275eebb425ea77cbde98701234110f7ad709` |
| `scripts/fragment_read_pool.py` | `ac9273d893a4beebb19726cd08a24e0be01b0e9a07f9e689a2ed764ba169be9c` |
| `scripts/fragment_read_pool_validation.py` | `8b64f92681fcfe4e1dd60c1fffb4b8cb0cdf0ecb6184508c28bccdeb32021e48` |
| `scripts/fragment_calibrated_flow.py` | `ca5a101f21887c4cff42533d3272d05faf7baef226f562e603cbc53819b183f4` |
| `scripts/fragment_calibrated_flow_validation.py` | `c7e0f4ef682888198ae04ba809b3f775fd7dc6a8c11d68a0910c8c7228f5f896` |
| `scripts/fragment_window_join.py` | `36ca7c650e36aa8be835c56e1e1d1969f1527946a00c51165b2f485afab450d4` |
| `scripts/fragment_occurrence.py` | `df8a21d57420546f6bc4aae87d1adc37a61f91bd194853af9c30d5a6e1f04183` |

## 主线与边界

输入为给定的 paired seed、一个未分组且文库方向一致的 paired-read 池、固定 40 bp 读长和无噪声序列。全局物理 ID 去重，每个 seed 在原始读端顺序和互换读端两种方向下寻找有根局部路径。复用有方向 14 bp pathlet 索引提议候选，逐字面和双端几何核验。每个 seed 局部起点限于 −150 至 150，支持分子 insert 为 42／56／76／160 bp，最多 40 层。校准以按 ID 排序后第一 seed 的有根 R1 坐标为原点。

两窗中能够同时匹配双端放置的物理组提出相对位移。可用于坐标约束的重叠，需要两个不同的固定放置组，在共同坐标中具有至少 14 bp 的连续字面重叠、交叠可测位置完全一致，且二者合计至少观察到 80 个位置。弱候选及其出处一并输出。已证实边的坐标约束允许通过中间窗口传递，全部一致的方向和坐标解均保留。无法得到足够的相互验证时保留局部候选并报告坐标未解。一个物理组在各窗观察到的放置合并为全局备选，每个布局保存来源窗口。当前精确压缩要求每个布局具有一个由全局唯一放置祖先支撑的证明；仍依赖多位置祖先的范围保留局部来源并报告未解。未知 seed 间隔始终保持未知。

计量阶段沿用声明的理想采集设计、单 copy marker、整数 sampling yield 和 copy 容量。采集样本的 marker、区域流量和上下文角色可随布局变化。联合枚举 marker 计量和整数 genome 丰度、copy 状态，逐候选建立按来源分开的精确流量容量，再核对每组物理分子能否分配到相容的布局和来源。组容量等于独立物理分子数。保存符合约束的全部 genome/copy 组态及最小 genome 数。用户可查询一个组在某个双端布局的精确数量。缺关键校准、无法证明的计量放置和预算限制分别保留局部结果和未解状态。

## 冻结验收

- 六个留出种子各六个面板。每个面板包含三个或四个 seed，至少一个 seed 的输入为反向读端，两端窗口无直接强边，由中间支持互证。核对全部坐标及放置、相同分子去重、稀疏分支、双端几何干扰、未知间隔与原始证明。用独立逐坐标字面扫描和逐物理分子分配核对全部组态。对照包括单 genome 多 copy、两个 genome、两种数目均可行，以及各自加入跨区域 A–A 后的收缩。
- 混合计量角色面板有三个同序列独立分子，两处可行放置分别计入 marker 或区域。两个 A/G 区域各有一份 A 和一份 G。配合固定 marker，局部 marker 候选计数为 1–4。独立穷举须核对最终两个 marker 单位和至少两个 genome。三个分子的交换组在 marker 位置的精确数量仅 `1` 可行，任何个体成员均能承担该位置。
- 保留坐标环中的两个穷举解，排除不满足环约束的混合解。仅共享重复的另一组对照保留条件位移并停在未解。附加核对输入顺序和重放、缺采集校准、缺 marker、候选发现、坐标、局部路径及 genome 预算。
- 固定四 seed、序列组结构和计量分子，将重复覆盖从 2 千、2 万增至 20 万个物理 ID。按阶段记录索引、核验、坐标及求解；预期结构核验和求解操作计数稳定且解释相同。固定 2 千个分子，加入 1、4、8、16 类不同起点，再单独把真实分支由 2 处增至 3、4 处，核对结构和保留的可行解释。后两组只启用局部求解。

```shell
.venv/bin/python -m scripts.fragment_ideal_validation --read-length 40 > /tmp/helixatlas-pe40-regression.json
```

在当前 JSON 入口回放本规格时，输入应明确指定 `"read_length": 40`。
