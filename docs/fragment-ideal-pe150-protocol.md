# PE150 理想环境主线验收方案

默认规格为 R1、R2 各 150 bp。开发种子 12591 通过预试后冻结，六个留出种子为 12601–12606。2 × 40 bp 的冻结结论仍见[历史报告](fragment-ideal-findings.md)。

| 源码 | SHA-256 |
| --- | --- |
| `scripts/fragment_multi_seed.py` | `9c0460d7837e54f4e220ea4b9ab4c8abd5531d1e0833d8e20f0d3135f3120da5` |
| `scripts/fragment_joint_roles.py` | `f94355f30b4137a6b115157b023ab23f2b86ec1d710f04325de4a45606f1e2dd` |
| `scripts/fragment_ideal_pipeline.py` | `917de97bf8b88ac49672ee18100452c612d25e997e9b36fadff4f2192e3947b4` |
| `scripts/fragment_ideal_validation.py` | `856853ec53edf44e6860dda939827921e9e5d01b7601cfa944b8ed55b9173072` |
| `scripts/fragment_pe150_validation.py` | `a84ec528307ee0ebd0e6902d4dbcf23ee7465a5bb4bbdd359cd11022bc105d4e` |
| `scripts/fragment_calibrated_flow.py` | `7a772b0c05bab649ac1144444cc0677159e7ce56afcc50c46ee9c36d457f3819` |
| `scripts/fragment_occurrence.py` | `df8a21d57420546f6bc4aae87d1adc37a61f91bd194853af9c30d5a6e1f04183` |
| `scripts/fragment_read_pool.py` | `ac9273d893a4beebb19726cd08a24e0be01b0e9a07f9e689a2ed764ba169be9c` |
| `scripts/fragment_window_join.py` | `36ca7c650e36aa8be835c56e1e1d1969f1527946a00c51165b2f485afab450d4` |

## 输入与判定

从随机生成的 3.4 kb 模板直接切取完整的 150 bp reads。模板含两处分叉、两个 166 bp 重复片段。三 seed 面板的坐标为 `0、648、1320`，四 seed 面板增加 `1128`；包括反向 seed 和第一 seed 反向。支持分子有错开的起点，窗口内字面重叠长度为 48 bp，seed 相对起点范围为 −600 至 600。冻结面板允许的支持分子 insert 为 158、214、294 和 630 bp，实际文库的 insert 几何由该文库另行指定。跨位点连锁使用一条两端各 150 bp 的配对观测。未测的中间区间保持未知。

相对坐标从已观测的窗口约束求出。只有共享重复时报告条件位移。计量角色由 PE150 的实际双端布局和给定的理想采集设计确定。校准位点可以落在任一 read 的整个 150 bp 范围内。双端分配保留物理 ID 和原始窗口来源，copy 容量按 genome 分开核对。

## 冻结验收

- 六个种子各六个面板。完整联合坐标、双端放置和局部路径应与构造真值及独立逐坐标字面扫描一致。全部有界 genome/copy 组态用原始物理读段的逐分子独立穷举核对。六个面板依次为单 genome、两个 genome、两个 genome 加连锁、两种数目均可行、两种数目加连锁和混合计量角色。可行组态数依次为 2、2、1、28、22、2。
- 混合计量角色面板中，三个可互换分子有两个放置，最终恰有一份计入 marker、两份计入区域流量。保留原始身份；查询其他 marker 数量应不可行。核对读长不一致、反向 seed、重放、预算、缺关键校准、干扰 reads 和只有重复相似时的未解。
- 固定四个 seed、内容分组和计量分子，从 2 千、2 万增至 20 万个物理分子。结构核验和联合求解的操作计数须保持一致。固定 2 千分子，另行增加 1、4、8、16 类起点，以及实际稀疏分支位点。分开记录登记与索引、核验、坐标与 genome/copy 求解。

```shell
.venv/bin/python -m scripts.fragment_ideal_validation > results/fragment_ideal_pe150.json
.venv/bin/python -m scripts.fragment_ideal_pipeline input.json
```
