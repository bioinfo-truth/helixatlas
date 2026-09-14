# 生产包络 — F23 全量肠道参考命名 + mock TPR 重估 findings（revealed development）

关联 gate spec：`production-f23-gate-spec.md`（frozen before outcomes）。

## 结论速览

**四个 gate 全部通过。** 方向 (a) 全量 panel 落地：300 个 UHGG v2 物种代表（20 门纲、
质量过滤 + 分层抽样）预标注进 ReferenceSphere 后，对 795 条真实肠道 unitig 的**覆盖从
46-panel 的 ~51% 升到 85%**（≥1 k-mer 命中），且命名保持诚实（overlap-cluster + support
分布，无误归属）。方向 (c) 修复：mock 上加 `min_matched=10` 下限后，可命名 unitig 上
**clean-pin 率 = 100%、误归属 = 0**，证明 F22 的「17.5%」是伪影分母，不是 naming 失败。

## Part A — 300 物种全量面板命名

| 指标 | 值 |
| --- | --- |
| 面板基因组 | 300（UHGG v2 物种代表，20 门纲） |
| 索引节点 | 65,687,628（stride=13） |
| 建库峰值 RSS | 7.4 GB |
| 查询 unitig | 795（F18 缓存） |
| matched ≥ 1（覆盖） | **676 / 795 = 85.0%**（46-panel 基线 ≈51.2%） |
| pinned（support≥0.95, matched≥10） | 115 |
| overlap_cluster | 11（10 个 2 路 + 1 个 5 路） |
| unattributed | 669（含 119 条 0 命中 + 550 条 matched 但 <0.95 或 <下限） |

### support 分布（每条 unitig 的 top support 直方，诚实报告）

| top support | unitig 数 |
| --- | --- |
| 1.0 | 311 |
| 0.9 | 63 |
| 0.8 | 100 |
| 0.7 | 70 |
| 0.6 | 55 |
| 0.5 | 59 |
| 0.4 | 5 |
| 0.3 | 10 |
| 0.2 | 3 |
| no_match | 119 |

**解读**：311 条（39%）有 100% support 的「干净物种级命中」；365 条（46%）落在 0.2–0.9
—— 这是细菌共享 k-mer（同属/保守区）导致的**诚实部分命中**，正是 F21 预言的「细菌
support ≈0.85–0.90」现象；119 条（15%）0 命中 = 不在 300 面板内（或肠道样本未表征的
多样性）。0.95 阈值把 0.2–0.9 那 365 条判为 unattributed，所以 confident pin 只有 115
（14.5%）——这是**覆盖度与信心的 trade-off**，不是算法缺陷。

## Part B — mock TPR 重估（min_matched 下限）

| 指标 | 值 |
| --- | --- |
| min_matched | 10 |
| 伪影率（matched < 10） | 87.3%（55/63，与 F22 的 81% 一致） |
| 可命名 unitig | 8 |
| clean-pin（support≥0.95 单源） | 8 |
| **clean-pin 率** | **100%** |
| 误归属 | **0** |

F22 的「17.5% pinned」是拿 63 条 unitig（含 87% 伪影）当分母；换成「可命名」分母后
TPR=100%。naming 本身可信，问题始终在 mock 组装的低覆盖伪影。

## Gates

| gate | 结果 |
| --- | --- |
| G-A1 覆盖 | **PASS**：85.0% > 51.2%（基线） |
| G-A2 诚实 | **PASS**：overlap_cluster=11、unattributed=669 均报告，无强制单 top |
| G-B1 TPR | **PASS**：clean-pin 率 1.0 ≥ 0.85，误归属 0 |
| G-B2 伪影 | **PASS**：伪影率 0.873 ≥ 0.7 |

## 效率（延续 F19）

300 基因组建库（stride=13）65.7M 节点、峰值 7.4GB；795 条 unitig 命名仍是 O(L)/条、
与 N 无关。stride 从 7 提到 13 是内存 trade-off（139.8k 节点/Mbp 实测 → 72.6M 节点），
support 阈值语义不变（真源仍是 ~1.0）。

## 诚实边界

- 300 面板是「质量过滤 + 门纲分层」的代表性子集，不是全部 3331 个合格物种；剩余 119 条
  0 命中 unitig 里有一部分来自面板外的物种。
- `qualification_claimed` 仍只覆盖 P4 双基因组包络。
- Part B 未重新组装 mock（仍 63 条），只重算分母与下限，验证 F22 自查结论；更干净的
  校准仍需更高覆盖的 mock 组装（后续）。
