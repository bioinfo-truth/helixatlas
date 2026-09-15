# 生产包络 — F26 命名阈值的「可得知性」gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机（来自 F24 + 用户追问）

F24 证明覆盖已饱和（99.12%），瓶颈是阈值语义：0.95 把 top-support 0.8–0.9 的 unitig 判为
unattributed，confident pin 只有 42%。用户追问「实操时这个阈值能得知吗」。F26 回答这个
认识论问题，双轨：

- **Part A（闭环 mock 校准）**：证明「mock 给不出真实阈值」——闭环里真源 support≈1.0，
  阈值在 [0.3,0.99] 几乎都 TPR≈100%，因此 mock 校准只能验证机制、不能迁移到真实样本。
- **Part B（面板自相似度推导噪声下限）**：对参考面板算两两 k-mer Jaccard，取「最大跨种
  共享」作为阈值的**可观测下界**（低于它会被共享 k-mer 误 pin）。

## 材料（frozen）

- Part A：`data/mock_unitigs_1m_cache.json`（F25 的 5863 条干净 mock unitig）+ 10 个成员
  参考（stride 7，k=20）。
- Part B：`data/ncbi/production_f23_gut/manifest.json`（300 个门纲分层的物种代表）作
  3331 面板的代表性子样本（stride 13，k=20，与 F23 一致）。

## 方法（frozen）

1. Part A：对每条 mock unitig 算 matched+support（真源=最高 support 参考），扫阈值
   {0.3,0.5,0.7,0.8,0.9,0.95}，报 TPR / 误归属 / unattributed；
2. Part B：`ReferenceSphere.pairwise_jaccards()` 算 300 面板两两 Jaccard，报
   `max cross-species Jaccard`（不同种之间的最大共享）作为噪声下限；
3. 综合：阈值下界 = 噪声下限 + 边距；上界（能否接受 strain 变体）是**策略选择**、无真值
   不可得 → 建议「报告 support 分布 + top-K」而非单一硬阈值。

## Gates

| gate | 内容 |
| --- | --- |
| G1 机制 | Part A 在 [0.5,0.95] 内 TPR ≥ 0.99（闭环 mock 真源 support≈1.0 的机制 sanity） |
| G2 噪声下限 | Part B 的 max 跨种 Jaccard < 0.5（阈值存在高于噪声下限的可行区间） |
| G3 结论诚实 | findings 明确写出「阈值上界不可无真值得知」，并给出分布报告建议 |

## 诚实边界

- Part B 用 300 子样本近似 3331 面板的噪声下限（更多同属种 → 真实噪声下限可能略高）；
- `qualification_claimed` 仍只覆盖 P4 双基因组包络。
