# 生产包络 — F24 全量肠道参考命名（分片精确索引）gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F23 用 300 个 UHGG v2 物种代表把覆盖从 51% 提到 85%。要把面板扩到**全量 3331 个合格
物种代表**，单球索引放不下（300 @ stride13 = 7.4GB → 3331 ≈ 82GB）。bottom-s MinHash
草图对 340bp 片段是错误工具（片段与 4096 草图的期望重叠 ≈0.4，是噪声）。F24 用**分片
精确索引**：面板切成多个 `ReferenceSphere`（每片 ~300），逐片建库+查询+释放，跨片按
并集语义合并 support —— 内存有界（一片），片段灵敏度不变。

## 材料（frozen）

- 面板：3331 个 UHGG v2 物种代表（Completeness≥90 / Contamination≤5，20 门纲），
  `data/ncbi/production_f24_gut/manifest.json`。
- 查询：`data/ncbi/production_f18_gut/unitigs_cache.json`（795 条，≥500bp）。

## 方法（frozen）

1. 预计算每条 unitig 的 fwd/rc 20-mer 编码（位置序，保留重复）；
2. 面板按 ~300 基因组/片分片（stride=13，k=20）；
3. 逐片：建 `ReferenceSphere` → 对每条 unitig 累加 fwd/rc 的 `matched` 位置标志与
   per-genome support → 释放该片（峰值内存 = 一片 ≈8GB）；
4. 合并：每条 unitig 选命中更多的那条链；`matched`=命中位置数（跨片并集，位置只计一次，
   共享 k-mer 同时 credit 两个 owner）；support≥0.95 且 matched≥10 → pinned / overlap /
   unattributed。

## Gates

| gate | 内容 |
| --- | --- |
| G1 正确性 | `ShardedReferenceSphere.annotate` 与单球 `annotate` 逐项一致（单元测试） |
| G2 覆盖 | 全量 3331 面板的 attributed 率（matched≥1）≥ F23 的 85.0%（应更高） |
| G3 内存 | 峰值 RSS ≤ 12GB（一片 ~300 @ stride13），证明内存有界、可扩展到任意 N |
| G4 诚实 | overlap_cluster + support 分布照常报告，无误归属 |

## 诚实边界

- 分片建库总时长 ~O(N)（12 片 × ~7min），查询 O(L)×片数；本 gate 只冻结「正确性+覆盖+
  内存有界」，不冻结墙钟时间；
- `qualification_claimed` 仍只覆盖 P4 双基因组包络。
