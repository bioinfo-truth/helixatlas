# 生产包络 — F17 真实宏基因组 contig 级 composition findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f17-gate-spec.md`（frozen before outcomes）。

## 结论一句话

**reference-free 的 contig 级 composition 在真实宏基因组上跑通了**：300k reads → 795 条去重
unitig（k=25）→ 8 个 GC 从 **0.346 到 0.652** 的组成簇——这是 F7（read 级失败）和 F14（浅采样
无 contig）都拿不到的真实物种结构。但**命名仍被 panel 缺口拖累**：4-genome panel 里唯一细菌是
E. coli，导致 5 个簇被错贴「E. coli」（其中 GC 0.41/0.65 的显然不是 E. coli）。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 端到端 | 8 个非平凡簇（795 条 unitig） | ✅ GREEN |
| G2 结构 | GC 跨度 0.346–0.652（0.306） | ✅ GREEN |
| G3 命名 | 5 簇「E. coli」含 GC 0.41/0.65（错贴，panel 缺口） | ⚠️ 诚实记录 |

## 结果（300k reads，k=25，去重 795 条 unitig ≥500bp，K=8）

| 簇 | unitig 数 | GC | 命名 top |
| --- | --- | --- | --- |
| 1 | 115 | 0.419 | Segatella 1.0 |
| 6 | 95 | 0.346 | Segatella 1.0 |
| 0 | 92 | 0.516 | E. coli 1.0 |
| 4 | 124 | 0.518 | E. coli 1.0 |
| 5 | 77 | 0.614 | E. coli 1.0 |
| 2 | 65 | 0.652 | E. coli 1.0 |
| 3 | 123 | 0.412 | E. coli 0.67 |
| 7 | 104 | 0.615 | 无（unattributed） |

## 怎么读

1. **组成（composition）成功了**：8 个 GC 分明的簇（0.35 / 0.41 / 0.42 / 0.52 / 0.61 / 0.65）
   是真实肠道样本的多物种组成结构——F7 的 read 级 0.114>0.079 塌掉、F14 的 30k 无 contig，都
   在这一步被翻转。
2. **命名（naming）还是 panel 缺口**：4-genome panel 里唯一的细菌是 3 株 E. coli，所以
   `matched_encodings` 命中的那一点点保守 k-mer 全被归给 E. coli——GC 0.65/0.41 的簇也「support
   1.0」地贴 E. coli，是假阳性命名。这正是 F3/F7 反复指向的「panel 缺肠道物种」，不是算法问题。

## 诚实边界

- 单端（仅 R1），无 paired 长边；
- 300k 仍非全量 2.55M；簇是「物种级结构存在性」的诚实断言，不是定量物种画像；
- 命名的 support 值在稀疏命中下会虚高（1–2 个保守 k-mer 就 support 1.0），需真肠道 panel；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `kmer_sphere_production_f17_composition.py` — 端到端 runner（int_unitigs → dedup → TNF → k-means → 命名）。
