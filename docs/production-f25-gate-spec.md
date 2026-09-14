# 生产包络 — F25 高覆盖 mock 组装 + 命名 TPR 校准 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F22/F23 发现 300k-read 的 Zymo mock 组装是伪影主导（87% unitig 零命中），根因是
~1.3× 覆盖。F25 用**更高覆盖**（1M reads，~3.3× 总覆盖，主种 ~7–10×）重新组装，
在干净 unitig 上做方向 (c) 的命名 TPR 校准。

## 材料（frozen）

- Zymo mock `data/ncbi/production_f2_mock/zymo_R1.fastq.gz`，reservoir 抽样 1M reads
  （seed 7，同 F22 抽样器）。
- 10 个成员参考（同 F22/F23 Part B）。

## 方法（frozen）

1. `int_unitigs(reads, k=25, min_support=2, min_len=500)` → `dedup_unitigs`；
2. 缓存 unitig 到 `data/mock_unitigs_1m_cache.json`（本地，gitignored）；
3. `ReferenceSphere(k=20, stride=7)` 预标注 10 参考；
4. 每条 unitig 算 `matched` + per-genome support；`min_matched=10`、`support≥0.95`
   分 pinned / overlap / unattributed；
5. 报告：unitig 数、伪影率（matched<10）、可命名数、clean-pin 率、误归属、per-reference
   原始重叠（哪些成员真的组装出来了）。

## Gates

| gate | 内容 |
| --- | --- |
| G1 检出 | 高覆盖组装检出的细菌成员数 ≥ 5（F22 只有 4，且其中 2 个是 1-kmer 伪 pin） |
| G2 TPR | 可命名 unitig 上 clean-pin 率 ≥ 0.9 且误归属 = 0 |
| G3 伪影 | 伪影率（matched<10）严格低于 F22 的 87.3%（更高覆盖应更干净） |

## 诚实边界

- 该 mock 的 read 丰度高度偏斜（F2 粗估 E.coli/Salmonella≈58%、Lactobacillus≈0.9%），
  稀有成员在 1M reads 下仍可能 <1×、无法组装——G1 只承诺「检出数 ≥5」，不承诺 8/8。
- `qualification_claimed` 仍只覆盖 P4 双基因组包络。
