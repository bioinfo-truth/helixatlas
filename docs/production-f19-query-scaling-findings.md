# 生产包络 — F19 查询时间缩放验证 findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f19-gate-spec.md`（frozen before outcomes）。

## 结论一句话

**sphere 直接 k-mer 命名是 O(contig 长)、与库大小 N 无关——实验钉死**：固定 795 条 unitig，
N 从 13 到 200，命名耗时 **2.039 → 2.120 → 2.179 → 2.161s（几乎不变，比值 1.07）**；而 build
时间 15 → 51 → 102 → 227s（线性）、节点数 6.6M → 53.2M（增长）。**代价在 build，不在 query。**

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 查询平坦 | 795 条 unitig 命名耗时 N=13→200 比值 1.07（< 2） | ✅ GREEN |
| G2 代价在 build | build 时间 + 节点数随 N 单调增长（线性/近线性） | ✅ GREEN |

## 结果

| N | build（s） | 节点数 | 命名 795 条 unitig（s） |
| --- | --- | --- | --- |
| 13 | 15.4 | 6.6M | 2.039 |
| 50 | 50.7 | 10.4M | 2.120 |
| 100 | 101.6 | 13.3M | 2.179 |
| 200 | 226.8 | 53.2M | 2.161 |

- **query 平坦**：N 涨 15 倍，命名耗时只 +6%（且 N=200 还比 N=100 略降，纯噪声）——因为命名是
  每个 contig 的 k-mer 各自查一次 dict，跟「库里有多少基因组」无关；
- **build 线性**：~1.1s/基因组（值基采样 + 滚动编码）；
- 节点数 N=200 跳到 53M，是散装 panel 里混进了大基因组（真核/大细菌），不影响 query 结论。

## 意义

这直接回答了「效率速度」选哪套：**按 sphere 建库 + 直接 k-mer 匹配（owner 的设想）就是最快的**。
MinHash 那套的 O(N) 草图比对在查询上是退步，只在「索引塞不进内存」时才值得（内存/速度 trade）。

## 诚实边界

- 命名耗时是墙钟（含 Python 常数），趋势结论不受常数影响；
- 节点数 N=200 的异常是散装 panel 不均匀（含大基因组），非算法问题；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `kmer_sphere_production_f19_query_scaling.py` — 查询时间 vs 库大小 scaling runner。
