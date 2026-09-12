# 生产包络 — F16 k scan + dedup findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f16-gate-spec.md`（frozen before outcomes）。

## 结论一句话

k 扫描（200k reads，unitig ≥500bp，去重后）：**k=25 是当前深度的甜点**——最长 unitig
2351bp（k=20 的 2042 → k=25 的 2351），假分支更少；k=31 变短（1727bp），说明 200k 深度撑不起
31-mer。同时诚实记录：gate spec 里预想的「read 级 canonical 坍缩」**测试抓出是错的**，已回退。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 正确性 | `int_unitigs` 与 `WeightedSphere.unitigs` 一致 | ✅ GREEN |
| G2 减半（canonical 坍缩） | read 级 min(read, RC) **链向不一致**，回退 | ❌ RED（见修正 1） |
| G3 k 效果 | k=25 最长（2351）> k=20（2042）；k=31 变短（1727） | ⚠️ 部分（非单调，k=25 是甜点） |

## k 扫描结果（200k reads，dedup 后）

| k | 耗时 | ≥500bp unitig（去重） | 最长 | 中位 |
| --- | --- | --- | --- | --- |
| 20 | 306s | 135 | 2042 | 563 |
| 25 | 309s | 107 | **2351** | 562 |
| 31 | 289s | 83 | 1727 | 569 |

**解读**：k 20→25，假分支（错误/跨物种 20-mer）减少 → 最长 unitig 变长（2042→2351）、条数略降；
k 25→31，31-mer 太稀有、200k 深度支撑不够 → 条数和最长都掉。**甜点在 k=25**；更大 k 需更深。

## 修正 1（G2 canonical 坍缩）：read 级 canonical 是错的

gate spec 预想的「每条 read 加 min(read, RC(read)) 单链」**测试抓出 bug**：per-read 的
min(read, RC) 在**重叠 read 之间链向不一致**（read1 判正链、read2 判反链，重叠区的 k-mer 落在
相反链上），图被缝错。正确做法是 **BCALM 式 per-k-mer 的 oriented canonical 图**（更复杂），
留作后续。

本步改做**输出去重** `dedup_unitigs`（每条 unitig 与它的 RC 保留 canonical 一个）——给出正确的
「唯一 locus」计数，但不省内存。顺带纠正 F15 的一个口径：F15 报的 1907 条 ≥500bp unitig 其实
是 **~953 个唯一 locus**（RC 重复了约 2×）。

## 交付物

- `helixatlas_path/int_debruijn.py` — 新增 `dedup_unitigs`（RC 对去重）。
- `kmer_sphere_production_f16_kscan.py` — k ∈ {20,25,31} 扫描 runner。
- `tests/test_int_debruijn.py` — 3 个测试（等价性 / 去重 / min_len）。

## 诚实边界

- read 级 canonical 坍缩（省内存的 2×）**未实现正确版**（需 BCALM 式 oriented 图）；本步只做了
  输出去重（正确但不省内存）；
- 200k 深度下 k=25 是甜点，全量 2.55M 深度下甜点可能上移（需更深扫描）；
- `qualification_claimed` 仍只覆盖 P4 包络。
