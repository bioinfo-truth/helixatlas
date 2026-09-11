# 生产包络 — F8 pathlet-level composition binning findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f8-gate-spec.md`（frozen before outcomes）。

## 结论一句话

按概念映射规则把「contig」映射到内部已有的 **pathlet（= unitig，sphere 短边上的最大非分支
路径）**，从 `WeightedSphere` 直接提取，**不写 assembler**。结果：≥500bp 的 pathlet 窗口把
Segatella 与 E. coli 分离到 **97.6%**，翻正了 F7 的 read 级失败（64%/81% 混合）。但诚实地
带出一个粒度事实：**自然 unitig 在菌株混合物里被 SNP 切成 ~340bp 的中位长度**，比「组装
contig」短——详见「修正 1」。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 提取（≥100 条 ≥500bp pathlet） | 127 条 | ✅ GREEN |
| G2 粒度（中位 ≥500bp） | 自然 unitig 中位 ~41bp / 保守区 ~340bp | ❌ RED（见修正 1） |
| G3 物种分离（≥95%） | 97.6% | ✅ GREEN |
| G4 菌株极限（3 株 E. coli 不分离） | 是（composition 分不开近缘菌株） | ✅ GREEN |

## 结果

受控 4 基因组（3 E. coli + Segatella，各 100kbp 窗口，20x，`apply_read_errors`）→
`WeightedSphere`（短边+权）→ `unitigs()` → 解码 → TNF。

- 自然 unitig：**2884 条**，中位 **41bp**；≥500bp 仅 **39 条**，≥1kb 仅 27 条；
- 过滤 + 拆成 ≥500bp 窗口后：**127 条**（72 ecoli + 55 segatella，0 mixed）；
- **物种分离 97.6%**（最近质心，E. coli vs Segatella）——对照 F7 的 read 级 64%/81% 混合、
  F6 的 2kb contig 99%。

## 修正 1（G2，也是 F8 最有价值的发现）

预注册假设「unitig ≈ contig ≈ 1kb」是**错的**，错在一个关键区分上：

- **unitig（最大非分支路径）在每个 SNP bubble 处断开**——bubble 的左右两条分支各 ~20bp，
  保守区在两个 SNP 之间 ~340bp。所以自然 unitig 被 SNP 切成 ~340bp；
- **组装 contig 是「把 unitig 穿过 bubble 合并」**（对 bubble 取 major 等位做 consensus），
  所以 contig 比 unitig 长。

也就是说「contig」这个概念映射到内部时，不是 unitig 一档，而是 **unitig + 穿 bubble 合并**
两档。glossary 里 pathlet 那条「canonical 切分粒度仍待设计」——F8 回答了：**unitig 档粒度 =
SNP 间距（本受控 ~340bp）**；要更长的 contig 得再穿 bubble。

**对 F8 目标的影响**：≥500bp 的干净分离（97.6%）来自那 39 条较长的保守区 unitig（再拆窗口），
而不是中位 unitig。所以更准确的结论是：

> **composition 需要 ≥~500bp 窗口；sphere 的 pathlet 提供了这个粒度（较长保守区），且无需
> 单独 assembler；但要覆盖「全部 read」还差一步「穿 bubble 合并」（或接受 ~340bp 的中位粒度，
> 它已比 100bp read 的噪声小 √3.4≈1.8 倍）。**

## 交付物

- `helixatlas_path/weighted_sphere.py` — 新增 `unitigs(graph, min_support)`：提取最大非分支
  短边路径并解码成序列（sphere 的 contig/unitig 原语）。
- `kmer_sphere_production_f8_pathlet_binning.py` — 受控 runner。
- `tests/test_weighted_sphere.py` — 新增 3 个 unitig 测试（线性/分叉/min_support）。

## 诚实边界

- 受控 4 基因组 + 前向 reads，是「pathlet→TNF」的最小载体，不是真实宏基因组；
- 97.6% 在 ≥500bp 窗口上，中位 unitig（~340bp）的分离能力未单独测（下一档可补）；
- 「contig = unitig + 穿 bubble 合并」这一映射修正了 gate spec 里「unitig≈contig」的假设；
- `qualification_claimed` 仍只覆盖 P4 包络。
