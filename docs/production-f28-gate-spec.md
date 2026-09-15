# 生产包络 — F28 基因组大小归一丰度 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F27 的丰度用「unitig 数/种」计，但 unitig 数偏大基因组（基因组越大、同覆盖下 locus 越多）。
F28 改成 **genome-size 归一**：`coverage_proxy(species) = Σ(归到该种的 unitig 长度) /
该种基因组长度`。exact 档归到种；near 档（同属多候选）诚实归到**属级**，不强行拆到种。

## 材料（frozen）

- 复用 F27 缓存：`data/meta_unitigs_cache.json`（4097 条 unitig）。
- 参考面板：`data/ncbi/production_f24_gut/manifest.json`（含 `length_bp`、`lineage` 的 `g__`）。

## 方法（frozen）

1. 复用缓存 unitig，重跑分片 3331 命名（12 片 stride 13），逐 unitig 记
   `{len, matched, tier, candidates}` 并 dump 到 `data/meta_attribution_cache.json`；
2. exact 档 → 种级：`bases(species) += len(unitig)`，`normalized = bases / length_bp`；
3. near 档 → 属级（`lineage` 的 `g__`）：`bases(genus) += len(unitig)`；
4. 报告：normalized 排名（种）、属级合计、并与 F27 的 raw unitig 数排名对照。

## Gates

| gate | 内容 |
| --- | --- |
| G1 复现 | 重命名复现 F27 三档计数（4097 unitig：exact 1527 / near 1218 / unknown 1352） |
| G2 机制 | normalized 值 = Σunitig长度 / 该种 length_bp（对 top 种逐项可核验） |
| G3 诚实 | near 档归属级（不拆种）、unknown 排除、`qualification_claimed=false` |

## 诚实边界

- normalized 是「组装可恢复部分的覆盖度代理」，不是绝对丰度（真实样本无真值）；
- near 档只到属级——近缘种共享 k-mer 无法在种级可靠拆开。
