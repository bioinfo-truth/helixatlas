# 生产包络 — F20 种级肠道命名 findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f20-gate-spec.md`（frozen before outcomes）。

## 结论一句话

panel 扩到 **46 个基因组**（3 E. coli + Segatella + 42 个肠道种）后，命名从「属级」升到「种级」，
E. coli 假阳性彻底消失。但诚实地暴露一个局限：命名现在是**「panel 里最近的那个种」**，且被
**Roseburia hominis（5/8 簇）和 Faecalibacterium prausnitzii（3/8 簇）** 两个种主导——这既可能
是它们真的丰度高，也可能是「它们有跨物种共享的 Firmicutes k-mer、把别的种也吸了过来」，**无
真值无法区分**。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 库 | 46 基因组、~15 属 | ✅ GREEN |
| G2 种级 | 命名到种（Roseburia hominis vs intestinalis 可区分） | ✅ GREEN |
| G3 正名 | E. coli 假阳性消失（top-match 只剩残留 support） | ✅ GREEN |

## 结果（46-genome panel 命名 8 簇）

| 簇 | GC | top 种 | support |
| --- | --- | --- | --- |
| 0 / 3 / 4 / 6 | 0.35–0.52 | Roseburia hominis | 0.73–0.96 |
| 1 | 0.42 | Roseburia hominis + Bacteroides fragilis + Eubacterium rectale | 混合 |
| 2 / 5 / 7 | 0.61–0.65 | Faecalibacterium prausnitzii | 0.91–0.96 |

## 诚实的局限（比 gate 更重要）

1. **「top match」= panel 里最近的那个种**：一个 contig 若来自 panel 之外的种，会被归给它 k-mer
   最接近的 panel 种。F20 被 Roseburia hominis / Faecalibacterium prausnitzii 主导，可能是
   真丰度（二者确实是肠道常见种），也可能是「Firmicutes 通用 k-mer」把别的种吸了过来——**无真值
   无法区分**；
2. **命名对 panel 组成敏感**：F18（13 基因组）把某簇归 Roseburia intestinalis，F20（46 基因组）
   同簇变成 Roseburia hominis——加基因组会改 top match，说明是「最近匹配」而非「真身份」；
3. **top-match 摘要掩盖了 overlap 歧义**：F5 的 multi-owner 语义本会报「重叠簇」，但 top-match
   只看 support 最高那个，把歧义压没了。

## 结论

种级命名**做出来了**，但「最近匹配」的精度受 panel 完整性限制。要让命名**可信**，要么（a）
把 panel 扩到全肠道参考集（几百个种），要么（b）改报「重叠簇 + support 分布」而非单一 top-match，
要么（c）引入一个已知组成的 mock 样本来标定命名的真阳性率。

## 交付物

- `data/ncbi/production_f19_gut/` — 33 个种级参考基因组（45MB，gzip 已验证）；
- `kmer_sphere_production_f20_species_naming.py` — 46-genome panel 种级命名 runner。

## 诚实边界

- 每「种」仍只取 1 个代表（未到株级）；同种多株区分不在本步；
- 命名精度受 panel 完整性限制，无真值标定；
- `qualification_claimed` 仍只覆盖 P4 包络。
