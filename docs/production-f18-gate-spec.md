# 生产包络 — F18 肠道命名库 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F17 的 contig 级 composition 已跑出 8 个 GC 分明的簇，但命名被 4-genome panel（唯一细菌是
3 株 E. coli）拖累：5 个簇被假贴「E. coli」。F18 补一个**肠道参考库**，把这些簇正名。

## 材料（frozen）

- F17 的 8 个簇（GC 0.346 / 0.412 / 0.419 / 0.516 / 0.518 / 0.614 / 0.615 / 0.652）；
- 目标肠道 taxa（按 GC 对应）：Bacteroides（~42%）、Prevotella（~45%，已有 Segatella copri）、
  Faecalibacterium（~57%）、Bifidobacterium（~60%）、Akkermansia（~55%）、Ruminococcus /
  Roseburia / Blautia（~45–57%）等，每个 taxon 取 1 个代表 RefSeq 基因组。

## 方法（frozen）

1. 用 NCBI 查询（eutils / datasets）为每个目标 taxon 找 1 个代表 RefSeq 基因组（complete 优先）；
2. 下载到 `data/ncbi/production_f18_gut/`；
3. 建 multi-owner `ReferenceSphere`（值基采样）；
4. 重跑 F17 的命名：对 8 个簇的 unitig 匹配新 panel，报 top 匹配。

## Gates

| gate | 内容 |
| --- | --- |
| G1 库 | 下载 ≥ 6 个肠道 taxon 的代表基因组（覆盖 GC ~40–60%） |
| G2 建球 | multi-owner `ReferenceSphere` 建成，节点数 > 0 |
| G3 正名 | 重命名后，「假 E. coli」簇数从 5 下降（有簇被正名为 Bacteroides/Faecalibacterium 等） |

## 诚实边界

- 每个 taxon 只取 1 个代表基因组，是「物种级正名」的最小库，非完整肠道参考集；
- GC 对应是近似（物种 GC 有分布，单簇可能含多个物种）；
- `qualification_claimed` 仍只覆盖 P4 包络。
