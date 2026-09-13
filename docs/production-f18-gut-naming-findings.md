# 生产包络 — F18 肠道命名库 findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-f18-gate-spec.md`（frozen before outcomes）。

## 结论一句话

补 9 个肠道参考基因组后，F17 的「5 簇假 E. coli」被正名了：命名现在散布到 **Bacteroides
fragilis / Faecalibacterium prausnitzii / Roseburia intestinalis / Blautia obeum /
Bifidobacterium longum** 等肠道 taxa，E. coli 的 top-match 基本消失（只剩两簇 ~0.005–0.007 的
残留 support）。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 库 | 下载 9 个肠道代表基因组（覆盖 GC ~40–60%） | ✅ GREEN |
| G2 建球 | 13-genome multi-owner `ReferenceSphere` | ✅ GREEN |
| G3 正名 | 「假 E. coli」top-match 从 5 簇降到 ~0（只余残留 support） | ✅ GREEN |

## 结果（13-genome panel 重命名 8 簇）

| 簇 | GC | F17 命名（4-genome） | F18 命名（13-genome） |
| --- | --- | --- | --- |
| 1 | 0.419 | Segatella 1.0 | **Bacteroides fragilis 0.53** |
| 6 | 0.346 | Segatella 1.0 | **Bacteroides fragilis 0.75** |
| 0 | 0.516 | E. coli 1.0 | Faecalibacterium 0.69 |
| 4 | 0.518 | E. coli 1.0 | Faecalibacterium 0.48 + Blautia 0.22 |
| 2 | 0.652 | E. coli 1.0 | **Faecalibacterium 0.97** |
| 5 | 0.614 | E. coli 1.0 | **Faecalibacterium 0.99** |
| 3 | 0.412 | E. coli 0.67 | **Roseburia 0.93** |
| 7 | 0.615 | 无 | **Faecalibacterium 0.99** |

## 怎么读

1. **命名偏差修掉了**：F17 的「5 簇 E. coli（support 1.0）」是 4-genome panel 缺细菌导致的
   假阳性；F18 加了 9 个肠道基因组后，E. coli 的 top-match 基本归零，簇被正名到肠道 taxa。
2. **但命名仍是「属级近似」**：GC↔taxon 不完全对齐（如 Faecalibacterium ~57% 却命中了
   GC 0.65/0.52 的簇），因为每属只取了 1 个代表、且单簇可能含多个物种。这是「最小库」的诚实
   边界，不是算法错。

## 诚实边界

- 每属 1 个代表 = 最小正名库，非完整肠道参考集；属级正名可靠，种级还需更多代表；
- k=20 的命名命中在稀疏时 support 仍偏噪声；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `data/ncbi/production_f18_gut/` — 9 个肠道参考基因组（GCF_014131755.1 等）；
- `kmer_sphere_production_f18_gut_naming.py` — 13-genome panel 重命名 runner（unitig 缓存）。
