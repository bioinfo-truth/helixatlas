# 生产包络 — F20 种级肠道命名 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F18 每属只取 1 个代表 → 命名是「属级近似」。F20 补 33 个种（Bacteroides 8 种、Bifidobacterium
5 种、Alistipes 3 种、Parabacteroides 2 种、Eubacterium 3 种、Dorea/Coprococcus 各 2 种、
Roseburia/Ruminococcus/Blautia 各 2 种、Prevotella 2 种），把 panel 扩到 ~46 个，重跑命名，
看能否到**种级**。

## 材料（frozen）

- 已下载 33 个种级参考基因组（`data/ncbi/production_f19_gut/`，gzip 已验证）；
- 查询对象：F18 缓存的 795 条 unitig。

## 方法（frozen）

1. 建 ~46-genome multi-owner `ReferenceSphere`（stride=7）；
2. 重跑 795 条 unitig 的 k-means + 命名，报各簇 top 匹配（种级）。

## Gates

| gate | 内容 |
| --- | --- |
| G1 库 | panel ≥ 40 个基因组（覆盖 ≥ 10 个属） |
| G2 种级 | 命名 top 匹配到**种**（如 Bacteroides fragilis vs Bacteroides uniformis 可区分），不再只有属级标签 |
| G3 正名 | F17 的 8 个 GC 簇被种级命名（E. coli 假阳性不再出现） |

## 诚实边界

- 每「种」仍只取 1 个代表（未到「株」级）；同种多个株的区分不在本步；
- 种级命名的精确性受「单簇含多物种」限制，如实记录；
- `qualification_claimed` 仍只覆盖 P4 包络。
