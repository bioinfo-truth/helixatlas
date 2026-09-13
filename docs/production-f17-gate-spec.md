# 生产包络 — F17 真实宏基因组 contig 级 composition gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F14 的端到端 pipeline 卡在「30k 采样 form 不出 ≥500bp unitig」。F15/F16 已解决：int 键 +
k=25 甜点，300k reads 能产出数百条 ≥500bp unitig。F17 就把 composition 这一半真正跑起来，
完成 F14 没能做到的那步。

## 材料（frozen）

- `ERR16080110` R1，reservoir 采样 **300k reads**（与 F15/F16 同 seed）；
- 命名 panel：4 基因组（3 E. coli + Segatella，multi-owner `ReferenceSphere`）。

## 方法（frozen）

1. `int_unitigs(k=25, min_support=2)` + `dedup_unitigs`，过滤 ≥500bp；
2. 对每条 unitig 算 `tetranucleotide_frequency`，k-means K=8；
3. 报：非平凡簇数、各簇 GC 均值、各簇 unitig 数（丰度）；
4. 轻量命名：各簇匹配 4-genome panel，报 top 匹配（E. coli / unknown）。

## Gates

| gate | 内容 |
| --- | --- |
| G1 端到端 | 得到 ≥1 个非平凡 unitig 簇（≥2 条 unitig） |
| G2 结构 | 簇间 GC 有实质差异（GC 跨度 ≥ 0.05，即存在 ≥2 个不同组成簇） |
| G3 命名 | 如实报出 E. coli 簇（panel 唯一肠道相关）；非 E. coli 簇报 unknown |

## 诚实边界

- 单端（仅 R1），无 paired 长边；
- 4-genome panel 缺肠道物种 → 大部分簇 unattributed（panel 缺口，非算法）；
- 300k 仍非全量 2.55M，是「物种级结构存在性」的诚实断言，非定量物种画像；
- `qualification_claimed` 仍只覆盖 P4 包络。
