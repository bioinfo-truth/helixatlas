# 生产包络 — F21 可信命名 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F20 暴露了两个命名可信度问题：①「top-match」把 multi-owner 的 overlap 歧义压没了（一个 contig
被硬贴成单一物种，即使 support 只高一点点）；② 命名精度无真值标定。F21 做两件事：把命名改成
**overlap 集合 + support 分布**（复用 F5 的 `annotate`，support ≥ 0.95），并用 **Zymo mock**
（F2 已知组成：8 细菌 + 2 酵母）标定真阳性率。

## 材料（frozen）

- 查询对象：F18 缓存的 795 条 unitig（46-genome panel）；
- Zymo mock：`data/ncbi/production_f2_mock/zymo_R1.fastq.gz`（1.7GB）+ 10 个已知成员参考
  （8 细菌 + 2 酵母，F2 已下载）。

## 方法（frozen）

1. **overlap 命名**：对每个簇/unitig，报 `annotate`（support ≥ 0.95）的 overlap 集合 + support
   分布，不再只报单一 top-match；
2. **mock 标定**：把 Zymo mock 组装成 unitig（`int_unitigs`），对 10 个成员参考命名，报
   正确归属 / 未归属 / 错归属 的 unitig 数与比例。

## Gates

| gate | 内容 |
| --- | --- |
| G1 overlap 报告 | 命名输出含「overlap 集合（support≥0.95）」+ support 分布，歧义 contig 报重叠而非硬贴 |
| G2 mock 标定 | Zymo mock 的 unitig 命名给出真阳性率（正确归属到 10 个已知成员的比例），且被如实记录 |
| G3 诚实 | 错归属（matched 到非其来源成员）与未归属被分别记录，不合并 |

## 诚实边界

- Zymo mock 的 10 个成员**就是** panel 本身（闭环标定，衡量的是「命名机制」而非「panel 完整性」）；
  真实宏基因组的 panel 完整性是另一个问题（F20 已记）；
- 酵母（2 个）GC 与细菌不同，属「跨域命名」边界；
- `qualification_claimed` 仍只覆盖 P4 包络。
