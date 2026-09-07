# 生产包络扩展 — E5 真实多菌株 mixture preregistration

Status: **frozen before outcomes**。
结合 E3（真实 reads）+ E4（菌株级）：真实双菌株 reads 按已知比例混合，管线恢复 K + 丰度比。

## 1. 目标

两株近缘 E. coli 的**真实 reads** 按已知比例 r 混合，菌株特异 SNP k-mer 计数 + Binomial
factor graph 恢复 K=2 + 丰度比（真实 reads、真实错误、真实质量）。

## 2. 材料（frozen）

- 菌株 A：Escherichia coli **K-12 MG1655**（GCF_000005845.2），真实 reads = ENA
  `SRR13921545`（R1，下载前 ~60MB partial）；
- 菌株 B：Escherichia coli **O157:H7 EDL933**（GCF_000732965.1），真实 reads = ENA
  `SRR1509643`（R1，下载前 ~60MB partial）；
- 两株同种 E. coli（近缘；共享 k-mer 率入 G1）。

## 3. 方法（frozen）

1. 验证两株近缘（共享 k-mer 率 > 0.5）；
2. 取菌株特异 SNP k-mer（A-specific 在 A 不在 B、B-specific 在 B 不在 A）；
3. 解析两个 partial FASTQ（容忍 gzip 截断），按比例 r ∈ {1, 3} 混合采样（A 概率 r/(r+1)）；
4. read 计数（A-specific / B-specific）+ Binomial factor graph（`decide_K2`）。

## 4. Frozen gates

| gate | 内容 |
| --- | --- |
| G1 近缘 | 共享 k-mer 率 > 0.5 |
| G2 真实 reads 有信号 | 两菌株各自真实 reads 命中自身特异 k-mer > 0 |
| G3 r=3 | commit K=2（k2 mass ≥ 0.95）且 top r=3 |
| G4 r=1 | abstain（k2 mass < 0.95） |
| G5 交叉零误报 | A 特异 k-mer 在 B reads 命中 = 0（反之亦然） |

## 5. Stopping rule

冻结菌株 / run / 混合比例 / 阈值后才跑；跑一次；失败 gate 原样公布；缺陷透明修正记 amendment。

## 6. 诚实边界

- `qualification_claimed` 仍只覆盖 P4 包络；E5 是揭示开发；
- 用 partial（前 60MB）reads，非完整 run；比例混合是采样（非真实生物混合）；
- 这是「真实 reads + 真实菌株」的机制级闭环，不是新的生产资格。
