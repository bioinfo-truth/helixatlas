# 生产包络扩展 — E3 真实 reads findings

Status: **revealed development**；`qualification_claimed = false`（仍只覆盖 P4 包络）。

## 1. 交付

alignment-free 的 read 计数机制在**真实测序 reads** 上验证通过：
- 真实 paired-end FASTQ（ENA `SRR15171190`，Segatella copri DSM 18205，R1 269MB / 4.17M reads）；
- 真实 Phred 质量 + 真实错误 + 真实 insert size。

## 2. Amendment 1（材料修正）

第一次误把 `GCF_025151535.1` 的 BioSample 写成 `SAMN19845250`（实为 SARS-CoV-2），
下载了 `SRR14935755`。修正为正确 run `SRR15171190`；误下的 SARS-CoV-2 reads 保留为
**第二个阴性对照**。

## 3. 结果（G1–G4 全过）

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 阳性 | Segatella 唯一 k-mer 在自身真实 reads 命中 | **7228 reads**（100 个 k-mer）✓ |
| G2 阴性 | Leptotrichia k-mer 在 Segatella reads 命中 | **0** ✓ |
| G3 跨门阴性 | Segatella k-mer 在 SARS-CoV-2 reads 命中 | **0** ✓ |
| G4 质量可变 | 真实 Phred 非恒定 | min 2 / max 37 ✓ |

## 4. 真实发现

1. **真实 reads 的质量是分箱的**：`SRR15171190` 的质量只有 4 个离散值（Phred 2 / 11 /
   25 / 37，均值 36.2）——这是 Illumina 数据常见的 quality binning，不是连续 Phred。
   E2 模拟的「连续可变质量」在真实数据里是「分箱可变质量」，G4 门槛据此从
   `>5 distinct` 放宽为 `min < max`。
2. **命中率合理**：100 个唯一 k-mer 命中 7228 reads（≈72/k-mer），在 ~126× 覆盖下与
   预期同量级；误差来自真实 reads 的错误 + 变长（~119bp）+ 质量尾巴，不是退化/爆炸。

## 5. 结论

管线在真实 reads 上「看见」目标基因组（阳性），且对跨门/跨界基因组零误报（两个阴性）。
alignment-free 的物种特异 k-mer 计数在真实数据上成立。

## 6. 包络扩展进度

E1 K=3 ✅ → E2 indel+可变 Phred ✅ → E3 真实 reads ✅ → E4 菌株级（最后一块，近缘基因组 K 歧义）。
