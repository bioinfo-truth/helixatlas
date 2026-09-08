# 生产包络 — F2 mock community findings

Status: **revealed development**；`qualification_claimed = false`（仍只覆盖 P4 包络）。

## 1. 材料

- 真实测序样本：`ERR3890111`（ENA，sample_description = "ZymoBIOMICS Microbial Community
  Standard"，WGS 配对端，R1 1.7GB）；
- 参考 panel：8 个 Zymo 细菌基因组（E. coli / P. aeruginosa / S. enterica / B. subtilis /
  S. aureus / L. monocytogenes / L. fermentum / E. faecalis）；
- 方法：strand-aware k-mer 匹配（复用 `occurrence_index.reverse_complement`）→ 每 read
  归到命中最多的参考 → 相对丰度。

## 2. 结果（200k reads reservoir 采样）

| 成员 | 丰度 | 革兰氏 |
| --- | --- | --- |
| Escherichia coli | 31.0% | 阴性 |
| Salmonella enterica | 27.6% | 阴性 |
| Pseudomonas aeruginosa | 18.0% | 阴性 |
| Enterococcus faecalis | 12.8% | 阳性 |
| Staphylococcus aureus | 6.5% | 阳性 |
| Listeria monocytogenes | 1.8% | 阳性 |
| Bacillus subtilis | 1.2% | 阳性 |
| Limosilactobacillus fermentum | 1.1% | 阳性 |
| 未归属 | 21.6% | — |

## 3. 解读

- **8 个成员全部检出**（非零），归属方向正确；
- 丰度**非均等**（1.1%~31%），但方向符合 Zymo D6300 的**已知偏置**：革兰氏阴性菌（易裂解）
  过代表、阳性菌（难裂解）欠代表——理论 12% 是「按 DNA 质量」，测序丰度是「按 read 数」，
  两者本就不同；本次结果与文献报道的 Zymo 观测组成方向一致；
- 未归属 21.6% 高于预期（2 个酵母 ~1%）：主要是**参考 k-mer 采样稀疏**（每参考只采 100k
  个 20-mer）+ 低质量/错误 read。

## 4. 教训（数据发现）

`scientific_name="synthetic metagenome"` 不可靠——第一次下的 `DRR433142` 实为 E. coli 为主
的样本（99.98% E. coli）。必须用 `sample_description` 确认是 Zymo 标准；且 Zymo 的 WGS
（shotgun）run 很少（多数是 16S AMPLICON，不能用），最终确认 `ERR3890111`。

## 5. 下一步（F2 收尾）

1. 提高参考 k-mer 采样密度（100k → 500k/参考），压低未归属；
2. 冻结 F2 gate spec（归属正确性 + 丰度与「基因组大小校正后的 Zymo 观测组成」的对照）；
3. 之后 F3 = 未知组成真实宏基因组样本的完整归属。
