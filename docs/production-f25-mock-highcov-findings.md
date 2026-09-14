# 生产包络 — F25 高覆盖 mock 组装 + 命名 TPR 校准 findings（revealed development）

关联 gate spec：`production-f25-gate-spec.md`（frozen before outcomes）。

## 结论速览

**三个 gate 全部通过。** 把 Zymo mock 从 300k 提到 1M reads 重新组装，伪影率从 F22 的
**87.3% 降到 10.2%**（5863 条 unitig，全 10 个成员都检出，含 2 个酵母）；在可命名 unitig
上 **clean-pin 率 99.89%、误归属 0**。F22 的「17.5% pinned」彻底被证实是低覆盖伪影分母
问题，而非 naming 缺陷。

## 数字

| 指标 | F22（300k） | F25（1M） |
| --- | --- | --- |
| unitig（≥500bp） | 63 | **5863** |
| 伪影率（matched<10） | 87.3% | **10.2%** |
| 检出成员 | 4 | **10 / 10** |
| 可命名 unitig | 8 | 5263 |
| clean-pin 率 | 1.0（但 n=8） | **0.9989（n=5263）** |
| 误归属 | 0 | 0 |
| 峰值 RSS | — | 5.9 GB |
| 组装耗时 | ~6 min | 108 min |

### per-reference 原始重叠（哪 10 个成员真的组装出来了）

| 成员 | unitig 数 |
| --- | --- |
| Salmonella_enterica | 2919 |
| Escherichia_coli | 2840 |
| Enterococcus_faecalis | 840 |
| Pseudomonas_aeruginosa | 168 |
| Staphylococcus_aureus | 38 |
| Listeria_monocytogenes | 32 |
| Bacillus_subtilis | 24 |
| Saccharomyces_cerevisiae | 17 |
| Cryptococcus_neoformans | 13 |
| Limosilactobacillus_fermentum | 10 |

## 关键发现

1. **覆盖度是伪影的根因（再证 F22 自查）**：1M reads 下伪影率 87%→10%，检出成员 4→10。
2. **naming 可信**：5263 条可命名 unitig 里 5257 条 100% 命中单一真源、正确 pin；6 条
   （0.11%）matched≥10 但 support<0.95 → 诚实报 unattributed；**0 误归属**（结构性保证：
   pin 要求 support≥0.95，而 mock 成员是不同种、共享 <20% k-mer，跨种 pin 在结构上不可能）。
3. **这个「Zymo-style」合成 mock 高度偏斜**：E.coli + Salmonella 占 unitig 的 98%
   （2840+2919 / 5863），远超「均等 12.5%」假设；稀有成员（Lactobacillus/Cryptococcus 等）
   在 1M reads 才首次组装出来、各自只有 ~10–17 条 unitig。F2 的 single-best-match 丰度
   （E.coli 30%/Salmonella 28%）方向正确，但真实偏斜比它更极端。
4. **效率提示**：1M reads 组装 108min，比 300k（~6min）的 3.3× 慢 ~18×，说明当前
   `int_unitigs` 在图规模上有超线性成分（`sorted(succ[u])` / `pred` 构建），是大规模组装的
   下一个优化点（不在本 gate 内）。

## Gates

| gate | 结果 |
| --- | --- |
| G1 检出 ≥5 | **PASS**：10/10 成员检出 |
| G2 TPR ≥0.9 且误归属 0 | **PASS**：0.9989，误归属 0 |
| G3 伪影 <87.3% | **PASS**：10.2% |

## 诚实边界

- `qualification_claimed` 仍只覆盖 P4 双基因组包络。
- 本 mock 是合成且高度偏斜的，F25 校准的是「机制正确性 + 覆盖度对伪影的影响」，不是
  「真实宏基因组的物种均衡性」。
- clean-pin 率的「误归属=0」是结构性保证（support≥0.95 + 不同种共享<20%），不是逐 unitig
  的外部真值核对。
