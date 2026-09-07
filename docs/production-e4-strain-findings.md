# 生产包络扩展 — E4 菌株级 mixture findings

Status: **revealed development**；`qualification_claimed = false`（仍只覆盖 P4 包络）。

## 1. 交付

最后一环：**菌株级 mixture**。两株近缘 E. coli 共享 75% k-mer，K 不再由「谁有非零 read」
决定，而靠**菌株特异 SNP k-mer 的丰度比**区分 K=1 vs K=2。

## 2. 材料

- 菌株 A：Escherichia coli **K-12 MG1655**（GCF_000005845.2，4.64MB，完整）；
- 菌株 B：Escherichia coli **RM9387**（GCF_000801165.1，4.83MB，完整）；
- 共享 k-mer 率 75.45%（近缘，非相同）。

> 初稿的 Segatella copri 菌株对弃用（Indica 是不完整 draft 442KB，几乎无共享）。

## 3. 结果（8 seeds，G1–G4 全过）

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 近缘 | 共享 k-mer 率 75.45% > 0.5 | ✓ |
| G2 特异探针 | K-12 特异 500 + RM9387 特异 500 | ✓ |
| G3 r=3 | commit K=2，top r=3，k2 mass 1.0 | ✓ |
| G4 r=1 | abstain，k2 mass 0.0 | ✓ |

r=3 臂：A 特异命中 ~3229 / B 特异 ~1040（ratio≈3.1）→ commit K=2；
r=1 臂：~2192 / ~2092（ratio≈1.05）→ abstain。

## 4. 结论

即便两基因组共享 3/4 的 k-mer，菌株特异 SNP k-mer 的丰度比仍给出干净的 K≥2 判别——
这是整条 V23「最小基因组」线的硬核场景（genome vs copy vs strain 竞争里最难的一环）。

## 5. 包络扩展完成度

**E1 K=3 ✅ → E2 indel+可变 Phred ✅ → E3 真实 reads ✅ → E4 菌株级 ✅**，四环全齐。

生产资格 track（P1–P4）+ 包络扩展（E1–E4）到此完整闭环。
