# 生产包络扩展 — E4 菌株级 mixture preregistration

Status: **frozen before outcomes**。

## 1. 目标

最后一环：**菌株级 mixture**——两个近缘菌株共享大量 k-mer，K 不再由「谁有非零 read」直接
决定，而要靠**菌株特异 SNP k-mer 的丰度比**区分 K=1 vs K=2。这是整条 V23「最小基因组」
线的硬核场景。

## 2. 材料（frozen）

- 菌株 A：`GCF_000005845.2`（**Escherichia coli K-12 MG1655**，完整，已在 data/，4.64MB）；
- 菌株 B：`GCF_000801165.1`（**Escherichia coli RM9387**，完整，下载，4.83MB）；
- 两株同种 E. coli，共享 k-mer 率 74.2%（近缘、含菌株特异 SNP + accessory 差异）。

> 初稿的 Segatella copri 菌株对（Indica）因 Indica 是不完整 draft（442KB）几乎无共享，
> 弃用；改用 E. coli 完整菌株对（本 material 改动发生在出结果前）。

## 3. 方法（frozen）

1. 验证两株共享多数 k-mer（共享率 > 0.5，确认「近缘」）；
2. 取菌株特异 SNP k-mer：A-specific（在 A 不在 B）、B-specific（在 B 不在 A）；
3. 按比例 r ∈ {1, 3} 物化 reads（Q40 替换 1e-4，read 100 / depth 20，每株各取 100kbp 窗口）；
4. read 计数 + Binomial factor graph（`decide_K2`）：A-specific vs B-specific 的 read 计数比。

## 4. Frozen gates

| gate | 内容 |
| --- | --- |
| G1 近缘 | 两株共享 k-mer 率 > 0.5 |
| G2 特异探针 | A-specific 与 B-specific 各非空 |
| G3 r=3 | commit K=2（k2 mass ≥ 0.95）且 top r=3 |
| G4 r=1 | abstain（k2 mass < 0.95） |

## 5. Stopping rule

冻结菌株 / 臂 / 阈值后才跑；跑一次；失败 gate 原样公布；缺陷透明修正记 amendment。

## 6. 诚实边界

- `qualification_claimed` 仍只覆盖 P4 包络；E4 是揭示开发；
- reads 是**模拟的**（从真实菌株基因组物化，可控比例）——真实菌株 reads 的双菌株混合
  是更后面的工作；E4 验证的是「菌株特异 SNP k-mer 的丰度比判别」机制。
