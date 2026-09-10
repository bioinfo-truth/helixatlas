# 生产包络 — F4 reference-free 菌株解析 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 材料（frozen）

- 样本：`ERR16080110`（feces metagenome，partial R1，已下载）；
- reference-free：仅用 reads 的 k-mer coverage 分布，不用任何参考 panel；
- 注释：200 基因组散装 panel（与 F3 同），每 coverage bin 采样 500 个 k-mer 匹配。

## 方法（frozen）

1. reservoir 采样 200k reads；
2. strand-aware k-mer coverage Counter（每个不同 k-mer 的出现次数）；
3. 按 log2(coverage) 分 bin → 候选菌株（coverage tier）；
4. 每 bin 采样 k-mer，匹配 panel → 注释率 + 注释质量。

## Gates

| gate | 内容 |
| --- | --- |
| G1 解析出多菌株 | 候选菌株数 > 1（coverage 分布非单一） |
| G2 参考自由丰度 | 每个 coverage bin 有非零 k-mer（丰度画像非空） |
| G3 注释率报告 | 注释率（有明确参考匹配的 bin 占比）被如实记录 |
| G4 注释质量报告 | 每 bin 的 top 参考匹配分率被如实记录 |

## 诚实边界

- coverage-based binning 是**最简的 reference-free 丰度估计**，不是完整菌株解析（后者需
  composition + connectivity）；本步只证明「不用参考也能分 coverage tier」；
- 注释质量低是预期（panel 非肠道库，F3 已证 84% 未归属）；
- `qualification_claimed` 仍只覆盖 P4 包络。
