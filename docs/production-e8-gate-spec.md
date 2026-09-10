# 生产包络 — E8 long-edge connectivity gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机（含对 E7 边界的一次修正）

E7 的「同 read 共现」相位只能连到 read 长度内的变体；E7 的边界文字曾写「稀疏变体靠
组装级连通性（短边跨 read 链 contig）」。**推进前自查发现这句不准确**：短边（1bp 邻接）
链出的 backbone 是两株共享的保守序列，走 backbone 只给出「bubble 的顺序」，**不给出相位**；
相位必须有一条**同分子**（read / fragment）跨到两个变体。因此：

- 短边（short edge）→ 给变体位点 + 顺序（结构），**不相位**；
- 长边（long edge，paired ~110bp 跳）→ 把同一 fragment 的两端连起来，**才相位**（把可相位
  距离从 ~read 长 100bp 延到 ~insert 长 210bp）；
- 超过 insert 长的变体：短读在**信息论上不可相位**（组装给的是 consensus，不是单分子链），
  这是硬边界，不是实现缺口。

E8 就把「长边相位」这一级做出来，并如实记录这条硬边界。

## 材料（frozen）

- **受控 2 菌株**：两条合成单倍型 H1/H2，长 20kb，变体间隔 ~150bp（约 133 个 SNP），
  GC≈50%，固定 seed；SNP 真值只用于评估。
- reads：**paired-end**，R1/R2 各 100bp、insert 210bp（R2 是 forward 序列的反向互补），
  用 `read_errors.apply_read_errors` 模拟，~20x/株，丰度比 r ∈ {1:1, 1:3}。
- 参考不参与算法。

## 方法（frozen）

1. `detect_variant_sites`（复用 E7）：从 R1 + 正向化后的 R2 建短边分叉，找变体位点。
2. **长边相位** `phase_haplotypes_fragments`：把同一 fragment 的 R1 与正向化 R2 的变体
   walk 并成一条「分子 walk」，再做 2×2 共现 + BFS 相位（复用 E7 的相位核心）。
3. **单端对照** `phase_haplotypes`（E7 原版）：把同样数据当 100bp 单端（拆掉 pairing），
   预期共现边≈0、相位失效。
4. 丰度：`estimate_abundance`（相位）与 `estimate_abundance_unphased`（per-site）。

## Gates

| gate | 内容 |
| --- | --- |
| G1 变体发现 | reference-free 召回 ≥ 80% 的真 SNP 位点 |
| G2 长边相位 | paired-end 相位 ≥ 95%；且单端对照在**同一数据**上共现边≈0（相位失效） |
| G3 丰度 | 相位丰度 r=1、r=3 都在真值 ±20% 内 |
| G4 硬边界 | 明确记录：变体间隔 > insert 长（210bp）时，短读无法相位（组装只给 consensus） |

## 诚实边界

- 合成 2 菌株 + paired-end 是「长边相位」这一级的最小载体，不是真实宏基因组；
- 长边把可相位距离从 ~100bp 延到 ~210bp，但**不突破 insert 长度**；真实 E. coli（SNP
  间隔 ~1kb）仍无法全局相位，须长读/连读（linked-read/Hi-C）或满足于「per-site 丰度 +
  局部相位 + 命名」；
- `qualification_claimed` 仍只覆盖 P4 包络。
