# V23 K≥2 两基因组 mixture 测试 spec（frozen before outcomes）

## 问题

minimum-genome 目标在「genome vs copy」竞争上，能否用**丰度比例连续性**区分：

- **K=2（两个基因组）**：两个基因组按已知比例混合（如 3:1），在共享 locus 的
  分叉处，两条 alternative 序列的 flow 比例 = 基因组丰度比例；
- **K=1 + copy=2（一个基因组两份拷贝）**：两条 alternative 序列的 flow 比例
  **恒等于 1:1**（同一基因组的两个拷贝）。

## 方法

1. 造两个基因组：`genome_A`、`genome_B`，共享一条 ~2kb 骨架，仅在单个位点有一个
   碱基差异（SNV）。
2. 按比例 `r:1` 物化 reads（每条 read 以概率 `r/(r+1)` 取自 A，否则取自 B）。
   - 实验臂 r=3（3:1）；对照臂 r=1（1:1）。
3. 在 SNV 位点两侧，各取一个覆盖该位点的 20-mer（A-allele 与 B-allele），用
   occurrence-count flow 测两者的 read 覆盖数。
4. 判定：`ratio ≈ r` → K=2（两基因组，丰度 r:1）；`ratio ≈ 1`（无论 r）→ K=1+copy。

## 冻结量

- k=20；read=100；insert 210；depth 20（每个基因组的 reads 数按 depth×骨架长/100 折算）；
- 实验臂 r ∈ {1, 3}；每种 8 seeds；
- 判定阈值：|log2(measured ratio) − log2(r)| ≤ 0.5 判 K=2；r=3 臂 measured ratio < 1.5
  判 K=1+copy（对照臂 r=1 两者不可分，仅作 sanity）。

## 诚实边界

- 两个基因组是合成的（同骨架单 SNV），不是真实 metagenome 全基因组差异；
- 只测「丰度比例」这一个判别器；copy-specific flank、flow conservation 等其他
  判别器不在本测试范围；
- `qualification_claimed: false`。
