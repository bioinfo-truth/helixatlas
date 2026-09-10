# 生产包络 — E7 connectivity 菌株解析 gate spec（frozen before outcomes）

Status: **frozen before outcomes**。

## 动机

F4（coverage）与 F6（composition）都只到「物种」为止：F4 在真实宏基因组上 64.5%
singleton、无 strain 峰；F6 在受控 2kb contigs 上把三株 E. coli 分到 28–46%（≈ 随机）。
缺的是 **connectivity**——变体等位基因在**同一条分子**（read / fragment）上如何共现。
两株菌共享 ~99% 的序列，差别是散布的 SNP；单个 SNP 分不出菌株，但「SNP A 的哪个等位
与 SNP B 的哪个等位同现」能连出两条单倍型。E7 就证明这一点，且**全程 reference-free**
（算法只看 reads，参考只用于出结果后对答案）。

## 材料（frozen）

- **受控 2 菌株**：两条合成单倍型 H1/H2，长 20kb，差 M=500 个 SNP（~1 SNP/40bp），
  GC≈50%，其余相同；SNP 位置与等位由固定 seed 生成，作为**只用于评估**的真值。
- reads：100bp 单端，用 `read_errors.apply_read_errors` 模拟，覆盖 ~20x/株，
  丰度比 r ∈ {1:1, 1:3}（两档，seed 固定）。
- 参考基因组**不参与算法**，仅在算完后对照真值。

## 方法（frozen）

1. **reference-free 变体发现**：从混合 reads 建 k-mer 短边图（1bp 邻接，复用
   `occurrence_index.reverse_complement` 正向化）；「分叉」（一个 k-mer 有两个后继
   k-mer，且两支都有 ≥5 reads 支持）判为变体位点，过滤测序误差造成的单支噪声。
2. **connectivity 相位**：对每条 read，记录它跨过的每个变体位点的等位；对相邻变位点
   统计 2×2 等位共现；按共现对角（同现=同单倍型）把 M 个位点相位成 K=2 条单倍型。
3. **丰度**：用两条单倍型各自等位的覆盖加权估计丰度比。
4. **对照**：对同一对单倍型的 2kb contigs 跑 F6 的 TNF（`composition` 原语），记录其
   per-contig 分类准确率（预期 ≈ 随机）。

## Gates

| gate | 内容 |
| --- | --- |
| G1 变体发现 | reference-free 从 reads 检出 ≥ 400 / 500 个真 SNP 位点（召回 ≥ 80%），且每个检出的位点两支都有 reads 支持 |
| G2 相位恢复 | 相位出的 2 条单倍型在**检出位点**上与真值 ≥ 95% 一致（等位分配正确率） |
| G3 丰度 | 恢复的丰度比在两档都落在真值 ±20% 内（r=1 → [0.8,1.2]，r=3 → [2.4,3.6]） |
| G4 对照 | 同一对菌株的 TNF 分类准确率 ≈ 随机（< 60%），而 connectivity 相位 ≥ 95%——connectivity 补上 composition 的菌株级缺口 |

## 诚实边界

- 合成单倍型（SNP 密度 ~1/40bp）是为**给 connectivity 机制一个干净的最小载体**；真实
  E. coli 核心区 SNP 稀疏（~1/1kb），须靠整图/组装级连通性，留作后续；
- 本步是受控机制证明，不是真实宏基因组菌株解析；
- 相位用共现对角，是对 2 菌株 + 低误差的干净设定；真实误差下的 cross 相位会在后续补；
- `qualification_claimed` 仍只覆盖 P4 包络。
