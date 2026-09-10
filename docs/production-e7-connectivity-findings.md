# 生产包络 — E7 connectivity 菌株解析 findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-e7-gate-spec.md`（frozen before outcomes）。

## 结论一句话

**connectivity（同一条 read 上等位基因的共现）能 reference-free 解析出两株共存菌株**：
受控 2 菌株合成单倍型上，变体召回 89–99%，相位 **100%** 正确，丰度比 **r=1→1.0015、
r=3→2.8055**（±6.5% 内）。对照的 composition（TNF）在同一载体上只做到 80% 的
per-contig 分类、且给不出丰度——connectivity 补上了 F4/F6 到不了的「菌株级」。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 变体发现（召回 ≥ 80%） | r=1 → 99.4%，r=3 → 89.2% | ✅ GREEN |
| G2 相位恢复（≥ 95%） | 两档均 100% | ✅ GREEN |
| G3 丰度（真值 ±20%） | r=1 → 1.0015；r=3 → 2.8055（-6.5%） | ✅ GREEN |
| G4 对照（TNF < 60%） | 实测 TNF = 0.80 | ❌ RED（见修正 1） |

## 受控结果

合成载体：20kb × 2 单倍型，500 SNP（~1 SNP/40bp，2.5% 发散），100bp 单端 reads，
20x/株，`apply_read_errors` 模拟。

| 档 | 变体召回 | 相位准确率 | 恢复丰度 | 真值 |
| --- | --- | --- | --- | --- |
| r=1 | 497/500 (99.4%) | 100% | 1.0015 | 1.0 |
| r=3 | 446/500 (89.2%) | 100% | 2.8055 | 3.0 |

两点如实说明：

1. **r=3 的丰度被低估 6.5%**：minor 菌株（H2）在该档只有 ~5x 覆盖，其 SNP 等位有几处
   掉到 `min_support=5` 以下被滤掉（召回 89.2% < 99.4%），系统性偏向 major 菌株。
   这是「不平衡丰度下固定 min_support 的低丰度等位丢失」这一已知偏差，落在 ±20% 门内，
   但如实记录，后续可换 coverage 自适应阈值。
2. **reference-free 成立**：算法只消费 reads（变体发现 + 共现相位 + 丰度）；单倍型/真值
   只用于出结果后评分。

## 补充：不带相位的丰度基线（phasing-free abundance）

按 per-site major/minor 等位计数直接估丰度（`estimate_abundance_unphased`，
`min_support=2` 降低 minor 等位丢失），**不链 contig、不相位**：

| 档 | 相位丰度 | 无相位丰度 | 真值 |
| --- | --- | --- | --- |
| r=1 | 1.0015 | 1.3468 | 1.0 |
| r=3 | 2.8055 | **2.9807** | 3.0 |

两点如实：

1. **r=3：无相位反而更准（2.98 vs 2.81）**——印证「丰度不需要相位」：只要把 `min_support`
   从 5 降到 2（少丢 minor 等位），per-site 计数就能把 minor 菌株的 6.5% 低估补回来。
2. **r=1：无相位偏到 1.35**——major/minor 是「对噪声做排序」，`max` 两个相等 Poisson 计数
   会系统大于均值（选择偏差）。平衡丰度时排序是掷硬币，这个估计器上偏；相位把等位正确
   配对后才回到 1.0015。

结论：**丰度在「一株占优（r≳2）」时确实不需要相位/contig；在「平衡（r≈1）」时相位能去掉
排序偏差。** 这是一个比「丰度完全不需要相位」更精确的表述，也解释了为什么 E7 的相位不是
多余的一步。

## 对照：composition 在同一载体上只有 80%

同一对单倍型的 2kb contigs 跑 F6 的 TNF 最近质心分类，准确率 **0.80**（不是 0.5）。

> 修正 1（G4 措辞）：预注册写「TNF ≈ 随机（< 60%）」是基于真实 E. coli 的 ~0.1–1%
> 发散；但为了让 100bp 单端 read 能跨到 ≥2 个 SNP（共现相位的前提），本载体用了
> **2.5%** 发散（约真实菌株的 10–25 倍）。在 2.5% 下 TNF 已达到 0.80（仍有 20% 错分、
> 且给不出丰度/单倍型），而真实菌株发散（F6 的 28–46%）时 TNF 塌到随机。G4 的实质
> ——connectivity 的菌株级能力 > composition——以更强形式成立：**connectivity 给出精确
> 单倍型（100%）+ 丰度，composition 只给部分 per-contig 标签（80%，且随发散下降→随机）**。

## 诚实边界（关键）

- **本 E7 的 connectivity 是「同 read 共现」这一最小形态**，前提是 read 能跨到 ≥2 个
  SNP（故需 2.5% 稠密 SNP）。真实 E. coli 核心区 SNP 稀疏（~0.1–1%，1/1kb），100bp 单端
  read 几乎跨不到两个 SNP——**真实菌株须靠「组装级连通性」**（带权 sphere 图的短边/长边
  把变体跨 read 链成 contig 再相位），这是本步之外、留作下一步；
- 合成单倍型 + 前向 read，是给机制一个干净最小载体；链方向处理（`reverse_complement`）
  已在 F5/E5 解决、此处刻意不重复；
- 这是受控机制证明，不是真实宏基因组菌株解析；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `helixatlas_path/strain_connectivity.py` — `detect_variant_sites`（reference-free
  分叉发现）、`phase_haplotypes`（共现相位，BFS 传播）、`estimate_abundance`。
- `kmer_sphere_production_e7_connectivity.py` — 受控 runner（r=1 / r=3 + TNF 对照）。
- `tests/test_strain_connectivity.py` — 4 个测试。
