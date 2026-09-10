# 生产包络 — E8 long-edge connectivity findings（revealed development）

Status: **revealed development**（`qualification_claimed: false`，仍只覆盖 P4 包络）。
Prereg: `docs/production-e8-gate-spec.md`（frozen before outcomes）。

## 结论一句话

**长边（paired-end）把可相位距离从单 read 的 ~100bp 延到 insert 的 ~210bp**：受控 2 菌株
（变体间隔 150bp）上，100bp 单端 read 跨不到两个变体（相位失效，`single_end_phasing_trivial
= true`），而 210bp-insert paired fragment 能跨两个变体，`phase_haplotypes_fragments`
**100% 相位正确**、丰度 r=1→1.005、r=3→2.939。这是 E7「同 read 共现」到「长边共现」的自然
延伸，也是 V23 带权 sphere 里**长边（long edge）**原语第一次落地。

## Gate 结果

| gate | 内容 | 结果 |
| --- | --- | --- |
| G1 变体发现（召回 ≥ 80%） | 133/133 = 100% | ✅ GREEN |
| G2 长边相位（≥ 95% + 单端失效） | paired 100%；单端 `trivial = true` | ✅ GREEN |
| G3 丰度（真值 ±20%） | r=1 → 1.005；r=3 → 2.939 | ✅ GREEN |
| G4 硬边界 | 记录于「诚实边界」 | ✅（文档化） |

## 受控结果

载体：20kb × 2 单倍型，133 个 SNP（~1/150bp），paired-end（R1/R2 各 100bp，insert 210bp），
20x/株，`apply_read_errors` + `reverse_complement` 模拟真实 R2 链向。

| 档 | 变体召回 | paired 相位 | 单端相位 | 相位丰度 | 真值 |
| --- | --- | --- | --- | --- | --- |
| r=1 | 100% | 100% | trivial（失效） | 1.005 | 1.0 |
| r=3 | 100% | 100% | trivial（失效） | 2.939 | 3.0 |

复现并印证 E7 的丰度结论：r=1 时无相位基线偏到 1.186（major/minor 排序偏差），相位后回到
1.005；r=3 时无相位基线 ≈ 相位（排序可靠），都是 2.939。

## 对 E7 边界文字的修正（如实记录）

E7 的边界曾写「稀疏变体靠组装级连通性（短边跨 read 链 contig）」。本步推进前自查发现这句
**不准确**，已修正为：

- **短边（1bp 邻接）** 给出变体位点与顺序（结构），**不给出相位**——backbone 是两株共享的
  保守序列，走 backbone 只是「bubble 在一条染色体上、按这个顺序」，不能判定哪个等位跟哪个
  等位同株；
- **长边（paired 跳）** 把同一 fragment 两端连起来，**才提供相位**——相位必须有**一条同分子**
  跨到两个变体；
- **超过 insert 长（~210bp）的变体，短读在信息论上不可全局相位**：组装给的是 consensus（可能
  混两条单倍型），不是单分子链；这是硬边界，不是实现缺口。

## 诚实边界

- 长边把可相位距离从 ~100bp 延到 ~210bp，但**不突破 insert 长度**；真实 E. coli（SNP 间隔
  ~1kb）仍无法全局相位，须长读/连读（linked-read/Hi-C），或满足于「per-site 丰度 + 局部相位
  + 命名（F5）」；
- 合成 2 菌株 + paired-end 是「长边相位」这一级的最小载体，不是真实宏基因组；
- `qualification_claimed` 仍只覆盖 P4 包络。

## 交付物

- `helixatlas_path/strain_connectivity.py` — 新增 `phase_haplotypes_fragments`（长边相位），
  并把相位核心抽取为 `_phase_from_walks`（单端/paired 共用）。
- `kmer_sphere_production_e8_connectivity.py` — paired-end 受控 runner + 单端对照。
- `tests/test_strain_connectivity.py` — 新增 paired-end 相位测试（6 个测试）。
