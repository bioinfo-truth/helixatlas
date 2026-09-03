# V23 K≥2 两基因组 mixture findings

Spec: `docs/v23-k2-mixture-spec.md`（frozen）
Runner: `kmer_sphere_v23_k2_mixture.py`
Result: `results/kmer_sphere_v23_k2_mixture.json`
Status: revealed-development, `qualification_claimed: false`。

## 结果

两个共享骨架、单 SNV 差异的合成基因组，按比例混合 reads，用 occurrence-count flow
测两条 allele 的覆盖比例：

| 臂 | 期望比例 | 测得比例 | 归属 |
| --- | --- | --- | --- |
| r=3 | 3:1 | **3.321** | **K=2**（两基因组，丰度 ~3:1） |
| r=1 | 1:1 | 1.423 | 歧义 / K=1+copy |

## 意义

- **丰度比例判别器有效**：r=3 时测得 ~3.3:1，正确判 K=2——这是「genome vs copy」
  竞争的核心判别器（minimum-hypothesis-inference §93-110 的「abundance ratio
  continuity」）。
- **r=1 是本质歧义**：K=2 在 1:1 时与 K=1+copy=2 在丰度上不可分——诚实记录，不
  假装能区分。

## 诚实边界

- 两个基因组是**合成的**（同骨架单 SNV），不是真实 metagenome 的全基因组差异；
- 只测了「丰度比例」一个判别器；copy-specific flank、flow conservation、多 locus
  丰度连续性等其他判别器未测；
- 这是一个最小验证：证明判别器方向对，但离「full production 的 K≥2 mixture」还差
  真实多基因组材料 + 完整 factor-graph。

## 下一步（上强度的自然延伸）

1. **多 locus 丰度连续性**：多个独立 locus 的丰度比例一致 → 强证据 K=2（单 locus
   可能撞上 K=1+copy 的 1:1 歧义）；
2. **copy-specific flank 判别器**：两个拷贝共享 flank vs 不同 flank；
3. **完整 factor-graph**：把丰度、copy、placement、flank 合成一个联合推断。
