# V23 第二次盲样（genome-disjoint）findings

Source contract: `results/kmer_sphere_v23_blind2_source_contract.json`（frozen）
Selection audit: `results/kmer_sphere_v23_blind2_selection_audit.json`
Runner: `kmer_sphere_v23_blind2.py`
Result: `results/kmer_sphere_v23_blind2.json`
Amendment: `docs/v22-sphere-flow-occurrence-count-amendment.md`

## Outcome — PASS（6/6 genomes）

| Gate | Result |
| --- | --- |
| G1 最少 genome（全 K=1） | ✅ pass |
| G2 placement 后验 + commit | ✅ pass（0 错误 commit） |
| G3 copy number（回归） | ✅ pass |
| G4 事件分型 | ✅ pass |
| G5 / G6 / G7 | ✅ pass |

## 面板（与第一次盲样及全部历史不相交）

| Accession | Organism | repeat | spacer |
| --- | --- | --- | --- |
| GCF_002355155.1 | Corynebacterium | 216 | 177 |
| GCF_000222485.1 | Cyclobacterium | 151 | 163 |
| GCF_000012365.1 | Burkholderia | 137 | 130 |
| GCF_041953405.1 | Providencia | 142 | **59** |
| GCF_029277305.1 | Guptibacillus | 146 | **91** |
| GCF_027941755.1 | Tenacibaculum | 178 | 303 |

含两个短 spacer 的 stress locus（Providencia 59、Guptibacillus 91），仍全过。

## 意义

这是**不偷看答案的验证**：copy-number 修复（`set()→multiset` 出现计数 +
只数 context 内 + ratio-of-means）在**一个全新的、与暴露 bug 的 panel 不相交的
panel** 上通过全部 gate，而不是在同一个 panel 上重放。

- 第一次盲样失败暴露了 collapsed-graph flow 的三处 bug；
- 修复 + amendment 记录语义修正；
- 第二次盲样在新 panel 上全过 → **修复得到独立验证**。

## 边界（诚实）

- 这是 **mechanism-level** 的 genome-disjoint 验证（G1–G7 在自然 repeat locus 上）；
- `qualification_claimed: false`：还不是 full production qualification——仍需
  （a）真实 metagenome mixture（K≥2 多基因组）端到端、（b）完整 factor-graph、
  （c）更大规模 / 更多 panel 的统计把握；
- 三层里 placement / event / 三层独立 / 资源包络在两次盲样都稳；copy number
  经过修复后也在第二次盲样稳定。
