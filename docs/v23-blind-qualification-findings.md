# V23 盲样资格认定 findings（首次 genome-disjoint）

Source contract: `results/kmer_sphere_v23_blind_source_contract.json`（frozen）
Selection audit: `results/kmer_sphere_v23_blind_selection_audit.json`
Runner: `kmer_sphere_v23_blind.py`
Result: `results/kmer_sphere_v23_blind.json`
Prereg: `docs/v23-blind-qualification-preregistration.md`

## Outcome — FAIL（2/6 genomes）

| Gate | Result |
| --- | --- |
| G1 最少 genome（全 K=1） | **FAIL** — Methylomonas、Bartonella 返回 K=2 |
| G2 placement 后验 + commit | pass（0 错误 commit，12 决策全对） |
| G3 copy number（回归） | **FAIL** — 2 个 genome 有「commit 到错误 copy number」的段 |
| G4 事件分型 | pass |
| G5 / G6 / G7 | pass |

## 失败细节

**GCF_050154735.1（Methylomonas）** — repeat 134、spacer 793，但 locus 内部有
**多重子重复**（segment multiplicity 达 2/3/4/5，段长 25–71bp，不是干净的 tandem
repeat）。一个 `m=3` 的 25bp 段 flow ratio = **4.067**（比 3 高 35%），被
unambiguous-rounding guard commit 到 **4**（错）。

**GCF_009936175.1（Bartonella）** — 一个 `m=2` 的 31bp 段 flow ratio = **1.296**
（比 2 低 35%），commit 到 **1**（错）。这是「两个 occurrence 距离 < read length，
一条 read 同时覆盖两份、`set()` 去重后少算」的紧邻重复效应。

## 根因（诚实诊断）

sphere-flow copy number + unambiguous-rounding guard 是在 V21z.2 的**干净 tandem
repeat（μ≤3、拷贝间距大）**上校准的。盲样暴露它不稳健于：

1. **高 multiplicity 复杂重复**（Methylomonas μ 到 5，且 repeat 内部有子重复结构，
   段被切成 25–71bp 的碎段）；
2. **紧邻重复**（Bartonella 的 31bp motif 两个 occurrence 距离 < read length）。

两种情况下 flow ratio 都有**系统性偏差**，而 guard 用的 `standard deviation` 是
**跨 seed 的波动**——它不捕捉系统性偏差（所有 seed 都被同一个几何/重复结构偏掉），
所以 guard 把「系统偏错的 R」当成「unambiguous」，commit 到错误的整数。

这正是 V22 已标记但未在 V21z.2 上触发的边界：**「occurrence distance < read length
系统性偏时也弃权」这条 glossary 边界，guard 当前并没有真正实现**——它只靠跨 seed
std，而跨 seed std 对系统性偏置是盲的。

## 结论与下一步

- 这是**真盲样失败**，按 prereg 原样公布，不改 panel / 阈值 / 深度 / 排除。
- G2/G4/G5/G6/G7 通过，说明 **placement、事件分型、三层独立、资源包络**在盲样上
  是稳的；唯一崩的是 **copy number 的 flow→整数 这一步**。
- 下一步修 copy number：要么让 guard 对「跨 seed std 之外的系统性偏置」敏感（例如
  用 occurrence distance 与 read length 的关系显式弃权，或改用更稳健的 copy-number
  估计），要么把高 multiplicity / 紧邻重复明确声明为 data-limited。修好后再跑第二次
  genome-disjoint 盲样（换新 panel）。
