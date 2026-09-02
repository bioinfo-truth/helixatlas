# V23 最少假设推断引擎 preregistration

Status: **frozen before outcomes**（本文件在跑任何 outcome 前冻结）。
Design: `docs/v23-minimum-hypothesis-inference-design.md`（DRAFT → 本 prereg 冻结）。
Issue: https://github.com/bioinfo-truth/helixatlas/issues/126

## 1. Question and inference boundary

Does a Bayesian minimum-hypothesis inference engine — a factor graph over
`{genome count K, paths, abundance α, integer copy number c, placements}`, with
a hard `K*` sparsity prior, residual-driven greedy search, and a
placement-posterior commit threshold τ — correctly explain the natural
exact-repeat loci as **K=1 genome with internal copy number**, and commit /
abstain on placement by the posterior (no hand-crafted scoring function)?

## 2. Scope — new in V23 vs V22

| V23 new | V22 → V23 |
| --- | --- |
| placement confidence = likelihood posterior (no hand-crafted μ-gradient scoring) | V22 used a binary 11 bp window |
| τ commit/abstain = Bayes factor `top mode / second mode ≥ 20` | V22 had no placement-posterior threshold |
| minimum-genome objective `K*`（genome vs copy-number 竞争） | V22 did not test genome-count attribution |
| comparison arm: Bayes factor vs mass-fraction（非 gate） | — |

Carried over as **regression**（必须继续过，不重新冻结其机制）：copy number via
sphere flow（V22 G5）、event μ-typing（V22 G2/G3/G6）、evidence-ownership
invariants（V22 G7）。

## 3. Frozen design (summary)

- **Objective**（硬稀疏）：
  `K* = min { K : 残差驱动搜索在 K 下无「error/copy 无法解释的连贯残差」}`。
- **后验形式**：
  `P(K, paths, α, c, placements | D) ∝ likelihood · placement factor ·
  flow-copy factor · event-μ factor · P(K)P(paths|K)`。
- **因子图三层**（独立）：placement、flow-copy、event-μ。
- **算法**：残差驱动稀疏贪心（`K=1` → 吸收相容 flow → 有连贯残差先试 error/copy
  模型 → 不可行才 `K←K+1`）。
- **placement 置信度 = 后验**：由 likelihood（k-mer 匹配 + quality）给出，不做手写
  打分；「μ=1 数量 / 暴露长度」仅作 emergent 摘要 / 计算捷径，不是证据源。
- **τ**：commit 当且仅当 `top mode / second mode ≥ 20`；否则 abstain（报等价类/
  区间）。这是 G5 unambiguous-rounding guard 在 placement 上的推广。
- **abstain** 是报告策略，不是推断规则；推断始终产出完整后验/等价类。

## 4. Frozen panel

复用 V21z.2 六 locus（revealed development material，非盲样）：

| Accession | Organism | Locus | Spacer |
| --- | --- | --- | --- |
| GCF_030295935.1 | Thalassotalea | L192 | 468 |
| GCF_000022565.1 | Acidobacterium | L123 | 371 |
| GCF_037482225.1 | [Mycoplasma] | L289 | 366 |
| GCF_947251945.1 | Wolbachia | L143 | 604 |
| GCF_014524565.1 | Croceimicrobium | L128 | 526 |
| GCF_001687625.2 | Planococcus | L131 | 85 |

盲样资格认定留待后续，使用全新 panel；本 pass 不作 qualification claim。

## 5. Frozen data generation

- 受控臂：复用 geometry-faithful materializer（insert 210、PE100 exact Q40、
  jitter 0/5），major-only + 4 受控突变事件，事件位置由 occurrence index 在
  freeze 时定。
- 流臂：tiled reads depth 20（gate）、depth 5/10（abstention 边界）。
- 基因组 attribution 用同一 materializer 的 major path + 重复结构。

## 6. Frozen gates

**G1 — minimum genome.** 全部 6 locus 返回 `K* = 1`，把重复冗余归属为 copy number
（μ=2 或 3），不归属为 K≥2 genome。

**G2 — placement posterior + τ.** 受控臂上，placement 后验在 `top/second ≥ 20` 时
commit，且 top mode 等于 truth；后验平坦（无 mode 以 ≥20 支配第二 mode）时 abstain；
任意 depth/arm **0 次 commit 到错误 mode**。

**G3 — copy number（回归，V22 G5 机制）.** depth 20 对每个 ≥24bp 段恢复
`round(R)==m`；depth 5/10 对会错段的段 abstain；任意 depth 0 次错误 commit
（unambiguous-rounding guard 不变）。

**G4 — event 分型（回归，V22 G2/G3/G6）.** major-only → 0 序列事件；受控事件按 μ
分 case-1/case-3；unique replacement 正向唯一。

**G5 — 三层独立.** placement、flow-copy、event-μ 三个 factor 互不串证据：event
分型不随 flow depth 改变；copy number 不随 placement 的 commit/abstain 改变。

**G6 — 证据所有权不变量（回归，V22 G7）.** 单 read occurrence 单 identity；一个
fragment 的多个 placement 是 OR、权重最多用一次；等价类保留；不可识别 abstain。

**G7 — 资源包络.** placement-network / local space / queue 用结构公式，安全阀
per-arm ≤ 1.0 s、RSS < 2 GiB。

**比较 arm（非 gate）.** option 1（Bayes factor ≥ 20）vs option 2（mass ≥ 0.95）
在 commit/abstain 判定上的一致性矩阵与分歧点。

## 7. Freeze-before-outcome quantities

1. `τ = 20`（placement commit 阈值，Bayes factor，复用 G4）。
2. `p = 0.95`（比较 arm option 2 的质量占比）。
3. 硬 `K*` 稀疏先验；默认主算法 = 残差驱动稀疏贪心。
4. depth 20（flow gate）/ depth 5、10（abstention 边界）。
5. 三层独立（不合成联合 factor graph）。

## 8. Stopping rule and amendment

在跑 outcome 前冻结 panel、索引、事件位置、深度、阈值、gate。跑一次；所有失败
gate 原样公布，不改 panel/分类器/阈值/深度/排除。fixture/audit 缺陷可透明修正，
并在 accepted replay 前记录 amendment。

## 9. Deliverables

- 本 prereg + 设计草案；
- placement-posterior 与 τ commit/abstain 实现；
- minimum-genome（K*=1 + copy number）attribution 实现；
- 三 factor 层的 wiring runner、machine-readable result、targeted + regression tests；
- 比较 arm 报告 + findings。

## 10. Resolved decisions

- τ = Bayes factor `top/second ≥ 20`（owner 确认；比较 arm 同时评估 mass ≥ 0.95）；
- placement 置信度 = 后验，无手写打分（「μ=1 数量/暴露长度」仅 emergent 摘要）；
- 硬 K* 稀疏先验；残差驱动贪心为默认主算法（BP/变分为等价实现）；
- 三层独立；新增术语逐条确认后才进 glossary。
