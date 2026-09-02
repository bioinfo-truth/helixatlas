# V23 minimum-hypothesis inference — commit-threshold amendment (Plan A)

Amends: `docs/v23-minimum-hypothesis-inference-preregistration.md`（frozen；本文件
是权威映射，不改原文件）。

## What is amended

The frozen prereg froze the placement commit threshold as **Bayes factor
`top mode / second mode ≥ 20`**.  Plan A (owner-confirmed) replaces it with a
single, unambiguous quantity across the whole project:

> **posterior probability mass ≥ 0.95**（top mode 占后验 ≥ 95%）。

Bayes factor 与 log-likelihood ratio 退为**信息项**（仍报告，但不作为 commit 判据）。

## Phrase-by-phrase mapping

| prereg phrase | Plan A reading |
| --- | --- |
| G2 «placement posterior + τ … `top/second ≥ 20` 时 commit» | commit iff top placement posterior probability mass ≥ 0.95 |
| §3 «τ：commit 当且仅当 `top mode / second mode ≥ 20`» | commit iff top mode posterior probability mass ≥ 0.95 |
| §7 item 1 «τ = 20（Bayes factor，复用 G4）» | posterior probability mass ≥ 0.95 |
| §7 item 2 «p = 0.95（比较 arm option 2）» | this is now the commit rule itself, not a comparison arm |
| 比较 arm «option 1 vs option 2» | downgraded to informational: Bayes factor ≥ 20 is reported, not a gate |

## Cross-project unification (also affects V22 G4/G5 readings)

- **G4 junction**：`log-likelihood ratio (copy2_rel−100)²/200 ≥ 20` 重新读作
  `posterior probability mass ≥ 0.95`（对应 log-likelihood ratio ≥ ln 19 ≈ 2.94）。
  实测 233–2790 仍远超，任何结果不变。
- **G5 copy number**：`unambiguous rounding（2× standard deviation）` 近似等价于
  `Gaussian posterior probability mass ≥ 0.95`。

## Correction to the earlier targeted-tests finding

The targeted tests (Test A) previously reported a "coordinate-level divergence
between Bayes factor and mass at Q∈[14,16]".  That was an artifact of a wrong
1-base-shift model: a full 100 bp read shifted by 1 bp misaligns **all 100**
bases (not one), so there is no read-level 1-base-shift ambiguity — that concept
is k-mer-level, not read-level.  The only real placement ambiguity is the
**copy level**, where Bayes factor and posterior probability mass are equivalent.
Empirically, the noisy materialization confirms: copy-level commit
(posterior probability mass ≥ 0.95) iff `flank exposure × Phred quality ≥ ~13`.
