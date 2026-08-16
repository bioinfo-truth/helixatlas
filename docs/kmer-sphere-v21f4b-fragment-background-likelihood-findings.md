# V21f4b findings: candidate-fair fragment/background likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4b **fails the frozen development exit rule**. It fixes two important
statistical defects—candidate escape and long-path no-target calibration—but does
not improve exact-path recovery. Reserved heldout remained sealed and no threshold
was repaired after outcome inspection.

## Frozen result

The selected operating point was `s8_g0.25_x0.5_l0.0_m0.0`: sequence scale 8,
geometry weight 0.25, missing-geometry penalty 0.5, adjusted log Bayes factor at
least zero, and no additional runner-up margin.

| Endpoint | Result | Frozen gate | Pass |
|---|---:|---:|:---:|
| Candidate-complete positives / genomes | 42 / 6 | >=18 / 6 | yes |
| Correct-link genome-macro exact | 9.4% | >=30% | **no** |
| Broken-link exact | 7.6% | descriptive | — |
| Correct-minus-broken exact | +1.9 pp | >=+5 pp | **no** |
| Gapped correct-link exact | 0% | >=20% | **no** |
| No-target false alternate | **0%** | <=2% | yes |
| Truth ranked first before threshold | 13.7% | descriptive | — |
| Gain over V21f3 9.7% exact | -0.3 pp | >=+10 pp | **no** |
| Wrong-orientation exact | 3.3% | <=correct | yes |
| Candidate-fragment fairness | 100% | required | yes |
| Deterministic | yes | required | yes |
| Peak RSS | 0.362 GiB | <2 GiB | yes |

Context non-regression passed, but only weakly: correct-minus-broken was +5.6
points for donor paths and zero for substitution and tandem repeat. The frozen
joint result fails because exact recovery, practical pairing gain, gapped recovery,
and gain over V21f3 all miss their gates.

## What was successfully fixed

Every candidate now receives the same candidate-independent fragment-set digest
and contribution count. A fragment that does not map to a candidate contributes
an explicit negative geometry outcome and remains represented in the
major/alternate/background mixture. Candidates can no longer evade constraints
by receiving zero evidence.

This changes specificity dramatically. V21f3 reported an alternate in 70.4% of
long no-target cells; V21f4b reports 0/54 at every selected endpoint. The
background state, sphere branch gate, and multiplicity penalty therefore solve a
real null-calibration failure in this development slice.

The 42 candidate-complete positives span all six genomes. Correct links also
retain a small directionally favorable effect over broken links and wrong
orientation. Thus the physical-pair signal is present, but the present candidate
decoder cannot turn it into exact sequence ranking.

## Post-hoc failure attribution

The explicitly diagnostic audit leaves all confirmatory gates unchanged.

| Truth disposition | Cells | Interpretation |
|---|---:|---|
| No factorizable sphere projection | 4 | insufficient observed replicated branch pathlets |
| Truth placed inside major basin | 4 | hard factor assignment treats truth as H0 |
| Truth assigned major factor but outside three-path basin | 6 | truth is excluded from both H0 and H1 |
| Truth compared as alternate, rank 1 | 6 | candidate likelihood succeeds |
| Truth compared as alternate, rank 2–5 | 11 | useful signal, insufficient ranking |
| Truth compared as alternate, rank >5 | 11 | weak or misleading candidate ranking |

Hard factor assignment therefore removes 10/42 truth paths before alternate
comparison. Four more lack a usable projection. Among the remaining 28 cells,
truth ranks first in only six, within the top five in 17, and below fifth in 11.
Threshold changes cannot repair either candidate exclusion or within-factor
misranking.

The gapped boundary is especially clear. Of 24 candidate-complete gapped cells,
four lack projection, seven assign truth to the major side, and only two rank
truth first. Both rank-one gapped truths have negative adjusted evidence at the
frozen operating point, leaving gapped exact recovery at zero.

## Interpretation

The experiment rejects one part of the design: sphere factors should not be used
as a hard major/minor candidate filter. A factor captures local branch structure,
not a globally pure strain identity. This is most damaging when two mates observe
separated branch neighborhoods or when a repeat makes the major and alternate
paths share factor mass.

The current cosine score also collapses ordered pathlet evidence into one scalar
per candidate/fragment. It does not distinguish a coherent run of specific edges
from scattered matches, and it sums fragments independently without rewarding
multiple pairs that support the same ordered transition. Those are precisely the
signals required to resolve the 11 truth-rank-2-to-5 cells.

## Decision

Retain the candidate-fair mixture, explicit background state, multiplicity
penalty, and fragment-set audit. Replace two ranking choices in a separately
frozen V21f4c:

1. use sphere-factor similarity as a **soft candidate prior**, never an exclusion;
2. replace whole-row cosine with ordered specific-edge/pathlet-run evidence;
3. aggregate independent paired fragments by shared ordered transition, with
   diminishing returns and duplicate control;
4. combine separated branch neighborhoods using insert likelihood only after
   their local path votes agree;
5. preserve the 0/54 no-target result as a non-regression gate.

V21g heldout qualification and production use remain blocked.

## Artifacts

- preregistration:
  `docs/kmer-sphere-v21f4b-fragment-background-likelihood-preregistration.md`
- frozen contract:
  `results/kmer_sphere_v21f4b_fragment_background_likelihood_contract.json`
- complete development rows:
  `results/kmer_sphere_v21f4b_fragment_background_likelihood_development.json`
- post-hoc attribution:
  `results/kmer_sphere_v21f4b_fragment_background_likelihood_diagnostic.json`

