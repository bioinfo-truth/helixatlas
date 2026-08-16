# V21f4e findings: common flanks and conditional linkage LLR

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

V21f4e is a highly informative frozen failure. It raises correct-link exact from
21.3% to 36.6%, gapped exact from 4.2% to 12.5%, and retains 0/54 no-target calls.
The conditional linkage statistic finally separates correct from broken links,
but total exact pairing gain is +2.4 points, below the frozen +5-point gate.
Heldout remained sealed.

## Frozen result

The selected point was `f0_l0.0_l0.0_m0.0`: separated marginal mate alignment
weight 2, no appended flank, no additive conditional-LLR weight, log Bayes
threshold zero and margin zero.

| Endpoint | Result | Gate | Pass |
|---|---:|---:|:---:|
| V21f4d process control | 21.3%, 0/54 null | reproduce | yes |
| Correct exact | **36.6%** | >=25% | yes |
| Gain over V21f4d | **+15.2 pp** | >=+5 pp | yes |
| Broken exact | 34.2% | descriptive | — |
| Pairing gain | **+2.4 pp** | >=+5 pp | **no** |
| Gapped correct exact | **12.5%** | >=10% | yes |
| Gapped pairing delta | −4.2 pp | >=0 | **no** |
| Conditional LLR gain | **+0.168** | >=+0.05 | yes |
| No-target false alternate | **0/54** | <=2% | yes |
| Candidate fairness / deterministic | yes / yes | required | yes |
| Peak RSS | 0.346 GiB | <2 GiB | yes |

The 120-base common-flank arm reconstructed a genome-macro mean 188.8 total flank
bases. At the frozen log-Bayes-4 endpoint it reached 35.6% correct exact, 16.7%
gapped exact, and +4.76 points correct-minus-broken—just below the +5-point gate.
This near miss is retained without changing the selection order or threshold.

## Interpretation

Separating marginal mate alignment from linkage is a major improvement. Marginal
quality-aware placement alone outperforms V21f4d's mixed total-joint score, while
the conditional statistic is less negative for correct than broken links. Thus
physical linkage is now observable in the intended direction.

The frozen additive conditional weight 2 does not improve exact recovery: with
120-base flanks it keeps correct exact at 35.6% but raises broken exact from 30.9%
to 33.2%. The LLR is therefore useful as a mechanism/control statistic, but its
absolute per-fragment value is not yet calibrated as a candidate-ranking term.
It should next be expressed as a candidate-relative linkage contrast or used as a
gate on otherwise strong marginal-alignment candidates.

Common flanks solve part of the truncation problem. They increase strict-endpoint
gapped exact from 12.5% to 16.7% and pairing gain from +2.4 to +4.76 points. The
mean extension is below the requested 240 bases because observed depth-leading
walks stop at unsupported or repeated edges, which is the correct fail-closed
behavior.

## Decision

Retain marginal quality-aware placement, fixed common flanks, conditional linkage
diagnostics, candidate fairness and null calibration. Next test a candidate-relative
linkage delta—candidate LLR minus the leave-one-out major-basin LLR—with a minimum
linkage gate, rather than adding raw LLR to every fragment. Preserve the strict
flank arm as the primary configuration and keep broken links as the mechanism
control. V21g and production remain blocked.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4e-flank-conditional-linkage-preregistration.md`
- contract: `results/kmer_sphere_v21f4e_flank_conditional_linkage_contract.json`
- development rows: `results/kmer_sphere_v21f4e_flank_conditional_linkage_development.json`
