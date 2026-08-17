# V21f4l v2 implementation amendment

V1 was executed and is retained.  It exposed two implementation omissions relative
to the frozen model, without motivating any parameter or gate change.

1. A paired posterior sufficiently close to one underflowed other path
   probabilities to exactly zero.  The entropy implementation evaluated
   `0 * log(0)` and produced NaN.  V2 sums entropy only over positive probability
   mass, the standard continuous extension.
2. V1 labeled any frontier path with positive pair log-Bayes factor as a no-target
   report.  The preregistration explicitly separates H0/H1 presence from conditional
   path identity.  V2 carries the unchanged V21f4j residual presence decision into
   the frontier result and permits a pair-supported report only after `h1_added`.

The active frontier, pair likelihood, insert models, mixture fractions, cells,
prefixes, seeds, thresholds, gates, and held-out boundary are unchanged.  V1
contract and result hashes are included in the v2 contract.
