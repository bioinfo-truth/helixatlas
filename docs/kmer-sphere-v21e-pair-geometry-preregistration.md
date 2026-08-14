# V21e preregistration: paired-fragment path compatibility

Issue: https://github.com/bioinfo-truth/helixatlas/issues/22

Contract: `results/kmer_sphere_v21e_pair_geometry_contract.json`

## Question

Does true mate association provide path information beyond the V21d quality model
when pairing is represented as orientation and fragment-length compatibility rather
than a generic fragment bonus?

Only the V21b development genomes and frozen V21c/V21d screening slice are used.
The V21d selected configuration is the control.  For every cell, correct and broken
arms contain identical R1 and R2 read multisets; the broken arm rotates complete R2
sequence/quality records while retaining R1.  Observability is evaluation-only.

For each candidate, exact k-mer positions estimate the path-coordinate offset of R1
and reverse-complemented R2.  Their offset difference plus read length estimates the
physical fragment length.  A pair is informative only when at least one mate covers
a candidate-specific edge and both mates have at least three consistent positioning
k-mers.  FR order and distance within a frozen z-score define compatibility.  Missing
central bases are never inferred from pairing.

The development grid crosses geometry weight, minimum compatible pairs, and maximum
insert z-score.  Selection maximizes correct-minus-broken exact recovery among fully
observable positives, then correct-arm exact recovery, then specificity and parameter
strictness.

## Exit rule

Correct pairing must produce a strictly positive exact-recovery gain over broken
links, correct-arm exact recovery must not fall below the V21d control, no-target
false alternates must remain at most 2%, and peak RSS must remain below 2 GiB.
Passing licenses pair geometry for joint-likelihood development only; it does not
open heldout, promote a caller, or claim sequence across an unobserved insert gap.

