# V21c findings: repeat-aware local traversal

Issue: https://github.com/bioinfo-truth/helixatlas/issues/20

V21c passed its narrow development gate.  The selected bounded repeat state moved
exact recovery in the fully observable tandem-repeat slice from 0/18 to 2/18
(11.1%).  Pooled substitution and donor-segment recovery remained 22/36 (61.1%),
and no-target reporting remained 36/54 (66.7%).  Peak RSS was 0.35 GiB.

The selected development configuration uses beam 64, at most six visits per node,
five visits per edge, 40 repeated-edge traversals, 220 total path edges, and a
copy-number deviance weight of 3.0.  Search state records visit multiplicity and an
explicit repeat budget; it no longer rejects every revisit as a cycle.  A normalized
Poisson deviance compares observed repeated-edge counts with candidate copy
multiplicity.  Unit tests cover five-copy recovery, self-loop bounding, acyclic
non-regression, deterministic orientation, and V20R integration.

## Interpretation

This is an expressivity result, not an adequate caller result.  The strict gain proves
that node revisits were one structural cause of V21 repeat failure, but 2/18 remains
far below the eventual 80% complete-observability target.  Equal non-repeat recovery
shows the bounded traversal did not consume performance elsewhere on this screening
slice.  Equal, very high no-target reporting shows that repeat traversal did not fix
the more important error-versus-minor discrimination problem.

Only V21b development genomes were used.  Reserved-heldout caller outcomes remain
sealed.  V21c authorizes the selected repeat state for V21d quality-aware error
modeling; it does not unblock V22 and does not change V19 or V20R.

