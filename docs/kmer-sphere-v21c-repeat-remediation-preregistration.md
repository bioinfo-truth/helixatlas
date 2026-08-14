# V21c preregistration: repeat-aware local traversal

Issue: https://github.com/bioinfo-truth/helixatlas/issues/20

Contract: `results/kmer_sphere_v21c_repeat_remediation_contract.json`

## Question

Can a bounded repeat-aware graph state recover a true local path that revisits
k-mer nodes, without regressing acyclic paths or admitting cyclic decoys?  V21c
changes candidate traversal and copy-number ranking only.  It does not add a
quality model, paired-fragment geometry, or final call calibration.

## Authorized development slice

Only the six V21b development genomes are opened.  The six `reserved_heldout`
genomes remain sealed.  The screening slice fixes alternate depth at 4x, major
depth at 10x, error probability at 0.002, physical insert mean at 220 bp, and
uses all three frozen technical seeds.  Two-strain and no-target samples and all
three contexts remain included.  Exact recovery is evaluated conditionally on
all truth edges being present in the reads; observability is never supplied to
the solver.

The old simple-path configuration is the locked control.  Repeat-aware
candidates cross beam width, repeat-edge budget, and copy-deviance weight.  Node
and edge visits, maximum spelled length, deterministic ordering, and resource
limits remain explicit.  Selection first maximizes tandem-repeat exact recovery,
then non-repeat exact recovery, then minimizes no-target reports and runtime.

## Exit rule

The selected repeat-aware configuration must strictly improve exact recovery in
the fully observable tandem-repeat stratum, must not reduce pooled substitution
and donor-segment exact recovery, must not increase no-target false alternates,
and must remain within the frozen time/RSS budget.  Failure records the boundary
and leaves the simple traversal in place.  Passing V21c licenses integration into
later remediation development only; it does not promote a caller or open heldout.

