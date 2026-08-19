# V21f6h preregistration: implicit minimum paired-witness calibration

Issue: [#35](https://github.com/bioinfo-truth/helixatlas/issues/35)

## Rationale

V21f6g passed every biological and safety gate but failed its resource gates:
two of 72 arm outcomes abstained during exhaustive maximal-matching enumeration,
and the slowest cell took 12.04 seconds against a 10-second limit. The reserved
V21g genomes remain sealed.

V21f6h changes only the representation of the outer matching uncertainty. It
materializes every minimum witness consisting of two source-disjoint,
path-overlapping factors and returns the outer union of those witness-specific
path equivalences. It does not enumerate their maximal matching extensions.
Alternative witness weights are never summed because they reuse observations.
This is a deliberately weaker presence boundary than a fully resolved maximal
matching: it answers whether at least one independent paired witness supports a
path, while retaining ambiguity instead of selecting a ranked matching.

## Fixed development design

The independent unit is the source genome. The six V21b development genomes and
three frozen biological contexts are used; loci and contexts are nested. The
locked slice is the 360 bp path `120:480`, PE150, dominant depth 10x, alternate
depth 4x, error rate 0.002, and `gapped_narrow` insert distribution 420 +/- 15
bp. Two-strain and no-target samples are evaluated under correct and frozen
R2-rotation broken links. The untouched development technical seed is
2026081511. All six `reserved_heldout` genomes remain sealed.

The V21f3 short result remains the frozen non-regression endpoint. Caller input
excludes truth, source label, sample type, observability, fragment origin,
reference candidates, and permutation nulls.

## Locked caller

1. Construct and cache one placement model per molecule.
2. Discover quality-aware pairwise pathlet factors after exact-duplicate
   collapse, retaining up to 64 factors without rank truncation.
3. Materialize every source-disjoint, path-overlapping two-factor witness,
   bounded at 2,000 witnesses.
4. Infer one joint sphere-path equivalence per witness and return their outer
   union. Do not enumerate maximal extensions or sum alternative weights.
5. Emit H1 only if at least one two-factor witness exists. Overflow is an
   explicit abstention; no top-ranked fallback is permitted.

## Frozen gates

The V21f6g gates are unchanged and conjunctive: short genome-macro exact at
least 0.80, non-repeat exact 1.00, and no-target at most 0.02; long correct-link
genome-macro truth-containing H1 at least 0.10; correct-minus-broken gain at
least 0.05 with no negative context; long no-target H1 at most 0.02; zero wrong
exact calls, source reuse, rank pruning, and reference candidates; zero resource
abstentions; maximum cell runtime 10 seconds; peak RSS below 2 GiB; deterministic
replay; and the V21g accessions remain sealed.

Passing closes #35 and authorizes a separately frozen V21g contract. Failure is
retained without threshold repair.
