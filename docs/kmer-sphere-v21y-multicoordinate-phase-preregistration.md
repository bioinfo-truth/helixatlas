# V21y multi-coordinate fragment phase quotient preregistration

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/125>

V21y was opened after the first actual-read engineering fixture exposed a real
representation defect: two mutually exclusive coordinate interpretations were
published as independently additive binary phase relations. The defect and the
placement-conditioned disjunctive-factor repair were recorded on the issue
before this full audit was generated. This document freezes the post-repair
development replay; it is not a retrospective qualification claim.

## Source units and fixed layout

Three independently seeded 600 bp contexts contain a 120 bp exact repeat at
full-context coordinates 100:220 and 300:420. Prefix, spacer, repeat, and suffix
are otherwise aperiodic at k=20. Two nested technical layouts use read-start
jitter 0/5 bp and are not counted as independent biological sources.

The raw path interval is 100:540, read length is 100, expected insert is 210 bp,
insert SD is 10 bp unless a symmetric-geometry control is named, and bases are
exact Q40. Repeat events occur at 160 and 360; unique endpoint events occur at
260 and 460.

One ambiguous molecule has a repeat-end read compatible with both repeat copies
and a unique mate whose insert geometry favors copy 1. A second informative
molecule uses the same repeat observation but a unique mate on the far side of
copy 2, so its geometry favors copy 2. Every phase molecule must publish one
factor whose terms are conditioned on its two existing placement variables.

## Frozen arms per source/technical block

- `asymmetric_single`: one ambiguous molecule; supported-one-copy and both-copy
  hypotheses may remain tied, but conjunction must not receive extra phase mass.
- `symmetric_single`: the same molecule with effectively flat insert geometry;
  copy-1, copy-2, and both-copy explanations must remain tied.
- `redundant_same_information`: two independent molecules carrying the same
  copy-1-favoring constraint; repetition may increase total evidence but must
  not falsely resolve the copy quotient.
- `informative_intersection`: two independent molecules whose insert geometries
  favor opposite repeat copies; the both-copy explanation should become uniquely
  best because two distinct molecules supply the two informative constraints.
- `unlinked_intersection`: identical oriented reads and qualities as the prior
  arm, with molecule pairing removed.
- `unique_coordinate_phased` and `unique_coordinate_unlinked`: the second repeat
  is replaced by an independent sequence; phase must reproduce V21w's exact
  one-unit incremental behavior.
- `matched_major_only`: coordinates, pairing, and qualities from the informative
  arm but all bases from the major context; no alternate event may appear.

Three existing actual-read equal-conflict source controls are also replayed.

## Frozen gates

One physical molecule may contribute at most one phase unit regardless of term
count. Each factor is evaluated exactly once. Factor scoring is max/OR over
placement-conditioned terms; no term or molecule Cartesian product may be
materialized. Candidate carriers and upstream read, quality, cover, and insert
evidence ownership remain unchanged.

All requested repeat/unique events must be observable. Symmetric and redundant
controls must retain multiple best explanations; informative opposite-geometry
molecules must make the both-copy truth uniquely best; unlinked arms publish no
phase factor; the unique-coordinate paired-minus-unlinked truth margin gain is
exactly one. State, queue, runtime, and RSS are bounded by the frozen contract.

Any double counting, false unique resolution, truth/no-target error, V21w/V21x
regression, global state product, or resource failure stops the audit. This is a
controlled representation test, not general repeat copy-number qualification.

## Fixture amendment before the accepted replay

The first full engineering execution used path start 120. The 5 bp technical
jitter moved the copy-1 read start to 115, outside that carrier, while the
homologous copy-2 placement remained internal. This introduced an unintended
6.93 anchor-weight asymmetry in every jitter-5 source and failed only the frozen
symmetry/intersection fixture checks. No safety, mass, state, or unique-coordinate
gate failed. The carrier start was therefore amended to 100 so both complete
repeat copies and both homologous read placements are represented symmetrically.
No factor code, expected biological outcome, score threshold, or resource gate
was changed. The accepted replay is the first run under the amended carrier.
