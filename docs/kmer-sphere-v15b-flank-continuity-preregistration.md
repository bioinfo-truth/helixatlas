# K-mer sphere V15b flank-continuity preregistration

## Question and claim boundary

V15b asks whether read-pair linkage from a branch anchor into its immediate left
and right genomic flanks can safely recover genuine neighborhood evidence near
the V15a 0.25x transition.  It does not redefine HDE04/HDE06, and it does not
claim terminal-strain identification.  A flank is an opportunity/continuity
feature only: every positive call must still contain the frozen V14 branch
identity evidence.

## Experimental units and blinding

The held-out genome is the biological unit.  Two FASTQ seeds and the two mixture
contexts are repeated measurements nested within a genome; reads, pairs,
markers and anchors are not independent replicates.

The eight V15a positive genomes are stratified by label and previously reported
difficulty.  Development contains HDE04 F3-48 (`GCF_026095235.1`) and BgG5_1
(`GCF_902399905.1`), plus HDE06 MSK.21.44 (`GCF_019127575.1`) and Y7FG
(`GCF_016803185.1`).  Heldout contains HDE04 Indica (`GCF_002224675.1`) and
Ncuspy 516 (`GCF_054890165.1`), plus HDE06 Y7XP (`GCF_016803255.1`) and 1A8_2
(`GCF_051861805.1`).  Two strict negatives are assigned to each partition.
The split, feature construction and complete candidate grid are frozen before
any V15b flank outcome is read.

V15a already exposed the branch-only outcomes for these materialized FASTQs, so
V15b is a heldout evaluation of a new feature, not an independent biological
validation of the baseline caller.  Heldout flank evidence remains unopened
until one rule has been selected and checksum-locked from development alone.

## Training-only flank markers

For every callable V14 150 bp branch anchor, the candidate left and right flank
is the adjacent 150 bp in the anchor-source reference.  Anchors without a full
flank on both sides are ineligible.  Canonical 31-mers are retained separately
within each fold only when they:

1. occur exactly once in the label's anchor-source reference;
2. occur in at least 80% of remaining core-reference-quality neighborhood
   members after excluding the fold's test genome;
3. occur across at least three submitter cohorts among those training members;
4. do not overlap any frozen branch marker; and
5. map unambiguously to one label/anchor/side within the fold.

An anchor is flank-callable only when at least five markers survive on each
side.  Unlike branch markers, flank markers need not be absent outside the
neighborhood, because they cannot establish identity and cannot call alone.

## Pair-level continuity features

The original branch count is unchanged: a pair supports an anchor only when it
contains markers from at least two frozen branch islands.  For the same pair and
anchor, a left (right) link requires at least one frozen branch marker and one
left (right) flank marker.  Library-level features are branch-occupied anchors,
total branch-phased pairs, maximum single-anchor concentration, left-linked
anchors, right-linked anchors, their union and bidirectional anchors.  Branch
counts must reproduce every V15a stored count exactly.

The locked `sparse_o8_t8_c050` baseline remains authoritative.  A rescue rule is
considered only when the baseline abstains and requires branch occupied anchors,
total branch-phased pairs, concentration at most 0.50, and minimum left, right
and union-linked anchor counts.  The frozen grid crosses occupied anchors
`{4,5,6}`, total pairs `{5,6,8}`, per-side linked anchors `{1,2}`, and linked
union `{3,4}` (36 rules).  Flanks cannot override a baseline call or create a
call without branch-phased evidence.

## Development selection

Candidates are ranked by target-label seed calls at 0.25x.  A candidate is
eligible only if development has no target-label calls at 0x, no calls of either
label in strict negatives, and retains all baseline target calls at 0.5x.
Ties prefer larger occupied, total, per-side and union thresholds in that order.
The selected rule and the complete development table are written and hashed
before the heldout FASTQs are scanned for flank evidence.

## Heldout gates

V15b's flank-rescue claim passes only if all of the following hold on heldout:

1. all fold exclusions and training-only marker construction checks pass;
2. branch counts exactly match the V15a audit for every scanned library;
3. neither label is called in strict negatives, and the true target label is
   never called at 0x;
4. every heldout target library remains called at 0.5x in both contexts/seeds;
5. the selected rule adds at least one correct 0.25x heldout seed call over the
   frozen baseline without losing a baseline call; and
6. peak RSS remains below 16 GB.

Failure of gate 5 is an informative negative result: immediate pair-linked
flanks do not justify lowering the stable 0.5x operating point under this design.
All 0.1x outcomes and per-genome flank patterns are secondary/descriptive.

## Required artifacts

- frozen split/feature/candidate contract and source hashes;
- fold-specific compressed flank-marker artifact and construction audit;
- development outcomes and checksum-locked selection;
- heldout outcomes, gates, summary figure, tests and findings report.
