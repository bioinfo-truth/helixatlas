# K-mer sphere V15c continuity-decoy preregistration

## Question and claim boundary

V15c asks the attribution question left open by V15b: with branch evidence held
exactly at six or seven distributed anchors, can pair-level left/right continuity
reject topology-broken decoys while retaining a continuity-preserving control?
This is a synthetic mechanism audit.  It cannot estimate biological or open-world
specificity and cannot establish terminal-strain presence.

The two rules are frozen from V15b and are not tuned in V15c:

- matched branch relaxation: at least six occupied anchors, six branch-phased
  pairs and maximum single-anchor concentration 0.50;
- `flank_o6_t6_s2_u4`: the same branch requirements plus at least two left-linked,
  two right-linked and four union-linked anchors.

The production `sparse_o8_t8_c050` rule is a second negative reference.  Because
all V15c libraries contain only six or seven branch anchors, it must abstain.

## Experimental unit and paired blocking

The experimental unit is an independently seeded anchor set, not a read, marker
or transformed library.  Four leakage-free V14/V15b positive folds are used: two
heldout HDE04 folds and two heldout HDE06 folds.  Each fold crosses bandwidth
six and seven with three deterministic anchor-set seeds, yielding 24 blocks.

Within each block the identical anchor set is transformed into all five topology
conditions.  Thus mechanism comparisons are paired within fold, bandwidth and
anchor set.  The five libraries are repeated transformations within a block, not
120 independent biological observations.  Stable-hash run order is frozen before
outcomes are scanned.

## Topology treatments

Each library contains exactly three times the requested bandwidth in PE150 pairs.
All identity-bearing pairs use the 150 bp source branch-anchor sequence as one mate.
Random background pairs fill every condition to the same total pair count.

1. `anchor_only_broken`: anchor mate + random mate; no flank sequence.
2. `left_only_broken`: anchor mate + its adjacent left flank; all links one-sided.
3. `right_only_broken`: anchor mate + its adjacent right flank; all links one-sided.
4. `balanced_unlinked_broken`: anchor and balanced left/right flank sequences are
   both present, but occur in different pairs; global density is preserved while
   pair linkage is destroyed.
5. `balanced_linked_control`: each anchor is paired directly to either its left or
   right flank, balanced as evenly as bandwidth permits.

The same selected anchors and side allocation are shared across conditions in a
block.  Only the pair topology changes.  Canonical 31-mer scanning and the frozen
fold-specific branch/flank signatures are unchanged.

## Frozen responses and gates

The primary response is target-label call status for matched branch relaxation
versus the flank composite.  Secondary responses are exact branch bandwidth,
total phased pairs, side-linked counts, union width and absent-label calls.

V15c passes only if:

1. all 120 libraries complete in the frozen order;
2. every library has exactly its requested six/seven occupied anchors, total
   phased pairs, concentration `1 / bandwidth` and three-times-bandwidth pairs;
3. all topology metrics exactly match their treatment definition;
4. matched branch relaxation calls all 120 libraries and the production baseline
   calls none;
5. the flank composite rejects all 96 topology-broken libraries and calls all 24
   balanced-linked positive controls;
6. neither label is called when it is absent under any of the three rules;
7. every one of the 24 paired blocks shows the complete expected separation; and
8. all source hashes remain frozen and peak RSS is below 16 GB.

Failure is reported without threshold or topology changes.  Passing proves that
the implemented flank features can perform their intended logical discrimination
on controlled constructs; it does not show that such decoys occur naturally or
that the feature improves real-sample specificity.

## Required artifacts

- frozen machine-readable contract with blocks, anchor IDs, side allocations and
  randomized library order;
- per-library reads, exact evidence metrics and three-rule calls;
- paired block audit, gates, figure, findings and regression tests.
