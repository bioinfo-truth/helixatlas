# K-mer sphere V15e scanner-matched pair perturbation preregistration

## Question and claim boundary

V15e asks whether the V15b flank composite responds to the exact feature that it
computes: branch-marker and side-flank-marker co-occurrence within the same PE150
read pair.  V15d imposed the narrower requirement that all branch phasing reside
in one mate and the flank evidence exclusively in the other; V15e removes that
extra biological-topology assumption without changing the V15b scanner or caller.

The experiment is a mechanism challenge on V15a simulated reads materialized
from four held-out complete genomes.  It does not estimate open-world specificity,
natural discordance prevalence, or terminal strain presence.

## Two-stage freeze and construction-only search

Before candidate extraction, the source panel freezes all 16 V15b-heldout 0.5x
positive FASTQ libraries, the four strict-negative donor libraries, input hashes,
the candidate definition, transformation search and analysis gates.

Candidate extraction records every pair that, under the immutable fold:

1. contributes exactly one phased branch count to exactly one target anchor;
2. contributes no phased branch count to the opposite label; and
3. has at least one V15b left or right link to that same target anchor.

The inventory is then hashed.  A deterministic search considers sets of six
distinct anchors and seeded mate derangements.  A set is constructible only when:

- the intact six pairs pass the frozen V15b flank composite (at least two left,
  two right and four union-linked anchors);
- the deranged pairs contain the identical unordered set of 12 read strings;
- the complete branch-count vector is identical before and after derangement;
- the deranged pairs fail the frozen flank composite; and
- both arms retain exactly six occupied anchors, six phased fragments and maximum
  single-anchor concentration 1/6.

These scanner outcomes are declared construction constraints, not post hoc caller
endpoints.  The search order, seed and first-feasible rule are frozen; pairs,
sources or permutations cannot be changed after the inventory is written.

## Experimental units and blocking

The primary blocks are the eight genome-by-context cells (four held-out genomes ×
`outside_background` or `opposite_neighborhood_10x`).  The two FASTQ seeds within
each cell are technical availability replicates, not independent biological units.
The lowest stable-hash feasible seed is selected per cell.  V15e stops if any of
the eight cells lacks a constructible source.

Each selected block has two paired treatments:

1. `intact_linked_control`: six original pairs plus 994 marker-clean negative pairs;
2. `mate_deranged_decoy`: the same 12 special read strings with either R1 or R2
   reassigned by a frozen derangement, plus the same 994 filler pairs.

Thus read identity, read abundance, total flank sequence density, sequencing error,
library size and complete branch-count vector are controlled within block.  Only
mate association changes.  Library run order is deterministically randomized with
seed `20260807`.

## Frozen callers and pass gates

The compared rules remain unchanged:

- production `sparse_o8_t8_c050` baseline;
- matched branch-only o6/t6/c0.50 relaxation;
- V15b `flank_o6_t6_s2_u4` composite.

V15e passes only if:

1. all eight genome-by-context cells yield a feasible, frozen source;
2. all 16 mini-libraries contain 1,000 pairs;
3. every paired block has identical branch vectors and read multisets;
4. all arms have six occupied anchors, six phased fragments and concentration 1/6;
5. the production baseline calls none and branch-only o6/t6 calls all 16;
6. the flank composite calls all eight intact controls and none of the eight
   mate-deranged decoys;
7. neither rule calls the absent label, all eight blocks discriminate, all donor
   filler reads are marker-clean, and peak RSS remains below 16 GB.

Passing would show that the deployed V15b feature is pair-association-sensitive on
materialized held-out reads, closing the definition mismatch exposed by V15d.  It
would not authorize caller promotion without broader natural or wet-lab validation.

## Required artifacts

- frozen source panel and source-file hashes;
- checksum-recorded scanner-matched pair inventory;
- frozen execution contract with selected pair IDs and mate permutation;
- per-library topology, exact branch-vector/read-multiset audits and caller results;
- paired block summary figure, findings document and automated tests.
