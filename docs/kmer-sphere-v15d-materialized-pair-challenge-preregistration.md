# K-mer sphere V15d materialized-pair challenge preregistration

## Question and claim boundary

V15d asks whether the V15c pair-continuity mechanism survives realistic read
strings from complete held-out genomes: fixed-insert PE150 reads materialized by
V15a with 0.2% substitutions, gzip serialization and the original V14/V15b
fold-specific signatures.  It compares intact branch--side-flank pairs with
matched mate-rotated and strict-negative-mate replacements.

V15d is more realistic than the ideal sequences in V15c, but it is still based on
simulated reads from natural genomes rather than wet-lab libraries.  It cannot
estimate open-world specificity or terminal-strain presence.

## Two-stage freeze

Before any candidate extraction, a source panel freezes all 16 V15b-heldout 0.5x
positive FASTQ libraries (four genomes, two contexts, two seeds) and all four
heldout strict-negative donor libraries.  It also freezes the pair-eligibility
algorithm below.  Candidate extraction may measure eligibility but cannot alter
the algorithm, source set, rules or endpoints.

The extracted inventory is then hashed.  A final contract deterministically
selects six distinct anchors per source library--three left-linked and three
right-linked--and freezes donor assignment, three paired treatments, run order and
gates before any mate perturbation is generated or scanned.

If any source library lacks three eligible anchors per side with six distinct
anchors, V15d stops as infeasible rather than weakening the design.

## Eligible natural-materialized pairs

An eligible pair must satisfy all of the following under its immutable fold:

1. exactly one target-label branch anchor is phased by at least two branch-marker
   islands;
2. all branch-phasing evidence lies in one mate;
3. that branch-bearing mate alone has no flank link;
4. the other mate supplies exactly one left or right link to the same anchor;
5. neither mate produces branch evidence for the opposite label; and
6. the complete pair has exactly one target branch count and the declared single
   side link.

This isolates pairs in which physical mate association, rather than co-occurrence
within one read, establishes branch--flank continuity.  Read strings, substitutions
and orientations are retained exactly from gzip FASTQ.

## Experimental units and paired treatments

The source FASTQ library is the paired block.  The four held-out genomes are the
biological units; context and seed blocks are nested technical conditions.  Reads
and transformed mini-libraries are not independent biological replicates.

Each block contains the same six branch-bearing reads and 994 identical clean
strict-negative filler pairs, for 1,000 pairs per treatment:

1. `intact_linked_control`: retain each original branch/flank mate association;
2. `mate_rotated_decoy`: cyclically rotate the six flank mates across distinct
   anchors, preserving the exact read multiset but breaking same-anchor linkage;
3. `negative_mate_replaced_decoy`: retain branch-bearing reads but replace their
   flank mates with clean reads from a frozen strict-negative donor.

The intact and mate-rotated arms therefore have identical individual read strings,
branch evidence, flank sequence density and library size.  Only pairing changes.

## Frozen callers and gates

The three rules remain unchanged:

- production `sparse_o8_t8_c050` baseline;
- matched branch-only o6/t6/c0.50 relaxation;
- V15b `flank_o6_t6_s2_u4` composite.

V15d passes only if:

1. all 16 source libraries yield a feasible six-anchor balanced inventory;
2. all 48 mini-libraries contain exactly 1,000 pairs, six occupied anchors, six
   branch-phased pairs and concentration 1/6;
3. all intact libraries have exactly three left, three right and six union-linked
   anchors, while both disrupted treatments have zero links;
4. branch-count vectors are identical across all three treatments within every
   block;
5. intact and mate-rotated libraries have identical unordered read multisets;
6. production baseline calls none and matched branch relaxation calls all 48;
7. flank composite calls all 16 intact controls and neither of the 32 disruptions;
8. neither rule calls the absent label, all 16 blocks fully discriminate, donor
   filler reads are marker-clean and peak RSS remains below 16 GB.

Failure is reported without selecting different pairs, thresholds or sources.
Passing demonstrates robustness to materialized read errors and FASTQ transport;
it does not by itself authorize production deployment.

## Required artifacts

- frozen source panel and source-file hashes;
- checksum-recorded eligible-pair inventory;
- frozen execution contract with selected pair IDs and donor assignments;
- per-library topology, read-multiset and caller outcomes;
- paired block audit, figure, findings and tests.
