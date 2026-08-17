# V21f4k preregistration: sphere paired-path decision

## Question

Does correct R1/R2 linkage add path-decision evidence beyond the same unpaired
read and k-mer multiset?  V21f4k tests this after the V21f4j residual-path signal.

## Frozen decomposition

The procedure has two explicitly separated stages.

1. **Pairing-invariant proposal.** Sort all mate sequences and give every mate an
   independent synthetic ID.  Run the frozen V21f4j major/residual path pursuit on
   this unlinked multiset.  Correct and broken arms must therefore propose exactly
   the same paths and edge-only gain.
2. **Joint pair decision.** Restore the supplied R1/R2 links.  Infer at most 120
   bases of depth-leading sphere flank on each side from the same unlinked multiset.
   For fragments containing an added-path-specific 21-mer, retain up to 32 tied
   placements per mate and marginalize them.  Score correct orientation, order,
   and insert distance under the cell's fixed normal insert distribution.  Every
   exact physical fragment contributes once.  H1 requires at least two compatible
   path-specific fragments.

The pair linkage log gain is added to the frozen residual edge gain with weight
1.0.  No reference strain candidates, truth labels, source labels, simulated
fragment positions, realized inserts, or observability annotations enter the
caller.

## Pilot and controls

Use the same three V21f4j positive mechanism cells and their matched no-targets at
technical seed 2026081505.  Each cell has two arms:

- correct: original physical R1/R2 links;
- broken: the existing half-cell rotation of complete R2 sequence and quality.

The read and k-mer multisets are identical across arms.  Source genome is the
independent block; loci and geometries are nested, so the three examples are a
mechanistic pilot rather than a performance estimate.  Held-out genomes remain
sealed.

## Frozen gates

- correct and broken proposal path hashes and edge-only gains match in all 3 blocks;
- all 3 correct positives propose a distinct path and at least 2/3 equal truth;
- at least 2/3 correct positives retain H1 after pair conditioning;
- correct pair-linkage gain exceeds broken in all 3 blocks;
- correct has more compatible path-specific fragments than broken in at least 2/3;
- no correct matched no-target calls H1;
- zero reference candidates, deterministic output, at most 250,000 expanded graph
  states, and at most 2 GiB peak RSS.

A full pass authorizes only an H0-identifiable-null expansion under a new frozen
contract.  Failure retains V21f4j edge-path discovery and localizes the problem to
proposal observability, joint placement, or pair-conditioned stopping.
