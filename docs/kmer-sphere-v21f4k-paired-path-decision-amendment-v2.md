# V21f4k v2 implementation amendment

The frozen v1 pilot was executed and retained as
`results/kmer_sphere_v21f4k_paired_path_decision_v1.json`.  It failed the paired
gates.  All three inferred right flanks were zero bases while the left flanks were
90--113 bases.

Code inspection localized this asymmetry to `_unlinked_mates`: stored R2 FASTQ
sequences remained reverse-complemented after their mate role was discarded, then
the flank walker treated them as forward R1 sequences.  Candidate-free graph search
was unaffected because that graph explicitly includes both orientations, but the
one-direction flank walker could not see downstream R2 evidence.  This especially
invalidated joint placement for gapped fragments.

V2 makes exactly one implementation correction before rerunning outcomes:

- normalize stored R2 to `reverse_complement(R2)` and reverse its quality string
  before sorting the unlinked mate multiset.

All model parameters, cells, controls, thresholds, gates, seeds, and held-out
boundaries remain identical to v1.  The original v1 contract and result hashes are
included in the v2 contract.  No v1 outcome is removed or reclassified.
