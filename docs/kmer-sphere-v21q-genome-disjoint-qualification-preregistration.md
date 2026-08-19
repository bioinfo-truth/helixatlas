# V21q cover-merge genome-disjoint qualification preregistration

Issue: [#117](https://github.com/bioinfo-truth/helixatlas/issues/117)

## Independent panel

Six latest RefSeq Complete Genome assemblies were selected before caller
outcomes: *Mycobacterium tuberculosis* H37Rv, *Vibrio cholerae* N16961,
*Neisseria meningitidis* MC58, *Listeria monocytogenes* EGD-e,
*Campylobacter jejuni* NCTC 11168, and *Acinetobacter baumannii* ATCC 17978.

The published selection audit verifies NCBI MD5 checksums, complete/latest
metadata, zero accession overlap with all 298 historical genomes, and no
candidate-to-history or candidate-to-candidate FastANI hit at the 80% reporting
floor. The qualification boundary is 95% ANI.

Three deterministic 600-base loci per genome represent substitution,
tandem-repeat, and donor-segment contexts. Locus selection uses only sequence
validity, unique entrance/exit anchors, spacing, and a frozen seed. It does not
run the caller or inspect observability/recovery. Donor sequences rotate across
genomes. All source sequences, transforms, hashes, accessions, and selection
audit hashes are frozen before outcomes.

## Design

The source genome is the independent unit. Context, narrow/wide fragment
geometry, two-strain/no-target sample type, and correct/broken pairing are nested
within genome. This yields 72 cells and 144 paired arms. The technical seed is
fixed. Correct/broken comparisons are blocked within cells; pairing inference is
tested by exact sign flipping of genome-level mean differences.

The V21p source is frozen unchanged. Cover extraction, neutral
multi-explanation opinions, joint error/path opinions, paired late refinement,
and the common subset-preserving merge run without threshold or code changes.

## Qualification gates

- at least 24 of 36 positive cells are E0-truth observable;
- narrow correct recovery at least 60% and correct-minus-broken at least +20
  points;
- wide correct recovery at least 55% and correct-minus-broken at least +10
  points;
- at least 90% recovery among E0-observable correct arms in each geometry;
- every genome has at least two E0-observable cells and at least 33.3% correct
  recovery;
- exact genome-clustered one-sided pairing p-value at most 0.05 in both
  geometries;
- zero no-target H1, chimera H1, wrong exact calls, source reuse, path creation,
  rank pruning, and reference candidates;
- zero compatible-factor extraction abstentions or resource-unresolved arms;
- neutral and abstention sets never overlap, and V21m isolated-error controls
  remain unresolved without H1;
- maximum 256 pathlets, 200,000 filter states, 10 seconds per cell, and 2 GiB
  RSS.

## Stopping rule

Open the frozen panel once and publish every gate. Do not change loci, seeds,
thresholds, caller code, or exclusions after the reveal. Any data-integrity,
algorithm, resource, or scientific anomaly stops for discussion. Failure does
not invalidate the V21p development result; success advances the stack toward a
production caller.
