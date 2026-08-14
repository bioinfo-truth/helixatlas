# V21 preregistration: local entrance-to-exit path reconstruction

Status: **frozen before simulation, development selection, or heldout outcomes**  
Issue: [#10](https://github.com/bioinfo-truth/helixatlas/issues/10)  
Contract: `results/kmer_sphere_v21_path_reconstruction_contract.json`

## Question and claim boundary

V21 tests whether an observed, oriented sphere-flow graph can reconstruct a secondary entrance-to-exit local path at least as reliably as a task-matched targeted de novo graph on the same paired reads. The solver is given the entrance and exit coordinates of a local band but never the internal alternate sequence. This isolates path inference from whole-genome locus discovery.

The independent unit is the source genome. Loci, coverage cells, insert/error settings, sample types, and simulation seeds are nested technical observations. Conclusions are macro-averaged over genomes; reads are never treated as replicates.

V21 does not test whole-genome assembly, unknown-locus discovery, abundance calibration, real clinical sensitivity, or production readiness. V19 and the V20R canonical observation schema remain immutable.

## Frozen panel and leakage boundary

Eight previously checksum-locked *Segatella copri* assemblies from V16 are blocked by prior panel category and divided 1:1 between development and one-time heldout sets. Three non-overlapping 600 bp loci per genome represent:

- a 30 bp substitution tract;
- a 50 bp tandem-repeat proxy;
- a 50 bp donor-segment/HGT proxy from another frozen genome.

The exact genome, contig, coordinate, local-sequence hash, alternate-sequence hash, transformation, and donor are frozen in the machine-readable contract. Development genomes may select solver parameters. Heldout genomes cannot select graph thresholds, beam width, evidence margin, or abstention rules.

Entrance and exit are common 20-mer graph nodes flanking the transformed core for `k=21`. They define the same targeted task for both methods; neither method receives the true internal path. A V20R integration fixture verifies that reconstruction consumes decoded ordered observations without changing them.

## Factorial design

Within every genome/locus block, a seeded randomized full factorial varies:

- alternate depth: 0.1x, 0.25x, 0.5x, 1.0x;
- substitution error: 0.2% and 1%;
- mean insert: 250 and 500 bp;
- sample: two-strain and no-target;
- two nested simulation seeds.

The dominant local path is fixed at 10x. PE150 reads use an insert SD of 30 bp. A broken-link ablation deterministically permutes R2 pair identities while preserving the read multiset. Run order is seeded and blocked so method, depth, error, insert, context, and sample type are not confounded with genome or execution order.

## Frozen methods

1. **Sphere solver:** oriented graph retains count and independent-fragment membership for every observed edge (`min_count=1` candidate allowed). A bounded deterministic beam enumerates entrance-to-exit paths. It reports the best supported secondary path only when fragment support and the score margin pass a development-locked rule. Pair membership contributes only to ranking/support; it cannot invent unobserved bases.
2. **Targeted de novo baseline:** the same local read multiset builds a conventional count-pruned de Bruijn graph (`min_count` selected from 2 or 3). It enumerates entrance-to-exit contigs using edge depth only, without pair identity. It uses the same `k`, endpoints, maximum path length, and evaluation.
3. **Broken-link ablation:** the locked sphere solver receives the same reads with R2 identities permuted, testing the contribution of correct pairing rather than read content.

Candidate grids are fixed before development. Selection maximizes genome-macro exact recovery at depth >=0.5x, then minimizes chimera, then maximizes abstention accuracy, using development genomes only. Ties prefer fewer paths, higher minimum fragment support, and smaller beam width.

## Endpoints and classifications

- `exact`: reconstructed secondary path exactly equals the truth, orientation included;
- `near_exact`: normalized edit identity at least 0.99;
- `chimera`: a reported sequence is neither the major nor alternate truth and has identity below 0.99 to both;
- `non_identifiable`: no candidate satisfies the locked evidence rule;
- `false_alternate`: any secondary path reported in a no-target sample.

Primary summaries are per-genome exact recovery at depth >=0.5x, macro-averaged across heldout genomes; per-read or per-cell confidence intervals are forbidden. Edit distance, continuity, unsupported-edge fraction, abstention, runtime, and peak RSS are secondary endpoints.

## Frozen exit gates

All are required to promote the V21 solver:

1. Heldout sphere exact-recovery macro rate at depth >=0.5x is no worse than targeted de novo by more than 0.10.
2. Every heldout genome has sphere exact recovery at 1x of at least 0.20.
3. Sphere chimera rate among reports is at most 0.02.
4. No-target false-alternate rate is at most 0.02.
5. At 0.1x, at least 0.80 of two-strain cells abstain unless the exact path is recovered.
6. Correct pairing is not worse than broken-link ablation in heldout genome-macro exact recovery.
7. All reported paths use observed edges, all invalid inputs fail closed, peak RSS is below 2 GiB, and results are deterministic.
8. The full repository regression, V20R contract/integrity tests, and frozen V19 release verification pass.

Superiority may be claimed only if sphere-minus-baseline exact recovery is positive for every heldout genome. Otherwise the conclusion is limited to non-inferiority or failure. A failed heldout gate is retained and closes V21 as an informative negative result; it does not authorize threshold repair on the same genomes.
