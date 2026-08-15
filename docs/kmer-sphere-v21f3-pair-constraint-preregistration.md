# V21f3 preregistration: joint paired-fragment path constraints

Issue: https://github.com/bioinfo-truth/helixatlas/issues/34

Contract: `results/kmer_sphere_v21f3_pair_constraint_contract.json`

V21f2 recovered 45/54 (83.3%) fully observable short paths but correct and
broken mate associations were tied.  The path was about 100 bp and therefore fit
inside one 150 bp mate.  V21f3 separates evidence by identifiability and tests the
more specific claim that multiple independent paired fragments compress long-path
candidates when no single mate spans the entrance-to-exit traversal.

## Units, strata, and leakage control

The independent experimental unit is the source genome.  Loci, library geometry,
and technical seeds are nested observations.  Only the six V21b development
genomes are authorized; all six `reserved_heldout` genomes remain sealed.

The short stratum reuses the frozen V21f2 100 bp path and 220 +/- 30 bp PE150
slice.  Its purpose is to preserve ordered single-read recovery and specificity;
no pairing-gain requirement applies after a mate directly spans a candidate.

The long stratum freezes common nodes at local coordinates 120:140 and 460:480,
giving a 360 bp truth traversal.  It crosses three fragment regimes:

- abutting: insert 300 +/- 30 bp;
- gapped narrow band: insert 420 +/- 15 bp;
- gapped wide band: insert 420 +/- 60 bp.

Every regime uses dominant depth 10x, alternate depth 4x, error rate 0.002,
PE150, the three substitution/repeat/donor contexts, two-strain and no-target
samples, and the three frozen V21b technical seeds.  Run order and pair-prefix
order are seeded.  Candidate generation receives no truth or observability label.

## Solver change

For every candidate path, R1 and reverse-complemented R2 are mapped to all tied
best offsets.  The offset combination closest to the supplied empirical fragment
distribution contributes a bounded normal log-likelihood ratio.  Log likelihoods
are summed across unique `(R1,R2)` observations; identical duplicate observations
count once.  Candidate posterior entropy and `exp(entropy)`, the effective
candidate count, are reported without imposing a hard path veto.

The caller must not manufacture sequence across an unobserved gap.  Long cells are
pair-informative only when the truth path was generated from observed graph edges,
is present among candidates, is not contained by either mate, has at least two
geometry-informative fragments, and competes with at least one other alternate
candidate.  These eligibility labels are evaluation metadata only.

## Controls and selection

Correct associations are compared on identical read multisets with:

- broken links produced by rotating complete R2 sequence/quality records;
- wrong orientation produced by reversing each stored R2 before caller input;
- no-target libraries;
- equal-length substitution and donor paths, which define a boundary where insert
  length alone must not invent sequence discrimination.

The V21f2 selected quality, repeat, ordered-span, and abstention settings are
locked.  Only pair-geometry weights 0.025, 0.05, and 0.10 are screened.  Selection
first requires the short accuracy/specificity floor, then maximizes genome-macro
long-path correct-minus-broken exact recovery, correct exact recovery, and finally
prefers the lower weight.  Candidate-compression curves are confirmatory outputs
for the selected configuration and are not used to repair selection.

Constraint curves use deterministic prefixes of 0, 1, 2, 4, 8, 16, and all
observed pairs while holding the full-read candidate set fixed.  Correct and broken
arms use matched prefixes.  The primary compression endpoint is the genome-macro
ratio of effective candidate count at all pairs versus one pair, among eligible
cells with at least eight unique pair observations.

## Frozen exit rule

V21f3 passes only if all conditions hold:

1. short-stratum genome-macro exact recovery is at least 80%;
2. short pooled non-repeat exact recovery remains 100%;
3. short and long no-target false alternate rates are each at most 2%;
4. every development genome contributes a long pair-informative cell and there
   are at least 18 such cells overall;
5. long pair-informative genome-macro exact recovery for correct links exceeds
   broken links by at least 5 percentage points;
6. in every biological context, correct-link exact recovery is not below broken;
7. among compression-eligible cells, the genome-macro effective-candidate ratio
   at all pairs versus one pair is at most 0.80;
8. correct links improve truth-top-rank rate over broken links by at least 5
   percentage points;
9. wrong orientation does not outperform correct links;
10. selected outputs are deterministic and peak RSS remains below 2 GiB.

A joint pass closes Issue #34 and unblocks the one-time V21g heldout qualification
in Issue #24.  Any failure is retained without threshold repair; heldout and V22
remain blocked.

