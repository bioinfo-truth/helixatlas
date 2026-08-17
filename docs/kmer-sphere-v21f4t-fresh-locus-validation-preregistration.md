# V21f4t preregistration: fresh-genome/locus adaptive-caller validation

## Question

Does the complete V21f4s stack generalize prospectively to genome/locus units
that were absent from all V21 caller outcomes: saturation-triggered fragment
frontier proposal, artifact-aware presence, and H0-inclusive component identity?

## Panel selection and independence

The independent unit is genome by locus.  Factor cells and technical seeds are
nested observations and are never counted as independent replicates.

Candidate assemblies were required to be checksum-pinned local RefSeq FASTAs,
absent from every V21 outcome artifact, and distinct from the six sealed V21g
accessions.  Eligible accessions were ordered by SHA-256 of
`2026082101:v21f4t:accession:<accession>`.  The first four assemblies able to
yield two unique-anchor loci under the frozen locus-selection rule were selected:

- `GCF_026015425.1`
- `GCF_026015565.1`
- `GCF_009494105.1`
- `GCF_009695805.1`

For each genome, two non-overlapping 1,200-base loci are selected from a seeded
permutation, one with a six-base intervention motif and one with a ten-base
motif.  Local sequence, motif, entrance, exit, longest contig, and FASTA are all
checksum-pinned before any caller outcome is run.

## Blocked challenge design

Each of eight genome/locus units receives the same blocked screen:

- 12 two-strain observations: six combinations spanning 3/5/8 copies,
  perfect/interrupted repeat topology, 0.5x/2x alternate depth, 220/420-base
  inserts, and constant/cycle quality, each at two technical seeds;
- four matched no-target observations spanning both insert/quality regimes;
- two fixed-cycle systematic-error observations;
- two heterogeneous-chimera observations.

This yields 96 positives, 32 no-target controls, 16 systematic-error controls,
and 16 chimera controls.  Cell order is deterministically randomized.  The
caller cannot consume truth, sample type, source labels, fragment starts,
realized inserts, observability labels, reference candidates, or permutation
nulls.

## Frozen analysis

Complete observability means every truth-specific edge was observed.  Primary
rates are first calculated within genome/locus and then macro-averaged across
units.  The layers are evaluated separately:

1. **proposal recall:** truth occurs as either H0/major or in the adaptive
   fragment frontier;
2. **selective presence coverage:** fraction reaching artifact-aware H1 rather
   than abstaining or remaining ambiguous;
3. **conditional identity:** among H1 calls, truth remains in the symmetric
   component set;
4. **artifact specificity:** H1 and false-unique behavior in matched controls.

Natural-sampling rates over all positives are descriptive secondary endpoints.

## Frozen gates

- at least six genome/locus units contain complete-observable positives;
- complete-observable unit-macro proposal recall at least 0.90;
- unit-macro H1 coverage at least 0.50 and ambiguity rate at most 0.50;
- unit-macro truth-in-component-set among H1 calls at least 0.95;
- per-genome proposal recall at least 0.50;
- no H1 calls in 32 no-targets, 16 systematic-error controls, or 16 chimeras;
- zero false unique control calls and median H1 component width at most six;
- no false adaptive triggers or missed saturation triggers, selected width at
  most 768, peak RSS below 2 GiB, deterministic output, and zero reference
  candidates.

## Stopping rule

The gates are conjunctive.  Any failure freezes V21f4t without threshold repair
and returns the stack to development.  A pass authorizes only finalization of
the V21g design.  The six V21g genomes remain sealed in either outcome.

