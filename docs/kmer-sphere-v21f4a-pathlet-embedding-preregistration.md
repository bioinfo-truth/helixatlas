# V21f4a preregistration: decodable fragment-by-pathlet embedding

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4a_pathlet_embedding_contract.json`

The V21f3 post-hoc attribution audit localized dominant-anchor leakage to
gapped tandem repeats but found that most substitution and donor failures are
alternate-near-truth paths one or two bases from exact.  V21f4a therefore tests
the representation needed by both later remedies: can sparse fragments reveal
shared local path information while every learned feature remains a decodable
walk on the k-mer sphere?

This is a development-only representation experiment.  It neither changes the
V21f3 failure nor opens V21g heldout qualification.

## Representation

One unique paired fragment is one row.  Its features are the union of all
forward-oriented pathlets in R1 and reverse-complemented R2.  A pathlet is an
ordered DNA string and therefore a connected sequence of single-base shifts on
the sphere; it can be decoded without a learned coordinate inversion.

The matrix uses binary TF-IDF.  Pathlets observed in fewer than the frozen
minimum fragment support are excluded from model fitting but retained in
diagnostics.  This makes the many overlapping k-mers created by one isolated
base error count as one unsupported local event rather than many votes.
Pathlets observed in more than a frozen fraction of fragments may also be
excluded, yielding a branch-focused residual matrix instead of allowing the
shared backbone to dominate factorization.

Two non-negative factors are fit without source labels, truth sequences,
fragment starts, or candidate paths.  Factor features remain inspectable DNA
pathlets.  Candidate-to-factor similarity is used only after fitting to test
whether the factors decode to the two known source paths.

## Units, panel, and controls

The source genome is the independent unit.  Only the six V21b development
genomes are authorized.  All six `reserved_heldout` genomes remain sealed.

The screen uses the frozen V21f3 360 bp long-path cells at technical seed
`2026081505`: three contexts, three fragment geometries, two-strain and no-target
samples, for 54 positive and 54 no-target cells.  Correct pairs are compared with
the same R1/R2 read multisets after the frozen V21f3 broken-link rotation.

Source labels and known major/alternate sequences are evaluation metadata only.
A fragment is evaluation-informative when at least one observed pathlet occurs
in exactly one of the known local source paths.  A cell is eligible for source
separation when both sources contribute at least four such embedded fragments
and the matrix supports two factors.  This evaluation mask is never used during
matrix construction or factor fitting.

The no-target arm monitors matrix size, reconstruction error, factor mass, and
spurious factor balance.  Because a forced two-factor model can split a single
genome by coordinate or coverage, no-target factor count is descriptive and is
not interpreted as a strain call.

## Frozen screen and selection

The Cartesian grid is:

- pathlet bases: 31, 41, 61;
- minimum fragment support: 2, 3;
- maximum fragment fraction: 0.50, 0.75, 0.90;
- stride: 1; binary TF-IDF; two-factor deterministic NMF;
- seed: 2026081605; maximum iterations: 500.

For each configuration, report eligible cells/genomes, genome-macro
permutation-invariant balanced source accuracy, correct-minus-broken accuracy,
the fraction whose major and alternate paths decode to different factors, and
the corresponding metrics by context and geometry.  Direct candidate-to-fragment
similarity is reported as a mechanistic secondary endpoint.

Selection first requires all six genomes and at least 18 eligible positive cells,
then maximizes in order:

1. correct-minus-broken genome-macro balanced source accuracy;
2. correct-link genome-macro balanced source accuracy;
3. genome-macro distinct-factor decoding rate;
4. shorter pathlets, lower support, and higher maximum fragment fraction.

The final tie-break deliberately prefers the less restrictive representation.

## Frozen feasibility rule

V21f4a passes as a representation feasibility result only if all conditions hold:

1. all six development genomes and at least 18 positive cells are eligible;
2. selected correct-link genome-macro balanced source accuracy is at least 0.75;
3. correct links exceed broken links by at least 0.05 genome-macro accuracy;
4. genome-macro distinct-factor decoding rate is at least 0.75;
5. correct-link accuracy is not below broken-link accuracy in any biological
   context;
6. all embedding unit tests pass, output is deterministic, and peak RSS is below
   2 GiB.

A pass authorizes integration of pathlet evidence into V21f4b's
candidate-independent fragment/background likelihood.  It does not authorize a
strain call, heldout access, or production release.  A failure is retained and
must be addressed by a separately frozen representation (for example explicit
pathlet-graph propagation rather than unconstrained NMF).

