# V21f4b preregistration: candidate-fair fragment/background likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

Contract: `results/kmer_sphere_v21f4b_fragment_background_likelihood_contract.json`

V21f3 allowed a candidate to receive zero evidence from fragments it could not
map, producing weak candidate compression and 70.4% long-path no-target reports.
V21f4a2 subsequently showed that candidate-free sphere-branch projection recovers
84.3% source structure but that gapped fragments still require physical linkage.
V21f4b integrates those mechanisms into one fair mixture likelihood.

This is a development-only long-path experiment. Reserved heldout remains sealed,
the V21f3 failure is unchanged, and the validated V21f2 short-path caller is not
replaced or retuned here.

## Hypotheses and candidate fairness

For every cell, sphere-branch projection freezes one eligible fragment set before
candidate scoring. Every retained fragment must contribute to every candidate;
non-mapping, wrong orientation, and implausible insert geometry receive explicit
scores rather than zero evidence.

The compared hypotheses are:

- `H0 = inferred major-path basin + background/error`;
- `H1 = inferred major-path basin + one alternate candidate + background/error`.

The two-factor sphere decomposition is fit without candidates or labels. The
larger fragment-mass factor defines the major factor. Up to three generated paths
that decode most strongly to that factor form a parallel major basin; the
depth-leading generated path remains a safety anchor. Candidates decoding to the
other factor are alternate hypotheses.

Per-fragment sequence evidence is normalized pathlet cosine similarity. Pair
geometry maps R1 and forward-oriented R2 to all tied best offsets and scores their
implied insert against the supplied library distribution. Candidate failure to
map either mate receives a frozen negative score. H1 maximizes over a frozen
alternate-abundance grid, then pays a log candidate-multiplicity penalty.

Candidate sequence, truth, source labels, fragment start, and realized insert are
excluded from fragment eligibility and factor fitting. The fragment-set digest
and contribution count are emitted for every candidate.

## Units, panel, and controls

The source genome is the independent unit; loci and geometry are nested. Use only
the six V21b development genomes and the V21f3 360 bp long cells at technical seed
`2026081505`: 54 two-strain and 54 no-target cells across three contexts and three
fragment geometries.

Generate candidates once from correct-link reads with the locked V21f3 path
generator. Score that identical candidate set using correct links, frozen
broken-link rotation, and wrong R2 orientation. This blocks candidate-generation
differences from masquerading as linkage effects. Run order is the seeded V21f3
order.

A positive cell is evaluation-eligible when truth is among at least two generated
paths and no single mate contains the complete 360 bp truth path. Eligibility is
truth-side metadata only and does not alter caller input. No-target cells are all
included in specificity.

## Frozen screen

Sphere and mixture constants:

- 41-base pathlets; minimum fragment support 2; branch radius 20;
- graph weight 1.0; two factors; maximum 300 iterations;
- background fraction 0.10;
- alternate fractions 0.05, 0.10, 0.20, 0.30, 0.40;
- maximum three major-basin paths;
- candidate multiplicity penalty `log(1 + alternate_candidates)`;
- mapping k=21, minimum three mapping k-mers, maximum insert z=3;
- minimum four candidate-independent branch fragments.

The core full-factorial screen is:

- sequence score scale: 4, 8;
- geometry weight: 0, 0.25;
- missing-geometry penalty: 0.5, 1.0.

Each core fit is evaluated under the predeclared operating grid without refitting:

- minimum adjusted log Bayes factor: 0, 2, 4;
- minimum top-versus-runner margin: 0, 1.

Selection first requires all six genomes, at least 18 eligible positive cells,
and genome-macro no-target false alternate rate at most 2%. It then maximizes, in
order, correct-link genome-macro exact recovery, correct-minus-broken exact
recovery, gapped correct-link exact recovery, distinct truth-top rate, and prefers
the lower sequence scale, geometry weight, missing penalty, and stricter operating
thresholds.

## Frozen exit rule

V21f4b passes only if all conditions hold:

1. all six genomes and at least 18 positive cells are evaluation-eligible;
2. correct-link genome-macro exact recovery is at least 30%;
3. correct links exceed broken links by at least 5 percentage points;
4. no-target false alternate rate is at most 2%;
5. correct-link gapped exact recovery is at least 20% and is not below broken;
6. no biological context has lower correct-link than broken-link exact recovery;
7. exact recovery improves by at least 10 points over the locked V21f3 9.7%;
8. wrong orientation does not outperform correct links;
9. every scored candidate has the same fragment digest and contribution count,
   results are deterministic, and peak RSS is below 2 GiB.

A pass authorizes a separate robustness and null-calibration audit, not heldout or
production use. Any failed gate is retained without threshold repair.

