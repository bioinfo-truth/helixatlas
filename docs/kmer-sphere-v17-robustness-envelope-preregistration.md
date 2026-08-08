# K-mer sphere V17 production-caller robustness preregistration

## Objective

V17 freezes the supported operating envelope of the retained production
`sparse_o8_t8_c050` caller.  V16 did not support flank promotion, so no flank
threshold is tuned or evaluated for production in V17.

The caller and branch signatures remain unchanged.  V17 varies technical operating
conditions and asks where the fixed caller retains genome-level sensitivity and
specificity.  Conditions outside the confirmed envelope must produce an explicit
unsupported/abstain status in a future production wrapper.

## Experimental unit and split

The genome is the biological unit.  Poisson seeds, contexts and factor cells are
nested technical repeated measurements.

The genome split is frozen before simulation.  Development uses four positive and
four strict-negative genomes; heldout uses eight positive and four strict-negative
genomes.  Each fold excludes its test genome from marker construction.  No heldout
outcome may alter the selected envelope.

## Factor grid

- target depth: 0.1, 0.25, 0.5 and 1.0x;
- substitution error: 0.2%, 1% and 2%;
- insert size: 250, 350 and 500 bp;
- background: outside-neighborhood or opposite target neighborhood at 10x;
- eight technical Poisson seeds per positive cell;
- strict negatives at 10x for every error/insert combination and eight seeds.

Read length is fixed at paired PE150.  Any other read length is declared outside the
V17 supported envelope; it is not inferred from insert/error robustness.

Simulation uses exact branch-marker start masses on complete natural assemblies,
then Poisson thinning.  V14/V15a already audited this approximation against
materialized gzip FASTQ.  V17 is an operating-envelope experiment, not a new
transport-format test.

## Two-stage selection

Before development outcomes, V17 freezes 18 candidate rectangular envelopes formed
from:

- minimum depth: 0.25, 0.5 or 1.0x;
- maximum error: 0.2%, 1% or 2%;
- insert set: `{350}` or `{250,350,500}`.

Both contexts are always required.  Within each included positive genome/factor
cell, success requires at least 6/8 technical seeds to call the truth label.  A
candidate is development-eligible only when every included positive cell succeeds
and no development strict-negative library calls either label.

The eligible candidate covering the largest number of frozen factor cells is
selected; deterministic ties prefer lower minimum depth, higher maximum error,
the broader insert set and then candidate ID.  The development result and selected
envelope are written and hashed before heldout simulation.

## Heldout gates

V17 confirms the selected envelope only if:

1. every heldout positive genome/factor cell inside the envelope succeeds at 6/8;
2. neither label is called in any heldout strict-negative library inside the
   selected error/insert range;
3. all fold-exclusion, catalog hashes, simulation row counts and resource gates pass;
4. peak RSS remains below 16 GB.

No narrower envelope may be substituted after heldout results.  If the selected
envelope fails, V17 reports failure and requires a newly preregistered development
cycle.  Conditions outside the selected envelope are reported descriptively as
stress boundaries but cannot expand the supported range.

## Required artifacts

- frozen factor/split contract;
- development outcomes and hashed envelope selection;
- one-time heldout validation;
- supported/unsupported condition matrix, resource benchmark and failure taxonomy;
- figure, detailed findings and automated tests.

