# V21x phase rescue of a marginally misranked combination

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/124>

V21x is frozen before outcome generation. It asks whether bounded paired phase
can rescue an exact two-event truth combination that independent marginal read
evidence deliberately ranks below a decoy combination.

## Units and factorial

The biological/source units are the same three independently seeded aperiodic
600 bp contexts used by V21w. Two read-materialization seeds are nested
technical repeats, not independent biological replicates. The complete
factorial is source(3) × technical(2) × separation(140/200 bp) × true spanning
molecules(4/8) × excess second-event decoy reads(1/2) × insert SD(5/25 bp), for
96 matched blocks and 288 randomized arms.

Fixed values are k=20, read length 100, insert mean 260, path interval 120:480,
and Q10 exact observations. The truth haplotype changes both events. A distinct
decoy allele changes only the second event and receives P+E singleton reads,
where P is the number of truth fragments and E is the frozen excess. Thus the
unlinked marginal model should prefer truth-left/decoy-right over the complete
truth combination.

The phased arm retains the P truth read pairs. The unlinked arm contains the
exact same oriented sequences and qualities with separate molecule identities.
The major-only arm preserves observation topology and coordinates using the
major sequence. Run order is reproducibly randomized.

## Prespecified score boundary

At Q10, one exact substitution contributes `log(27)` ≈ 3.296 marginal log
weight. Each true phase molecule contributes exactly one bounded phase unit.
Therefore the expected truth competitor margin after phase is
`P - E*log(27)`: 4 molecules should rescue E=1 but not E=2, while 8 molecules
should rescue both. This is a prespecified calibrated boundary, not a hard
calling threshold.

The primary responses are unlinked and phased exact truth-combination rank and
competitor margin. Required safety checks cover exact matched marginal evidence,
truth/event observability, matched-major-only absence of alternate events,
equal-conflict multi-explanation retention, candidate immutability, one total
phase unit per molecule, one evaluation per relation, and bounded local state,
runtime, and RSS.

Any unexpected rescue-boundary inversion or algorithm/safety/resource failure
stops autonomous continuation. Fixture-only defects may be repaired without
changing this frozen comparison. This remains controlled mechanism development,
not production qualification.
