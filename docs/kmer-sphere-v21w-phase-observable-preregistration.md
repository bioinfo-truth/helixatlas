# V21w phase-observable short-read challenge preregistration

Issue: <https://github.com/bioinfo-truth/helixatlas/issues/123>

This development experiment asks whether the persistent fragment scaffold and
molecule-normalized phase merger improve the rank of the *joint* local path
hypothesis when the raw reads genuinely contain cross-event phase information.
It does not qualify a production caller and does not estimate population-level
uncertainty.

## Frozen experimental units

- Biological/source unit: three independently seeded, 600 bp, aperiodic local
  sequence contexts. Every 20-mer is unique within its source context.
- Technical repeat: two read-materialization seeds nested within each source.
  Technical repeats are not treated as independent biological replicates.
- Matched block: one source, technical seed, and one combination of the four
  factorial variables below. All arms in a block share event positions, read
  coordinates, insert draws, qualities, and randomized execution schedule.
- Reproducibility seeds: source `2026082400`; technical `2026082401` and
  `2026082402`; execution-order shuffle `2026082403`.

## Frozen 2^4 factorial

| Factor | Levels |
|---|---|
| Event separation | 140 bp, 200 bp |
| Phase-informative physical molecules | 1, 4 |
| Marginal alternate reads per event | 5, 9 |
| Insert standard deviation | 5 bp, 25 bp |

Fixed values are read length 100 bp, insert mean 260 bp, k=20, path interval
120:480, exact Q40 bases, and Top-K=8. Event substitutions occur at full-context
positions 200 and 200 plus the frozen separation.

The phase-observable arm has the requested number of alternate fragments whose
first and second mates cover the first and second events. Remaining marginal
alternate reads are single-ended. The unlinked arm contains those exact same
oriented read sequences and qualities but gives each end a distinct molecule
identity. Thus both arms have identical per-event sequence evidence. The
matched-major-only arm preserves the phase arm's observation topology and
coordinates but draws all bases from the major sequence.

An explicit zero-weight relation may connect the two event components for
post-hoc combination evaluation in every arm. It contains no evidence atom and
cannot change a score or candidate. It only makes the otherwise independent
event assignments visible in one local Top-K block.

## Frozen responses and checks

The primary response is the within-block difference between phased and
unlinked exact-truth-combination competitor margins. Secondary responses are
truth-combination rank, the 1-to-4 molecule monotonic response, equal-conflict
multi-interpretation retention, matched-major-only safety, per-molecule phase
mass, relation evaluation multiplicity, local state size, runtime, and peak
RSS.

The run stops for discussion if any requested event is unobservable, any truth
combination is lost from Top-K, a matched-major-only arm creates an alternate
event, candidates change, one molecule contributes more than one unit of phase
mass, a phase relation is evaluated more than once, upstream evidence is
rescored, or a state/resource gate fails. A fixture-only problem may be repaired
without changing the frozen biological comparison.

Because the three source contexts are the independent units, factorial rows and
technical repeats support mechanism development only; they must not be counted
as independent biological validation samples.
