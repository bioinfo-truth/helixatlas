# K-mer sphere v8b sparse cross-anchor aggregation findings

## Executive conclusion

V8b passed every frozen fresh-seed held-out gate and therefore authorizes the
next experiment: a materialized FASTQ implementation of the same frozen
identity signatures and selected aggregation rule.

The locked rule, `sparse_o8_t8_c050`, calls a neighborhood when exact
multi-island phased fragments occupy at least eight distinct identity anchors,
total at least eight fragments, and no single anchor contributes more than
50% of the mass. On 108 held-out libraries it achieved:

- 14/14 HDE04 and 5/5 HDE06 calls at 0.5x abundance;
- 14/14 and 5/5 calls at standard 3x abundance;
- 14/14 and 5/5 calls at 3x with 1% substitution error;
- both labels in all six dual-positive libraries;
- zero HDE04 calls in 53 libraries where HDE04 was absent;
- zero HDE06 calls in 84 libraries where HDE06 was absent; and
- zero calls across 18 one-anchor, two-anchor and unphased mechanism controls.

The result supports pooling sparse evidence across local branches. It does not
turn globally sparse reads into a naturally dense cloud, distinguish strains
within a neighborhood, or provide independent biological/temporal validation.

## Frozen sequential design

The completed v8 outcomes were explicitly treated as development data. Before
replaying them, v8b froze one baseline and a 27-member grid crossing minimum
occupancy (3, 5, 8 anchors), minimum total phased mass (3, 5, 8 fragments) and
maximum single-anchor concentration (0.50, 0.70, 1.00).

The old 102-library evidence was regenerated exactly from its immutable
assembly phased-start profiles and seeds. The v8 baseline calls matched all
102 recorded calls. Only then were candidate results opened. All 27 sparse
candidates passed development gates, while the baseline reproduced the v8
HDE04 low-abundance failure (7/14). The preregistered tie-break selected the
strictest tied candidate, `sparse_o8_t8_c050`, and stored it in a separate
checksum-locked artifact.

After locking, the same 102 biological designs were resampled with seeds
disjoint from development. Six two-anchor high-mass controls were added,
giving 108 held-out libraries. No held-out result was used to choose or alter
the caller.

## Held-out gate results

| Endpoint | HDE04 | HDE06 | Frozen gate |
|---|---:|---:|---:|
| Standard, 3x + 7x background | 14/14 (100%) | 5/5 (100%) | at least 90% |
| Low abundance, 0.5x + 9.5x background | 14/14 (100%) | 5/5 (100%) | at least 70% |
| High error, 3x at 1% substitutions | 14/14 (100%) | 5/5 (100%) | at least 80% |
| Submitter cohorts with a standard call | 13/13 | 4/4 | all |
| False calls when label absent | 0/53 | 0/84 | zero |

Both labels were recovered from all six dual-positive libraries. All six
one-anchor phased spikes (20 fragments at one locus), all six two-anchor
phased spikes (40 fragments split equally over two loci), and all six
three-anchor unphased spikes abstained. All 108 libraries completed with
0.14 GB peak RSS, well below the 16 GB gate.

The v8 baseline was evaluated descriptively on the same held-out evidence. It
also happened to cross every threshold in this draw, including HDE04 at 11/14
(78.6%) and HDE06 at 5/5 at 0.5x. The selected aggregator nevertheless
recovered all 19 low-abundance libraries and is the only rule entitled to the
confirmatory decision because it was locked before those draws were opened.
This comparison shows improved technical stability, not proof that the old
rule always fails.

## Evidence geometry and band width

At 0.5x, held-out HDE04 libraries occupied 14--35 anchors with 18--43 total
phased fragments. HDE06 occupied 25--39 anchors with 29--47 fragments. Their
largest single-anchor fractions were only 4.3--11.8%, far below the 50% cap.

The effective anchor count ranged from 12.5 to 31.3 for HDE04 and 21.6 to 35.1
for HDE06. Occupied-anchor bandwidth CV ranged from 0.21 to 0.54 and 0.29 to
0.45 respectively. In contrast, the concentrated controls had effective
support at exactly one or two anchors regardless of their high fragment mass.

This is the key mechanism: a true low-coverage neighborhood produces a broad,
sparse band of independent local branch hits. Requiring repeated sampling at
each locus wastes those singletons; pooling across loci preserves them while
the occupancy requirement rejects a narrow high-density artifact.

## What the result does and does not establish

V8b establishes technical feasibility for this frozen finite panel and exact
Poisson-thinned paired-fragment caller. It also validates the user's central
intuition that local branches, not globally separable whole-genome read
clusters, carry the strain-neighborhood evidence.

Three cautions remain:

1. all 27 sparse candidates passed development, so the selected thresholds are
   conservative tie-break settings rather than a uniquely estimated optimum;
2. held-out seeds are independent simulation draws over the same genomes, not
   new biological isolates, sequencing runs or future catalog entries; and
3. Poisson thinning is distributionally exact for this caller but bypasses
   FASTQ parsing, sequencing-quality encoding, read mapping/indexing behavior,
   indels and real laboratory artifacts.

The appropriate next step is therefore a materialized FASTQ equivalence and
pipeline audit, initially on a small locked subset. It should verify that the
full read/index implementation reproduces the Poisson-thinned anchor counts
and `sparse_o8_t8_c050` calls before expanding the panel or claiming calibrated
abundance.

## Reproducible artifacts

- Preregistration: `docs/kmer-sphere-v8b-aggregation-preregistration.md`
- Frozen schedules and candidates:
  `results/kmer_sphere_v8b_aggregation_panel.json`
- Development evidence and all candidate decisions:
  `results/kmer_sphere_v8b_development.json`
- Locked rule: `results/kmer_sphere_v8b_selection.json`
- Held-out evidence and gates: `results/kmer_sphere_v8b_heldout.json`
- Figure: `results/kmer_sphere_v8b_summary.png`
- Implementation: `kmer_sphere_v8b_aggregation.py`
- Tests: `test_kmer_sphere_v8b_aggregation.py`

The aggregation-stage development and held-out runs took 0.03 seconds each
because v8's checksum-locked assembly opportunity profiles were reused. The
complete repository test suite passed after the formal run.
