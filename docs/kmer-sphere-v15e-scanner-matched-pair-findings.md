# K-mer sphere V15e scanner-matched pair findings

## Executive conclusion

V15e passed every frozen feasibility, topology and caller gate.  The exact V15b
same-pair feature is sensitive to mate association on materialized held-out reads:
with the same individual read strings and the same complete branch-count vector,
the V15b flank composite called all 8 intact blocks and rejected all 8 mate-
deranged blocks.  The matched branch-only rule called both arms in all 8 blocks.

This closes the definition mismatch exposed by V15d.  It demonstrates that V15b's
implemented signal is genuine pair-level branch--side-flank co-occurrence; it does
not demonstrate that strict cross-mate topology is common, nor that the flank rule
improves unselected natural-sample accuracy.

![V15e summary](../results/kmer_sphere_v15e_scanner_matched_pair_summary.png)

## Frozen design

The [preregistration](kmer-sphere-v15e-scanner-matched-pair-preregistration.md) was
committed before candidate extraction.  It froze:

- all 16 held-out V15a positive FASTQs at 0.5x and four strict-negative donors;
- immutable V14 branch signatures, V15b flank markers and caller thresholds;
- the exact V15b same-pair eligibility definition, with no requirement that branch
  and flank evidence occupy different mates;
- deterministic six-anchor combination and cyclic mate-derangement search;
- eight genome-by-context blocks, selecting one of two technical seeds per block;
- paired intact/deranged 1,000-pair mini-libraries and all pass/stop gates.

The source panel and code were committed as `117880f` before reading candidate
availability.  FASTQ seeds are technical availability replicates; the four genomes
are the biological units.

## Candidate and feasibility results

The scanner parsed 2,116,608 materialized read pairs and found 219 eligible pairs
covering 8--17 distinct branch anchors per source FASTQ.  This compares with 137
strict cross-mate anchor/side opportunities in V15d.  All 16/16 sources were
constructible under the exact V15b definition, so all 8/8 genome-by-context cells
passed the preregistered feasibility gate.

The contrast with V15d is informative:

| Audit | Pair definition | Eligible inventory | Feasibility |
|---|---|---:|---:|
| V15d | branch fully phased in one mate; flank exclusively in the other | 137 anchor/side opportunities | 12/16 FASTQs |
| V15e | V15b branch/flank co-occurrence anywhere in the same pair | 219 pairs | 16/16 FASTQs; 8/8 cells |

Thus the V15d stop was caused by its stronger physical-topology requirement, not by
absence of V15b-compatible pair evidence.

Transformability was not equally easy in every source.  Most sources found a valid
construction early, while one source required evaluating 7,383 six-anchor sets;
across all sources the frozen search evaluated 303,886 mate derangements.  This
heterogeneity is another reason not to interpret selected constructs as an estimate
of natural signal prevalence.

## Paired caller result

Each block contained six selected branch-bearing pairs and 994 identical marker-
clean negative filler pairs.  The deranged arm cyclically reassigned one mate while
preserving the unordered set of all read strings.

| Treatment | Blocks | Branch o6/t6 calls | Flank-composite calls | Median left links | Median right links |
|---|---:|---:|---:|---:|---:|
| intact linked | 8 | 8 | 8 | 3.5 | 3.0 |
| mate deranged | 8 | 8 | 0 | 0.0 | 1.0 |

All eight paired blocks also satisfied:

- exact equality of the complete branch-count vector;
- exact equality of the unordered read multiset;
- six occupied anchors, six phased fragments and concentration 1/6 in both arms;
- no production eight-anchor baseline calls, as intended by construction;
- no absent-label calls and no donor-filler marker violations;
- full discrimination in both contexts for all four held-out genomes.

## What the result establishes

1. **The V15b implementation measures pair association.**  Library-wide branch and
   flank density alone cannot explain the result because individual reads and branch
   vectors are fixed within block.
2. **The relevant signal is broader than strict cross-mate continuity.**  Branch or
   flank markers may occur in either mate or within one read; V15b only asks whether
   they co-occur in the same pair and anchor.
3. **The V15c mechanism transports to realistic read strings.**  Substitutions,
   orientations and FASTQ materialization did not abolish the controlled effect.
4. **V15d and V15e are consistent.**  V15d tested a rarer physical subtype and
   stopped on availability; V15e tested the deployed scanner definition and passed.

## What the result does not establish

The construction search deliberately required intact pairs to pass and deranged
pairs to fail.  The subsequent caller counts therefore verify exact execution and
control invariants, but are not an unbiased estimate of effect frequency or accuracy.
V15e also uses simulated fixed-insert reads from only four genomes and fixes branch
bandwidth at six.  It cannot justify production promotion, quantify open-world
specificity, or prove that side-flank evidence adds sensitivity beyond branch-only
evidence on ordinary full libraries.

## Recommended next step

The next decisive experiment should stop selecting pairs by caller outcome.  Use
unmodified full FASTQ libraries from a larger panel of target strains and very close
non-target strains, scan all observed branch--flank links, and preregister outcomes at
the genome level.  The primary questions should be:

1. whether natural target genomes consistently show two-sided link breadth near true
   branch anchors;
2. whether close non-target genomes with relaxed six-anchor branch evidence lack that
   two-sided continuity; and
3. whether link breadth and branch bandwidth improve specificity at fixed sensitivity
   across depth, insert-size and sequencing-error strata.

That experiment would test prevalence and discrimination rather than constructibility,
which is the remaining evidence needed before reconsidering the production caller.

## Artifacts

- Preregistration: `docs/kmer-sphere-v15e-scanner-matched-pair-preregistration.md`
- Frozen panel: `results/kmer_sphere_v15e_scanner_matched_pair_panel.json`
- Candidate inventory: `results/kmer_sphere_v15e_scanner_matched_pair_inventory.json.gz`
- Execution contract: `results/kmer_sphere_v15e_scanner_matched_pair_contract.json`
- Validation result: `results/kmer_sphere_v15e_scanner_matched_pair_validation.json`
- Summary figure: `results/kmer_sphere_v15e_scanner_matched_pair_summary.png`
- Code: `kmer_sphere_v15e_scanner_matched_pair.py`

