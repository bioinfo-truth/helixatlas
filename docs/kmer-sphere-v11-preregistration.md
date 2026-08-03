# K-mer sphere v11 independent-oracle and full-depth breadth preregistration

Status: frozen on 2026-08-03 before opening any V11 oracle comparison or
full-depth breadth library outcome.

## Questions

V11 addresses two limitations identified after V10:

1. Does an independently implemented exact-string oracle reproduce the numeric
   canonical-code scanner, rather than merely sending the same scanner through
   two I/O paths?
2. Does the locked `sparse_o8_t8_c050` caller retain 0.5x sensitivity when
   materialized full-depth FASTQ is expanded from two targets to all 19 frozen
   v8 neighborhood representatives?

All v7/v8 neighborhoods, 249 anchors, 10,553 marker occurrences and the v8b
caller remain immutable. V11 does not authorize terminal-strain or open-world
claims.

## Independent oracle arm

The independent oracle is applied to the 19 frozen V9 gzip FASTQ libraries.
It decodes each frozen canonical marker code into a 31-base DNA string, adds
its reverse complement, constructs an Aho--Corasick exact-pattern automaton,
and scans R1/R2 strings directly. A pair supports an anchor once when matched
patterns span at least two marker islands.

This implementation cannot import or call V9's numeric `scan_pairs` function.
It may share only immutable marker definitions, FASTQ parsing and the locked
library aggregation rule. The comparison unit is a complete V9 library. Every
one of 249 anchor counts and every call must match the previously recorded
numeric result in all 19 libraries. Input FASTQ checksums and pair totals must
also match.

The oracle is algorithmically independent at the sequence-matching layer. It
is not a coordinate oracle and therefore does not independently validate the
fragment materializer's source-coordinate logic.

## Full-depth breadth arm

The biological units are the 19 frozen v8 representatives: all five HDE06
members and 14 HDE04 representatives spanning all 13 HDE04 submitter cohorts.
Each produces one independently seeded materialized library containing the
member at 0.5x and DSM 18205 background at 9.5x. Read length is 150 bp, insert
length 350 bp and substitution error 0.2%.

Four full-depth boundary controls use the first two frozen nearest-outside
genomes for each label at 10x. Two belong to the opposite neighborhood and
must call only that independently frozen label; two lie outside both and must
abstain. Thus specificity is evaluated per absent label rather than requiring
every boundary genome to be globally negative.

One v8 HDE04 representative is no longer current in the V10 RefSeq snapshot.
It remains included because membership and representatives were frozen before
V11; current-catalog status is reported as a stratification variable and is
not an exclusion rule.

## Frozen gates

The independent-oracle arm passes only if:

- all 19 V9 R1/R2 checksums and parsed pair totals reproduce;
- all 4,731 library-by-anchor counts match the numeric scanner; and
- all 19 independent-oracle calls match the frozen V9 calls.

The breadth arm passes only if:

- all 19 low-abundance member libraries call exactly their expected label;
- every represented submitter cohort has a call;
- all four boundary controls return exactly their independently frozen truth,
  giving zero absent-label false calls;
- manifest and parsed pair totals, 249 anchor counts and calls agree within
  every materialized library;
- all 23 libraries complete and peak RSS remains below 16 GB.

V11 advances only if both arms pass. Thresholds, markers, representatives,
controls and seeds cannot change after outcomes are opened.

## Required reporting

The report must show individual libraries, not only averages. Required figures
include independent-vs-numeric anchor counts, per-representative occupancy and
mass relative to thresholds, concentration/effective-anchor diagnostics,
boundary-control outcomes, resource usage and explicit evidence-quality
limitations. Figures use a colorblind-safe palette and are exported as both
high-resolution PNG and vector PDF.
