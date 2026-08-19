# V21f6g long-path calibration findings

Issue: [#35](https://github.com/bioinfo-truth/helixatlas/issues/35)

V21f6g failed two of fifteen frozen gates, so V21g remained sealed. The failure
was computational rather than biological: all accuracy, specificity, pairing,
context, source-independence, and safety gates passed, but two of 72 arm results
abstained at a resource bound and the slowest arm took 12.04 seconds against a
10-second ceiling.

| endpoint | result | gate | status |
| --- | ---: | ---: | --- |
| frozen short genome-macro exact | 0.833 | >=0.80 | pass |
| frozen short non-repeat exact | 1.000 | 1.00 | pass |
| long correct-link truth-containing H1 | 0.333 | >=0.10 | pass |
| long broken-link truth-containing H1 | 0.167 | — | — |
| correct-minus-broken gain | +0.167 | >=0.05 | pass |
| long no-target H1 | 0.000 | <=0.02 | pass |
| resource abstentions | 2/72 | 0 | **fail** |
| maximum cell runtime | 12.04 s | <=10 s | **fail** |

Correct links were non-inferior to broken links in every context: donor +0.167,
tandem repeat +0.333, and substitution tied at zero. No wrong exact sequence,
molecule reuse, rank pruning, or reference candidate occurred. Peak RSS was
0.374 GiB.

The result validates the matching mechanism but rejects exhaustive maximal-set
enumeration as the qualification implementation. The next version must replace
the exponential subset materialization with an implicit minimum independent-pair
witness family. Evidence thresholds and biological gates remain unchanged; a new
technical seed is required. Reserved V21g genomes were not opened.
