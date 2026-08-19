# V21f6h implicit minimum paired-witness findings

V21f6h is a retained failed development calibration. The V21g heldout panel was
not opened.

The representation removed combinatorial abstention and strengthened the
paired-read signal: correct-link genome-macro truth-containing recovery was
0.500, broken-link recovery was 0.111, and the difference was +0.389. Every
context was non-negative (substitution +0.667, tandem repeat +0.333, donor
segment +0.167). No-target H1 was 0, with no wrong exact call, source reuse,
rank pruning, reference candidate, or resource-bound outcome. The frozen short
endpoint remained 0.833 genome-macro exact, 1.000 non-repeat exact, and 0
no-target false alternate.

The run nevertheless failed its unchanged runtime gate: the slowest cell took
36.62 seconds against a 10-second limit. A profile on the disclosed development
seed localized the cost to repeatedly rebuilding and scoring the same
two-factor Cartesian placement products; one 10-factor/15-witness cell spent
32.43 seconds in joint inference versus 4.33 seconds in proposal discovery.

This failure therefore does not weaken the paired-witness biological result. It
identifies a representation-level execution defect: witness alternatives share
the same base language and factor states, but V21f6h solved each through the
generic Python component loop. The next calibration may vectorize and share
that exact two-factor scoring computation, but may not alter evidence,
thresholds, witnesses, gates, or the sealed heldout panel.
