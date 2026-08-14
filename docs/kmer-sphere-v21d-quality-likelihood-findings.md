# V21d findings: quality-aware error likelihood

Issue: https://github.com/bioinfo-truth/helixatlas/issues/21

V21d passed every development gate.  On the 54 fully observable positive cells,
the selected quality-aware configuration recovered 39/54 exact paths (72.2%),
versus 24/54 (44.4%) for the locked V21c control.  Pooled substitution and
donor-segment recovery rose from 22/36 to 36/36; tandem-repeat recovery rose from
2/18 to 3/18.  No-target alternate reports fell from 36/54 (66.7%) to 0/54.

The selected configuration requires at least two independent fragments, uses a
quality score weight of 0.05, and requires multiple-testing-adjusted quality log
odds of at least 2.0.  It retains the V21c beam-64, repeat-40, copy-deviance-3.0
state.  Mean elapsed time increased from 20.1 ms to 104.6 ms per development cell;
peak RSS was 0.33 GiB.

## Mechanistic interpretation

V21c showed that graph expressivity explained a small part of repeat failure.  V21d
shows that evidence modeling was a much larger general bottleneck.  The old solver
allowed one fragment to create many candidate-specific k-mer edges and then treated
edge count as path support.  V21d collapses those edges within fragment, scales by k,
uses the retained Phred values, and charges for the searched graph size.  This both
removes one-base error paths and improves ranking of coherent observed alternates.

The result remains development-only and conditional on complete observability at a
favorable 4x alternate depth and 220 bp fragment mean.  Constant calibrated qualities
in the controlled simulator do not cover empirical quality cycles, systematic errors,
or platform shifts.  Repeat recovery remains only 16.7%, so the overall 80% target has
not yet been reached.  Reserved-heldout outcomes remain sealed.  V21d licenses the
quality model for V21e paired-fragment geometry development; it does not promote a
caller or unblock V22.

