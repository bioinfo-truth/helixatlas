# V21e findings: paired-fragment path compatibility

Issue: https://github.com/bioinfo-truth/helixatlas/issues/22

V21e passed every preregistered development gate.  Under the frozen selection rule,
the strict selected configuration recovered 40/54 (74.1%) fully observable positives
with correct links and 31/54 (57.4%) after R2 association was broken: a 9/54 or 16.7
percentage-point pairing gain.  The V21d control recovered 39/54 (72.2%).  Correct-arm
and broken-arm no-target reporting were both 0/54.  Peak RSS was 0.34 GiB.

The selected configuration uses geometry weight 0.1, a two-SD insert window, and at
least one compatible pair.  Correct-arm context recovery was 17/18 substitutions,
17/18 donor segments, and 6/18 repeats.  Broken-link recovery was respectively 13/18,
14/18, and 4/18.

## Mechanistic boundary

This establishes that mate association contains real information: identical R1/R2
multisets yield different recovery when their association changes, and the direction
favors the true links.  The inferred evidence is path-coordinate FR compatibility,
not a generic pair-ID bonus, and it never spells missing insert bases.

The strict selection also exposes why pair geometry should not be a standalone veto.
It abstained on one substitution and one donor-segment cell that V21d recovered.  A
secondary soft-only configuration (weight 0.1, no minimum compatible-pair gate, two-SD
window) recovered 42/54 correct versus 40/54 broken, retained 36/36 non-repeat recovery,
and improved repeats to 6/18.  It had a smaller pairing contrast and therefore did not
win the preregistered primary ordering, but it is the safer integration candidate for
V21f joint likelihood.

The result remains development-only at 4x alternate depth and 220 bp mean insert.
Reserved-heldout outcomes remain sealed.  V21e licenses both the strict mechanistic
winner and soft-only non-regressing candidate for preregistered V21f integration; it
does not promote a caller or unblock V22.

