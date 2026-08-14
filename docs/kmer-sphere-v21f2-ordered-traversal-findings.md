# V21f2 findings: ordered fragment traversal

Issue: https://github.com/bioinfo-truth/helixatlas/issues/32

V21f2 crossed the algorithmic accuracy target but did not pass its complete contract.
The selected configuration recovered 45/54 fully observable positives (83.3%), with
36/36 non-repeat and 9/18 repeat paths exact.  No-target reporting was 0/54 and peak
RSS was 0.34 GiB.  This improves V21f from 42/54 and repeat recovery from 6/18.

Correct and broken mate associations both recovered 45/54, so the preregistered
strict pairing-gain gate failed.  The result is therefore recorded as `passed: false`;
the 83.3% accuracy does not silently waive the failed mechanism gate.

## Interpretation

Ordered single-mate traversal is a strong copy-number observation.  The selected
weight is only 0.25; larger weights begin to over-rank error-containing spans and
regress non-repeat recovery.  At the selected setting, an observed mate containing
the complete candidate entrance-to-exit sequence resolves three additional repeat
cells without a specificity cost.

The zero pairing gain is expected for this benchmark geometry rather than evidence
that V21e was spurious.  The local truth path is about 100 bp while each mate is 150
bp.  Once one mate spans the complete path, relinking its partner cannot add sequence
information.  V21e previously demonstrated pairing value before ordered spans were
used.  Pairing should instead be tested in a separate stratum where the path exceeds
one read and neither mate alone contains the complete traversal.

Reserved-heldout outcomes remain sealed and V21g stays blocked.  The next contract
must stratify evidence by identifiability: short paths test ordered single-read
traversal; long paths test correct-versus-broken pair gain.  Only a joint pass should
open V21g.

