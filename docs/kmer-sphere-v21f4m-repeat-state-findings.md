# V21f4m findings: denoised tandem-repeat states

Issue: https://github.com/bioinfo-truth/helixatlas/issues/50

## Outcome

V21f4m passed every frozen mechanism gate. The V21f4l tandem positive still
enters inference as 32 raw linear paths and truth still has raw paired rank 12.
After fragment-level event denoising, all 32 paths map to one denoised sequence
class whose representative is truth. The matched no-target remains
presence-non-identifiable and emits no repeat-state report.

This is not evidence that short reads uniquely resolve every tandem repeat. It is
evidence that the particular V21f4l failure was caused by singleton read errors
being promoted to separate linear paths, rather than by 32 independently supported
biological repeat traversals.

## Denoising attribution

Across the 31 non-center raw paths, 72 base-deviation events were examined. Every
event was supported by exactly one physical fragment, every supporting base had
the simulator's constant Q27, and every event failed the frozen requirement for
two independent fragments. No event survived denoising.

| Quantity | Result |
|---|---:|
| Raw tandem paths | 32 |
| Raw truth paired rank | 12 |
| Candidate deviation events | 72 |
| Events with one independent fragment | 72/72 |
| Events with at least two fragments | 0/72 |
| Retained events | 0 |
| Denoised sequence classes | 1 |
| Top-class raw members | 32 |
| Top-class aggregated paired mass | 0.99999999999999 |
| Top-class representative | truth |

The center allele at each rejected event had 4--20 independently matching
fragments, while each alternate allele had one. This directly confirms the
proposed DADA2-like mechanism: the high paired likelihood of a near-truth path
came from fitting a fragment-specific error, not from independently replicated
support for a new sequence state.

The posterior mass above is an aggregation of the old raw-path softmax mass. It
must not be interpreted as a calibrated 100% biological probability. Calibration
requires multiple loci, empirical qualities, and systematic-error controls.

## Repeat depth and flow

The denoised representative contains an exact 10-bp motif repeated five times.
Repeat-specific junction tokens have mean observed depth 1.778 and the ten
repeat-cycle token families contribute mass 65. The frozen overdispersed flow
model reports:

| Copy number | Posterior |
|---:|---:|
| 4 | 0.0918 |
| 5 | 0.1932 |
| 6 | 0.2058 |
| 7 | 0.1765 |
| 8 | 0.1399 |
| 9 | 0.1080 |
| 10 | 0.0828 |

Copy numbers 2--3 receive approximately zero mass, but the 95% credible set is
4--10 and the MAP is 6 rather than the true 5. Depth therefore contributes useful
lower-bound information but does not justify a unique copy count in this sparse,
mixed-strain cell. This is the desired behavior: preserve the bounded state and
wait for stronger insert-length, reference-prior, or long-read evidence rather
than manufacture exact certainty.

## Explicit multi-explanation boundary

The process controls distinguish a copy-number credible set from an observational
equivalence class:

- high junction depth returns the unique copy set `{5}`;
- low junction depth returns `{3,4,5,6,7,8,9,10}`, which contains truth but remains
  deliberately broad;
- two different strings with identical entry, exit, repeat family, copy support,
  denoised-event signature, and length signature remain two members of one
  multi-explanation class.

The output model can therefore report strain-path presence and a resolved
entry/repeat/exit corridor while abstaining on the exact member string. Reference
or long-read evidence can later refine the same state instead of replacing the
data structure.

## Boundaries and limitations

- This is one development genome, one tandem locus, one abundance, and one
  technical seed. It is mechanism evidence, not a repeat-caller accuracy estimate.
- Simulator qualities are constant Q27. The result tests independent-fragment
  abundance more than empirical quality discrimination.
- The current event bridge uses exact centered 21-mers. Indels, imperfect motifs,
  long repeat units, context-dependent errors, and placement-equivalent mutations
  need separate validation.
- PCR/optical duplicates are not simulated. Production independence must mean
  molecules, not merely different FASTQ identifiers.
- The raw-edge-leading center happens to be truth in this case. A future iterative
  partition model must verify that center selection remains stable when the
  dominant raw path itself contains a systematic error.
- Cycle k-mers and neighboring observations are correlated; the deliberately
  overdispersed flow posterior is a pilot approximation, not a calibrated copy
  number likelihood.

Reserved-heldout genomes remained sealed, zero reference candidates entered
inference, peak RSS was 0.353 GiB, output was deterministic, and the complete
regression suite passed 251 tests.

## Decision

V21f4m authorizes only a separately frozen multi-locus tandem expansion. The next
experiment should vary motif, copy number, alternate abundance, fragment geometry,
quality profile, and technical seed while scoring three endpoints separately:

1. branch/repeat-family presence;
2. calibrated copy-number credible-set coverage and width;
3. exact path recovery only within the identifiable subset.

Reference priors and long-read spans should be added as explicit evidence channels
after this short-read baseline is frozen, so their incremental information can be
measured rather than assumed.

## Artifacts

- preregistration: `docs/kmer-sphere-v21f4m-repeat-state-preregistration.md`
- implementation: `helixatlas_path/repeat_state.py`
- experiment driver: `kmer_sphere_v21f4m_repeat_state.py`
- frozen contract: `results/kmer_sphere_v21f4m_repeat_state_contract.json`
- development result: `results/kmer_sphere_v21f4m_repeat_state_development.json`
