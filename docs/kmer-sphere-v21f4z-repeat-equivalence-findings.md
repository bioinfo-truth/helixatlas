# V21f4z findings: repeat path equivalence

## Decision

V21f4z passed every frozen fresh-confirmation gate.  Unresolved tandem-repeat
paths can be reported as stable evidence-equivalence classes without forcing an
arbitrary representative.  Multiplicity-adjusted depth bands produced no new
split in development or confirmation, so depth is a negative discriminator for
the current short-read geometry.  V21g remains sealed.

## Representation

For a one-path minimum explanation, every complete sphere walk covering the same
compatible event/linkage mask becomes one class.  The result contains a stable
class hash, all member hashes, variable sequence intervals, invariant-base
fraction, and member count.  A minimum requiring multiple paths is reported as a
path-set equivalence; linkage-insufficient evidence remains abstention.

This output distinguishes “the strain-specific path is known” from “the reads
prove this family of copy/order paths but cannot distinguish its members.”

## Revealed development

Among the 22 V21f4y identity-observable cells, six had multi-member single-path
classes and the remaining unresolved case required a multi-path set.  Truth was
present in the reported unique/equivalence members for 19/22 cells.  Every true
multi-member class had depth-MAD margin exactly zero.  The frozen 0.5 margin
therefore split zero classes and introduced zero incorrect identities.

## Fresh confirmation

Eight new loci were selected in four genome blocks, one predicted-high and one
companion per genome, with two nested positive draws and three controls per locus
for 40 cells.

| Endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| High identity-observable | 5 | at least 4 | pass |
| Companion identity-observable | 5 | at least 4 | pass |
| Truth in unique/equivalence class | 9/10 = 0.90 | at least 0.80 | pass |
| Incorrect unique selection | 0 | 0 | pass |
| Control unique selection | 0/24 | 0 | pass |
| Bound exceeded | 0 | 0 | pass |
| Reference candidates | 0 | 0 | pass |

Within the ten observable positives, six already had one evidence-equivalent
member, three retained a repeat equivalence class, and one required a multi-path
set.  No multi-member class was split by depth band.  Peak RSS was below the
frozen 2 GiB bound.

## Interpretation

The positive result is the correctness and stability of the uncertainty object,
not increased exact-sequence sensitivity.  For these tandem repeats, alternative
copy/order walks have the same supported event set, fragment linkage, and
multiplicity-adjusted local depth.  The data therefore do not justify selecting
one sequence.

The next informative intervention should add a genuinely new coordinate scale:
longer reads/fragments, a wider entrance-to-exit corridor, or an external
reference anchor.  Further depth-band threshold tuning is not justified.  Before
V21g, the unique/equivalence output must also be integrated with the existing
presence/artifact gate so a structurally unique but biologically unobservable
path cannot become a production H1 call.
