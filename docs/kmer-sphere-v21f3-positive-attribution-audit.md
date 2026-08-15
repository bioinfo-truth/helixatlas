# V21f3 positive-development attribution audit

Status: explicitly post hoc, development-only diagnostic.  No confirmatory gate
was changed and no reserved-heldout outcome was opened.

Issue: https://github.com/bioinfo-truth/helixatlas/issues/35

## Scope and reconciliation

The audit independently recomputed all 108 V21f3 pair-informative long-path
cells and exactly reconciled their outcomes with the committed development
artifact.  Across all 162 long two-strain cells, 12 were exact, 129 reconstructed
the wrong path, and 21 abstained.  The pair-informative subset contained 11
exact, 95 wrong, and two abstentions.

## Failure attribution

| Context | Eligible | Exact | Wrong | Abstain | Wrong major anchor | Strict major-like leakage |
|---|---:|---:|---:|---:|---:|---:|
| Substitution | 38 | 1 | 36 | 1 | 0 | 0 |
| Tandem repeat | 32 | 4 | 27 | 1 | 13 | 12 |
| Donor segment | 38 | 6 | 32 | 0 | 0 | 0 |
| **Total** | **108** | **11** | **95** | **2** | **13** | **12** |

Using all 97 non-exact outcomes as denominator, dominant-anchor error accounts
for 13.4%.  Strict major-like leakage accounts for 12.6% of the 95 wrong calls.
These are real but localized effects: all 12 strict leakage cases occur in
gapped tandem-repeat cells, including 8/10 wrong `gapped_narrow` repeat calls.
No abutting cell showed strict leakage.

The pattern replicated across all six development genomes.  Genome-level anchor
error ranged from 6.25% to 21.43% of failures.  Among tandem-repeat wrong calls,
major-like leakage ranged from 25% to 100%, with a genome macro mean of 48.53%.

Most errors outside repeats are not major-path substitutions.  Median edit
distance from the wrong reported sequence to `(major, truth)` was `(23, 2)` for
substitution, `(28, 28)` for tandem repeat, and `(31, 1)` for donor segment.
Wrong-call supporting-fragment totals likewise favored the alternate source in
substitution (63 major versus 214 alternate) and donor cells (43 versus 213),
while tandem repeats favored major (132 versus 85).

## Post-hoc comparator

Replacing the inferred dominant anchor with the actual major sequence is an
oracle diagnostic, not an authorized caller.  It ranked truth first in only
6/97 failures and within the top five in 31/97; an exact-style call resulted in
5/97.  All material changes were tandem-repeat cases, and all 12 strict leakage
calls were demoted to rank 20 or worse.  Thus a parallel major basin is a useful
repeat/gap remediation, but it is not a global solution.

## Decision

V21f4 should pursue two complementary mechanisms:

1. a repeat/gap-specific parallel major-path basin; and
2. a global candidate-independent likelihood in which every eligible fragment
   contributes alternate, major, or explicit background/non-mapping evidence.

The first implementation slice, V21f4a, tests a sparse fragment-by-pathlet
embedding.  It keeps paired mates in one row, suppresses singleton error pathlets,
and preserves a direct decoding from every feature back to a connected k-mer
sphere walk.  It is a representation feasibility test, not a production caller
qualification.

