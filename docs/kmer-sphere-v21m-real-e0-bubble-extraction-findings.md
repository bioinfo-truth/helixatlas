# V21m real-E0 bubble extraction audit findings

Issue: [#112](https://github.com/bioinfo-truth/helixatlas/issues/112)

## Decision

The frozen audit stopped the automatic issue chain: 19 of 21 checks passed, but
the exact-provenance ordering check and reported-RSS check failed. Both failures
are audit implementation defects rather than biological or path-inference
failures. The failed result remains immutable; no threshold, fixture, compiler,
or result repair was performed.

## Extraction result

| Component | Extracted events | Local relations | V21l result |
|---|---:|---:|---|
| *K. pneumoniae* V21k false H1 | 1 event from 21 edges; 2 Q27 alternate / 7 major reads | 0 | unresolved; no H1 |
| *S. enterica* V21k false H1 | 1 event from 21 edges; 2 Q27 alternate / 6 major reads | 0 | unresolved; no H1 |
| *S. aureus* real positive | 3 events from 24, 16, and 1 edges | 2; connected component | compound events preserved; eligible single-base event unresolved |

The two false bubbles were reconstructed at coordinates 349 and 380. The
*K. pneumoniae* alternate provenance was exactly `major:9/R2` and
`major:15/R2`. The positive events appeared at coordinates 265, 292, and 314
with 24, 23, and 1 divergent bases. All three factors were evaluation-only
truth-path edge subsets. No factor abstained.

Reversing input order, renaming every pair, and adding an exact duplicate read
left the semantic hash unchanged. Replacing the positive events' read
associations with disjoint identifiers preserved their marginal support counts
but removed both local relations. This confirms that the relation signal comes
from shared observed-read provenance rather than event abundance alone.

No paired relation was manufactured in these local cells. Event proposal did
not inspect pair identity, and the compiler used no path materialization,
reference candidate, or rank pruning. Maximum stored observation state was 20
and maximum cell time was 0.477 seconds.

## The two audit defects

### Provenance ordering

The frozen expected list was `major:9/R2, major:15/R2`; the deterministic code
emitted ordinary lexical order `major:15/R2, major:9/R2`. The sets are exactly
equal. Read identity and biological provenance are correct, but an order-sensitive
gate was used for an unordered scientific quantity.

### RSS units

On macOS, `resource.ru_maxrss` is bytes. V21m divided by `1024**2` and labeled
the result GiB, producing values from 387.5 to 400.6. Applying the repository's
existing platform-aware conversion gives 0.378 to 0.391 GiB, below the frozen
1 GiB gate. The failed artifact is retained as recorded rather than rewritten.

## Proposed remediation boundary

A V21m2 audit-only correction would be allowed to change exactly two things:

1. compare provenance as canonical set content, or freeze the same lexical order
   emitted by the compiler;
2. reuse the repository's established `ru_maxrss` conversion.

It must reuse the same three cells, event compiler, likelihood, expected event
rows, semantic hashes, and all other thresholds. Only a newly frozen pass would
authorize the full development replay issue. Because the preregistered anomaly
rule fired, #112 remains open and no next issue was created automatically.
