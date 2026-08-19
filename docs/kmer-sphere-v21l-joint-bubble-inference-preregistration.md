# V21l joint sphere-bubble inference preregistration

Issue: [#111](https://github.com/bioinfo-truth/helixatlas/issues/111)

## Question

Can an explicit joint error-versus-minor-path model prevent isolated replicated
errors from supporting strain presence while allowing multiple path-linked
bubbles to converge on a biological explanation?

This is an outcome-informed targeted mechanism experiment after V21k. It is not
a full development replay or independent qualification.

## Frozen model

Each bubble is one event regardless of how many overlapping k-mer edges it
contains. Alternate support counts independent source molecules, not edges.

The error hypothesis uses the same-substitution probability `10^(-Q/10)/3` and
an exact binomial likelihood. An explicitly supplied sphere path relation may
share one latent minor abundance across its bubbles using a Beta(1,9) integrated
likelihood. The log prior for one new minor path is -14. A relation requires at
least two bubbles plus either two shared molecules or two paired links. Each
paired link contributes one log unit. Biological/error decisions require a
five-log-unit margin; otherwise the result is unresolved.

Single bubbles can never independently prove strain presence. Unresolved events
remain in the input equivalence class but do not emit H1. Relations and paired
links cannot create bubble events or paths.

## Frozen cases and gates

The bubble/path component is the experimental unit. Seven cases are fixed:

1. V21k *K. pneumoniae* false bubble: 7 major, 2 Q27 alternate molecules,
   one event and two pair opinions -> unresolved, no presence.
2. V21k *S. enterica* false bubble: 6 major, 2 Q27 alternate molecules,
   one event and two pair opinions -> unresolved, no presence.
3. Evidence-matched true single SNP: identical 7:2/Q27 observation -> unresolved,
   because the data are locally indistinguishable.
4. Three 7:2/Q27 bubbles supported by the same two molecules -> biological path.
5. Two distant 7:2/Q27 bubbles connected by two paired links -> biological path.
6. Three evidence-matched bubbles without a path relation -> unresolved events,
   no presence.
7. One 7:2/Q10 bubble -> error-favoring, no presence.

Require every expected opinion, deterministic order invariance, output subset
semantics, unresolved preservation, zero path creation, rank pruning, or
reference candidates, and at most seven event states.

## Stopping rule

Run once and publish without changing priors, margins, linkage rules, or fixtures.
A pass authorizes development-only integration as independent plugin opinions at
the common merge barrier. It does not authorize a full replay until extraction
from real E0 bubbles is audited.
