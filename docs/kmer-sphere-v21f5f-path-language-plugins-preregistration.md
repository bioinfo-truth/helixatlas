# V21f5f PathLanguage constraint-plugin kernel

Issue: https://github.com/bioinfo-truth/helixatlas/issues/90

## Question

Can path equivalence become the primary immutable inference state, with short
reads, paired geometry, quality evidence, references, and long reads supplied as
plugins, without changing the established V21f5d/e biological conclusions?

## Design

This is a behavior-preserving architecture experiment with two strata.

1. Synthetic contracts isolate algebraic semantics: permutation of plugins,
   repeated application, contradictory bases, open- versus closed-world
   references, and compatible/incompatible long reads.
2. The two revealed-label V21f5d positive read sets form biological replay units.
   Their existing conditional classes are decomposed into a hard denoised-base
   plugin, an ordered paired-pathlet/fragment-geometry plugin, and a soft quality
   evidence plugin. All six plugin orders are applied to the same initial
   entrance-to-exit language.

The biological replay supplies no truth or reference path to any plugin. Truth
is used only after inference to check membership.

## Fixed semantics

- Membership and state hashes exclude application order and provenance.
- Hard constraints intersect membership.
- Ordered noisy short-read pathlets and fragment intervals remain relational
  constraints; their denoised base consequence is a separate hard plugin.
- Soft evidence and open-world references change state/provenance but cannot
  remove a member.
- Closed-world references intersect an explicitly declared path panel.
- Hard long-read pathlets may fix bases and may expose a reference conflict.
- Reapplying an identical plugin deduplicates its semantic constraint while
  retaining an audit application record.
- Empty languages report conflict constraint IDs and become caller abstentions.

## Frozen gates

- Synthetic membership and state hashes are invariant across every tested order.
- A repeated plugin changes neither hash.
- Contradictory hard bases yield an empty language with both constraint IDs.
- Open-world reference leaves membership unchanged; closed-world reference can
  converge to one member.
- Compatible long-read evidence converges and incompatible long-read/reference
  evidence yields an explicit empty language.
- Wide and overlap biological replays are order invariant and idempotent.
- Wide remains truth-compatible conditional; overlap remains exact truth.
- V21f5e caller outputs remain conditional and unique respectively.
- Biological replay uses zero reference candidates, deterministic output, and
  the full unit suite passes.

## Attribution boundary

An exploratory audit showed that extending the old flank from 80 to roughly 200
bases leaves both known wide proposal misses at H0: their truth path is absent
from the frontier. This experiment therefore certifies the plugin kernel before
adding candidate-free residual-pathlet discovery. It does not claim H0 rescue,
arbitrary variable-length paths, complete wildcard-walk enumeration, or access
to the sealed V21g panel.
