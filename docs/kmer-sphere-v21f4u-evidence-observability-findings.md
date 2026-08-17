# V21f4u findings: evidence observability and reconverged histories

## Decision

V21f4u failed one frozen gate and therefore does not authorize another fresh-locus
validation or V21g.  The fresh-seed path-observable proposal recall was 8/9 =
0.889, below the preregistered 0.90 floor.  Every evidence-observability,
selective-presence, identity, artifact-control, and operational gate passed.

The experiment produced two durable advances despite the formal failure:

1. path observability, presence observability, H1 coverage, abstention, and
   conditional identity are now separately defined and measured without exposing
   truth to the caller;
2. the original V21f4t miss was proven to be a reconverged-history pruning defect,
   but a fixed three-history quota did not generalize to the fresh draw.

## Development result

On all 160 revealed V21f4t rows, retaining three histories per active sphere node:

- recovered the one known complete-edge proposal miss;
- increased path-observable proposal recall from 30/31 to 31/31;
- lost none of the 30 baseline truth proposals;
- added one H1, which was the recovered truth component;
- introduced zero new false H1 identities;
- preserved no-target, systematic-error, and chimera H1 counts at zero.

Step tracing supplied a mechanistic explanation.  The known truth path survived
through step 110 of 140.  At step 111 it was global rank 813 among 835 expanded
states but rank three among histories ending at the same k-mer node.  One or two
histories per node failed; three or more recovered truth across beam widths
256--1024.  This justified freezing the minimal quota of three rather than merely
increasing the global beam.

The truth-only evaluation audit separated 31 path-observable cells from 26
presence-observable cells.  Ten path-observable positive cells were not
presence-observable and correctly tended to remain molecule/cycle ambiguous.
This confirms that observing every truth edge is insufficient to prove biological
origin.

## Frozen fresh-seed confirmation

| Endpoint | Result | Gate | Decision |
|---|---:|---:|---|
| Path-observable positives | 9 | at least 6 | pass |
| Presence-observable positives | 5 | at least 4 | pass |
| Path-observable proposal recall | 8/9 = 0.889 | at least 0.90 | **fail** |
| Lost baseline truth proposals | 0 | 0 | pass |
| Presence-observable H1 coverage | 4/5 = 0.80 | at least 0.80 | pass |
| Presence-observable H1 component identity | 4/4 = 1.00 | at least 0.95 | pass |
| Presence-unobservable H1 | 0 | 0 | pass |
| H1-bearing genome/locus units | 4 | at least 4 | pass |
| No-target H1 | 0/8 | 0 | pass |
| Systematic-error H1 | 0/8 | 0 | pass |
| Chimera H1 | 0/8 | 0 | pass |
| Control false unique | 0/24 | 0 | pass |

All four path-observable but presence-unobservable cells abstained rather than
emitting H1.  Every systematic-error control was explicitly
`molecule_or_cycle_ambiguous`; all no-target and chimera controls were
H0-sufficient.  Thus the new denominators describe the intended behavior without
weakening artifact specificity.

Only one of 48 cells triggered 512-to-768 adaptive expansion.  There were no
false or missed saturation triggers, no reference candidates, deterministic
output, and peak RSS of 0.330 GiB.  History-aware caller runtime totaled 5.92
seconds with a 0.080-second median per cell.

## Fresh proposal-miss attribution

The single miss was a presence-observable, interrupted eight-copy path at 0.5x
alternate depth and 220-base insert from `GCF_009494105.1_v21f4t_1`.  Both the
baseline and frozen three-history caller saturated at 768 states and returned H0.

Post-outcome history-quota results were:

| Histories retained per node | Truth proposed | H1 outcome |
|---:|---:|---|
| 0--3 | no | H0-sufficient |
| 4--5 | no | **wrong H1 component** |
| 6, 8, 12, 16 | yes | truth retained in H1 component set |

The posthoc minimum for this instance was therefore six, versus three for the
revealed development miss.  Those results cannot convert V21f4u into a pass.

More importantly, the intermediate wrong-H1 behavior shows that biological
presence evidence cannot repair a truncated identity hypothesis space.  If the
correct coherent path is absent, another supported walk may receive convincing
fragment evidence.  Proposal completeness and presence proof are separate
requirements.

## Interpretation

The fixed three-history mechanism was a correct diagnosis but an over-specific
remedy.  A sphere node is not Markov-complete once fragment/path history matters,
yet the necessary number of histories varies with local reconvergence structure.
Changing the fixed constant to six would repeat the same mistake at a larger
number.

The next mechanism should be locally adaptive:

1. detect nodes where several near-competitive fragment histories reconverge;
2. expand history capacity only at those nodes, bounded by observed history or
   fragment-signature diversity rather than reference-strain count;
3. compare component sets across successive local expansions;
4. emit `search_incomplete_ambiguous` rather than H1 when the component set is not
   stable under the frozen expansion schedule;
5. retain the V21f4u path/presence-observability estimands unchanged.

This is consistent with the sphere representation: compute should scale with the
number of locally ambiguous reconvergence events, not with the theoretical number
of strain sequences.  A small V21f4v development audit should test a 3-to-6 local
history escalation and component-stability certificate on the two known misses,
retention cases, and artifact controls before any further fresh validation.

V21f4t remains a frozen failure, V21f4u is also a frozen failure, and all V21g
accessions remain sealed.

