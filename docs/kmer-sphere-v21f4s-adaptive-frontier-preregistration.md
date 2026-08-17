# V21f4s preregistration: saturation-triggered adaptive fragment frontier

## Question

V21f4r recovered three of six known beam-pruned truth paths at a 512-state
portfolio bound.  A post-outcome diagnostic recovered the remaining three at
768 states, and every miss had saturated the original bound.  V21f4s asks the
narrow prospective-development question: does a truth-independent saturation
trigger reproduce that recovery without weakening artifact-aware presence?

## Experimental boundary

- The V21f4q and V21f4r positive rows are revealed development data.  They can
  confirm the proposed mechanism but cannot estimate prospective performance.
- The six beam-pruned cases, 36 retention cases, one H0 label-swap case, and 22
  previously multi-fragment H1 cases are fixed from the V21f4r contract.
- Fresh no-target, systematic-error, and chimera controls are generated with
  technical seeds `2026082001` and `2026082002`.  Their opaque cell identifiers
  change the deterministic read draws and are frozen before outcomes.
- The reserved V21g heldout accessions remain sealed.
- Evaluation units are genome/locus/sample instances.  Frontier paths and
  evidence blocks are correlated observations, not independent replicates.

## Frozen mechanism

1. Run the unchanged fragment-aware portfolio at a 512-state beam bound.
2. If and only if its retained-state peak reaches 512, rerun the same observed
   graph at a 768-state bound.
3. Select the second result after expansion; otherwise retain the initial result.
4. The trigger cannot inspect truth sequence, truth membership, candidate rank,
   sample label, or the downstream presence decision.
5. Keep the V21f4r artifact-aware presence and component-set logic unchanged.

The adaptive pass is still bounded.  It does not enumerate reference strains
and does not use a permutation null.

## Frozen gates

- recover all 6/6 known beam-pruned truth paths;
- retain truth in at least 34/36 previously successful frontiers;
- retain the H0 label-swap truth in the component set (1/1);
- retain artifact-aware H1 in at least 11/22 previous multi-fragment H1 rows;
- promote zero old single-fragment-eligible rows to H1;
- produce zero H1 calls in each fresh control class and zero false unique calls;
- every adaptive expansion must correspond to initial saturation, and every
  saturated initial run must expand;
- selected frontier width is at most 768, peak RSS is below 2 GiB, execution is
  deterministic, and reference-candidate count remains zero.

## Stopping rule

A pass authorizes a separately frozen fresh-locus validation of this complete
proposal-plus-presence mechanism.  A failure returns to development.  Neither
outcome opens V21g or constitutes a production-caller claim.

