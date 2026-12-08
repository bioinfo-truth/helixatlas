"""Expose reference-free phase-equivalence classes after retaining source-usable physical bridges."""
from collections import Counter


def with_source_phase_options(joined,annotation):
    """Original phase pointers resolve to the complete immutable candidate/physical role ledger."""
    counts=Counter();output=[]
    for ai,(original,scored) in enumerate(zip(joined.get('allocations',[]),annotation['allocations'],strict=True)):
        phases=[]
        for pi,(ph,pointer) in enumerate(zip(original['phases'],scored['phase_bridge_set'],strict=True)):
            bset=scored['bridge_sets'][pointer]
            all_bridges=set(ph['bridge_ids']);usable=set(bset['usable_roles'])
            if all_bridges!=set(bset['candidate_roles']) or not usable<=all_bridges:
                raise ValueError('Inconsistent original/checked physical bridge roles')
            options=[]
            for oi,o in enumerate(ph['options']):
                # stage4_join.phase_at uses only joint, two-site calls as blockers.
                # Preserve any further blockers from a future producer.
                original_blockers=o['contradicted_by']
                blockers=[n for n in original_blockers if n not in all_bridges or n in usable]
                options.append(dict(candidate_option=oi,paths=o['paths'],remaining_blockers=blockers))
            admitted=[i for i,o in enumerate(options) if not o['remaining_blockers']]
            if sum(not o['contradicted_by'] for o in ph['options'])!=ph['remaining']:
                raise ValueError('Original surviving option count differs from its evidence')
            phases.append(dict(original_phase=pi,original_remaining=ph['remaining'],remaining=len(admitted),
                               candidate_bridge_set=pointer,admissible_option_indices=admitted,options=options))
            counts[len(admitted)]+=1
        output.append(scored|dict(source_phase_options=phases))
    return annotation|dict(allocations=output,source_phase_interpretation='Conditional on verified bridge origins. Original observations, allele marginals, paths and rejected option roles remain available at joined.allocations[a].phases[p].options[o].',
                           summary=annotation['summary']|dict(source_phase_remaining={str(k):v for k,v in sorted(counts.items())}))
