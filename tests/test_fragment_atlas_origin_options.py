import unittest
from scripts.fragment_atlas_origin_options import with_source_phase_options


class OptionTests(unittest.TestCase):
    def project(self,usable,blockers=(('x',),())):
        ph=dict(bridge_ids=['x','y'],remaining=sum(not b for b in blockers),marginals_remain_independent=True,
                options=[dict(paths=p,contradicted_by=list(b)) for p,b in zip([[['A','C'],['G','T']],[['A','T'],['G','C']]],blockers)])
        joined=dict(allocations=[dict(phases=[ph])])
        annotation=dict(summary={},allocations=[dict(phase_bridge_set=[0],bridge_sets=[dict(candidate_roles=['x','y'],usable_roles=usable)])])
        out=with_source_phase_options(joined,annotation)
        self.assertNotIn('source_phase_options',annotation['allocations'][0])
        return out['allocations'][0]['source_phase_options'][0]

    def test_removing_only_bridge_restores_both_paths_keeping_original(self):
        out=self.project([])
        self.assertEqual((out['original_remaining'],out['remaining']),(1,2))
        self.assertEqual(out['admissible_option_indices'],[0,1])
        self.assertEqual(out['options'][0]['paths'],[['A','C'],['G','T']])

    def test_valid_bridge_blocks_only_its_incompatible_option(self):
        self.assertEqual(self.project(['x'])['admissible_option_indices'],[1])
        self.assertEqual(self.project(['y'])['admissible_option_indices'],[0,1])

    def test_conflicting_observed_bridges_and_unrelated_constraints(self):
        self.assertEqual(self.project(['y'],(('x',),('y',)))['admissible_option_indices'],[0])
        self.assertEqual(self.project([],(('non_bridge_constraint',),('y',)))['admissible_option_indices'],[1])
