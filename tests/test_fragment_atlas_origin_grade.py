import unittest

from scripts.fragment_atlas_origin_grade import frame_comparison, reference_placement, single_phase_roster, status_table


class GradeTests(unittest.TestCase):
    def test_independent_signed_mate_coordinates(self):
        anchor=dict(contig='g|1',reverse=True,origin=1000)
        target=dict(contig='g|1',reverse=False,origin=776,r2_left=801)
        pose=([50,75],True)
        self.assertEqual(reference_placement(anchor,target,pose),'correct_placement')
        self.assertEqual(reference_placement(anchor,target|dict(contig='g|2'),pose),'wrong_placement')
        self.assertEqual(reference_placement(anchor,target|dict(r2_left=802),pose),'wrong_placement')
        self.assertEqual(reference_placement(None,target,pose),'reference_unresolved')

    def test_dispositions_are_counted_per_physical_id_and_missing_inputs_stay_visible(self):
        t=status_table({'a','b','c'},{'a':{'source_unresolved'},'b':{'source_unresolved','local_track_supported'}})
        self.assertEqual(t['physical_ids'],3)
        self.assertEqual(t['by_current_disposition'],dict(source_unresolved=1,not_recovered_in_new_phase=1,
                          differing_dispositions_by_allocation=1))

    def test_seed_and_source_denominators_remain_separate(self):
        phase=dict(remaining=1,absolute_sites=[10,20],reference_contig='g',status='contradicted_physical_witness',
                   witnesses={'x':dict(status='physical_placement_disagrees'),'y':dict(status='calls_support_surviving_paths')})
        old={('a','b'):dict(status='correct',frames=[[1,False]],physical_phases=[phase]),
             ('u','v'):dict(status='correct',frames=[[0,True]],physical_phases=[])}
        new={('a','b'):dict(status='correct',frames=[[1,False]]),
             ('c','d'):dict(status='wrong',frames=[[2,False]])}
        out=frame_comparison(old,new)
        self.assertEqual(out['original_correct'],2)
        self.assertEqual(out['unchanged_and_reference_correct'],1)
        self.assertEqual(out['original_correct_missing'],[('u','v')])
        self.assertEqual(out['newly_asserted'][0]['grade'],'wrong')
        groups=single_phase_roster(old)
        self.assertEqual(next(iter(groups['baseline_misplaced'].values())),{'x'})
        self.assertEqual(next(iter(groups['baseline_correct_in_contested'].values())),{'y'})
