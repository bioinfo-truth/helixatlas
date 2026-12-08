import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts.fragment_stage4_exhaustive_replay import case_table, phase_experiments, replay_groups, verify_cases


class ExhaustivePhaseReplayTests(unittest.TestCase):
    @staticmethod
    def phase(sites, owner):
        return dict(sites=sites, bridge_ids=[owner], remaining=1, marginals_remain_independent=True)

    def test_physical_group_does_not_drop_another_seed_or_site(self):
        one = self.phase([5, 13], "physical")
        two = self.phase([6, 13], "physical")
        right = self.phase([5, 13], "other")
        def record(seeds, phases):
            return dict(seeds=seeds, allocations=[dict(phases=phases)])
        discovery = dict(joins=[record(["A","B"],[one,two]), record(["A","B"],[one,two]),
                                record(["A","C"],[one,right])])
        runs = phase_experiments(discovery)
        self.assertEqual(len(runs), 4)
        self.assertEqual([r["selected"] for r in case_table(runs)], [2]*4)
        rows = dict.fromkeys(["A","B","C","physical","other"])
        calls = []
        def solve(names, pool, cfg):
            calls.append((frozenset(names), frozenset(pool)))
            return dict.fromkeys(names)
        def result(pair, sites, ph, count, hidden, full):
            return dict(seeds=pair, sites=sites, removed=ph["bridge_ids"], selected=count)
        with TemporaryDirectory() as tmp, \
             patch("scripts.fragment_stage4_exhaustive_replay.solve_seeds",side_effect=solve), \
             patch("scripts.fragment_stage4_exhaustive_replay.join_phase_inputs",return_value={}), \
             patch("scripts.fragment_stage4_exhaustive_replay.replay_result",side_effect=result):
            folder=Path(tmp)
            (folder/"discovery.json").write_text(json.dumps(discovery))
            (folder/"phase-cases.json").write_text(json.dumps(case_table(runs)))
            work=replay_groups(folder,runs,rows,None,{})
            self.assertEqual(work,dict(experiments=4,reduced_pools=2,hidden_seed_solves=5,restored_seed_solves=3))
            self.assertEqual(len(calls),3)
            self.assertIn((frozenset("ABC"),frozenset(rows)-{"physical"}),calls)
            self.assertIn((frozenset("AC"),frozenset(rows)-{"other"}),calls)
            self.assertEqual(verify_cases(folder),4)
            (folder/"replay-1.json").unlink()
            with self.assertRaisesRegex(ValueError,"incomplete"):
                verify_cases(folder)

    def test_empty_slice_retains_denominator(self):
        with TemporaryDirectory() as tmp, patch("scripts.fragment_stage4_exhaustive_replay.solve_seeds") as solve:
            self.assertEqual(replay_groups(Path(tmp), [], {}, None, {})["experiments"], 0)
            solve.assert_not_called()
