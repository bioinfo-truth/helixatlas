"""Controls for physical evidence and feasibility independent from the solver."""

import unittest

from scripts.fragment_whole_scaling import audit_phase, expand_roles, fixture, source_alleles


class WholeScalingTest(unittest.TestCase):
    def test_deepening_trunk_leaves_two_raw_alternate_molecules_and_starts(self):
        for depth in (20, 2_000, 200_000):
            panel = fixture(f"sparse_depth_{depth}")
            counts, starts = source_alleles(panel, panel.sources[0])[50]
            assert counts == {"A": 2, "G": depth // 2}
            assert starts["A"] == [(12, 82), (20, 90)]
            assert len(starts["G"]) == 3

    def test_matchings_that_survive_raw_linkage(self):
        options = [
            {"paths": [["A", "A"], ["G", "G"]], "contradicted_by": []},
            {"paths": [["A", "G"], ["G", "A"]], "contradicted_by": []},
        ]
        case = {"sites": [-50, 250], "options": options}
        panel = fixture("no_phase_bridge")
        assert audit_phase(panel, panel.sources[0], case) == (True, set())
        panel = fixture("with_phase_bridge")
        assert audit_phase(panel, panel.sources[0], case) == (False, {"link_1", "link_2"})
        options[1]["contradicted_by"] = ["link_1", "link_2"]
        assert audit_phase(panel, panel.sources[0], case) == (True, {"link_1", "link_2"})

    def test_seed_stays_separate_when_materializing_candidate_owners(self):
        alias = {
            "index_group": 0,
            "quality_key": "q",
            "representative_ids": ["a", "seed"],
            "physical_count": 4,
        }
        task = {
            "seed": "seed",
            "molecules": [alias],
            "representation": "unique_placement_sequence_quality_aliases",
        }
        members = {(0, "q"): {"a", "b", "c", "seed"}}
        assert expand_roles({"a": 7}, task, members, skip_seed=True) == {"a": 7, "b": 7, "c": 7}
        assert expand_roles({"a": 7, "seed": 7}, task, members, skip_seed=False) == dict.fromkeys(
            members[0, "q"], 7
        )


if __name__ == "__main__":
    unittest.main()
