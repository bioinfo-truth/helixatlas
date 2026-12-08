import unittest

from scripts.fragment_stage4_opportunity import evaluate


class PhaseOpportunityTests(unittest.TestCase):
    def test_requires_independent_marginals_after_bridge_removal(self):
        observed={}
        for site,alleles in ((0,"AG"),(200,"CT")):
            for base in alleles:
                for rep in range(2):
                    start=len(observed)
                    observed[f"{site}_{base}_{rep}"]=((start,start+50),{site:base})
        observed["link"]=((13,83),{0:"A",200:"C"})
        score=evaluate("seed",observed)
        self.assertEqual(score["ablation_opportunities"],1)
        self.assertEqual(evaluate("link",observed)["ablation_opportunities"],0)
        del observed["0_A_1"]
        self.assertEqual(evaluate("seed",observed)["ablation_opportunities"],0)
        del observed["link"]
        self.assertEqual(evaluate("seed",observed)["phase_with_raw_witness"],0)
