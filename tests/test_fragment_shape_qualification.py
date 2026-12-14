import unittest

from scripts.fragment_shape_qualification import public_alleles,predicted_sparse,sparse_allele,survey_interval


class IndependentShapeGradeTests(unittest.TestCase):
    def test_coordinates_and_reverse_allele_provenance(self):
        a=dict(origin=500,reverse=True)
        self.assertEqual(survey_interval(a,700),(1,700))
        self.assertEqual(survey_interval(dict(origin=950,reverse=False),1800),(600,1499))
        item=dict(site=20,confirmed=['A','C'],high_quality_paired_starts={
            'A':[[1,2],[2,3]],'C':[[3,6],[4,7],[5,8],[6,9]],'G':[[9,12]]})
        t=dict(window=dict(allele_support=[item]))
        self.assertEqual(public_alleles(t,a),{480:['G','T']})
        self.assertEqual(predicted_sparse(t,a),{480:'T'})

    def test_sparse_requires_two_different_starts_and_imbalance(self):
        self.assertIsNone(sparse_allele({'A':{1},'C':{1,2,3,4}}))
        self.assertIsNone(sparse_allele({'A':{1,2},'C':{1,2,3}}))
        self.assertIsNone(sparse_allele({'A':{1,2},'C':{1,2,3,4},'T':{2,3}}))
        self.assertEqual(sparse_allele({'A':{1,2},'C':{1,2,3,4},'T':{2}})['minority'],'A')
