import unittest

from scripts.fragment_stage4_locus_audit import opportunities, reference_sites, surviving_paths


class LocusAuditTests(unittest.TestCase):
    def test_reflected_and_forward_seeds_describe_same_asymmetric_paths(self):
        forward = (["id", "0", "contig", "191"], None, 200)
        reverse = (["id", "16", "contig", "51"], None, 200)
        options = lambda paths: [dict(paths=paths, contradicted_by=[])]
        first = dict(sites=[-1,14], options=options(["AC","TT"]))
        second = dict(sites=[-5,10], options=options(["GT","AA"]))
        assert reference_sites(forward, first["sites"]) == ("contig", [190,205])
        assert reference_sites(reverse, second["sites"]) == ("contig", [205,190])
        assert surviving_paths(forward, first) == surviving_paths(reverse, second) == [["AC","TT"]]


    def test_physical_bridge_and_overlapping_starts_are_counted_separately(self):
        local = {f"{i}-{base}-{s}": ((s,s+50), (None,base) if i else (base,None))
                 for i in (0,1) for base in "AG" for s in (1,2)}
        local["bridge"] = ((10,160), ("A","A"))
        result = opportunities(local, ["seed","neighbor"], ["AA","GG"])
        assert result["expected_marginals_after_removal"] and result["expected_phase_has_witness"]
        assert not result["seed_is_witness"]
        local["0-A-2"] = local["0-A-1"]
        local["seed"] = ((11,161), ("G","A"))
        result = opportunities(local, ["seed","neighbor"], ["AA","GG"])
        assert result["seed_is_witness"]
        assert not result["expected_marginals_after_removal"] and not result["expected_phase_has_witness"]
