"""Supplemental nomination keeps original observations and every existing case."""
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts.fragment_stage4_distant_sentinel import supplement
from scripts.fragment_stage4_distant_templates import file_sha
from tests.test_fragment_stage4_distant_templates import fixture, identifier
from dataclasses import replace


@unittest.skipUnless(shutil.which("c++") or shutil.which("clang++") or shutil.which("g++"), "native word matcher unavailable")
class DistantSentinelTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.core, self.sequences, self.family, self.rows = fixture()
        self.family["repeat_family"] = "same-repeat-family"

    def inputs(self, rows=None, all_reserved=False):
        rows = self.rows if rows is None else rows
        paths = [self.root/"r1.fq", self.root/"r2.fq"]
        for i, path in enumerate(paths):
            with path.open("w") as handle:
                for row in rows:
                    seq, q = (row.r1, row.q1) if i == 0 else (row.r2, row.q2)
                    handle.write(f"@{row.pair_id}\n{seq}\n+\n{q}\n")
        manifest = self.root/"freeze.json"
        manifest.write_text(json.dumps(dict(files=list(map(str,paths)),file_sha256={str(p):file_sha(p) for p in paths},
                                           geometry=dict(overlap=38, minimum_insert=150, maximum_insert=302))))
        catalog = self.root/"catalog.json"
        catalog.write_text(json.dumps(dict(schema="helixatlas.distant-38-templates.v1",core_width=38,private_width=55,families=[self.family])))
        pairs = [dict(seeds=[self.rows[0].pair_id,self.rows[2].pair_id],family="same-repeat-family",strata=["preserve-original-case"])]
        if all_reserved:
            pairs.append(dict(seeds=[self.rows[1].pair_id,self.rows[3].pair_id],family="same-repeat-family",strata=["preserve-second-case"]))
        existing = self.root/"existing.json"
        existing.write_text(json.dumps(dict(freeze_sha=file_sha(manifest),reference_used=False,selected=pairs)))
        return manifest, catalog, existing, pairs

    def test_reservations_only_change_seed_identity_not_full_start_support(self):
        manifest,catalog,existing,pairs = self.inputs()
        result = supplement(manifest,catalog,existing)
        self.assertEqual(result["selected"][:1],pairs)
        self.assertEqual(result["supplemental_selected"][0]["seeds"],[self.rows[1].pair_id,self.rows[3].pair_id])
        self.assertEqual(result["family_counts"][0]["full_support"]["independent_start_counts"],[2,2])
        self.assertEqual(result["family_counts"][0]["available_seed_identities"],[1,1])
        self.assertEqual(result["support_observations_removed"],0)
        self.assertEqual(result["same_family_retests"],1)
        self.assertFalse(result["reference_used"])

    def test_exhausted_identity_pool_preserves_existing_sentinels_and_denominator(self):
        manifest,catalog,existing,pairs = self.inputs(all_reserved=True)
        result = supplement(manifest,catalog,existing)
        self.assertEqual(result["selected"],pairs)
        self.assertEqual(result["supplemental_selected"],[])
        self.assertTrue(result["family_counts"][0]["full_support"]["both_sides_qualified"])

    def test_independent_physical_copy_is_not_removed_with_reserved_identity(self):
        copy = replace(self.rows[0],pair_id=identifier("A0copy"))
        manifest,catalog,existing,pairs = self.inputs([*self.rows,copy])
        result = supplement(manifest,catalog,existing)
        chosen=result["supplemental_selected"][0]["seeds"]
        self.assertNotIn(self.rows[0].pair_id,chosen)
        self.assertIn(copy.pair_id,chosen)
        self.assertEqual(result["family_counts"][0]["full_support"]["independent_start_counts"],[2,2])

    def test_original_sentinel_is_kept_and_its_unreserved_seed_can_be_reused(self):
        unrelated = identifier("outside-template")
        manifest,catalog,regular,pairs = self.inputs()
        deck=json.loads(regular.read_text())
        deck["selected"]=[dict(seeds=[self.rows[0].pair_id,unrelated],family="another-family")]
        regular.write_text(json.dumps(deck))
        original_sentinel=dict(seeds=[self.rows[0].pair_id,self.rows[2].pair_id],family="same-repeat-family",strata=["original-sentinel"])
        retained=self.root/"retained.json"
        retained.write_text(json.dumps(dict(deck,selected=[*deck["selected"],original_sentinel])))
        result=supplement(manifest,catalog,regular,retained_screen=retained)
        self.assertEqual(result["selected"][:2],[*deck["selected"],original_sentinel])
        self.assertEqual(result["supplemental_selected"][0]["seeds"],[self.rows[1].pair_id,self.rows[2].pair_id])
        self.assertEqual(result["reused_prior_sentinel_identities"],[self.rows[2].pair_id])
        self.assertEqual(result["family_counts"][0]["full_support"]["independent_start_counts"],[2,2])

    def test_changed_frozen_sample_or_selector_is_rejected(self):
        manifest,catalog,existing,_=self.inputs()
        raw=json.loads(existing.read_text());raw["freeze_sha"]="0"*64;existing.write_text(json.dumps(raw))
        with self.assertRaises(ValueError):supplement(manifest,catalog,existing)
        with patch("scripts.fragment_stage4_distant_sentinel.FROZEN_SELECTOR_SHA256","0"*64):
            with self.assertRaises(ValueError):supplement(manifest,catalog,existing)


if __name__ == "__main__":
    unittest.main()
