from __future__ import annotations

import hashlib
import unittest

from helixatlas_path import (
    assemble_component_path_set,
    score_artifact_aware_presence,
)


def _block(
    *, specific_events: int, observations: list[tuple[str, int, int]]
) -> dict:
    fragments = []
    for pair_id, position, cycle in observations:
        fragments.append({
            "pair_id": pair_id,
            "event_observations": [{
                "path_position": position,
                "read_cycle": cycle,
                "mate": "r1",
                "alignment_orientation": 0,
            }],
        })
    return {
        "status": "h1_added",
        "rows": [{
            "sequence": "ACGT",
            "eligible": True,
            "specific_event_count": specific_events,
            "net_gain": 10.0,
            "fragment_evidence": fragments,
        }],
    }


class ArtifactAwarePresenceTests(unittest.TestCase):
    def test_one_coherent_fragment_is_ambiguous_not_h1(self) -> None:
        result = score_artifact_aware_presence(_block(
            specific_events=3,
            observations=[("one", 42, 45)],
        ))
        self.assertEqual(result["status"], "molecule_or_cycle_ambiguous")

    def test_two_fragments_need_cycle_diversity(self) -> None:
        same_cycle = score_artifact_aware_presence(_block(
            specific_events=3,
            observations=[("one", 42, 45), ("two", 42, 45)],
        ))
        diverse = score_artifact_aware_presence(_block(
            specific_events=3,
            observations=[("one", 42, 20), ("two", 42, 60)],
        ))
        self.assertEqual(same_cycle["status"], "molecule_or_cycle_ambiguous")
        self.assertEqual(diverse["status"], "h1_added")

    def test_single_event_requires_three_fragments(self) -> None:
        two = score_artifact_aware_presence(_block(
            specific_events=1,
            observations=[("one", 42, 20), ("two", 42, 60)],
        ))
        three = score_artifact_aware_presence(_block(
            specific_events=1,
            observations=[("one", 42, 20), ("two", 42, 40), ("three", 42, 60)],
        ))
        self.assertEqual(two["status"], "molecule_or_cycle_ambiguous")
        self.assertEqual(three["status"], "h1_added")

    def test_quality_weighted_gain_concentrated_in_one_cycle_window_is_ambiguous(self) -> None:
        block = _block(
            specific_events=3,
            observations=[("one", 42, 20), ("two", 42, 60)],
        )
        block["rows"][0]["fragment_evidence"][0]["positive_cycle_log_gain"] = {
            45: 5.0, 46: 5.0,
        }
        block["rows"][0]["fragment_evidence"][1]["positive_cycle_log_gain"] = {
            46: 5.0, 47: 5.0,
        }
        result = score_artifact_aware_presence(block)
        self.assertEqual(result["status"], "molecule_or_cycle_ambiguous")
        self.assertEqual(
            result["reason"],
            "candidate_gain_is_explained_by_correlated_read_cycles",
        )
        self.assertEqual(result["rows"][0]["maximum_cycle_window"], (45, 48))
        self.assertEqual(result["rows"][0]["maximum_cycle_gain_fraction"], 1.0)

    def test_gain_dispersed_over_raw_cycles_remains_h1(self) -> None:
        block = _block(
            specific_events=3,
            observations=[("one", 42, 20), ("two", 42, 60), ("three", 42, 100)],
        )
        for fragment, cycle in zip(
            block["rows"][0]["fragment_evidence"], (10, 60, 110), strict=True
        ):
            fragment["positive_cycle_log_gain"] = {cycle: 5.0}
        result = score_artifact_aware_presence(block)
        self.assertEqual(result["status"], "h1_added")
        self.assertAlmostEqual(result["rows"][0]["maximum_cycle_gain_fraction"], 1 / 3)

    def test_component_set_keeps_h0_and_residual_members(self) -> None:
        major = "AAAA"
        alternate = "AAAT"
        digest = lambda value: hashlib.sha256(value.encode("ascii")).hexdigest()
        ranked = {
            "top_evidence_set": {"member_sequence_sha256": [digest(alternate)]},
            "classes": [{
                "in_top_evidence_set": True,
                "members": [{"sequence": alternate, "sequence_sha256": digest(alternate)}],
            }],
        }
        result = assemble_component_path_set(major, ranked)
        self.assertEqual(result["component_count"], 2)
        self.assertEqual(set(result["component_sequence_sha256"]), {digest(major), digest(alternate)})


if __name__ == "__main__":
    unittest.main()
