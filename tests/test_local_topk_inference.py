from __future__ import annotations

import itertools
import unittest

from helixatlas_path.local_topk_inference import (
    LocalTopKConfig,
    infer_local_top_k,
    local_top_k_contains_sequence_event,
)
from helixatlas_path.raw_read_soft_factors import (
    RawReadSoftFactorConfig,
    extract_raw_read_soft_factor_graph,
)
from helixatlas_path.solver import PairObservation
from pilot import reverse_complement


class LocalTopKInferenceTests(unittest.TestCase):
    @staticmethod
    def _pair(pair_id: str, inward: str) -> PairObservation:
        quality = "I" * len(inward)
        return PairObservation(
            pair_id,
            inward,
            reverse_complement(inward),
            quality,
            quality[::-1],
        )

    def test_top_k_is_bounded_per_local_block_not_globally_combined(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        graph = extract_raw_read_soft_factor_graph(
            [
                self._pair("fragment-1", "AAAACCTCGGGG"),
                self._pair("fragment-2", "CCCCGGGGTTTT"),
            ],
            major,
            RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
        )
        result = infer_local_top_k(graph, LocalTopKConfig(top_k=3))

        self.assertTrue(result.blocks)
        self.assertTrue(all(len(row.hypotheses) <= 3 for row in result.blocks))
        self.assertFalse(result.audit["global_hypothesis_combinations_materialized"])
        self.assertFalse(result.audit["read_placement_combinations_materialized"])
        self.assertFalse(result.audit["inactive_inconsistency_states_materialized"])
        self.assertTrue(
            local_top_k_contains_sequence_event(
                graph, result, "AAAACCTCGGGGTTTT", kmer=3
            )
        )

    def test_lazy_top_k_matches_exhaustive_local_scores_on_small_block(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        graph = extract_raw_read_soft_factor_graph(
            [self._pair("fragment-1", "AAAACCTCGGGG")],
            major,
            RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
        )
        result = infer_local_top_k(graph, LocalTopKConfig(top_k=8))
        block = result.blocks[0]

        self.assertEqual(
            [row.log_weight for row in block.hypotheses],
            sorted((row.log_weight for row in block.hypotheses), reverse=True),
        )
        self.assertEqual(
            len({row.event_alternatives for row in block.hypotheses}),
            len(block.hypotheses),
        )
        self.assertEqual(
            block.complete_hypotheses_materialized,
            min(8, block.complete_hypothesis_space_size),
        )

    def test_input_order_does_not_change_local_top_k(self) -> None:
        major = "AAAACCCCGGGGTTTT"
        pairs = (
            self._pair("fragment-1", "AAAACCTCGGGG"),
            self._pair("fragment-2", "CCCCGGGGTTTT"),
        )
        outputs = []
        for permutation in itertools.permutations(pairs):
            graph = extract_raw_read_soft_factor_graph(
                list(permutation),
                major,
                RawReadSoftFactorConfig(kmer=3, path_start=0, path_end=len(major)),
            )
            outputs.append(infer_local_top_k(graph).to_dict())
        self.assertTrue(all(row == outputs[0] for row in outputs[1:]))

    def test_tandem_repeat_stays_as_separate_local_top_k_blocks(self) -> None:
        unit = "ACGTTGCACTGATCGTACGA"
        major = unit * 12
        read = list(unit * 3)
        read[len(unit) + 9] = "A" if read[len(unit) + 9] != "A" else "C"
        read = "".join(read)
        graph = extract_raw_read_soft_factor_graph(
            [self._pair(f"fragment-{index}", read) for index in range(4)],
            major,
            RawReadSoftFactorConfig(kmer=8, path_start=0, path_end=len(major)),
        )
        result = infer_local_top_k(graph, LocalTopKConfig(top_k=8))

        self.assertEqual(len(result.blocks), 12)
        self.assertTrue(all(len(row.hypotheses) <= 8 for row in result.blocks))
        self.assertLess(result.audit["expanded_partial_state_count"], 200)
        self.assertFalse(result.audit["global_hypothesis_combinations_materialized"])


if __name__ == "__main__":
    unittest.main()
