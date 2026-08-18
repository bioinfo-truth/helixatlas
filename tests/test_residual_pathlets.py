from __future__ import annotations

import random
import unittest

from helixatlas_path import (
    PairObservation,
    PathLanguage,
    ResidualPathletDiscoveryConfig,
    apply_constraint_plugins,
    discover_replicated_residual_pathlets,
)
from pilot import reverse_complement


class ResidualPathletDiscoveryTests(unittest.TestCase):
    def setUp(self) -> None:
        rng = random.Random(17)
        self.major = "".join(rng.choice("ACGT") for _ in range(240))
        self.path_start = 40
        self.path_end = 200
        self.quality = "I" * 100
        self.config = ResidualPathletDiscoveryConfig(expected_insert_mean=180)

    def _alternate(self, positions: tuple[int, ...]) -> str:
        sequence = list(self.major)
        for position in positions:
            sequence[position] = next(
                base for base in "ACGT" if base != sequence[position]
            )
        return "".join(sequence)

    def _pair(self, pair_id: str, sequence: str, start: int) -> PairObservation:
        insert = 180
        fragment = sequence[start : start + insert]
        return PairObservation(
            pair_id,
            fragment[:100],
            reverse_complement(fragment[-100:]),
            self.quality,
            self.quality,
        )

    def test_replicated_multi_event_chain_becomes_truth_compatible_plugin(self) -> None:
        alternate = self._alternate((80, 82, 84, 86, 88, 90))
        pairs = [
            self._pair("fragment:1", alternate, 20),
            self._pair("fragment:2", alternate, 25),
        ]
        discovery = discover_replicated_residual_pathlets(
            pairs, self.major, self.path_start, self.path_end, self.config, "test"
        )
        self.assertEqual(discovery.audit["status"], "discovered")
        self.assertEqual(len(discovery.plugins), 1)
        self.assertGreaterEqual(
            discovery.audit["pathlets"][0]["base_event_count"], 3
        )
        language, _ = apply_constraint_plugins(
            PathLanguage.unconstrained(160), discovery.plugins
        )
        self.assertTrue(language.accepts(alternate[40:200]))
        self.assertIsNone(language.exact_sequence)

    def test_one_shared_error_does_not_become_a_pathlet(self) -> None:
        alternate = self._alternate((80,))
        pairs = [
            self._pair("fragment:1", alternate, 20),
            self._pair("fragment:2", alternate, 25),
        ]
        discovery = discover_replicated_residual_pathlets(
            pairs, self.major, self.path_start, self.path_end, self.config
        )
        self.assertFalse(discovery.plugins)
        self.assertGreater(
            discovery.audit["rejected_pathlets"].get(
                "insufficient_base_events", 0
            ),
            0,
        )

    def test_same_cycle_three_base_artifact_is_rejected(self) -> None:
        alternate = self._alternate((80, 81, 82))
        first = self._pair("fragment:1", alternate, 20)
        second = self._pair("fragment:2", alternate, 20)
        changed_r2 = list(second.r2)
        changed_r2[-1] = next(base for base in "ACGT" if base != changed_r2[-1])
        second = PairObservation(
            second.pair_id, second.r1, "".join(changed_r2), second.q1, second.q2
        )
        discovery = discover_replicated_residual_pathlets(
            [first, second], self.major, self.path_start, self.path_end,
            self.config,
        )
        self.assertFalse(discovery.plugins)
        self.assertGreater(
            discovery.audit["rejected_pathlets"].get(
                "correlated_raw_cycle_window", 0
            ),
            0,
        )

    def test_exact_duplicate_family_counts_once(self) -> None:
        alternate = self._alternate((80, 82, 84, 86))
        pair = self._pair("fragment:1", alternate, 20)
        duplicate = PairObservation(
            "fragment:2", pair.r1, pair.r2, pair.q1, pair.q2
        )
        discovery = discover_replicated_residual_pathlets(
            [pair, duplicate], self.major, self.path_start, self.path_end,
            self.config,
        )
        self.assertFalse(discovery.plugins)
        self.assertEqual(discovery.audit["duplicates"]["effective_molecules"], 1)

    def test_discovery_and_plugin_application_are_deterministic_and_idempotent(self) -> None:
        alternate = self._alternate((80, 82, 84, 86, 88, 90))
        pairs = [
            self._pair("fragment:1", alternate, 20),
            self._pair("fragment:2", alternate, 25),
        ]
        first = discover_replicated_residual_pathlets(
            pairs, self.major, self.path_start, self.path_end, self.config, "test"
        )
        second = discover_replicated_residual_pathlets(
            list(reversed(pairs)), self.major, self.path_start, self.path_end,
            self.config, "test",
        )
        self.assertEqual(first.audit, second.audit)
        self.assertEqual(first.plugins, second.plugins)
        initial = PathLanguage.unconstrained(160)
        once, _ = apply_constraint_plugins(initial, first.plugins)
        twice, results = apply_constraint_plugins(once, first.plugins)
        self.assertEqual(once.membership_sha256, twice.membership_sha256)
        self.assertFalse(results[0].membership_changed)


if __name__ == "__main__":
    unittest.main()
