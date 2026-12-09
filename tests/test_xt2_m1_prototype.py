"""Tests for the XT2 M1 development prototype.

The fixtures are self-contained toy two-template cases; the real development
package is never required and no evaluator material is touched.
"""
from __future__ import annotations

from dataclasses import replace
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

from helixatlas_path.xt2_m1_prototype import (
    Fragment,
    PointCloud,
    PrototypeConfig,
    ReplayLimits,
    SegmentGraph,
    build_base_replay,
    canonical_sha256,
    coordinate_swap_control,
    fragment_from_replay_target,
    identifiability,
    morphology_input_controls_from_replay,
    port_centroids_from_replay,
    predict_common,
    predict_morphology,
    prediction_from_replay,
    replay_projection,
    reverse_complement,
    score_predictions,
    search_independently,
    summarize_transfer,
    verify_inputs,
    verify_replay,
)
from scripts.xt2_m1_attribution_control import (
    EXPECTED_BATCH_TRANSITIONS,
    TOY_CASE_ID,
    build_toy_package,
    run_normal_entry_regression,
)


def _random_sequence(generator: random.Random, length: int) -> str:
    return "".join(generator.choice("ACGT") for _ in range(length))


def _write_fastq(path: Path, records: list[tuple[str, str, str]]) -> None:
    with path.open("w", encoding="ascii", newline="") as handle:
        for name, sequence, quality in records:
            handle.write(f"@{name}\n{sequence}\n+\n{quality}\n")


def toy_package(directory: Path, *, fragments_per_template: int = 60, corridor: int = 600,
                arm: int = 300, insert: int = 350, seed: int = 7) -> Path:
    """Two templates share a corridor; fragments are error-free PE150 reads."""
    generator = random.Random(seed)
    shared = _random_sequence(generator, corridor)
    left = {"A": _random_sequence(generator, arm), "B": _random_sequence(generator, arm)}
    right = {"A": _random_sequence(generator, arm), "B": _random_sequence(generator, arm)}
    templates = {key: left[key] + shared + right[key] for key in ("A", "B")}
    read_length = 150
    first_records: list[tuple[str, str, str]] = []
    second_records: list[tuple[str, str, str]] = []
    quality = "I" * read_length
    number = 0
    for key, template in templates.items():
        for _ in range(fragments_per_template):
            start = generator.randrange(0, len(template) - insert + 1)
            first = template[start:start + read_length]
            second = reverse_complement(template[start + insert - read_length:start + insert])
            name = f"pair{number:05d}"
            first_records.append((f"{name}/1", first, quality))
            second_records.append((f"{name}/2", second, quality))
            number += 1
    package = directory / "package"
    (package / "synthetic" / "input").mkdir(parents=True)
    _write_fastq(package / "synthetic/input/R1.fastq", first_records)
    _write_fastq(package / "synthetic/input/R2.fastq", second_records)
    manifest = []
    for relative in ("synthetic/input/R1.fastq", "synthetic/input/R2.fastq"):
        digest = hashlib.sha256((package / relative).read_bytes()).hexdigest()
        manifest.append(f"{digest}  {relative}")
    (package / "SHA256SUMS").write_text("\n".join(manifest) + "\n", encoding="ascii")
    return package


class ToyCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        cls.config = PrototypeConfig()
        cls.package = toy_package(Path(cls.directory.name))
        cls.case = verify_inputs(cls.package, cls.config)
        cls.graph = SegmentGraph.build(cls.case.fragments, cls.config)

    @classmethod
    def tearDownClass(cls):
        cls.directory.cleanup()

    def corridor_fragment(self) -> Fragment:
        for fragment in self.case.fragments:
            if len(predict_common(self.graph, fragment, self.config).classes) == 4:
                return fragment
        raise AssertionError("fixture contains no corridor fragment")

    def arm_fragment(self) -> Fragment:
        for fragment in self.case.fragments:
            if len(predict_common(self.graph, fragment, self.config).classes) == 2:
                return fragment
        raise AssertionError("fixture contains no arm fragment")

    def test_structure_recovers_two_arms_and_one_corridor(self):
        self.assertEqual(len(self.case.fragments), 120)
        self.assertEqual(len(self.graph.paths), 4)
        lengths = sorted(segment.length for segment in self.graph.segments)
        self.assertEqual(len(lengths), 5)
        self.assertLessEqual(lengths[-1], 610)

    def test_corridor_fragment_keeps_every_compatible_path(self):
        prediction = predict_common(self.graph, self.corridor_fragment(), self.config)
        self.assertEqual(prediction.status, "set_asserted")
        self.assertEqual(len(prediction.classes), 4)
        self.assertEqual(prediction.unresolved_reason, "multiple_observed_compatible_paths")
        for placements in prediction.placements.values():
            for _, _, insert in placements:
                self.assertEqual(insert, self.config.insert_center)

    def test_arm_fragment_keeps_two_paths_sharing_the_arm(self):
        prediction = predict_common(self.graph, self.arm_fragment(), self.config)
        self.assertEqual(len(prediction.classes), 2)
        shared = set(self.graph.paths[prediction.classes[0]])
        for key in prediction.classes[1:]:
            shared &= set(self.graph.paths[key])
        membership = {
            index: sum(1 for segments in self.graph.paths.values() if index in segments)
            for index in shared
        }
        arms = [index for index, count in membership.items() if count < len(self.graph.paths) // 2 + 1]
        self.assertEqual(len(arms), 1)

    def test_predictions_are_deterministic(self):
        first = [predict_common(self.graph, fragment, self.config).as_dict()
                 for fragment in self.case.fragments[:20]]
        second = [predict_common(self.graph, fragment, self.config).as_dict()
                  for fragment in self.case.fragments[:20]]
        self.assertEqual(json.dumps(first, sort_keys=True), json.dumps(second, sort_keys=True))

    def test_morphology_keeps_a_multi_class_set_on_the_toy(self):
        cloud = PointCloud(self.case.fragments, self.config)
        centroids = cloud.port_centroids(self.graph, self.case.fragments)
        for fragment in self.case.fragments[:30]:
            base = predict_common(self.graph, fragment, self.config)
            derived = predict_morphology(self.graph, fragment, base, cloud, centroids, self.config)
            self.assertEqual(derived.status, base.status)
            self.assertEqual(derived.classes, base.classes)
            self.assertIsNotNone(derived.morphology)
            self.assertFalse(derived.morphology["asserted_on_morphology_alone"])

    def test_coordinate_swap_moves_d_ranking_but_not_c(self):
        cloud = PointCloud(self.case.fragments, self.config)
        centroids = cloud.port_centroids(self.graph, self.case.fragments)
        control = coordinate_swap_control(self.graph, self.case.fragments, cloud, centroids, self.config)
        self.assertNotEqual(control.get("status"), "no_two_candidate_fragment")
        self.assertTrue(control["morphology_flipped"])
        self.assertTrue(control["c_class_unchanged"])

    def test_frozen_replay_matches_exhaustive_toy_and_rejects_mutation(self):
        replay = build_base_replay(self.case, self.config)
        self.assertTrue(verify_replay(replay))
        common = replay_projection(replay, "C")
        self.assertNotIn("fragment", common["targets"][0])
        for fragment, target in zip(self.case.fragments, common["targets"], strict=True):
            self.assertEqual(fragment.fragment_id, target["target_id"])
            old = predict_common(self.graph, fragment, self.config)
            self.assertEqual(prediction_from_replay(target, "C", self.config).placements, old.placements)
        replay["targets"][0]["response"]["complete"] = False
        with self.assertRaisesRegex(ValueError, "hash mismatch"):
            verify_replay(replay)

    def test_limited_replay_preserves_partial_witness_without_assertion(self):
        replay = build_base_replay(self.case, self.config, limits=ReplayLimits(1, 1))
        self.assertTrue(verify_replay(replay))
        for target in replay_projection(replay, "C")["targets"]:
            prediction = prediction_from_replay(target, "C", self.config)
            self.assertEqual(prediction.status, "unresolved")
            self.assertTrue(prediction.resource["limit_reached"])
        clipped = build_base_replay(self.case, replace(self.config, extension_segments=0))
        self.assertTrue(any(
            (target["request"]["error"] or {}).get("type") == "LocalSearchBoundary"
            for target in clipped["targets"]
        ))

    def test_independent_search_uses_equal_budget_and_preserves_unchecked_paths(self):
        limits = ReplayLimits(2, 1)
        c, d = (search_independently(self.case.fragments, view, self.config, 20261209, limits)
                for view in ("C", "D"))
        for records in (c, d):
            self.assertEqual(len(records), len(self.case.fragments))
            self.assertTrue(all(row["charged_units"] == 4 and row["cache_hits"] == 0 for row in records))
            self.assertTrue(all(row["prediction"]["status"] == "unresolved"
                                and row["remaining_candidates"] for row in records))
        self.assertTrue(any(first["request_order"] != second["request_order"]
                            for first, second in zip(c, d, strict=True)))

    def test_cli_arms_bind_the_same_frozen_replay_and_swap_guard(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory)
            replay = prefix / "replay.json"
            outputs = {}
            command = [sys.executable, "-m", "scripts.xt2_m1_dev_prototype"]
            subprocess.run(command + ["replay", "--package", str(self.package), "--out", str(replay)],
                           check=True, capture_output=True, text=True)
            for view in ("c", "d"):
                output = prefix / f"{view}.json"
                subprocess.run(command + [
                    "arm", "--view", view, "--replay", str(replay), "--out", str(output),
                ], check=True, capture_output=True, text=True)
                outputs[view] = json.loads(output.read_text())
            self.assertEqual(outputs["c"]["receipt"]["replay_sha256"], outputs["d"]["receipt"]["replay_sha256"])
            self.assertNotEqual(outputs["c"]["receipt"]["consumed_sha256"], outputs["d"]["receipt"]["consumed_sha256"])
            control = outputs["d"]["coordinate_swap_control"]
            self.assertTrue(control["morphology_flipped"])
            self.assertTrue(control["d_class_unchanged"])
            self.assertEqual(control["c_prediction_sha256_before"], control["c_prediction_sha256_after"])


class MorphologyAttributionControls(unittest.TestCase):
    """Positive and negative D-only shape-input controls on one frozen replay."""

    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        cls.config = PrototypeConfig()
        cls.package = build_toy_package(Path(cls.directory.name))
        cls.case = verify_inputs(cls.package, cls.config)
        cls.replay = build_base_replay(cls.case, cls.config)
        verify_replay(cls.replay)
        cls.targets = replay_projection(cls.replay, "D")["targets"]
        cls.fragments = tuple(fragment_from_replay_target(target) for target in cls.targets)
        cls.cloud = PointCloud(cls.fragments, cls.config)
        cls.centroids = port_centroids_from_replay(cls.targets, cls.cloud)
        cls.controls = morphology_input_controls_from_replay(
            cls.targets, cls.cloud, cls.centroids, cls.config
        )

    @classmethod
    def tearDownClass(cls):
        cls.directory.cleanup()

    def test_positive_shape_swap_changes_only_d_status(self):
        positive = self.controls["positive"]
        self.assertIsNotNone(positive)
        self.assertTrue(positive["d_status_changed"])
        self.assertEqual(positive["before"]["status"], "asserted")
        self.assertEqual(positive["after"]["status"], "unresolved")
        self.assertTrue(positive["d_class_unchanged"])
        self.assertTrue(positive["d_placements_unchanged"])
        self.assertTrue(positive["c_prediction_unchanged"])
        self.assertEqual(
            positive["c_prediction_sha256_before"],
            positive["c_prediction_sha256_after"],
        )
        self.assertEqual(
            positive["after"]["decision"]["verdict"],
            "shape_preference_outside_verified_class",
        )
        self.assertTrue(positive["after"]["decision"]["shape_conflict"])
        self.assertFalse(
            positive["after"]["decision"]["asserted_on_morphology_alone"]
        )

    def test_negative_strong_preference_keeps_every_class_and_placement(self):
        negative = self.controls["negative"]
        self.assertIsNotNone(negative)
        before = negative["before"]["shape_preference"]
        after = negative["after"]["shape_preference"]
        self.assertTrue(before["preference_passes_margin"])
        self.assertTrue(after["preference_passes_margin"])
        self.assertNotEqual(before["preferred_candidate"], after["preferred_candidate"])
        self.assertTrue(negative["d_status_unchanged"])
        self.assertTrue(negative["d_class_unchanged"])
        self.assertTrue(negative["d_placements_unchanged"])
        self.assertTrue(negative["c_prediction_unchanged"])
        self.assertEqual(len(negative["verified_class"]), 2)
        self.assertEqual(
            negative["after"]["decision"]["final_class"],
            negative["verified_class"],
        )

    def test_controls_are_deterministic(self):
        second = morphology_input_controls_from_replay(
            self.targets, self.cloud, self.centroids, self.config
        )
        self.assertEqual(canonical_sha256(self.controls), canonical_sha256(second))
        replay_again = build_base_replay(self.case, self.config)
        self.assertEqual(
            replay_again["hashes"]["replay_sha256"],
            self.replay["hashes"]["replay_sha256"],
        )


class NormalEntryRegression(unittest.TestCase):
    """The same frozen toy replay, consumed by both normal arms on raw coordinates."""

    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        cls.config = PrototypeConfig()
        cls.package = build_toy_package(Path(cls.directory.name), seed=11)
        cls.case = verify_inputs(cls.package, cls.config)
        cls.replay = build_base_replay(cls.case, cls.config, case_id=TOY_CASE_ID)
        cls.result = run_normal_entry_regression(cls.case, cls.replay, cls.config)

    @classmethod
    def tearDownClass(cls):
        cls.directory.cleanup()

    def test_batch_transitions_match_the_frozen_160_targets(self):
        batch = self.result["batch"]
        self.assertEqual(batch["targets"], 160)
        self.assertEqual(batch["transitions"], EXPECTED_BATCH_TRANSITIONS)
        self.assertEqual(batch["C"]["status"], {"asserted": 64, "set_asserted": 96})
        self.assertEqual(batch["D"]["status"],
                         {"asserted": 46, "set_asserted": 96, "unresolved": 18})
        self.assertTrue(batch["transitions_match"])

    def test_example_is_scored_from_the_read_level_reference(self):
        example = self.result["example"]
        self.assertEqual(example["target_id"], "pair00002")
        self.assertEqual(example["reference"]["class"], ["P0.2"])
        self.assertEqual(example["reference"]["placements"], {"P0.2": [[211, 411, 350]]})
        self.assertFalse(example["reference"]["request_truncated"])
        self.assertTrue(example["reference"]["response_complete"])
        enumeration = example["reference"]["read_enumeration"]
        self.assertEqual(enumeration["P0.2"]["r1_offsets"], [211])
        self.assertEqual(enumeration["P0.2"]["r2rc_offsets"], [411])
        self.assertEqual(enumeration["P1.2"]["r1_offsets"], [])
        self.assertEqual(enumeration["P1.2"]["r2rc_offsets"], [411])
        self.assertEqual(example["C"]["status"], "asserted")
        self.assertEqual(example["C"]["outcome"], "correct")
        self.assertEqual(example["D"]["status"], "unresolved")
        self.assertEqual(example["D"]["class"], ["P0.2"])
        self.assertEqual(example["D"]["outcome"], "unresolved")
        self.assertEqual(example["denominators"], {"C": 1, "D": 1})
        self.assertEqual(example["transfer"]["lost_correct"], 1)
        self.assertEqual(example["transfer"]["regressed_to_unresolved"], 1)
        self.assertEqual(example["transfer"]["newly_correct"], 0)
        self.assertEqual(example["transfer"]["introduced_errors"], 0)

    def test_replay_case_and_verification_hashes_are_bound(self):
        checks = self.result["checks"]
        self.assertEqual(self.result["case_id"], TOY_CASE_ID)
        self.assertEqual(self.replay["case_id"], TOY_CASE_ID)
        self.assertEqual(checks["replay_sha256"], self.replay["hashes"]["replay_sha256"])
        self.assertEqual(checks["request_sha256"], self.replay["hashes"]["request_sha256"])
        self.assertEqual(checks["response_sha256"], self.replay["hashes"]["response_sha256"])
        self.assertTrue(checks["targets_aligned"])
        self.assertTrue(checks["case_id_aligned"])
        self.assertTrue(checks["verification_hashes_match"])
        self.assertTrue(checks["batch_class_and_placements_match"])
        self.assertTrue(checks["class_and_placements_match"])
        self.assertIn("no swap", self.result["coordinates"])

    def test_normal_entry_is_deterministic_across_replays(self):
        second_replay = build_base_replay(self.case, self.config, case_id=TOY_CASE_ID)
        second = run_normal_entry_regression(self.case, second_replay, self.config)
        self.assertEqual(canonical_sha256(self.result["batch"]), canonical_sha256(second["batch"]))
        self.assertEqual(canonical_sha256(self.result["example"]), canonical_sha256(second["example"]))


class InputVerification(unittest.TestCase):
    def test_pair_replay_is_idempotent_and_conflicts_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            package = toy_package(Path(directory), fragments_per_template=1)
            mates = [package / relative for relative in ("synthetic/input/R1.fastq", "synthetic/input/R2.fastq")]
            originals = [path.read_text() for path in mates]

            def replay_pair(conflict: bool) -> None:
                checksums = []
                for path, original in zip(mates, originals, strict=True):
                    first = original.splitlines()[:4]
                    if conflict:
                        first[-1] = "J" * len(first[-1])
                    path.write_text(original + "\n".join(first) + "\n")
                    checksums.append(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.relative_to(package)}")
                (package / "SHA256SUMS").write_text("\n".join(checksums) + "\n")

            replay_pair(False)
            case = verify_inputs(package, PrototypeConfig())
            self.assertEqual(len(case.fragments), 2)
            self.assertEqual(case.files["identical_pair_replays"], 1)
            replay_pair(True)
            with self.assertRaisesRegex(ValueError, "conflicting replay"):
                verify_inputs(package, PrototypeConfig())

    def test_verify_inputs_rejects_checksum_mismatch(self):
        with tempfile.TemporaryDirectory() as directory:
            package = toy_package(Path(directory))
            manifest = package / "SHA256SUMS"
            lines = manifest.read_text(encoding="ascii").splitlines()
            manifest.write_text("0" * 64 + "  synthetic/input/R1.fastq\n" + lines[1] + "\n",
                                encoding="ascii")
            with self.assertRaisesRegex(ValueError, "checksum"):
                verify_inputs(package, PrototypeConfig())


class Scoring(unittest.TestCase):
    reference = {"a": ("P1", "P2"), "b": ("P1", "P2", "P3", "P4")}
    labels = {"a": "set", "b": "opaque"}

    def test_opaque_abstention_is_unresolved_not_correct(self):
        predictions = [
            {"fragment_id": "a", "status": "set_asserted", "class": ["P1", "P2"],
             "unresolved_reason": None},
            {"fragment_id": "b", "status": "set_asserted", "class": ["P1", "P2", "P3", "P4"],
             "unresolved_reason": "multiple_observed_compatible_paths"},
        ]
        scored = score_predictions(predictions, self.reference, self.labels)
        self.assertEqual((scored["correct"], scored["wrong"], scored["unresolved"]), (1, 0, 1))

    def test_over_assertion_is_wrong_even_if_narrower(self):
        predictions = [
            {"fragment_id": "a", "status": "asserted", "class": ["P1"], "unresolved_reason": None},
            {"fragment_id": "b", "status": "asserted", "class": ["P1"], "unresolved_reason": None},
        ]
        scored = score_predictions(predictions, self.reference, self.labels)
        self.assertEqual((scored["correct"], scored["wrong"], scored["unresolved"]), (0, 2, 0))
        self.assertEqual(scored["breakdown"]["wrong_over_assertion"], 1)


class ScoringLedger(unittest.TestCase):
    """Target-ledger alignment and #136 outcome accounting."""

    def test_reordering_missing_duplicate_and_unknown_ids(self):
        reference = {"a": ("P1",), "b": ("P2",), "c": ("P3",), "d": ("P4",)}
        labels = {key: "unique" for key in reference}
        predictions = [
            {"fragment_id": "c", "status": "asserted", "class": ["P3"]},
            {"fragment_id": "a", "status": "asserted", "class": ["P1"]},
            # A repeated target must not be counted twice or silently chosen.
            {"fragment_id": "a", "status": "asserted", "class": ["P1"]},
            {"fragment_id": "d", "status": "asserted", "class": ["P4"]},
            {"fragment_id": "zzz", "status": "asserted", "class": ["P9"]},
        ]
        scored = score_predictions(predictions, reference, labels)
        self.assertEqual(scored["denominator"], 4)
        self.assertEqual((scored["correct"], scored["wrong"], scored["unresolved"]), (2, 0, 2))
        self.assertEqual(scored["id_checks"]["missing"], ["b"])
        self.assertEqual(scored["id_checks"]["duplicate"], ["a"])
        self.assertEqual(scored["id_checks"]["unknown"], ["zzz"])
        self.assertFalse(scored["id_checks"]["ok"])
        self.assertEqual(scored["outcomes"],
                         {"a": "unresolved", "b": "unresolved",
                          "c": "correct", "d": "correct"})
        self.assertEqual(scored["breakdown"]["unresolved_missing_prediction"], 1)
        self.assertEqual(scored["breakdown"]["unresolved_duplicate_prediction"], 1)

    def test_empty_and_resource_limited_answers_are_unresolved(self):
        reference = {"a": ("P1",), "b": ("P2",)}
        labels = {"a": "unique", "b": "unique"}
        predictions = [
            {"fragment_id": "a", "status": "asserted", "class": []},
            {"fragment_id": "b", "status": "resource_exhausted", "class": ["P2"]},
        ]
        scored = score_predictions(predictions, reference, labels)
        self.assertEqual((scored["correct"], scored["wrong"], scored["unresolved"]), (0, 0, 2))
        self.assertEqual(scored["breakdown"]["unresolved_empty_answer"], 1)
        self.assertEqual(scored["breakdown"]["unresolved_resource_limit"], 1)
        self.assertEqual({row["reason"] for row in scored["unresolved_objects"]},
                         {"empty_answer", "resource_limit"})

    def test_illegal_superset_is_wrong(self):
        reference = {"u": ("P1",), "s": ("P1", "P2"), "o": ("P1", "P2", "P3", "P4")}
        labels = {"u": "unique", "s": "set", "o": "opaque"}
        predictions = [
            {"fragment_id": "u", "status": "asserted", "class": ["P1", "PX"]},
            {"fragment_id": "s", "status": "set_asserted",
             "class": ["P1", "P2", "PX"]},
            {"fragment_id": "o", "status": "set_asserted",
             "class": ["P1", "P2", "P3", "P4"]},
        ]
        scored = score_predictions(predictions, reference, labels)
        self.assertEqual((scored["correct"], scored["wrong"], scored["unresolved"]), (0, 2, 1))
        self.assertEqual({row["fragment_id"] for row in scored["errors"]}, {"u", "s"})
        self.assertEqual(scored["outcomes"]["o"], "unresolved")

    def test_compatible_superset_without_assertion_is_unresolved(self):
        reference = {"a": ("P1",)}
        predictions = [
            {"fragment_id": "a", "status": "unresolved", "class": ["P1", "P2"]},
        ]
        scored = score_predictions(predictions, reference, {"a": "unique"})
        self.assertEqual((scored["correct"], scored["wrong"], scored["unresolved"]), (0, 0, 1))
        self.assertEqual(scored["breakdown"]["unresolved_not_converged"], 1)
        predictions[0]["status"] = "set_asserted"
        self.assertEqual(score_predictions(predictions, reference, {"a": "unique"})["wrong"], 1)

    def test_foreign_case_does_not_answer_same_target_id(self):
        predictions = [{"case_id": "other", "fragment_id": "x", "status": "asserted", "class": ["P1"]}]
        scored = score_predictions(predictions, {"x": ("P1",)}, {"x": "unique"}, case_id="current")
        self.assertEqual(scored["outcomes"], {"x": "unresolved"})
        self.assertEqual(scored["id_checks"]["foreign_case"], [("other", "x")])
        self.assertEqual(scored["id_checks"]["missing"], ["x"])

    def test_class_member_order_does_not_change_an_exact_set(self):
        reference = {"a": ("P1", "P2")}
        predictions = [
            {"fragment_id": "a", "status": "set_asserted", "class": ["P2", "P1"]},
        ]
        scored = score_predictions(predictions, reference, {"a": "set"})
        self.assertEqual((scored["correct"], scored["wrong"], scored["unresolved"]), (1, 0, 0))

    def test_insufficient_evidence_is_a_separate_denominator(self):
        reference = {"a": ("P1",), "b": ("P2",)}
        labels = {"a": "unique", "b": "evidence_insufficient"}
        predictions = [
            {"fragment_id": "a", "status": "asserted", "class": ["P1"]},
            {"fragment_id": "b", "status": "asserted", "class": ["P2"]},
        ]
        scored = score_predictions(predictions, reference, labels)
        self.assertEqual((scored["correct"], scored["wrong"], scored["unresolved"]), (1, 0, 0))
        self.assertEqual(scored["insufficient"], 1)
        self.assertEqual(scored["denominator"], 2)
        self.assertEqual(scored["scorable_denominator"], 1)
        self.assertEqual(scored["insufficient_denominator"], 1)
        self.assertIsNone(scored["accuracy"])
        self.assertEqual(scored["scorable_accuracy"], 1.0)
        self.assertEqual(scored["outcomes"]["b"], "insufficient")
        self.assertEqual(scored["insufficient_objects"][0]["status"], "asserted")


class Transfer(unittest.TestCase):
    def test_transfer_is_aligned_by_id(self):
        c_outcomes = {
            "lost": "correct",
            "gained": "unresolved",
            "new_error": "unresolved",
            "worse": "correct",
            "steady": "correct",
        }
        d_outcomes = {
            "lost": "unresolved",
            "gained": "correct",
            "new_error": "wrong",
            "worse": "wrong",
            "steady": "correct",
        }
        # Reverse insertion order: the result must depend on IDs, not row order.
        transfer = summarize_transfer(
            dict(reversed(list(c_outcomes.items()))),
            dict(reversed(list(d_outcomes.items()))),
        )
        self.assertEqual(transfer["newly_correct"], 1)
        self.assertEqual(transfer["newly_correct_ids"], ["gained"])
        self.assertEqual(transfer["introduced_errors"], 2)
        self.assertEqual(transfer["introduced_error_ids"], ["new_error", "worse"])
        self.assertEqual(transfer["regressed_to_unresolved"], 1)
        self.assertEqual(transfer["regressed_to_unresolved_ids"], ["lost"])
        self.assertEqual(transfer["transitions"]["correct->unresolved"], 1)
        self.assertEqual(transfer["transitions"]["unresolved->wrong"], 1)
        self.assertEqual(transfer["transitions"]["correct->wrong"], 1)
        self.assertEqual(transfer["transitions"]["unresolved->correct"], 1)


if __name__ == "__main__":
    unittest.main()
