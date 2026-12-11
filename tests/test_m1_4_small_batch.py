"""Development-only checks. These seeds are outside the registered batch domain."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts.m1_4_small_batch import execution, generation, reference, scoring
from scripts.m1_4_small_batch.protocol import BASELINE, GRAMMARS, read_json, review_receipt, tree, utc, write_json


DEVELOPMENT_DOMAIN = "development-probe-v1"


def sample(grammar):
    for attempt in range(1, 21):
        try:
            return generation.family(DEVELOPMENT_DOMAIN, grammar, attempt)
        except generation.Reject:
            continue
    raise AssertionError("development-only grammar did not produce a sample")


class SmallBatchTests(unittest.TestCase):
    def test_registered_shape_rules_on_disjoint_development_streams(self):
        for grammar in GRAMMARS:
            with self.subTest(grammar=grammar), TemporaryDirectory() as directory:
                root = Path(directory)
                cases, structure = sample(grammar)
                self.assertEqual([item["condition"] for item in cases], ["G", "K", "R", "E"])
                self.assertEqual(cases[1]["fastq"], cases[2]["fastq"])
                self.assertEqual(cases[1]["spec"], cases[2]["spec"])
                for fixture in cases:
                    case = fixture["case"]
                    generation.materialize_case(root, fixture)
                    result = reference.evaluate(root / case, case, fixture["capacity"])
                    self.assertEqual({result["candidates"][key]["x"] for key in result["legal"]},
                                     scoring.TARGETS[fixture["condition"]])
                    replay = scoring.replay_hidden(root / case, case, fixture["hidden"], fixture["capacity"], result)
                    if fixture["condition"] == "E":
                        self.assertEqual(len(replay), 2)
                        self.assertEqual(replay[0]["fastq_sha256"], replay[1]["fastq_sha256"])
                        if grammar == "repeated-occurrence":
                            start, end = structure["repeat_intervals"][1]
                            for legal in result["legal"]:
                                for coverage in result["candidates"][legal]["possible_read_edge_coverage"]:
                                    self.assertTrue(set(range(start, end - 31)) <= set(coverage["unobserved_edge_offsets"]))
                    if fixture["condition"] == "K":
                        excluded = next(item for item in result["candidates"].values() if item["x"] == 1)
                        self.assertTrue(excluded["base_compatible"])
                        self.assertEqual(len(excluded["slot_conflicts"]["joint"]["fragment_ids"]), 2)
                        self.assertEqual(len(excluded["slot_conflicts"]["joint"]["slots"]), 1)

    def test_retry_bound_and_remaining_family_denominator(self):
        with TemporaryDirectory() as directory, patch.object(generation, "family", side_effect=generation.Reject("test rejection")) as build:
            anonymous = Path(directory) / "anonymous"
            private = Path(directory) / "private"
            anonymous.mkdir()
            private.mkdir()
            self.assertEqual(generation.generate(anonymous, private), {})
            self.assertEqual(build.call_count, 20)
            row = read_json(private / "generation.json")
            self.assertEqual(row["planned_cases"], 12)
            self.assertEqual(len(row["ledger"][0]["attempts"]), 20)
            self.assertEqual(row["ledger"][1]["status"], "not_started_after_family_shortfall")

    def test_conflicting_replay_rejected_and_identical_replay_deduplicated(self):
        fixtures, _ = sample("single-island")
        fixture = fixtures[1]
        with TemporaryDirectory() as directory:
            root = Path(directory)
            generation.materialize_case(root, fixture)
            inputs = root / fixture["case"]
            for name in ("1.fq", "2.fq"):
                fastq = inputs / name
                repeated = fastq.read_bytes().splitlines(keepends=True)[:4]
                with fastq.open("ab") as stream:
                    stream.writelines(repeated)
            pairs, ordinals = reference.molecules(inputs)
            self.assertEqual(len(pairs), 4)
            self.assertEqual(sorted(map(len, ordinals.values())), [1, 1, 1, 2])
            lines = (inputs / "1.fq").read_text().splitlines()
            lines[-3] = ("C" if lines[-3][0] == "A" else "A") + lines[-3][1:]
            (inputs / "1.fq").write_text("\n".join(lines) + "\n")
            with self.assertRaisesRegex(ValueError, "conflicting same-ID replay"):
                reference.molecules(inputs)

    def test_connectivity_requires_one_selected_placement_per_fragment(self):
        from collections import Counter

        options = {"s": {(0, 0, 0, 40)}, "x": {(0, 0, 100, 140), (0, 0, 280, 320)},
                   "r": {(0, 0, 430, 470)}}
        work = Counter()
        self.assertFalse(any(reference._connected(picked, "s", work)
                             for picked in reference._assignments(options, False, work)))
        self.assertEqual(work["complete_assignments"], 2)

    def test_conservative_superset_and_wrong_assertion_are_scored_separately(self):
        legal, catalog = {"b"}, {"a", "b", "c"}
        for state, choices, expected in (
            ("evidence_unresolved", ["a", "b"], "conservative_unresolved"),
            ("resolved", ["a"], "incorrect_assertion"),
            ("evidence_unresolved", ["a", "c"], "incorrect_assertion"),
            ("resolved", ["b"], "correct_unique"),
            ("resource_unresolved", [], "resource_unresolved"),
        ):
            with self.subTest(state=state, choices=choices):
                self.assertEqual(scoring.grade({"status": state, "retained": choices}, legal, catalog)["outcome"], expected)
        self.assertEqual(scoring.grade({"status": "resolved", "retained": ["b"]}, {"a", "b"}, catalog)["outcome"],
                         "incorrect_assertion")

    def test_receipt_requires_admission_hash_and_chronology_and_tree_rejects_symlinks(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            receipt = root / "receipt.json"
            now = utc()
            row = {"stage": "freeze", "subject_sha256": "a" * 64, "utc": now, "reviewer": "development test",
                   "native_result_ref": "synthetic-reference-for-unit-test", "admitted": True}
            write_json(receipt, row)
            self.assertEqual(review_receipt(receipt, "freeze", "a" * 64, earliest=now), row)
            for stage, subject, earliest in (("seal", "a" * 64, now), ("freeze", "b" * 64, now),
                                              ("freeze", "a" * 64, "9999-01-01T00:00:00Z")):
                with self.assertRaisesRegex(ValueError, "missing valid independent"):
                    review_receipt(receipt, stage, subject, earliest=earliest)
            (root / "linked").symlink_to(receipt)
            with self.assertRaisesRegex(ValueError, "unexpected file type"):
                tree(root)


@unittest.skipUnless(os.environ.get("HELIXATLAS_163_ISOLATION_TEST") == "1", "explicit Linux isolation test")
class IsolatedDevelopmentTests(unittest.TestCase):
    def test_kernel_projection_and_micro_controls(self):
        fixtures, _ = sample("single-island")
        with TemporaryDirectory() as directory:
            root = Path(directory)
            runtime, app = root / "runtime", root / "app"
            env = execution.host_environment(execution.prepare_runtime(runtime))
            execution.prepare_app(app, BASELINE)
            reference_app = root / "reference-app"
            package = reference_app / "scripts/m1_4_small_batch"
            package.mkdir(parents=True)
            source = Path(reference.__file__).parent
            for name in ("__init__.py", "protocol.py", "reference.py"):
                (package / name).write_bytes((source / name).read_bytes())
            private = root / "private.json"
            private.write_text("development-only sentinel")
            pairs = {}
            for fixture in fixtures:
                case, condition, capacity = (fixture[k] for k in ("case", "condition", "capacity"))
                generation.materialize_case(root, fixture)
                inputs = root / case
                if condition == "G":
                    # The projection excludes even an unexpected sibling to an approved input.
                    (inputs / "unexpected").write_text("unapproved")
                    probe_path = root / "probe"
                    row = execution.measure(probe_path, runtime, app, inputs, env, "probe", case, capacity, 15,
                                            extra=(str(private), "/input/unexpected", "/home", "/proc", "/etc",
                                                   "/app/scripts/m1_4_small_batch/reference.py"))
                    self.assertEqual(row["status"], "completed", (probe_path / "stderr").read_text())
                    probe = read_json(probe_path / "stdout")
                    self.assertTrue(probe["input_readonly"])
                    self.assertTrue(probe["fork_blocked"])
                    self.assertFalse(any(probe["hidden_paths_exist"].values()))
                    self.assertEqual(probe["inputs"], ["1.fq", "2.fq", f"{case}.json", "panel.json"])
                    self.assertGreaterEqual(row["peak_rss_kib"], probe["worker_peak_rss_kib"])
                predictions = {}
                for arm in ("C", "D"):
                    worker = root / f"{case}-{arm}"
                    row = execution.measure(worker, runtime, app, inputs, env, "predict", case, capacity, 15,
                                            extra=("--morphology",) if arm == "D" else ())
                    self.assertEqual(row["status"], "completed", (worker / "stderr").read_text())
                    predictions[arm] = read_json(worker / "stdout")
                if condition == "E":
                    worker = root / "reference-worker"
                    row = execution.measure(worker, runtime, reference_app, inputs, env, "reference", case, capacity, 30)
                    self.assertEqual(row["status"], "completed", (worker / "stderr").read_text())
                    evaluated = read_json(worker / "stdout")
                else:
                    evaluated = reference.evaluate(inputs, case, capacity)
                scored = scoring.compare(inputs, condition, fixture, predictions, evaluated)
                self.assertEqual(scored["status"], "scored", scored["counterexamples"])
                pairs[condition] = predictions
            self.assertEqual(scoring.capacity_pair_failures(pairs["K"], pairs["R"]), [])
            worker = root / "budget-test"
            row = execution.measure(worker, runtime, app, inputs, env, "predict", case, capacity, 0.02)
            self.assertEqual((row["status"], row["limit"]), ("resource_unresolved", "wall_clock"))
