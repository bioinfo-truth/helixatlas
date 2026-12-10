"""Compare the registered loop, all placements, and provenance to direct scans."""

import json
import unittest
from pathlib import Path

from helixatlas_sphere.repeat_loop import _analyze_case, _seed_component, analyze
from scripts.repeat_loop_reference import COMPLEMENT, exhaust

FIXTURE = Path(__file__).parent / "fixtures" / "repeat_loop"
MANIFEST = FIXTURE / "manifest.json"


def _label(explanation):
    return f"{explanation['traversals']}/{explanation['exit_id']}"


class RepeatLoopTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.prediction = analyze(MANIFEST)
        cls.cases = {case["id"]: case for case in cls.prediction["cases"]}
        cls.reference = exhaust(MANIFEST, FIXTURE / "registered.fasta")
        cls.manifest = json.loads(MANIFEST.read_text())

    def test_registered_explanations_and_every_placement_pair_match_reference(self):
        self.assertEqual(self.cases.keys(), self.reference["cases"].keys())
        for case_id, case in self.cases.items():
            with self.subTest(case=case_id):
                oracle = self.reference["cases"][case_id]
                equivalent = [_label(row) for group in case["equivalence_classes"] for row in group]
                self.assertEqual(equivalent, oracle["compatible_within_budget"])
                self.assertEqual(len(case["equivalence_classes"]), int(bool(equivalent)))
                self.assertEqual({row["fragment_id"]: row["input_ordinals"] for row in case["fragments"]},
                                 oracle["input_ordinals"])
                self.assertEqual([_label(row) for row in case["explanations"]], [
                    label for label, candidate in self.reference["paths"].items()
                    if candidate["traversals"] <= case["enumeration"]["max_traversals"]
                ])
                for explanation in case["explanations"]:
                    self.assert_explanation(case, explanation, oracle)

    def assert_explanation(self, case, explanation, oracle):
        label = _label(explanation)
        path = self.reference["paths"][label]
        self.assertEqual({key: explanation[key] for key in path}, path)
        k = self.prediction["k"]
        self.assertEqual(explanation["path_steps"], len(path["sequence"]) - k)
        self.assertEqual(explanation["compatible"], label in oracle["compatible_within_budget"])
        self.assertEqual(explanation["window"], oracle["windows"][label])
        supporting = oracle["supporting_fragment_ids"][label]
        self.assertEqual(explanation["supporting_fragment_ids"], supporting)
        self.assertEqual(explanation["fragment_support_count"], len(supporting))
        self.assertEqual(explanation["excluded_fragment_ids"], [
            fragment for fragment in oracle["scores"][label] if fragment not in supporting
        ])
        self.assertEqual([row["fragment_id"] for row in explanation["fragments"]],
                         list(oracle["scores"][label]))
        for fragment in explanation["fragments"]:
            expected = oracle["scores"][label][fragment["fragment_id"]]
            mates = fragment["mate_placements"]
            actual = [
                [(placement["strand"], *placement["path_interval"]) for placement in locations]
                for locations in mates
            ]
            self.assertEqual(actual, expected["mates"])
            accepted, rejected = [], []
            for alternative in fragment["placement_pairs"]:
                i, j = alternative["placement_indices"]
                strand1, start1, end1 = actual[0][i]
                strand2, start2, end2 = actual[1][j]
                span = alternative["implied_span_bp"]
                self.assertEqual(alternative["orientation"], {"+": "F", "-": "R"}[strand1]
                                 + {"+": "F", "-": "R"}[strand2])
                self.assertEqual(alternative["r2_minus_r1_start_steps"], start2 - start1)
                self.assertEqual(alternative["outer_path_interval"],
                                 [min(start1, start2), max(end1, end2)])
                self.assertEqual(alternative["outer_path_steps"] + k, span)
                if alternative["exclusions"]:
                    rejected.append([i, j, span, alternative["exclusions"]])
                else:
                    accepted.append([i, j, span])
            self.assertEqual(accepted, expected["accepted"])
            self.assertEqual(rejected, expected["rejected"])
            self.assertEqual(fragment["compatible"], bool(accepted))
            self.assertEqual(fragment["exclusions"], [] if accepted else ["no_compatible_placement_pair"])
            for mate, placements in enumerate(mates, 1):
                for placement in placements:
                    start, stop = placement["path_interval"]
                    self.assert_source(case, placement, path["sequence"][start:stop])
                    self.assertEqual(placement["mate"], mate)
                    self.assertEqual(placement["fragment_id"], fragment["fragment_id"])
                    self.assertEqual(placement["original_interval"], [0, 150])

    def assert_source(self, case, placement, literal):
        read = case["raw_reads"][placement["read_index"]]
        for key in ("fragment_id", "mate", "read_id"):
            self.assertEqual(placement[key], read[key])
        start, stop = placement["original_interval"]
        sequence = read["sequence"]
        reverse = placement["strand"] == "-"
        self.assertEqual(placement["interval"], [150 - stop, 150 - start] if reverse else [start, stop])
        source = sequence[start:stop]
        if reverse:
            source = source[::-1].translate(COMPLEMENT)
        self.assertEqual(source, literal)

    def test_raw_paths_and_legal_unobserved_transitions(self):
        k = self.prediction["k"]
        for case_id, case in self.cases.items():
            with self.subTest(case=case_id):
                for read in case["raw_reads"]:
                    seq = read["sequence"]
                    self.assertEqual(len(seq), 150)
                    encoded = seq.translate(str.maketrans("ACGT", "0123"))
                    self.assertEqual(read["oriented_states"],
                                     [int(encoded[i:i+k], 4) for i in range(len(seq)-k+1)])
                transitions = case["transitions"]
                expected = self.reference["cases"][case_id]["transitions"]
                self.assertEqual(transitions["legal_unobserved"], expected["legal_unobserved"])
                self.assertTrue(transitions["legal_unobserved"])
                observed = {}
                for literal, positions in transitions["observed"].items():
                    for placement in positions:
                        self.assert_source(case, placement, literal)
                    observed[literal] = sorted([
                        row["read_index"], row["strand"], row["original_interval"][0]
                    ] for row in positions)
                self.assertEqual(observed, expected["observed"])

    def test_controls_keep_or_narrow_the_same_loop(self):
        expected = {
            "direction_and_span": ["2/A"],
            "orientation_only": ["1/A", "2/A", "3/A"],
            "span_only": ["2/A", "2/B"],
            "no_flank_geometry": list(self.reference["paths"]),
            "short_span": list(self.reference["paths"]),
            "multiple_placements": list(self.reference["paths"]),
            "span_conflict": [],
            "swapped_seed": ["2/A"],
            "disconnected_fragment": [],
            "bridged_fragment": ["2/A"],
            "multiple_seed_windows": list(self.reference["paths"]),
        }
        for case_id, labels in expected.items():
            case = self.cases[case_id]
            self.assertEqual([_label(row) for group in case["equivalence_classes"] for row in group], labels)
            status = "unresolved" if len(labels) > 1 else "resolved" if labels else "conflict"
            self.assertEqual(case["structural_status"], status)
            self.assertEqual(case["resource_status"], "complete")
        for case_id in ("direction_and_span", "orientation_only", "span_only",
                        "no_flank_geometry", "short_span"):
            self.assertEqual(self.cases[case_id]["window"]["seed_fragment_id"], "short")
        survivor = self.cases["direction_and_span"]["explanations"][2]["fragments"][1]
        pair, = survivor["placement_pairs"]
        self.assertEqual(pair["implied_span_bp"], 869)
        self.assertEqual(pair["outer_path_steps"], 838)
        self.assertEqual(pair["r2_minus_r1_start_steps"], 719)
        self.assertEqual(self.prediction["scope"], "registered_local_repeat_loop")

    def test_seed_swap_changes_initial_window_and_flank_extension(self):
        main, swapped = (next(row for row in self.manifest["cases"] if row["id"] == name)
                         for name in ("direction_and_span", "swapped_seed"))
        self.assertEqual({**main, "id": swapped["id"], "seed_fragment_id": "flank"}, swapped)
        first, second = (self.cases[case["id"]]["explanations"][2] for case in (main, swapped))
        self.assertEqual(first["fragments"], second["fragments"])
        for explanation, seed, initial, other, relation in (
            (first, "short", [107, 299], "flank", "extends_both"),
            (second, "flank", [39, 908], "short", "within"),
        ):
            self.assertEqual(_label(explanation), "2/A")
            window = explanation["window"]
            self.assertEqual(window["seed_fragment_id"], seed)
            row, = window["initial_windows"]
            self.assertEqual(row["seed_placement_indices"], [0, 0])
            self.assertEqual(row["initial_path_interval"], initial)
            alternative, = row["alternatives"]
            self.assertEqual(alternative["relations_to_seed"], {other: relation})
            self.assertEqual(alternative["reachable_path_interval"], [39, 908])
            self.assertTrue(alternative["compatible"])
        for row in self.cases["swapped_seed"]["explanations"]:
            if _label(row) != "2/A":
                self.assertEqual(row["window"]["initial_windows"], [])
                self.assertEqual(row["window"]["exclusions"], ["seed_no_compatible_placement_pair"])

    def test_only_seed_connected_fragments_extend_the_window(self):
        for name, attached, reachable in (
            ("disconnected_fragment", False, [107, 299]),
            ("bridged_fragment", True, [39, 908]),
        ):
            row = self.cases[name]["explanations"][2]
            self.assertEqual(_label(row), "2/A")
            self.assertTrue(all(fragment["compatible"] for fragment in row["fragments"]))
            window, = row["window"]["initial_windows"]
            alternative, = window["alternatives"]
            self.assertEqual(alternative["relations_to_seed"]["multi"], "disjoint")
            self.assertEqual(alternative["reachable_path_interval"], reachable)
            self.assertEqual(alternative["unlinked_fragment_ids"], [] if attached else ["multi"])
            self.assertEqual(alternative["compatible"], attached)
            self.assertEqual(row["compatible"], attached)
            self.assertEqual(row["window"]["exclusions"], [] if attached else ["no_connected_assignment"])
            self.assertEqual(row["fragment_support_count"], 3 if attached else 1)

    def test_seed_placements_stay_separate_when_only_some_link(self):
        candidate = self.cases["multiple_seed_windows"]["explanations"][2]
        self.assertEqual(_label(candidate), "2/A")
        windows = candidate["window"]["initial_windows"]
        self.assertEqual([row["initial_path_interval"] for row in windows],
                         [[272, 456], [272, 685], [501, 685]])
        self.assertEqual([row["seed_placement_indices"] for row in windows], [[0, 0], [0, 1], [1, 1]])
        alternatives = [row["alternatives"][0] for row in windows]
        self.assertEqual([option["compatible"] for option in alternatives], [True, True, False])
        self.assertEqual([option["reachable_path_interval"] for option in alternatives],
                         [[107, 456], [107, 685], [501, 685]])
        self.assertEqual(candidate["fragment_support_count"], 2)

    def test_touching_half_open_intervals_do_not_join(self):
        self.assertEqual(_seed_component({"seed": [150, 350], "touches": [350, 550]}, "seed"),
                         ([150, 350], {"seed"}))

    def test_multiplicity_and_replay_preserve_fragment_support(self):
        original, replayed = (self.cases[case] for case in ("direction_and_span", "replayed"))
        for key in ("window", "raw_reads", "explanations", "transitions", "equivalence_classes"):
            self.assertEqual(original[key], replayed[key])
        self.assertEqual(replayed["fragments"], [
            {"fragment_id": "short", "input_ordinals": [0, 3]},
            {"fragment_id": "flank", "input_ordinals": [1, 4]},
        ])
        for row in self.cases["multiple_placements"]["explanations"]:
            fragment, = row["fragments"]
            self.assertEqual(row["fragment_support_count"], 1)
            self.assertEqual([len(mate) for mate in fragment["mate_placements"]], [row["traversals"]] * 2)
            self.assertEqual(len(fragment["placement_pairs"]), row["traversals"] ** 2)
            self.assertEqual(sum(not pair["exclusions"] for pair in fragment["placement_pairs"]),
                             2 * row["traversals"] - 1)
            self.assertEqual(len(row["window"]["initial_windows"]), 2 * row["traversals"] - 1)

    def test_a_single_survivor_does_not_resolve_a_truncated_window(self):
        result = self.cases["resource_limit"]
        self.assertEqual(result["enumeration"]["omitted_candidates"], 4)
        self.assertEqual(result["equivalence_classes"], [[{"traversals": 1, "exit_id": "A"}]])
        self.assertEqual(result["resource_status"], "unresolved")
        self.assertEqual(result["structural_status"], "undetermined")
        self.assertEqual(self.reference["cases"]["resource_limit"]["compatible_full"], ["1/A", "2/A", "3/A"])
        self.assertEqual([_label(row) for row in result["explanations"]], ["1/A", "1/B"])
        self.assertTrue(all(row["window"]["initial_windows"] for row in result["explanations"]))
        case = {**self.manifest["cases"][0], "max_traversals": 0}
        empty_budget = _analyze_case(case, self.manifest["loop"], self.prediction["k"], FIXTURE)
        self.assertEqual(empty_budget["explanations"], [])
        self.assertEqual(empty_budget["structural_status"], "undetermined")
        self.assertEqual(empty_budget["resource_status"], "unresolved")

    def test_missing_mate_and_library_only_exclusion_are_explicit(self):
        case = next(row for row in self.manifest["cases"] if row["id"] == "short_span")
        loop = {**self.manifest["loop"], "traversal_range": [0, 0]}
        missing = _analyze_case(case, loop, self.prediction["k"], FIXTURE)
        for row in missing["explanations"]:
            fragment, = row["fragments"]
            self.assertEqual(fragment["exclusions"], ["mate_2_no_exact_placement"])
            self.assertEqual(len(fragment["mate_placements"][0]), 1)
            self.assertEqual(fragment["mate_placements"][1], [])
        short = {**case["fragments"]["short"], "library_span_bp": [193, 193]}
        case = {**case, "fragments": {"short": short}}
        conflict = _analyze_case(case, self.manifest["loop"], self.prediction["k"], FIXTURE)
        self.assertEqual(conflict["structural_status"], "conflict")
        for row in conflict["explanations"]:
            pair, = row["fragments"][0]["placement_pairs"]
            self.assertEqual(pair["exclusions"], ["library_span_bp"])
            self.assertEqual(row["window"]["initial_windows"], [])
            self.assertEqual(row["window"]["missing_pair_fragment_ids"], ["short"])


if __name__ == "__main__":
    unittest.main()
