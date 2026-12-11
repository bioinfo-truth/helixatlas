"""Development-only checks. These seeds are outside the registered batch domain."""

from copy import deepcopy
from hashlib import sha256
import json
import os
from pathlib import Path
from shutil import copy2, copytree
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from helixatlas_sphere.local_path_shape import predict as predict_case
from scripts.m1_4_small_batch import __main__ as batch_cli, execution, generation, protocol, reference, scoring
from scripts.m1_4_small_batch.protocol import BASELINE, GRAMMARS, K, digest, read_json, review_receipt, tree, utc, write_json


DEVELOPMENT_DOMAIN = "development-probe-v1"
DEVELOPMENT_SEED = sha256(b"development-only test fixture anonymity").digest()


def sample(grammar, seed=DEVELOPMENT_SEED):
    for attempt in range(1, 21):
        try:
            return generation.family(DEVELOPMENT_DOMAIN, grammar, attempt, seed)
        except generation.Reject:
            continue
    raise AssertionError("development-only grammar did not produce a sample")


def _evidence(name, contents):
    if destination := os.environ.get("HELIXATLAS_163_DEV_EVIDENCE"):
        write_json(Path(destination) / name, contents)


def _development_receipt(path, stage, subject):
    write_json(path, {"stage": stage, "subject_sha256": digest(subject), "utc": utc(),
                      "reviewer": "development-only simulator", "native_result_ref": "synthetic-test",
                      "admitted": True})


def _predict(inputs, fixture):
    return {arm: json.loads(json.dumps(predict_case(inputs / "panel.json", fixture["case"], morphology=arm == "D",
                                                    sampling_capacity=fixture["capacity"]))) for arm in ("C", "D")}


class SmallBatchTests(unittest.TestCase):
    def test_registered_shape_rules_on_disjoint_development_streams(self):
        controls = {}
        for grammar in GRAMMARS:
            with self.subTest(grammar=grammar), TemporaryDirectory() as directory:
                root = Path(directory)
                cases, structure = sample(grammar)
                self.assertEqual([item["condition"] for item in cases], ["G", "K", "R", "E"])
                self.assertEqual(cases[1]["fastq"], cases[2]["fastq"])
                self.assertEqual(cases[1]["spec"], cases[2]["spec"])
                reports = {}
                controls[grammar] = {}
                for fixture in cases:
                    case = fixture["case"]
                    generation.materialize_case(root, fixture)
                    result = reference.evaluate(root / case, case, fixture["capacity"])
                    paired = _predict(root / case, fixture)
                    scored = scoring.compare(root / case, fixture["condition"], fixture, paired, result)
                    self.assertEqual(scored["status"], "scored", scored)
                    reports[fixture["condition"]] = paired
                    controls[grammar][fixture["condition"]] = {
                        "C_to_D": scored["C_to_D"], "candidate_count": len(result["candidates"]),
                        "base_x": sorted(result["candidates"][key]["x"] for key in result["base_compatible"]),
                        "legal_x": sorted(result["candidates"][key]["x"] for key in result["legal"]),
                        "physical_fragments": result["physical_fragments"],
                    }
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
                self.assertEqual(scoring.capacity_pair_failures(reports["K"], reports["R"]), [])
        _evidence("development-control-results.json", controls)

    def test_internal_rejoins_have_two_alleles_per_side_in_actual_mates(self):
        fixtures, structure = sample("internal-rejoins")
        evidence = {}
        with TemporaryDirectory() as directory:
            for fixture in fixtures:
                case = fixture["case"]
                root = Path(directory)
                generation.materialize_case(root, fixture)
                pairs, _ = reference.molecules(root / case)
                spec = fixture["spec"]
                phases, _ = reference.candidate_matrix(spec)
                verified = []
                for side, (region, parts) in enumerate(zip(structure["regions"], structure["island_parts"], strict=True)):
                    start, end = region
                    rejoin, split = start + parts[0], start + parts[0] + parts[1]
                    for boundary, offset in ((rejoin, rejoin - 1), (split, split - K)):
                        words = []
                        for allele in (0, 1):
                            path = phases[allele * 2 if side == 0 else allele]
                            edge = path[offset:offset + K + 1]
                            words.append(edge)
                            matches = []
                            for fragment, pair in pairs.items():
                                for index, raw in enumerate(pair):
                                    oriented = raw if index == 0 else reference.rc(raw)
                                    for grid in spec["assay_starts"]:
                                        a = grid[index]
                                        if a <= offset and offset + K + 1 <= a + len(raw) and path[a:a + len(raw)] == oriented:
                                            raw_at = offset - a if index == 0 else a + len(raw) - offset - K - 1
                                            matches.append({"fragment_id": fragment, "mate": index + 1,
                                                            "strand": "+" if index == 0 else "-",
                                                            "mate_path_interval": [a, a + len(raw)],
                                                            "mate_raw_edge_interval": [raw_at, raw_at + K + 1],
                                                            "raw_mate": raw})
                            self.assertTrue(matches, (fixture["condition"], side, boundary, allele))
                            match_ids = {(item["fragment_id"], item["mate"]) for item in matches}
                            for proof in fixture["junction_witnesses"]:
                                registered = next(item for item in proof if
                                                  (item["side"], item["boundary"], item["allele"]) == (side, boundary, allele))
                                self.assertEqual(registered["edge_literal"], edge)
                                self.assertEqual({(item["fragment_id"], item["mate"]) for item in registered["mates"]}, match_ids)
                            verified.append({"side": side, "allele": allele, "branch_interval": [start, end],
                                             "shared_interval": [rejoin, split], "boundary": boundary,
                                             "edge_interval": [offset, offset + K + 1], "edge_literal": edge,
                                             "matches": matches})
                        self.assertNotEqual(words[0], words[1])
                        shared = slice(1, None) if boundary == rejoin else slice(None, -1)
                        self.assertEqual(words[0][shared], words[1][shared])
                evidence[fixture["condition"]] = {"case": case, "witnesses": verified}
        _evidence("internal-rejoin-raw-mates.json", evidence)

    def test_private_random_stream_replays_and_kr_share_bytes_under_two_seeds(self):
        receipts = []
        for seed in (DEVELOPMENT_SEED, sha256(b"second development sample").digest()):
            cases, structure = sample("internal-rejoins", seed)
            self.assertEqual(sample("internal-rejoins", seed), (cases, structure))
            k, r = cases[1:3]
            self.assertNotEqual(k["case"], r["case"])
            self.assertEqual(k["spec"], r["spec"])
            self.assertEqual(k["fastq"], r["fastq"])
            receipts.append({"structure": structure["parameter_sha256"], "seed_commitment": sha256(seed).hexdigest(),
                             "cases": [x["case"] for x in cases], "molecules": list(k["spec"]["fragments"]),
                             "order": k["hidden"][0]["order"], "R_order": r["hidden"][0]["order"],
                             "K_fastq_sha256": [sha256(raw).hexdigest() for raw in k["fastq"]],
                             "R_fastq_sha256": [sha256(raw).hexdigest() for raw in r["fastq"]],
                             "K_spec_sha256": sha256(json.dumps(k["spec"], sort_keys=True).encode()).hexdigest(),
                             "R_spec_sha256": sha256(json.dumps(r["spec"], sort_keys=True).encode()).hexdigest()})
        self.assertEqual(receipts[0]["structure"], receipts[1]["structure"])
        for field in ("cases", "molecules"):
            self.assertFalse(set(receipts[0][field]) & set(receipts[1][field]))
        for first in receipts:
            self.assertEqual(first["order"], first["R_order"])
        self.assertNotEqual([receipts[0]["molecules"].index(f) for f in receipts[0]["order"]],
                            [receipts[1]["molecules"].index(f) for f in receipts[1]["order"]])
        _evidence("private-anonymization-replay.json", receipts)

    def test_scoring_rejects_missing_required_molecule_and_shared_occurrence_error(self):
        fixtures, structure = sample("repeated-occurrence")
        evidence = {}
        with TemporaryDirectory() as directory:
            for fixture in (fixtures[1], fixtures[3]):
                case, condition = (fixture[key] for key in ("case", "condition"))
                root = Path(directory)
                generation.materialize_case(root, fixture)
                inputs = root / case
                result = reference.evaluate(inputs, case, fixture["capacity"])
                reports = _predict(inputs, fixture)
                self.assertEqual(scoring.compare(inputs, condition, fixture, reports, result)["status"], "scored")
                edited = deepcopy(reports)
                key = result["legal"][0]
                candidates = [next(item for item in edited[arm]["candidates"] if item["id"] == key) for arm in ("C", "D")]
                if condition == "K":
                    shape = candidates[1]["shape"]
                    fragment = sorted(shape["slot_options"])[0]
                    del shape["slot_options"][fragment]
                    del shape["witness"][fragment]
                    self.assertIn(fragment, result["candidates"][key]["required_cross_region_slots"])
                    expected = "invalid_or_missing_shape_slot_certificate"
                    evidence[condition] = {"original_shape": reports["D"]["candidates"][
                        edited["D"]["candidates"].index(candidates[1])]["shape"], "edited_shape": shape}
                else:
                    (near_start, _), (far_start, _) = structure["repeat_intervals"]
                    for candidate in candidates:
                        path = candidate["paths"][0]
                        self.assertEqual(path["sequence"][near_start:near_start + K + 1],
                                         path["sequence"][far_start:far_start + K + 1])
                        self.assertNotIn(near_start, path["unobserved_edge_offsets"])
                        path["unobserved_edge_offsets"].remove(far_start)
                    self.assertTrue(scoring._same_common(edited["C"], edited["D"]))
                    expected = "literal_occurrence_edge_coverage_mismatch"
                    evidence[condition] = {"candidate": key, "path_index": 0, "observed_edge_offset": near_start,
                                           "mislabelled_edge_offset": far_start,
                                           "same_edge_literal": candidates[0]["paths"][0]["sequence"][far_start:far_start + K + 1]}
                    coverage = result["candidates"][key]["possible_read_edge_coverage"][0]
                    evidence[condition]["reference_fragment_ids_by_offset"] = {
                        str(offset): coverage["possible_edge_fragment_ids"][offset] for offset in (near_start, far_start)}
                scored = scoring.compare(inputs, condition, fixture, edited, result)
                self.assertEqual(scored["status"], "counterexample", scored)
                hits = [item for item in scored["counterexamples"] if item["reason"] == expected]
                self.assertEqual(len(hits), 1 if condition == "K" else 2, scored)
                evidence[condition]["counterexamples"] = hits
        _evidence("independent-scoring-counterexamples.json", evidence)

    def test_malformed_predictions_are_unassessed(self):
        fixtures, _ = sample("single-island")
        fixture = fixtures[0]
        case = fixture["case"]
        with TemporaryDirectory() as directory:
            root = Path(directory)
            generation.materialize_case(root, fixture)
            inputs = root / case
            evaluated = reference.evaluate(inputs, case, fixture["capacity"])
            reports = _predict(inputs, fixture)
            missing_flow = deepcopy(reports["D"])
            del missing_flow["candidates"][0]["base"]["local_flow"]
            malformed = []
            for variant in ([], reports["D"] | {"candidates": {}}, reports["D"] | {"candidates": [None]},
                            reports["D"] | {"work": {}}, reports["D"] | {"status": []}, missing_flow):
                pair = reports | {"D": variant}
                scored = scoring.compare(inputs, "G", fixture, pair, evaluated)
                self.assertEqual(scored["status"], "evidence_insufficient", scored)
                self.assertEqual(scored["grades"]["D"]["outcome"], "malformed_prediction_receipt")
                self.assertEqual(scored["grades"]["D"]["unassessed"], sorted(evaluated["candidates"]))
                self.assertEqual(scored["counterexamples"], [])
                malformed.extend(scored["evidence_errors"])
        _evidence("malformed-receipt-variants.json", malformed)

    def test_sealed_missing_candidates_stops_scoring_and_freeze_cannot_restart_across_paths(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            request, rules_admit = root / "rules.json", root / "rules-receipt.json"
            freeze_admit, seal_admit = root / "freeze-receipt.json", root / "seal-receipt.json"
            origin, prediction_copy, score_copy = (root / key for key in ("first", "prediction-copy", "score-copy"))
            launches = []
            journal = root / "trusted-development-task"
            identity = {"commit": "development-only"}
            environment = {"dependencies": {}}
            original_generate = generation.generate

            def generate_development(anonymous, private):
                return original_generate(anonymous, private, domain=DEVELOPMENT_DOMAIN, anonymity_seed=DEVELOPMENT_SEED)

            def stage_app(directory, *_args, **_kwargs):
                directory.mkdir()

            def measure(output, runtime, app, inputs, env, mode, case, capacity, seconds, *, extra):
                # In-process workers test the real orchestration, raw JSON envelopes and seals.
                began = utc()
                launches.append(mode)
                output.mkdir()
                if mode == "predict":
                    morphology = bool(extra)
                    result = predict_case(inputs / "panel.json", case, morphology=morphology,
                                          sampling_capacity=capacity)
                    if case == first_case and not morphology:
                        del result["candidates"]
                else:
                    result = reference.evaluate(inputs, case, capacity)
                write_json(output / "stdout", result)
                (output / "stderr").write_bytes(b"")
                return {"status": "completed", "mode": mode, "case": case, "capacity": capacity, "extra": list(extra),
                        "utc_started": began, "utc_finished": utc(), "wall_ns": 1, "peak_rss_kib": None,
                        "stdout_sha256": digest(output / "stdout"), "stderr_sha256": digest(output / "stderr")}

            with (patch.object(batch_cli, "code_identity", return_value=identity),
                  patch.object(protocol, "_launch_root", return_value=journal),
                  patch.object(generation, "generate", side_effect=generate_development),
                  patch.object(execution, "prepare_runtime", side_effect=lambda path: path.mkdir() or {}),
                  patch.object(execution, "prepare_app", side_effect=stage_app),
                  patch.object(execution, "host_environment", return_value=environment),
                  patch.object(execution, "measure", side_effect=measure)):
                batch_cli.request_rules(request)
                _development_receipt(rules_admit, "rules", request)
                freeze = batch_cli.prepare(origin, request, rules_admit)
                first_case = read_json(origin / "private/generation.json")["ledger"][0]["materialized"]["G"]
                manifest = read_json(freeze)
                self.assertEqual(manifest["anonymity_commitment_sha256"],
                                 digest(origin / "private" / generation.ANONYMITY_FILE))
                copytree(origin, prediction_copy)
                with self.assertRaisesRegex(ValueError, "independent freeze admission"):
                    batch_cli.predict(origin, rules_admit)
                self.assertEqual(launches, [])
                self.assertFalse(journal.exists())
                _development_receipt(freeze_admit, "freeze", freeze)
                seal = batch_cli.predict(origin, freeze_admit)
                self.assertEqual(launches, ["predict"] * 24)
                prediction_ledger = origin / "predictions/resources.json"
                original_prediction_ledger = digest(prediction_ledger)
                self.assertEqual(len(read_json(prediction_ledger)["rows"]), 24)
                self.assertEqual(digest(prediction_copy / "freeze.json"), digest(freeze))
                with self.assertRaisesRegex(ValueError, "predict already claimed"):
                    batch_cli.predict(prediction_copy, freeze_admit)
                self.assertFalse((prediction_copy / "predictions").exists())
                self.assertEqual(launches, ["predict"] * 24)
                copytree(origin, score_copy)
                with self.assertRaisesRegex(ValueError, "independent seal admission"):
                    batch_cli.score(origin, freeze_admit)
                self.assertFalse((origin / "scores").exists())
                _development_receipt(seal_admit, "seal", seal)
                stdout = origin / "predictions" / f"{first_case}-C" / "stdout"
                original_stdout = stdout.read_bytes()
                stdout.write_bytes(original_stdout + b" ")
                with self.assertRaisesRegex(ValueError, "changed sealed output"):
                    batch_cli.score(origin, seal_admit)
                self.assertEqual(launches, ["predict"] * 24)
                stdout.write_bytes(original_stdout)
                ledger_file = batch_cli.score(origin, seal_admit)
                original_scores_ledger = digest(ledger_file)
                ledger = read_json(ledger_file)
                self.assertEqual(ledger["stop_reason"], "malformed_prediction_receipt")
                self.assertEqual(len(ledger["cases"]), 12)
                first, *remaining = ledger["cases"]
                self.assertEqual(first["status"], "evidence_insufficient")
                self.assertEqual(first["grades"]["C"]["outcome"], "malformed_prediction_receipt")
                self.assertEqual(first["grades"]["C"]["unassessed"], first["candidate_ids"])
                self.assertEqual(first["grades"]["D"]["outcome"], "correct_unique")
                self.assertEqual(first["prediction_resources"]["C"]["stdout_sha256"], digest(stdout))
                self.assertEqual(read_json(stdout)["status"], "resolved")
                self.assertNotIn("candidates", read_json(stdout))
                self.assertTrue(all(row["status"] == "not_started" and row["unassessed"] == "all"
                                    and row["reason"] == ledger["stop_reason"] for row in remaining))
                minimal = origin / "scores/first-counterexample.json"
                self.assertIn("candidates", read_json(minimal)["reason"]["detail"])
                self.assertEqual(digest(score_copy / "freeze.json"), digest(freeze))
                self.assertEqual(digest(score_copy / "prediction-seal.json"), digest(seal))
                with self.assertRaisesRegex(ValueError, "score already claimed"):
                    batch_cli.score(score_copy, seal_admit)
                self.assertFalse((score_copy / "scores").exists())
                self.assertEqual(launches, ["predict"] * 24 + ["reference"])
                self.assertEqual(digest(prediction_ledger), original_prediction_ledger)
                self.assertEqual(digest(ledger_file), original_scores_ledger)
                evidence = {"domain": DEVELOPMENT_DOMAIN, "worker_measurement": "in-process simulator",
                            "freeze_sha256": digest(freeze), "prediction_seal_sha256": digest(seal),
                            "launches": {"first_prediction": 24, "copied_prediction": 0,
                                         "first_reference": 1, "copied_reference": 0},
                            "guards": ["missing freeze admission", "missing seal admission", "modified sealed stdout"],
                            "first_prediction_ledger_sha256": original_prediction_ledger,
                            "first_score_ledger_sha256": original_scores_ledger,
                            "claims": {name: read_json(origin / name / "stage-start.json")
                                       for name in ("predictions", "scores")}}
                _evidence("cross-directory-stage-claims.json", evidence)
                if destination := os.environ.get("HELIXATLAS_163_DEV_EVIDENCE"):
                    bundle = Path(destination) / "development-receipt-stop"
                    names = ["freeze.json", "prediction-seal.json", "predictions/resources.json",
                             "scores/ledger.json", "scores/first-counterexample.json",
                             f"scores/{first_case}/stdout", f"scores/{first_case}/score.json"]
                    names += [f"predictions/{first_case}-{arm}/{name}" for arm in ("C", "D")
                              for name in ("stdout", "stderr", "receipt.json")]
                    for name in names:
                        target = bundle / name
                        target.parent.mkdir(parents=True, exist_ok=True)
                        copy2(origin / name, target)

    def test_retry_bound_and_remaining_family_denominator(self):
        with TemporaryDirectory() as directory, patch.object(generation, "family", side_effect=generation.Reject("test rejection")) as build:
            anonymous = Path(directory) / "anonymous"
            private = Path(directory) / "private"
            anonymous.mkdir()
            private.mkdir()
            self.assertEqual(generation.generate(anonymous, private, domain=DEVELOPMENT_DOMAIN,
                                                 anonymity_seed=DEVELOPMENT_SEED), {})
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
