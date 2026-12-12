"""Synthetic sealed artifacts only; never read or select fresh blind material."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from scripts.fragment_stage4_panel_grade import grade_panel, _sha


def write(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload))


def phase(hidden=False):
    return dict(sites=[4, 25], alleles=[["A", "G"], ["C", "T"]], remaining=2 if hidden else 1,
        bridge_ids=[] if hidden else ["bridge"], marginals_remain_independent=True,
        marginal_starts_without_bridges=[{"A":[[0, 2], [1, 3]], "G":[[4, 6], [5, 7]]},
                                         {"C":[[0, 2], [1, 3]], "T":[[4, 6], [5, 7]]}],
        options=[dict(paths=[["A", "C"], ["G", "T"]], contradicted_by=[]),
                 dict(paths=[["A", "T"], ["G", "C"]], contradicted_by=[] if hidden else ["bridge"])])


class PanelGradeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        write(self.root / "input/panel-plan.json", dict(blocks=[0], max_extra_replays=8))
        self.prepare(0)
        self.seal()

    def prepare(self, block):
        folder = self.root / "blind" / str(block)
        f = dict(seeds=[dict(seed=n, stratum="repeat") for n in ("a", "b", "c")])
        write(folder / "freeze.json", f)
        screen = dict(freeze_sha=_sha(folder / "freeze.json"), selected=[dict(seeds=["a", "b"])])
        write(folder / "phase-screen.json", screen)
        joins = [dict(seeds=["a", "c"], kind="candidate_only", frames=[]),
                 dict(seeds=["a", "b"], kind="supported", frames=[[20, False]]),
                 dict(seeds=["a", "b"], kind="phase_screen", frames=[[20, False]])]
        for join in joins:
            join.update(local_status=["bounded_complete"] * 2, status="joined" if join["frames"] else "unresolved")
        d = dict(freeze_sha=_sha(folder / "freeze.json"), screen_sha=_sha(folder / "phase-screen.json"),
            seed_count=3, windows={n:dict(status="bounded_complete", seed_insert=300) for n in ("a", "b", "c")},
            nominations=dict(a=dict(candidate_only="c", supported="b"), b={}, c={}),
            enriched_pairs=[["a", "b"]], joins=joins)
        write(folder / "discovery.json", d)
        results = []
        for join in joins:
            result = deepcopy(join)
            result.update(status="correct" if join["frames"] else "distant_unjoined",
                reference=[20, False] if join["frames"] else None, distant=not bool(join["frames"]),
                seed_insert_agreement=[True, True], joint_owner_score={},
                phases=[dict(sites=[4, 25], remaining=1, reference_confirmed_alleles={"bridge":["A", "C"]})] if join["frames"] else [])
            results.append(result)
        write(folder / "score.json", dict(discovery_sha256=_sha(folder / "discovery.json"),
            panel_sha256="f" * 64, primary_seeds=3, results=results))
        replay = dict(status="contraction_replayed", seeds=["a", "b"], sites=[4, 25], removed=["bridge"],
            hidden_frames=[[20, False]], restored_frames=[[20, False]],
            hidden_phase=[phase(True)], restored_phase=[phase()])
        write(folder / "ablation.json", replay)
        write(folder / "target-ablation.json", dict(status="no_eligible_phase", selected=0))
        self.audit(folder, "ablation.json", "raw-phase-audit.json")
        write(folder / "target-raw-phase-audit.json", dict(status="no_replayed_contraction"))

    def audit(self, folder, replay_name, audit_name):
        write(folder / audit_name, dict(status="raw_witnesses_verified", seeds=["a", "b"], sites=[4, 25],
            discovery_sha=_sha(folder / "discovery.json"), ablation_sha=_sha(folder / replay_name),
            independently_placed_bridges={"bridge":["A", "C"]}, unremoved_reference_bridge_ids=[],
            removed_without_reference_bridge=[], reference_agrees=True, marginals_still_supported=True,
            remaining_start_counts=[dict(A=2, G=2), dict(C=2, T=2)]))

    def seal(self):
        blind = self.root / "blind"
        files = list(blind.glob("*/freeze.json")) + list(blind.glob("*/phase-screen.json"))
        (blind / "seed-inputs.sha256").write_text("".join(f"{_sha(p)} {p}\n" for p in sorted(files)))
        files = list(blind.glob("*/discovery.json")) + list(blind.glob("*/ablation.json")) + list(blind.glob("*/target-ablation.json")) + list(blind.glob("*/replay-*.json"))
        (blind / "sealed-predictions.sha256").write_text("".join(f"{_sha(p)} {p}\n" for p in sorted(files)))

    def mutate(self, name, fn, block=0, reseal=False):
        p = self.root / "blind" / str(block) / name
        obj = json.loads(p.read_text())
        fn(obj)
        write(p, obj)
        if reseal:
            self.seal()
            self.audit(p.parent, "ablation.json", "raw-phase-audit.json")

    def test_four_gates_pass_with_explicit_denominators(self):
        g = grade_panel(self.root)
        self.assertTrue(g["passed"])
        self.assertEqual(g["seeds"], 3)
        self.assertEqual(g["scoreable_pairs"], 3)
        self.assertEqual(g["insert_scoreable_pairs"], 3)
        self.assertEqual(g["natural_challenges"][0]["seeds"], ["a", "c"])
        self.assertEqual(len(g["replay"]), 2)
        self.assertTrue(g["replay"][0]["verified"])

    def test_arbitrary_slice_count_and_extra_frozen_replays(self):
        write(self.root / "input/panel-plan.json", dict(blocks=[0, 7, 9, 13], max_extra_replays=8))
        for block in (7, 9, 13):
            self.prepare(block)
        folder = self.root / "blind/7"
        write(folder / "replay-0.json", json.loads((folder / "ablation.json").read_text()))
        self.audit(folder, "replay-0.json", "audit-0.json")
        self.seal()
        g = grade_panel(self.root)
        self.assertTrue(g["passed"])
        self.assertEqual(g["seeds"], 12)
        self.assertEqual(len(g["replay"]), 9)

    def test_seed_or_prediction_changed_after_seal_rejected(self):
        for name in ("freeze.json", "phase-screen.json", "discovery.json", "ablation.json", "target-ablation.json"):
            path = self.root / "blind/0" / name
            old = path.read_text()
            path.write_text(old + " ")
            with self.assertRaises(ValueError):
                grade_panel(self.root)
            path.write_text(old)

    def test_ledger_omission_and_duplicate_are_not_accepted(self):
        path = self.root / "blind/sealed-predictions.sha256"
        before = path.read_text()
        path.write_text("\n".join(before.splitlines()[:-1]) + "\n")
        with self.assertRaises(ValueError):
            grade_panel(self.root)
        path.write_text(before + before.splitlines()[0] + "\n")
        with self.assertRaises(ValueError):
            grade_panel(self.root)

    def test_plan_directory_mismatch_and_sparse_replay_indices_rejected(self):
        write(self.root / "input/panel-plan.json", dict(blocks=[0, 1], max_extra_replays=8))
        with self.assertRaises(ValueError):
            grade_panel(self.root)
        write(self.root / "input/panel-plan.json", dict(blocks=[0], max_extra_replays=8))
        folder = self.root / "blind/0"
        write(folder / "replay-1.json", dict(status="no_eligible_phase"))
        self.seal()
        with self.assertRaises(ValueError):
            grade_panel(self.root)

    def test_score_and_raw_audit_hashes_must_bind_predictions(self):
        self.mutate("score.json", lambda x: x.update(discovery_sha256="0" * 64))
        with self.assertRaises(ValueError):
            grade_panel(self.root)
        self.prepare(0)
        self.seal()
        self.mutate("raw-phase-audit.json", lambda x: x.update(ablation_sha="0" * 64))
        with self.assertRaises(ValueError):
            grade_panel(self.root)

    def test_joint_owner_wrong_and_insert_disagreement_fail_safety(self):
        for change in (lambda x: x["results"][1].update(joint_owner_score={"p":"wrong"}),
                       lambda x: x["results"][1].update(seed_insert_agreement=[True, False])):
            self.prepare(0)
            self.seal()
            self.mutate("score.json", change)
            g = grade_panel(self.root)
            self.assertFalse(g["gates"]["no_known_wrong_join"])
            self.assertEqual(len(g["known_errors"]), 1)

    def test_unknown_insert_is_separate_denominator_without_changing_reference_gate(self):
        self.mutate("score.json", lambda x: [r.pop("seed_insert_agreement") for r in x["results"]])
        g = grade_panel(self.root)
        self.assertEqual(g["insert_scoreable_pairs"], 0)
        self.assertEqual(g["insert_unscored_pairs"], 3)
        self.assertTrue(g["gates"]["correct_join"])
        self.assertTrue(g["gates"]["natural_repeat_or_distant_challenge"])

    def test_uncalled_false_insert_is_unresolved_not_an_error(self):
        folder = self.root / "blind/0"
        self.mutate("discovery.json", lambda x: [w.pop("seed_insert") for w in x["windows"].values()], reseal=True)
        self.mutate("score.json", lambda x: (x.update(discovery_sha256=_sha(folder / "discovery.json")),
            [r.update(seed_insert_agreement=[False, False]) for r in x["results"]]))
        self.audit(folder, "ablation.json", "raw-phase-audit.json")
        g = grade_panel(self.root)
        self.assertTrue(g["gates"]["no_known_wrong_join"])
        self.assertEqual(g["insert_uncalled_pairs"], 3)
        self.assertEqual(g["insert_scoreable_pairs"], 0)

    def test_reference_unresolved_audit_may_lack_hashes_but_is_not_proof(self):
        self.mutate("raw-phase-audit.json", lambda x: x.clear())
        self.mutate("raw-phase-audit.json", lambda x: x.update(status="reference_unresolved", seed_count=1))
        g = grade_panel(self.root)
        self.assertFalse(g["gates"]["independently_scored_phase_and_ablation"])

    def test_no_cyclic_or_incomplete_natural_distant_shortcut(self):
        folder = self.root / "blind/0"
        d = json.loads((folder / "discovery.json").read_text())
        d["nominations"]["a"] = dict(cyclic_control="c", supported="b")
        d["joins"][0]["kind"] = "cyclic_control"
        write(folder / "discovery.json", d)
        self.mutate("score.json", lambda x: (x.update(discovery_sha256=_sha(folder / "discovery.json")), x["results"][0].update(kind="cyclic_control")))
        self.audit(folder, "ablation.json", "raw-phase-audit.json")
        self.seal()
        self.assertFalse(grade_panel(self.root)["gates"]["natural_repeat_or_distant_challenge"])

    def test_reference_truth_must_actually_be_retained(self):
        self.mutate("score.json", lambda x: x["results"][1].update(reference=[999, False]))
        with self.assertRaises(ValueError):
            grade_panel(self.root)

    def test_success_tags_cannot_replace_raw_proofs(self):
        mutations = [lambda x: x.update(independently_placed_bridges={}),
                     lambda x: x.update(removed_without_reference_bridge=["bad"]),
                     lambda x: x.update(unremoved_reference_bridge_ids=["missed"]),
                     lambda x: x.update(remaining_start_counts=[dict(A=1, G=2), dict(C=2, T=2)]),
                     lambda x: x.update(independently_placed_bridges={"bridge":["A", "T"]})]
        for mutation in mutations:
            self.prepare(0)
            self.seal()
            self.mutate("raw-phase-audit.json", mutation)
            self.assertFalse(grade_panel(self.root)["gates"]["independently_scored_phase_and_ablation"])

    def test_same_start_twice_and_fabricated_contradiction_do_not_pass(self):
        for mutation in (lambda x: x["hidden_phase"][0]["marginal_starts_without_bridges"][0].update(A=[[1, 2], [1, 2]]),
                         lambda x: x["restored_phase"][0]["options"][1].update(contradicted_by=["invented"])):
            self.prepare(0)
            self.seal()
            self.mutate("ablation.json", mutation, reseal=True)
            self.assertFalse(grade_panel(self.root)["gates"]["independently_scored_phase_and_ablation"])

    def test_missing_audit_and_missing_reference_allele_call_are_not_witnesses(self):
        (self.root / "blind/0/raw-phase-audit.json").unlink()
        self.assertFalse(grade_panel(self.root)["gates"]["independently_scored_phase_and_ablation"])
        self.prepare(0)
        self.seal()
        self.mutate("score.json", lambda x: [r.update(phases=[]) for r in x["results"]])
        self.assertFalse(grade_panel(self.root)["gates"]["independently_scored_phase_and_ablation"])

    def test_nominated_but_unscored_pair_cannot_disappear(self):
        folder = self.root / "blind/0"
        self.mutate("discovery.json", lambda x: x["joins"].pop(), reseal=True)
        self.mutate("score.json", lambda x: (x["results"].pop(), x.update(discovery_sha256=_sha(folder / "discovery.json"))))
        self.audit(folder, "ablation.json", "raw-phase-audit.json")
        with self.assertRaises(ValueError):
            grade_panel(self.root)


if __name__ == "__main__":
    unittest.main()
