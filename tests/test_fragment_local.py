"""Semantic fixtures for the conditional, fragment-first reference mechanism."""
from dataclasses import replace
import math
import unittest

from pilot import reverse_complement
from helixatlas_path.solver import PairObservation
from helixatlas_path.fragment_local import (
    FragmentLocalConfig, build_fragment_local_problem, refine_fragment_local_problem,
)


def pair(name, first, oriented_second="GGTCC", q1="", q2=""):
    return PairObservation(name, first, reverse_complement(oriented_second), q1, q2[::-1])


def repeat_problem(config=None):
    seed = pair("seed", "ACGTA")
    # Two occurrences with equal exposed sphere frontiers and distinct interiors.
    donor = pair("basis", "GGGATACGTAGGGGGCCCCGGGCTACGTAGGGGG", "TATTT")
    return build_fragment_local_problem(seed, [donor], config)


def weights(problem, molecule):
    return sorted(r.log_weight for r in problem.responses if r.molecule_id == molecule)


def test_seed_only_defines_problem_without_assembly():
    p = build_fragment_local_problem(pair("seed", "ACGTA"))
    assert p.skeleton.molecule_id == "seed"
    assert p.skeleton.second_read.sequence == "GGTCC"
    assert p.skeleton.bridge.sequence is None
    assert p.skeleton.bridge.status == "unsequenced"
    assert len(p.interpretations) == 1
    assert p.seed_origin_status == p.genome_copy_status == "unresolved"


def test_repeat_preserves_placements_and_observational_class():
    p = repeat_problem()
    assert len(p.interpretations) == 2
    assert len(p.classes) == 1
    assert len(p.classes[0].member_ids) == 2
    offsets = {o.seed_offset for i in p.interpretations for o in i.first.occurrences}
    assert offsets == {5, 24}
    assert p.skeleton.bridge.sequence is None


def test_actual_new_read_splits_response_not_seed_physical_origin():
    p = repeat_problem()
    refined = refine_fragment_local_problem(p, [pair("new", "GGGATACGTA")])
    assert len(refined.classes) == 2
    assert len(refined.interpretations) == 2
    assert weights(refined, "new")[0] < weights(refined, "new")[1]
    # The new molecule might be in A while seed is in C. Neither is excluded.
    assert refined.seed_origin_status == "unresolved"
    assert refined.interpretation_scope == "conditional_endpoint_context"
    assert refined.skeleton.bridge.sequence is None


def test_duplicates_order_and_refinement_batch_invariance():
    p = repeat_problem()
    a, c = pair("a", "GGGATACGTA"), pair("c", "GGGCTACGTA")
    together = refine_fragment_local_problem(p, [a, c, a])
    sequential = refine_fragment_local_problem(refine_fragment_local_problem(p, [c]), [a])
    assert together == sequential
    assert len(together.responses) == 6  # Three molecules, not one per placement.
    assert together.status == "conflicting_evidence_unresolved"
    assert together.conflict_molecule_ids == ("a", "c")


def test_unrelated_evidence_neutral_does_not_reweight_or_split():
    p = repeat_problem()
    q = refine_fragment_local_problem(p, [pair("unrelated", "TTTTT", "AAAAA")])
    assert len(q.classes) == 1
    assert weights(q, "unrelated") == [0, 0]
    assert all(r.applicability == "neutral" for r in q.responses if r.molecule_id == "unrelated")
    assert q.interpretations == p.interpretations


def test_source_multiplicity_and_renaming_not_biological_candidates():
    p = repeat_problem()
    donor = p.basis_pairs[0]
    doubled = build_fragment_local_problem(pair("seed", "ACGTA"),
        [donor, replace(donor, pair_id="another")])
    assert len(doubled.interpretations) == 2
    assert [i.interpretation_id for i in doubled.interpretations] == [i.interpretation_id for i in p.interpretations]
    assert len(doubled.classes) == 1
    renamed = build_fragment_local_problem(pair("renamed_seed", "ACGTA"),
        [replace(donor, pair_id="renamed_donor")])
    assert [i.interpretation_id for i in renamed.interpretations] == [i.interpretation_id for i in p.interpretations]
    assert weights(renamed, "renamed_seed") == weights(p, "seed")


def test_one_shared_kmer_is_not_co_location_or_negative_evidence():
    p = repeat_problem()
    q = refine_fragment_local_problem(p, [pair("short_anchor", "ACGTT", "TTTTT")])
    assert weights(q, "short_anchor") == [0, 0]
    assert all(r.applicability == "neutral" for r in q.responses if r.molecule_id == "short_anchor")
    assert len(q.interpretations) == 2


def test_resource_cap_no_prefix_result():
    p = repeat_problem(FragmentLocalConfig(max_interpretations=1))
    assert p.status == "resource_unresolved"
    assert p.required_interpretations == 2
    assert p.interpretations == p.classes == p.responses == ()
    assert p.skeleton.bridge.sequence is None
    assert refine_fragment_local_problem(p, [pair("new", "GGGATACGTA")]).status == "resource_unresolved"


def test_soft_insert_and_phred_zero_never_hard_prune():
    seed = pair("seed", "ACGTA", "GGTCC")
    basis = pair("basis", "TTTACGTATTTGGTCCAAA", "TATTT")
    p = build_fragment_local_problem(seed, [basis],
        FragmentLocalConfig(expected_insert=1e8, insert_sd=1))
    assert p.interpretations[0].observed_frame_inserts == (13,)
    assert math.isfinite(p.responses[0].log_weight)
    assert p.responses[0].log_weight < 0
    assert len(p.interpretations) == 1
    zero = refine_fragment_local_problem(repeat_problem(), [pair("zero", "GGGATACGTA", q1="!" * 10)])
    assert weights(zero, "zero") == [0, 0]


def test_equal_total_scores_do_not_merge_different_response_vectors():
    q = refine_fragment_local_problem(repeat_problem(),
        [pair("a", "GGGATACGTA"), pair("c", "GGGCTACGTA")])
    totals = [sum(r.log_weight for r in q.responses if r.interpretation_id == i.interpretation_id)
              for i in q.interpretations]
    assert totals[0] == totals[1]
    assert len(q.classes) == 2


def test_invalid_config():
    for kwargs in [dict(expected_insert=float("nan")), dict(insert_sd=float("inf")),
                   dict(artifact_floor=0), dict(k=True), dict(max_interpretations=0)]:
        with unittest.TestCase().assertRaises(ValueError):
            FragmentLocalConfig(**kwargs)


def test_bad_input():
    for bad in [PairObservation("", "ACGTA", "GGACC"), PairObservation("s", "ACNTA", "GGACC"),
                PairObservation("s", "acgta", "GGACC"), PairObservation("s", "ACGTA", "GGACC", "!"),
                PairObservation("s", "ACGTA", "GGACC", "\n" * 5)]:
        with unittest.TestCase().assertRaises(ValueError):
            build_fragment_local_problem(bad)


def test_same_id_conflicting_content_errors_and_generator_input_works():
    p = repeat_problem()
    with unittest.TestCase().assertRaisesRegex(ValueError, "conflicting"):
        refine_fragment_local_problem(p, [pair("seed", "ACGTT")])
    q = refine_fragment_local_problem(p, (x for x in [pair("new", "GGGATACGTA")]))
    assert len(q.evidence) == 2


def test_new_fragment_joint_geometry_uses_its_own_lengths_and_anchors():
    seed = pair("seed", "ACGTA", "GGTCC")
    basis = pair("basis", "GGGATACGTATTTGGTCCAAA", "TATTT")
    p = build_fragment_local_problem(seed, [basis], FragmentLocalConfig(expected_insert=12, insert_sd=1))
    new = pair("new", "GGGATACGTA", "GGTCCAAA")
    q = refine_fragment_local_problem(p, [new])
    row = next(r for r in q.responses if r.molecule_id == "new")
    assert row.joint_placements[0].implied_inserts == (21,)
    assert row.joint_placements[0].relation_status == "observed_frame_soft_geometry"
    assert row.log_weight < 0  # New insert=21, not seed insert=13.
    assert q.skeleton.bridge.sequence is None


def test_extreme_finite_geometry_safe():
    seed = pair("seed", "ACGTA", "GGTCC")
    basis = pair("basis", "TTTACGTATTTGGTCCAAA", "TATTT")
    p = build_fragment_local_problem(seed, [basis],
        FragmentLocalConfig(expected_insert=1e308, insert_sd=1e-308))
    assert math.isfinite(p.responses[0].log_weight)


def test_joint_layout_budget_never_returns_partial_scores():
    p = repeat_problem(FragmentLocalConfig(max_joint_placements=2))
    assert p.status == "complete_local"
    q = refine_fragment_local_problem(p, [pair("new", "ACGTAACGTA", "GGTCCGGTCC")])
    assert q.status == "resource_unresolved"
    assert q.responses == q.classes == ()
    assert q.required_joint_placements > 2
    assert q.seed_origin_status == "unresolved"


# Existing project test discovery is unittest; use FunctionTestCase for concise fixtures.
def load_tests(loader, tests, pattern):
    return unittest.TestSuite(unittest.FunctionTestCase(value)
        for name, value in sorted(globals().items()) if name.startswith("test_") and callable(value))
