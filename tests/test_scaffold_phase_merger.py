from __future__ import annotations

import itertools
import unittest

from helixatlas_path.late_paired_link import (
    FragmentScaffold,
    FragmentScaffoldEndpoint,
    FragmentScaffoldPathConstraint,
    ScaffoldEndpointLift,
)
from helixatlas_path.local_equivalence_merger import (
    BoundarySignature,
    LocalEquivalenceComponent,
    LocalPathAlternative,
)
from helixatlas_path.local_topk_inference import (
    LocalTopKConfig,
    infer_local_top_k,
)
from helixatlas_path.raw_read_soft_factors import RawReadSoftFactorGraph
from helixatlas_path.scaffold_phase_merger import (
    ScaffoldPhaseConfig,
    publish_scaffold_phase_opinions,
)


class ScaffoldPhaseMergerTests(unittest.TestCase):
    @staticmethod
    def _component(
        component_id: str,
        start: int,
        alternatives: tuple[str, ...],
    ) -> LocalEquivalenceComponent:
        return LocalEquivalenceComponent(
            component_id,
            BoundarySignature(
                "major-local-path", start, start + 2, "AAA", "CCC"
            ),
            tuple(
                LocalPathAlternative(
                    alternative_id,
                    (
                        "AAA",
                        f"A{index}{alternative_id[-1]}",
                        "CCC",
                    ),
                )
                for index, alternative_id in enumerate(alternatives)
            ),
        )

    @classmethod
    def _graph(cls, second_alternatives=("major", "b")) -> RawReadSoftFactorGraph:
        return RawReadSoftFactorGraph(
            components=(
                cls._component("path-event:left", 0, ("major", "a")),
                cls._component(
                    "path-event:right", 10, second_alternatives
                ),
            ),
            events=(),
            opinions=(),
            reads=(),
            placements=(),
            pathlets=(),
            covers=(),
            proposals=(),
            residuals=(),
            audit={},
        )

    @staticmethod
    def _scaffold(
        molecule_id: str,
        pairs: tuple[tuple[str, str, str, str], ...],
        *,
        endpoint_lifts: tuple[ScaffoldEndpointLift, ...] = (),
    ) -> FragmentScaffold:
        endpoint = FragmentScaffoldEndpoint(
            f"{molecule_id}:r1", "r1", 8, ("AAA", "CCC"), None, ()
        )
        constraints = tuple(
            FragmentScaffoldPathConstraint(
                f"interpretation-{index}",
                left_component,
                left_alternative,
                right_component,
                right_alternative,
            )
            for index, (
                left_component,
                left_alternative,
                right_component,
                right_alternative,
            ) in enumerate(pairs)
        )
        return FragmentScaffold(
            f"scaffold:{molecule_id}",
            molecule_id,
            endpoint,
            endpoint,
            (),
            endpoint_lifts,
            constraints,
            "lifted" if endpoint_lifts or constraints else "registered",
        )

    @staticmethod
    def _phase_pair(
        left="a", right="b"
    ) -> tuple[tuple[str, str, str, str], ...]:
        return ((
            "path-event:left",
            left,
            "path-event:right",
            right,
        ),)

    def test_multiple_fragments_favor_one_existing_phased_combination(self) -> None:
        graph = self._graph()
        scaffolds = tuple(
            self._scaffold(f"molecule-{index}", self._phase_pair())
            for index in range(3)
        )
        phase = publish_scaffold_phase_opinions(graph, scaffolds)
        result = infer_local_top_k(
            phase.output_graph, LocalTopKConfig(top_k=8)
        )

        self.assertEqual(len(result.blocks), 1)
        self.assertEqual(
            result.blocks[0].hypotheses[0].event_alternatives,
            (("path-event:left", "a"), ("path-event:right", "b")),
        )
        self.assertEqual(result.blocks[0].hypotheses[0].log_weight, 3.0)
        self.assertEqual(result.audit["paired_event_relation_count"], 3)
        self.assertEqual(
            result.audit["paired_event_relation_evaluation_count"], 3
        )
        self.assertTrue(result.audit["paired_event_relations_evaluated_once"])

    def test_one_fragment_is_soft_and_deletes_no_combination(self) -> None:
        graph = self._graph()
        phase = publish_scaffold_phase_opinions(
            graph, (self._scaffold("molecule-1", self._phase_pair()),)
        )
        result = infer_local_top_k(
            phase.output_graph, LocalTopKConfig(top_k=8)
        )

        self.assertEqual(result.blocks[0].complete_hypothesis_space_size, 4)
        self.assertEqual(result.blocks[0].complete_hypotheses_materialized, 4)
        self.assertEqual(
            {row.log_weight for row in result.blocks[0].hypotheses},
            {0.0, 1.0},
        )
        self.assertEqual(graph.components, phase.output_graph.components)

    def test_equal_conflicting_groups_remain_tied_multi_explanation(self) -> None:
        graph = self._graph(("major", "b", "c"))
        scaffolds = (
            self._scaffold("b-1", self._phase_pair(right="b")),
            self._scaffold("b-2", self._phase_pair(right="b")),
            self._scaffold("c-1", self._phase_pair(right="c")),
            self._scaffold("c-2", self._phase_pair(right="c")),
        )
        phase = publish_scaffold_phase_opinions(graph, scaffolds)
        result = infer_local_top_k(
            phase.output_graph, LocalTopKConfig(top_k=8)
        )
        best = result.blocks[0].hypotheses[:2]

        self.assertEqual([row.log_weight for row in best], [2.0, 2.0])
        self.assertEqual(
            {row.event_alternatives for row in best},
            {
                (("path-event:left", "a"), ("path-event:right", "b")),
                (("path-event:left", "a"), ("path-event:right", "c")),
            },
        )

    def test_coordinate_explanations_share_one_molecule_phase_mass(self) -> None:
        graph = self._graph(("major", "b", "c"))
        scaffold = self._scaffold(
            "molecule-1",
            (*self._phase_pair(right="b"), *self._phase_pair(right="c")),
        )
        phase = publish_scaffold_phase_opinions(
            graph,
            (scaffold,),
            ScaffoldPhaseConfig(phase_log_weight_per_molecule=1.0),
        )
        relation = phase.opinions[0].relations[0]

        self.assertEqual(
            sum(weight for _left, _right, weight in relation.pair_log_weights),
            1.0,
        )
        self.assertEqual(phase.audit["maximum_phase_mass_per_molecule"], 1.0)

    def test_duplicates_abstentions_and_order_are_invariant(self) -> None:
        graph = self._graph()
        informative = self._scaffold("molecule-1", self._phase_pair())
        same_event = self._scaffold(
            "molecule-2",
            (("path-event:left", "a", "path-event:left", "a"),),
        )
        lift = ScaffoldEndpointLift(
            "molecule-3:r1",
            "placement:1",
            "path-event:left",
            "a",
            0,
            2,
            "single_read_bounded",
        )
        single_end = self._scaffold(
            "molecule-3", (), endpoint_lifts=(lift,)
        )
        rows = (informative, same_event, single_end)
        outputs = [
            publish_scaffold_phase_opinions(graph, order).to_dict()
            for order in itertools.permutations(rows)
        ]
        duplicate = publish_scaffold_phase_opinions(
            graph, (informative, informative)
        )

        self.assertTrue(all(row == outputs[0] for row in outputs[1:]))
        self.assertEqual(outputs[0]["audit"]["informative_molecule_count"], 1)
        self.assertEqual(
            outputs[0]["audit"]["same_event_constraint_excluded_count"], 1
        )
        self.assertEqual(
            outputs[0]["audit"]["single_end_scaffold_excluded_count"], 1
        )
        self.assertEqual(duplicate.audit["physical_molecule_count"], 1)
        self.assertEqual(duplicate.audit["exact_duplicate_scaffolds_collapsed"], 1)

        first = publish_scaffold_phase_opinions(graph, (informative,))
        second = publish_scaffold_phase_opinions(
            first.output_graph, (informative,)
        )
        self.assertEqual(
            first.output_graph.opinions, second.output_graph.opinions
        )
        self.assertEqual(second.audit["already_present_opinion_count"], 1)


if __name__ == "__main__":
    unittest.main()
