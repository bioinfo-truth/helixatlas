import unittest

from summarize_kmer_sphere_v4 import build_summary


def library(condition, method, replicate, call, rate, retained, ceiling):
    major, minor, error = condition
    return {
        "library_id": (
            f"heldout_major{major}_minor{minor}_e"
            f"{int(error * 1000):03d}_r{replicate}"
        ),
        "frontend": method,
        "assigned_pair_fraction": 0.9,
        "runtime_seconds": 1.0,
        "peak_rss_gb": 2.0,
        "ablations": {
            "F": {
                "sample_call": call,
                "branch_signatures_per_callable_mb": rate,
                "retained_loci": retained,
                "ceiling_positive_loci": ceiling,
                "absolute_fraction_error": 0.02 if minor else None,
                "abundance_cv": 0.2 if minor else None,
                "shared_fraction": 0.05 if minor else None,
            }
        },
    }


class SummarizeKmerSphereV4Tests(unittest.TestCase):
    def test_summary_uses_library_as_independent_unit(self):
        conditions = (
            (20, 0, 0.002),
            (15, 5, 0.002),
            (100, 0, 0.010),
            (95, 5, 0.010),
        )
        methods = ("external_pangenome", "reference_free_unitig")
        rows = [
            library(
                condition,
                method,
                replicate,
                call=condition[1] > 0,
                rate=0.1 if condition[1] == 0 else 3.0,
                retained=1 if condition[1] else 0,
                ceiling=1 if condition[1] else 0,
            )
            for condition in conditions
            for method in methods
            for replicate in range(5)
        ]
        selection = {
            "selected_configuration": "F",
            "advance_to_heldout": True,
            "factorial": [
                {
                    "configuration": "F",
                    "maximum_negative_branches_per_mb": 0.1,
                    "pooled_bubble_retention": 1.0,
                    "feasibility": {"pass": True},
                }
            ],
        }
        development = {
            "panel_sha256": "same",
            "selection": selection,
            "peak_rss_gb": 1.0,
        }
        heldout = {
            "panel_sha256": "same",
            "selection": selection,
            "libraries": rows,
            "gates": {
                "all_pass": True,
                "expand_panel": True,
            },
            "peak_rss_gb": 2.0,
        }
        summary = build_summary(development, heldout)
        group = summary["heldout_groups"]["major15_minor5_e002"][
            "external_pangenome"
        ]
        self.assertEqual(group["n_libraries"], 5)
        self.assertEqual(group["sample_calls"]["calls"], 5)
        self.assertEqual(group["pooled_retention"], 1.0)
        self.assertEqual(summary["peak_rss_gb"], 2.0)

    def test_summary_can_attach_evaluation_only_paralog_diagnostic(self):
        conditions = (
            (20, 0, 0.002),
            (15, 5, 0.002),
            (100, 0, 0.010),
            (95, 5, 0.010),
        )
        rows = [
            library(
                condition,
                method,
                replicate,
                call=condition[1] > 0,
                rate=0.1 if condition[1] == 0 else 3.0,
                retained=1 if condition[1] else 0,
                ceiling=1 if condition[1] else 0,
            )
            for condition in conditions
            for method in ("external_pangenome", "reference_free_unitig")
            for replicate in range(5)
        ]
        selection = {
            "selected_configuration": "F",
            "advance_to_heldout": True,
            "factorial": [],
        }
        development = {
            "panel_sha256": "same",
            "selection": selection,
            "peak_rss_gb": 1.0,
        }
        heldout = {
            "panel_sha256": "same",
            "selection": selection,
            "libraries": rows,
            "gates": {"all_pass": False, "expand_panel": False},
            "peak_rss_gb": 2.0,
        }
        paralog = {
            "candidate_table_sha256": "candidate",
            "locked_selection_sha256": "selection",
            "libraries": [{"frontend": "external_pangenome"}],
        }
        summary = build_summary(development, heldout, paralog)
        self.assertEqual(
            summary["paralog_diagnostic"]["candidate_table_sha256"],
            "candidate",
        )


if __name__ == "__main__":
    unittest.main()
