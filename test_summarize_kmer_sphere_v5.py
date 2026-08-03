import unittest

from summarize_kmer_sphere_v5 import build_summary


def library(condition, method, replicate):
    major, minor, error = condition
    call = minor > 0
    return {
        "library_id": f"heldout_major{major}_minor{minor}_e{int(error * 1000):03d}_r{replicate}",
        "frontend": method,
        "assigned_pair_fraction": 0.8,
        "peak_rss_gb": 2.0,
        "ablations": {
            "PG": {
                "sample_call": call,
                "sample_abstain": not call,
                "branch_signatures_per_callable_mb": 0.1 if not call else 2.0,
                "retained_loci": 1 if call else 0,
                "ceiling_positive_loci": 1 if call else 0,
                "absolute_fraction_error": 0.02 if call else None,
                "abundance_cv": 0.2 if call else None,
                "shared_fraction": 0.05 if call else None,
            }
        },
    }


class SummarizeKmerSphereV5Tests(unittest.TestCase):
    def test_summary_preserves_library_level_replication_and_controls(self):
        conditions = (
            (20, 0, 0.002),
            (15, 5, 0.002),
            (100, 0, 0.010),
            (95, 5, 0.010),
        )
        methods = ("external_pangenome", "reference_free_unitig")
        rows = [
            library(condition, method, replicate)
            for condition in conditions
            for method in methods
            for replicate in range(5)
        ]
        controls = []
        for method in methods:
            row = library((20, 0, 0.002), method, 99)
            row["mechanism_control"] = "synthetic_paralog"
            controls.append(row)
        selection = {
            "selected_configuration": "PG",
            "advance_to_heldout": True,
            "factorial": [
                {
                    "configuration": "PG",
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
            "mechanism_controls": controls,
            "gates": {"all_pass": True, "expand_panel": True},
            "peak_rss_gb": 2.0,
        }
        summary = build_summary(development, heldout)
        group = summary["heldout_groups"]["major15_minor5_e002"]["external_pangenome"]
        self.assertEqual(group["n_libraries"], 5)
        self.assertEqual(group["sample_calls"]["calls"], 5)
        self.assertEqual(
            summary["mechanism_controls"]["synthetic_paralog"]["external_pangenome"]["calls"],
            0,
        )


if __name__ == "__main__":
    unittest.main()
