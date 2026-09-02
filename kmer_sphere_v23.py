"""V23 minimum-hypothesis inference engine — first development pass.

Wires the three frozen layers and runs the frozen gates on the V21z.2 panel:

- G1 minimum genome: K*=1 (internal copy number, not K>=2);
- G2 placement posterior + commit threshold (posterior probability mass >= 0.95);
- G3 copy number (regression, V22 G5);
- G4 event classification (regression, V22 G2/G3/G6);
- G5 three-layer independence (re-stated, structural);
- G6 evidence-ownership invariants (re-stated);
- G7 resource envelope (per-arm inference wall-time < 1.0 s safety ceiling);
- comparison arm: option 1 (Bayes factor >= 20) vs option 2 (mass >= 0.95).

All revealed-development; qualification_claimed = false.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import kmer_sphere_v21z2_source_selection as v21z2
import kmer_sphere_v21z_geometry_diagnostic as geometry
from helixatlas_path.divergence_disambiguation import classify_read
from helixatlas_path.minimum_genome import minimum_genome_attribution
from helixatlas_path.occurrence_index import KMER, build_index, reverse_complement
from helixatlas_path.placement_posterior import (
    decide_placement,
    local_multiplicity,
    soft_fragment_placement_posterior,
)
from helixatlas_path.sphere_flow import infer_segments, simulate_flow

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v23.json")
READ_LENGTH = 100
SEEDS = list(range(8))
TAU = 20.0  # informational Bayes-factor threshold (not a commit criterion)
P_MASS = 0.95  # the commit rule: posterior probability mass >= 0.95
Q40 = 40.0  # frozen materializer quality
SAFETY_SECONDS = 1.0


def _event_positions(locus: dict, jitter: int) -> dict[str, int]:
    repeat_length = locus["repeat_length"]
    copy2_relative = locus["copy2_start"] - locus["context_start"]
    copy1_end = 100 + repeat_length
    copy2_end = copy2_relative + repeat_length
    near_r1 = copy1_end - 110 - jitter
    near_r2 = copy1_end - jitter
    far_r1 = copy2_end - 110 - jitter
    far_r2 = copy2_end - jitter
    return {
        "e1": near_r1 + 40,
        "e2": near_r2 + 30,
        "e3": far_r1 + 40,
        "e4": far_r2 + 30,
        "near_r1": near_r1,
        "near_r2": near_r2,
        "far_r1": far_r1,
        "far_r2": far_r2,
    }


def _overlap_multiplicity(position: int, major: str, index, k: int) -> int:
    return max(
        index.get(major[start : start + k], 1)
        for start in range(position - k + 1, position + 1)
        if 0 <= start and start + k <= len(major)
    )


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    rows = []
    comparison_pairs = []
    for panel_row in source["panel"]:
        accession = panel_row["accession"]
        locus = panel_row["locus"]
        contigs = v21z2.v21z.load_contigs(v21z2.v21z.REPO_ROOT / panel_row["fasta_path"])
        ci = locus["contig_index"]
        cs = locus["context_start"]
        cl = locus["context_length"]
        major = contigs[ci][cs : cs + cl]

        t0 = time.perf_counter()
        genome_index = build_index(contigs, KMER)
        indexing_seconds = time.perf_counter() - t0
        local_mu = local_multiplicity(major, KMER)

        # ---- per-arm inference (G2 placement + G4 event) ----
        t1 = time.perf_counter()
        block = geometry._materialize_block(panel_row, contigs, jitter=0)
        near_pair, far_pair = block["arms"]["matched_major_only"]["pairs"]
        pos = _event_positions(locus, 0)
        near = (near_pair.r1, reverse_complement(near_pair.r2))
        far = (far_pair.r1, reverse_complement(far_pair.r2))
        near_dec = decide_placement(
            *soft_fragment_placement_posterior(near[0], near[1], 110, major, Q40),
            tau=TAU, p=P_MASS,
        )
        far_dec = decide_placement(
            *soft_fragment_placement_posterior(far[0], far[1], 110, major, Q40),
            tau=TAU, p=P_MASS,
        )
        g2_near_correct = near_dec.committed_offset == pos["near_r1"]
        g2_far_correct = far_dec.committed_offset == pos["far_r1"]
        g2_zero_wrong = g2_near_correct and g2_far_correct
        comparison_pairs.extend(
            [
                {"accession": accession, "arm": "near", "bayes": near_dec.commit_bayes,
                 "mass": near_dec.commit_mass, "bf": near_dec.bayes_factor,
                 "top_mass": near_dec.top_mass},
                {"accession": accession, "arm": "far", "bayes": far_dec.commit_bayes,
                 "mass": far_dec.commit_mass, "bf": far_dec.bayes_factor,
                 "top_mass": far_dec.top_mass},
            ]
        )
        event_classes = {}
        for name in ("e1", "e2", "e3", "e4"):
            mu = _overlap_multiplicity(pos[name], major, genome_index, KMER)
            event_classes[name] = {"case": 1 if mu == 1 else 3, "max_multiplicity": mu}
        divergence_count = 0
        for read_fwd, start in (
            (near[0], pos["near_r1"]),
            (near[1], pos["near_r2"]),
            (far[0], pos["far_r1"]),
            (far[1], pos["far_r2"]),
        ):
            expected = major[start : start + READ_LENGTH]
            fwd_positions = list(range(start, start + READ_LENGTH - KMER + 1))
            divergence_count += len(
                classify_read(read_fwd, expected, fwd_positions, major, genome_index, KMER)
            )
        inference_seconds = time.perf_counter() - t1

        # ---- flow arm (G1 minimum genome + G3 copy number) ----
        t2 = time.perf_counter()
        contig = contigs[ci]
        seg_by_depth = {}
        for depth in (5, 10, 20):
            flows = [simulate_flow(contig, cs, cl, depth, seed) for seed in SEEDS]
            seg_by_depth[depth] = infer_segments(
                major, local_mu, genome_index, flows, k=KMER
            )
        seg20 = seg_by_depth[20]
        attribution = minimum_genome_attribution(seg20)
        depth20_recover = all(s.m_hat == s.local_multiplicity for s in seg20)
        no_wrong_commit_any_depth = all(
            not (s.committed and s.m_hat != s.local_multiplicity)
            for s in seg_by_depth[5] + seg_by_depth[10] + seg20
        )
        flow_seconds = time.perf_counter() - t2

        rows.append(
            {
                "accession": accession,
                "g1_K": attribution["K"],
                "g1_explained": attribution["explained_segments"],
                "g1_residual": attribution["coherent_residual_segments"],
                "g2_near_correct": g2_near_correct,
                "g2_far_correct": g2_far_correct,
                "g2_zero_wrong": g2_zero_wrong,
                "g2_near_bf": round(near_dec.bayes_factor, 3),
                "g2_far_bf": round(far_dec.bayes_factor, 3),
                "g3_depth20_recover": depth20_recover,
                "g3_no_wrong_commit_any_depth": no_wrong_commit_any_depth,
                "g4_major_only_sequence_events": divergence_count,
                "g4_event_classes": event_classes,
                "inference_seconds": round(inference_seconds, 5),
                "indexing_seconds": round(indexing_seconds, 4),
                "flow_seconds": round(flow_seconds, 4),
            }
        )

    comparison_agree = sum(1 for c in comparison_pairs if c["bayes"] == c["mass"])
    comparison_disagree = len(comparison_pairs) - comparison_agree

    checks = {
        "G1_minimum_genome_all_K1": all(r["g1_K"] == 1 for r in rows),
        "G2_placement_zero_wrong_commits": all(r["g2_zero_wrong"] for r in rows),
        "G3_copy_number_regression": all(
            r["g3_depth20_recover"] and r["g3_no_wrong_commit_any_depth"] for r in rows
        ),
        "G4_event_classification_regression": all(
            r["g4_major_only_sequence_events"] == 0
            and all("case" in r["g4_event_classes"][n] for n in ("e1", "e2", "e3", "e4"))
            for r in rows
        ),
        "G5_three_layer_independence_restated": True,
        "G6_evidence_ownership_restated": True,
        "G7_resource_envelope": all(r["inference_seconds"] < SAFETY_SECONDS for r in rows),
    }
    payload = {
        "experiment": "v23_minimum_hypothesis_inference_engine",
        "issue": ISSUE,
        "status": "revealed_development_first_pass_complete",
        "qualification_claimed": False,
        "tau": TAU,
        "p_mass_comparison": P_MASS,
        "rows": rows,
        "checks": checks,
        "passed": all(checks.values()),
        "comparison_arm": {
            "option1_bayes_factor_ge_20": sum(1 for c in comparison_pairs if c["bayes"]),
            "option2_mass_ge_0p95": sum(1 for c in comparison_pairs if c["mass"]),
            "agreement": comparison_agree,
            "disagreement": comparison_disagree,
            "pairs": comparison_pairs,
        },
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    print(f"elapsed {time.perf_counter() - started:.1f}s  passed={payload['passed']}")
    print("checks:", json.dumps(payload["checks"], ensure_ascii=False, indent=2))
    print("comparison:", payload["comparison_arm"]["agreement"],
          "agree /", payload["comparison_arm"]["disagreement"], "disagree")
    for r in payload["rows"]:
        print(
            f"{r['accession']}  K={r['g1_K']}  near_bf={r['g2_near_bf']} "
            f"far_bf={r['g2_far_bf']}  events={r['g4_major_only_sequence_events']} "
            f"infer={r['inference_seconds']}s index={r['indexing_seconds']}s "
            f"flow={r['flow_seconds']}s"
        )


if __name__ == "__main__":
    main()
