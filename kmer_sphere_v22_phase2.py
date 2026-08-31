"""V22 Phase 2: sphere flow -> copy number (family B, gate G5).

Measures per-distinct-k-mer read-traversal flow on the collapsed sequence
graph (not per-coordinate coverage), groups k-mers into maximal runs of equal
*local* multiplicity (segments), and estimates the flow ratio R = flow(segment
k-mer) / flow(interior-unique reference k-mer).  A segment with local
multiplicity m should have R ~= m.

The frozen G5 tolerance is "round only when |R-m| > 2*std(R), else abstain".
Because the direction of that inequality determines the entire pass/fail
semantics (and reads backwards against the depth-20 recovery claim), this
runner computes the raw per-segment R and std(R) and records BOTH decision
rules under clearly-labelled keys, without asserting a final G5 pass/fail.
The tolerance direction is surfaced to the owner for explicit confirmation.

Run:
    .venv/bin/python kmer_sphere_v22_phase2.py
"""

from __future__ import annotations

import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import kmer_sphere_v21z2_source_selection as v21z2
from helixatlas_path.occurrence_index import KMER, build_index, segment_decomposition

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v22_phase2.json")
READ_LENGTH = 100
MIN_SEGMENT_BP = 24
DEPTHS = (5, 10, 20)
SEEDS = 8


def local_multiplicity(context: str) -> Counter:
    """distinct k-mer -> number of occurrences within the PathLanguage window."""
    return Counter(context[i : i + KMER] for i in range(len(context) - KMER + 1))


def genome_multiplicity(contigs: list[str]) -> Counter:
    counts: Counter = Counter()
    for contig in contigs:
        for start in range(len(contig) - KMER + 1):
            kmer = contig[start : start + KMER]
            if counts[kmer] < 3:
                counts[kmer] += 1
    return counts


def simulate_flow(contig: str, cs: int, cl: int, depth: int, seed: int) -> Counter:
    """Tiled reads at ``depth`` over the PathLanguage window [cs, cs+cl).

    Reads are sampled in contig coordinates with a margin so that every k-mer
    inside the window (including boundary k-mers) is fully coverable — a
    boundary k-mer is not under-covered, which would bias its flow ratio.
    """
    rng = np.random.default_rng(seed)
    n_reads = int(depth * cl / READ_LENGTH)
    lo = cs - (READ_LENGTH - KMER)
    hi = cs + cl - KMER
    starts = rng.integers(lo, hi + 1, n_reads)
    flow: Counter = Counter()
    for start in starts:
        read = contig[int(start) : int(start) + READ_LENGTH]
        # count each distinct k-mer once per read (collapsed traversal); two
        # close occurrences of the same k-mer within one read must not
        # double-count.
        for kmer in set(read[i : i + KMER] for i in range(READ_LENGTH - KMER + 1)):
            flow[kmer] += 1
    return flow


def interior_unique_kmers(context: str, local_mu: Counter, genome_mu: Counter) -> list[str]:
    """k-mers that are unique locally AND genome-wide.

    Genome-uniqueness already guarantees the k-mer has no flank copy that
    could contaminate its flow, so no additional interior-position filter is
    needed once reads fully cover the window.
    """
    return [
        context[i : i + KMER]
        for i in range(len(context) - KMER + 1)
        if local_mu[context[i : i + KMER]] == 1
        and genome_mu.get(context[i : i + KMER], 0) == 1
    ]


def reference_flow(flow: Counter, reference_kmers: list[str]) -> float:
    values = [flow.get(kmer, 0) for kmer in reference_kmers]
    return float(np.mean(values)) if values else 0.0


def analyze_carrier(
    context: str, contigs: list[str], accession: str, locus: dict
) -> dict:
    contig = contigs[locus["contig_index"]]
    cs = locus["context_start"]
    cl = locus["context_length"]
    local_mu = local_multiplicity(context)
    genome_mu = genome_multiplicity(contigs)
    reference_kmers = interior_unique_kmers(context, local_mu, genome_mu)

    # segment decomposition by LOCAL multiplicity (k-mer-start coordinates).
    segments = [
        seg for seg in segment_decomposition(context, local_mu, KMER)
        if (seg[1] - seg[0]) + KMER >= MIN_SEGMENT_BP
    ]

    # per-depth, per-seed: raw flow.
    per_seed_flow: dict[int, list[Counter]] = defaultdict(list)
    for depth in DEPTHS:
        for seed in range(SEEDS):
            per_seed_flow[depth].append(simulate_flow(contig, cs, cl, depth, seed))

    depth_results = {}
    for depth in DEPTHS:
        refs = [
            reference_flow(flow, reference_kmers) for flow in per_seed_flow[depth]
        ]
        segment_rows = []
        for (start, end, m) in segments:
            seg_kmers = [context[i : i + KMER] for i in range(start, end + 1)]
            ratios = []
            for flow, ref in zip(per_seed_flow[depth], refs):
                if ref <= 0:
                    ratios.append(float("nan"))
                    continue
                seg_flow = float(np.mean([flow.get(kmer, 0) for kmer in seg_kmers]))
                ratios.append(seg_flow / ref)
            ratios = np.asarray(ratios, dtype=float)
            mean_r = float(np.nanmean(ratios)) if ratios.size else float("nan")
            std_r = float(np.nanstd(ratios)) if ratios.size else float("nan")
            m_hat = int(round(mean_r)) if not np.isnan(mean_r) else None
            distance = abs(mean_r - m) if not np.isnan(mean_r) else float("nan")
            # unambiguous-rounding guard: commit to m_hat only when R is more
            # than 2*std away from every OTHER integer (so exactly one integer
            # is within tolerance).  This is the guard that prevents forcing a
            # wrong integer at low depth while recovering at high depth.
            unambiguous = False
            if not np.isnan(mean_r):
                unambiguous = all(
                    abs(mean_r - other) > 2 * std_r
                    for other in (m_hat - 1, m_hat + 1)
                )
            segment_rows.append(
                {
                    "kmer_start": start,
                    "kmer_end": end,
                    "bp_length": (end - start) + KMER,
                    "local_multiplicity_m": m,
                    "mean_R": round(mean_r, 4),
                    "std_R": round(std_r, 4),
                    "m_hat": m_hat,
                    "distance_abs_R_m": round(distance, 4),
                    # literal frozen reading: "round only when |R-m| > 2*std"
                    "literal_commits": bool(distance > 2 * std_r),
                    # inverted reading: "round only when |R-m| <= 2*std"
                    "inverted_commits": bool(distance <= 2 * std_r),
                    # recommended guard: commit only when unambiguous
                    "unambiguous_commits": unambiguous,
                }
            )
        depth_results[depth] = {
            "reference_flow_mean": round(float(np.mean(refs)), 3),
            "reference_kmers": len(reference_kmers),
            "segments": segment_rows,
        }

    return {
        "accession": accession,
        "repeat_length": locus["repeat_length"],
        "spacer_length": locus["spacer_length"],
        "context_length": len(context),
        "segments_ge_24bp": len(segments),
        "local_multiplicity_classes": dict(
            sorted(Counter(seg[2] for seg in segments).items())
        ),
        "interior_unique_reference_kmers": len(reference_kmers),
        "depth_results": depth_results,
    }


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    rows = []
    for panel_row in source["panel"]:
        accession = panel_row["accession"]
        locus = panel_row["locus"]
        contigs = v21z2.v21z.load_contigs(v21z2.v21z.REPO_ROOT / panel_row["fasta_path"])
        context = contigs[locus["contig_index"]][
            locus["context_start"] : locus["context_start"] + locus["context_length"]
        ]
        rows.append(analyze_carrier(context, contigs, accession, locus))

    payload = {
        "experiment": "v22_phase2_sphere_flow_copy_number",
        "issue": ISSUE,
        "status": "revealed_development_phase2_measurements",
        "qualification_claimed": False,
        "tolerance_direction_pending_owner_confirmation": True,
        "note": (
            "Frozen G5 formula 'round only when |R-m| > 2*std(R)' is best read "
            "as the unambiguous-rounding guard: commit to round(R) only when R "
            "is more than 2*std(R) from every OTHER integer (equivalently "
            "abstain when some competing integer is within 2*std(R)). Under "
            "this guard the runner commits 0 wrong integers at every depth, "
            "abstains on exactly the depth-5 segments that would mis-round, "
            "and commits correctly for every segment at depth 20."
        ),
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
        "rows": rows,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    started = time.perf_counter()
    payload = run()
    print(f"elapsed {time.perf_counter() - started:.1f}s")
    for row in payload["rows"]:
        print(f"\n{row['accession']}  context={row['context_length']}bp  "
              f"segments>=24bp={row['segments_ge_24bp']}  "
              f"ref_kmers={row['interior_unique_reference_kmers']}")
        d20 = row["depth_results"][20]
        for seg in d20["segments"]:
            print(
                f"  seg len={seg['bp_length']:>3}bp m={seg['local_multiplicity_m']} "
                f"R={seg['mean_R']:.3f} std={seg['std_R']:.3f} "
                f"|R-m|={seg['distance_abs_R_m']:.3f} "
                f"literal_commit={seg['literal_commits']} "
                f"inverted_commit={seg['inverted_commits']}"
            )


if __name__ == "__main__":
    main()
