"""Production qualification P4 — heldout genome selection (freeze before outcomes).

Selects two FRESH genomes (ANI-disjoint from history + blind1/blind2/blind3 and
from each other) for the heldout two-genome mixture.  No natural-repeat
requirement (the mixture discriminator uses species-unique k-mers).
"""

from __future__ import annotations

import json
from pathlib import Path

import kmer_sphere_v21z_source_selection as v21z

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SEED = 2026090700
ASSEMBLY_SUMMARY = Path("data/v23_blind2/assembly_summary.txt")
DATA_ROOT = Path("data/ncbi/production_p4_heldout")
SELECTION_AUDIT = Path("results/kmer_sphere_production_p4_selection_audit.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_production_p4_source_contract.json")

v21z.SEED = SEED


def _all_history() -> set[str]:
    acc = set(v21z.historical_accessions())
    for path in (
        "results/kmer_sphere_v21z_natural_repeat_source_contract.json",
        "results/kmer_sphere_v21z2_natural_repeat_source_contract.json",
        "results/kmer_sphere_v23_blind_source_contract.json",
        "results/kmer_sphere_v23_blind2_source_contract.json",
        "results/kmer_sphere_v23_blind3_source_contract.json",
    ):
        p = Path(path)
        if p.exists():
            acc |= {row["accession"] for row in json.loads(p.read_text())["panel"]}
    return acc


def select() -> dict:
    history = sorted(_all_history())
    history_set = set(history)
    history_fastas = sorted(
        path
        for path in Path("data/ncbi").glob("**/*.fna.gz")
        if "production_p4_heldout" not in str(path)
    )
    snapshot_meta, pool = v21z.parse_assembly_summary(ASSEMBLY_SUMMARY, history_set)
    summary_sha256 = v21z.file_sha256(ASSEMBLY_SUMMARY)
    print(f"history={len(history)} fastas={len(history_fastas)} pool={len(pool)}")
    history_mapper = v21z._build_history_mapper(history_fastas)

    accepted: list[dict] = []
    accepted_mapper = None
    examined = 0
    rejected: dict[str, list[str]] = {}
    for candidate in pool:
        if len(accepted) == 2:
            break
        accession = candidate["assembly_accession"]
        genus = v21z._genus(candidate["organism_name"])
        if any(row["genus"] == genus for row in accepted):
            rejected.setdefault(accession, []).append("genus already accepted")
            continue
        examined += 1
        fasta_path = v21z._download(accession, candidate["ftp_path"], DATA_ROOT)
        if fasta_path is None:
            rejected.setdefault(accession, []).append("download failed")
            continue
        contigs = v21z.load_contigs(fasta_path)
        history_hits = v21z._query(history_mapper, contigs)
        if history_hits:
            rejected.setdefault(accession, []).append(
                f"history ANI hit {max(hit['ani'] for hit in history_hits):.2f}"
            )
            continue
        if accepted_mapper is not None:
            pair_hits = v21z._query(accepted_mapper, contigs)
            if any(hit["ani"] >= v21z.ANI_CLUSTER_THRESHOLD for hit in pair_hits):
                rejected.setdefault(accession, []).append("candidate pair cluster hit")
                continue
        row = {
            "accession": accession,
            "organism": candidate["organism_name"],
            "genus": genus,
            "fasta_path": str(fasta_path.resolve().relative_to(v21z.REPO_ROOT)),
            "fasta_sha256": v21z.sha256(fasta_path),
        }
        accepted.append(row)
        import pyfastani

        sketch = pyfastani.Sketch()
        for accepted_row in accepted:
            sketch.add_draft(
                accepted_row["accession"],
                v21z.load_contigs(v21z.REPO_ROOT / accepted_row["fasta_path"]),
            )
        accepted_mapper = sketch.index()
        print(f"accepted {accession} ({genus}) examined={examined}")

    if len(accepted) != 2:
        raise RuntimeError(f"accepted={len(accepted)} examined={examined}")

    checks = {
        "zero_exact_accession_overlap": not ({r["accession"] for r in accepted} & history_set),
        "two_genomes": len(accepted) == 2,
        "distinct_genera": len({r["genus"] for r in accepted}) == 2,
    }
    audit = {
        "experiment": "production_p4_selection_audit",
        "issue": ISSUE,
        "seed": SEED,
        "historical_accession_count": len(history),
        "assembly_summary": {"url": v21z.ASSEMBLY_SUMMARY_URL if hasattr(v21z, "ASSEMBLY_SUMMARY_URL") else None, "sha256": summary_sha256, "rows_after_filter": snapshot_meta["rows_after_filter"]},
        "candidate_accessions": [r["accession"] for r in accepted],
        "examined_candidates": examined,
        "rejected_candidates": rejected,
        "checks": checks,
        "passed": all(checks.values()),
    }
    SELECTION_AUDIT.parent.mkdir(parents=True, exist_ok=True)
    SELECTION_AUDIT.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")

    contract = {
        "schema_version": 1,
        "experiment": "production_p4_heldout_panel",
        "status": "frozen_before_outcomes",
        "qualification_claimed": False,
        "seed": SEED,
        "heldout_arms": [2.0, 0.5],
        "genomes": accepted,
        "selection_audit_sha256": v21z.file_sha256(SELECTION_AUDIT),
        "selection_checks": checks,
    }
    SOURCE_CONTRACT.write_text(json.dumps(contract, indent=2, sort_keys=True) + "\n")
    return contract


def main() -> int:
    contract = select()
    print(json.dumps({"status": contract["status"], "genomes": [g["accession"] for g in contract["genomes"]]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
