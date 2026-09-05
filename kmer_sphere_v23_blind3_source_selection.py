"""Freeze the V23 THIRD blind panel (weighted-sphere line, fresh genomes, new seed).

Same machinery as the second blind selection, but: a new seed, output paths under
``v23_blind3``, and the history now *includes* the second blind panel (so new
candidates are ANI-checked against blind1 AND blind2).  Reuses the already-downloaded
``assembly_summary.txt`` snapshot.
"""

from __future__ import annotations

import json
from pathlib import Path

import kmer_sphere_v21z_source_selection as v21z

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SEED = 2026090501
ASSEMBLY_SUMMARY = Path("data/v23_blind2/assembly_summary.txt")  # same RefSeq snapshot
ASSEMBLY_SUMMARY_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt"
)
DATA_ROOT = Path("data/ncbi/v23_blind3_natural_repeat")
SELECTION_AUDIT = Path("results/kmer_sphere_v23_blind3_selection_audit.json")
SOURCE_CONTRACT = Path("results/kmer_sphere_v23_blind3_source_contract.json")
PREREGISTRATION = Path("docs/v23-weighted-sphere-blind3-preregistration.md")

v21z.SEED = SEED


def _all_history() -> set[str]:
    acc = set(v21z.historical_accessions())
    for path in (
        "results/kmer_sphere_v21z_natural_repeat_source_contract.json",
        "results/kmer_sphere_v21z2_natural_repeat_source_contract.json",
        "results/kmer_sphere_v23_blind_source_contract.json",
        "results/kmer_sphere_v23_blind2_source_contract.json",
    ):
        p = Path(path)
        if p.exists():
            acc |= {row["accession"] for row in json.loads(p.read_text())["panel"]}
    return acc


def select() -> tuple[dict, dict]:
    history = sorted(_all_history())
    history_set = set(history)
    history_fastas = sorted(
        path
        for path in Path("data/ncbi").glob("**/*.fna.gz")
        if "v23_blind3_natural_repeat" not in str(path)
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
        if len(accepted) == 6:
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
        locus = v21z.find_natural_repeat(contigs)
        if locus is None:
            rejected.setdefault(accession, []).append("no valid natural repeat locus")
            continue
        row = {
            "accession": accession,
            "organism": candidate["organism_name"],
            "species_taxid": int(candidate["species_taxid"]),
            "genus": genus,
            "fasta_path": str(fasta_path.resolve().relative_to(v21z.REPO_ROOT)),
            "fasta_sha256": v21z.sha256(fasta_path),
            "longest_contig_sha256": v21z.text_sha256(max(contigs, key=len)),
            "locus": locus,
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

    if len(accepted) != 6:
        raise RuntimeError(f"accepted={len(accepted)} examined={examined}")

    candidate_pair_hits: list[dict] = []
    for row in accepted:
        for hit in v21z._query(
            accepted_mapper, v21z.load_contigs(v21z.REPO_ROOT / row["fasta_path"])
        ):
            if hit["reference"] != row["accession"]:
                candidate_pair_hits.append({"query": row["accession"], **hit})
    maximum_pair_ani = max((hit["ani"] for hit in candidate_pair_hits), default=0.0)

    checks = {
        "zero_exact_accession_overlap": not (
            {row["accession"] for row in accepted} & history_set
        ),
        "all_candidate_fastas_audited": all(
            (v21z.REPO_ROOT / row["fasta_path"]).is_file() for row in accepted
        ),
        "all_historical_fastas_audited": all(path.is_file() for path in history_fastas),
        "candidate_history_cluster_disjoint": True,
        "candidate_pair_cluster_disjoint": maximum_pair_ani < v21z.ANI_CLUSTER_THRESHOLD,
        "every_genome_has_natural_repeat": all(row["locus"] is not None for row in accepted),
        "every_locus_layout_frozen": all(
            row["locus"]["path_start"] == v21z.PATH_START
            and row["locus"]["path_end"]
            == row["locus"]["copy2_start"]
            - row["locus"]["context_start"]
            + row["locus"]["repeat_length"]
            + v21z.DOWNSTREAM_PATH_MARGIN_BP
            and row["locus"]["context_length"]
            == row["locus"]["path_end"] + v21z.CONTEXT_TAIL_BP
            for row in accepted
        ),
    }
    audit = {
        "experiment": "v23_blind3_source_selection_audit",
        "issue": ISSUE,
        "seed": SEED,
        "history_commit": v21z._git_head(),
        "historical_accession_count": len(history),
        "historical_accessions": history,
        "ani_reporting_floor": v21z.ANI_REPORTING_FLOOR,
        "ani_cluster_threshold": v21z.ANI_CLUSTER_THRESHOLD,
        "assembly_summary": {
            "url": ASSEMBLY_SUMMARY_URL,
            "sha256": summary_sha256,
            "rows_after_filter": snapshot_meta["rows_after_filter"],
        },
        "candidate_accessions": [row["accession"] for row in accepted],
        "candidate_fasta_count": len(accepted),
        "examined_candidates": examined,
        "rejected_candidates": rejected,
        "candidate_pairwise_reported_hits": sorted(
            candidate_pair_hits, key=lambda hit: (hit["query"], hit["reference"])
        ),
        "maximum_nonself_candidate_pair_ani": maximum_pair_ani,
        "candidate_to_history_reported_hits": [],
        "exact_accession_overlap": [],
        "checks": checks,
        "passed": all(checks.values()),
    }
    SELECTION_AUDIT.parent.mkdir(parents=True, exist_ok=True)
    SELECTION_AUDIT.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")

    panel = [
        {
            "accession": row["accession"],
            "organism": row["organism"],
            "species_taxid": row["species_taxid"],
            "split": "blind_qualification_3",
            "fasta_path": row["fasta_path"],
            "fasta_sha256": row["fasta_sha256"],
            "longest_contig_sha256": row["longest_contig_sha256"],
            "locus": row["locus"],
        }
        for row in accepted
    ]
    contract = {
        "schema_version": 1,
        "experiment": "v23_blind3_source_panel",
        "issue": ISSUE,
        "status": "frozen_before_outcomes",
        "inference_class": "genome_disjoint_blind_qualification",
        "qualification_claimed": False,
        "seed": SEED,
        "experimental_unit": "source genome",
        "nesting": "locus, arm, and technical layout are nested within genome",
        "outcome_visibility": {
            "v21z_development_seen": True,
            "v21z2_development_seen": True,
            "v23_blind1_outcomes_seen": True,
            "v23_blind2_outcomes_seen": True,
            "v23_blind3_read_outcomes_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": False,
        },
        "selection_audit_sha256": v21z.file_sha256(SELECTION_AUDIT),
        "selection_checks": checks,
        "panel": panel,
        "arms": list(v21z.ARMS),
        "fixed": {
            **v21z.FIXED_PARAMETERS,
            "geometry_invariant": "realized_insert_210_bp_exact",
            "read_length": 100,
        },
        "gates": {
            **v21z.GATES,
            "maximum_placement_network_assignment_count": 18,
        },
        "expected": {
            **v21z.EXPECTED,
            "placement_bound_formula": (
                "2 * reads_per_arm * copy_multiplicity + 2 "
                "with reads_per_arm=4 and copy_multiplicity=2"
            ),
        },
        "source_artifact_sha256": {
            "kmer_sphere_v23_blind3_source_selection.py": v21z.file_sha256(
                Path("kmer_sphere_v23_blind3_source_selection.py")
            ),
            str(SELECTION_AUDIT): v21z.file_sha256(SELECTION_AUDIT),
        },
        "stopping_rule": (
            "freeze accessions, FASTA hashes, loci, seeds, layouts, and all "
            "gates before any read outcome; run once and publish every failed "
            "gate without changing the panel, pipeline, thresholds, seeds, or "
            "exclusions; fixture or audit defects fixed transparently with an "
            "amendment before the accepted replay"
        ),
    }
    SOURCE_CONTRACT.write_text(json.dumps(contract, indent=2, sort_keys=True) + "\n")
    return audit, contract


def main() -> int:
    audit, contract = select()
    print(json.dumps({"audit_passed": audit["passed"], "status": contract["status"]}, indent=2))
    return 0 if audit["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
