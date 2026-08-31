"""V22 prototype: quantify oriented ambiguity classes on natural loci.

Classifies every PathLanguage 20-mer into:
  - palindromic: K == reverse-complement(K)
  - direct-repeat: forward_count(K) >= 2 (same-strand copy)
  - inverted: K != RC(K) and forward_count(K) == 1 and forward_count(RC(K)) >= 1
    (a reverse-complement copy exists elsewhere)
and reports the frequency of each, both in the PathLanguage and as genome-wide
background.  A 20-mer is long enough that these matches are structural, not
chance (4^-10 for palindromicity; ~5e-6 for a random RC match in a 5 Mbp genome).
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import kmer_sphere_v21z2_source_selection as v21z2

ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
SOURCE_CONTRACT = v21z2.SOURCE_CONTRACT
RESULT = Path("results/kmer_sphere_v22_oriented_ambiguity_probe.json")
KMER = 20

RC_TABLE = str.maketrans("ACGT", "TGCA")


def rc(sequence: str) -> str:
    return sequence.translate(RC_TABLE)[::-1]


def classify(counts: Counter, kmers) -> dict:
    """Classify a set of k-mers by oriented ambiguity; return fractions."""
    palindromic = direct = inverted = cross_strand = unique = 0
    total = 0
    for kmer in kmers:
        total += 1
        fwd = counts.get(kmer, 0)
        reverse_complement = rc(kmer)
        rc_count = counts.get(reverse_complement, 0)
        if kmer == reverse_complement:
            palindromic += 1
            if fwd >= 2:
                direct += 1
            elif fwd == 1:
                unique += 1
            continue
        if fwd >= 2:
            direct += 1
        elif fwd == 1:
            if rc_count >= 1:
                inverted += 1
            else:
                unique += 1
        if rc_count >= 1:
            cross_strand += 1
    if total == 0:
        return {"total": 0}
    return {
        "total": total,
        "palindromic": round(palindromic / total, 6),
        "direct_repeat": round(direct / total, 6),
        "inverted_partner": round(inverted / total, 6),
        "any_reverse_complement_match": round(cross_strand / total, 6),
        "unique_both_strands": round(unique / total, 6),
        "counts": {
            "palindromic": palindromic,
            "direct": direct,
            "inverted": inverted,
            "cross_strand": cross_strand,
            "unique": unique,
        },
    }


def genome_counter(contigs: list[str]) -> Counter:
    counts: Counter = Counter()
    for contig in contigs:
        for start in range(len(contig) - KMER + 1):
            kmer = contig[start : start + KMER]
            if counts[kmer] < 3:
                counts[kmer] += 1
    return counts


def run() -> dict:
    source = json.loads(SOURCE_CONTRACT.read_text())
    rows = []
    for panel_row in source["panel"]:
        locus = panel_row["locus"]
        contigs = v21z2.v21z.load_contigs(v21z2.v21z.REPO_ROOT / panel_row["fasta_path"])
        context = contigs[locus["contig_index"]][
            locus["context_start"] : locus["context_start"] + locus["context_length"]
        ]
        counts = genome_counter(contigs)
        carrier_kmers = [context[i : i + KMER] for i in range(len(context) - KMER + 1)]
        rows.append(
            {
                "accession": panel_row["accession"],
                "carrier": classify(counts, carrier_kmers),
                "genome_background": classify(counts, list(counts.keys())),
            }
        )
    payload = {
        "experiment": "v22_oriented_ambiguity_probe",
        "issue": ISSUE,
        "status": "diagnostic",
        "qualification_claimed": False,
        "source_contract_sha256": v21z2.v21z.file_sha256(SOURCE_CONTRACT),
        "rows": rows,
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    for row in payload["rows"]:
        carrier = row["carrier"]
        bg = row["genome_background"]
        print(
            row["accession"],
            "| carrier: pal", carrier["palindromic"], "dir", carrier["direct_repeat"],
            "inv", carrier["inverted_partner"], "cross", carrier["any_reverse_complement_match"],
            "uniq", carrier["unique_both_strands"],
            "| genome: pal", bg["palindromic"], "dir", bg["direct_repeat"],
            "inv", bg["inverted_partner"],
        )


if __name__ == "__main__":
    main()
