"""Production E3 — real sequencing reads (revealed dev).

Parses real paired-end FASTQ and checks the alignment-free read-count mechanism:
- positive: Segatella copri DSM 18205 unique k-mers ARE seen in its own real reads
  (SRR15171190);
- negative: Leptotrichia unique k-mers are NOT seen in Segatella reads;
- cross-organism negative: Segatella k-mers are NOT seen in SARS-CoV-2 reads
  (SRR14935755);
- the real Phred quality is variable.

Prereg: docs/production-e3-real-reads-preregistration.md
Amendment 1: docs/production-e3-real-reads-amendment1.md
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

RESULT = Path("results/kmer_sphere_production_e3_real_reads.json")
P4_CONTRACT = Path("results/kmer_sphere_production_p4_source_contract.json")
SEGATELLA_FASTA = Path("data/GCF_025151535.1_genomic.fna.gz")
SEGATELLA_R1 = Path("data/ncbi/production_e3_real_reads/SRR15171190_1.fastq.gz")
SARSCOV2_R1 = Path("data/ncbi/production_e3_real_reads/SRR14935755_1.fastq.gz")

KMER = 20
N_UNIQUE = 100


def _load(path: Path) -> str:
    seqs: list[str] = []
    name = None
    buf: list[str] = []
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs.append("".join(buf))
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        seqs.append("".join(buf))
    return max(seqs, key=len)


def _select_unique_kmers(genome: str, n: int) -> set[str]:
    out: set[str] = set()
    stride = max(1, (len(genome) - KMER + 1) // (n * 20))
    for i in range(0, len(genome) - KMER + 1, stride):
        kmer = genome[i : i + KMER]
        if genome.count(kmer) == 1 and kmer not in out:
            out.add(kmer)
        if len(out) >= n:
            break
    return out


def _scan(path: Path, pos_set: set[str], neg_set: set[str]) -> dict:
    n_pos = n_neg = n_reads = 0
    phred: list[int] = []
    with gzip.open(path, "rt") as f:
        lines = iter(f)
        for header in lines:
            seq = next(lines).strip()
            next(lines)
            qual = next(lines).strip()
            n_reads += 1
            kmers = [seq[i : i + KMER] for i in range(len(seq) - KMER + 1)]
            if any(k in pos_set for k in kmers):
                n_pos += 1
            if any(k in neg_set for k in kmers):
                n_neg += 1
            if len(phred) < 10000:
                phred.extend(ord(c) - 33 for c in qual)
    return {"reads": n_reads, "pos": n_pos, "neg": n_neg, "phred": phred}


def run() -> dict:
    segatella = _load(SEGATELLA_FASTA)
    p4 = json.loads(P4_CONTRACT.read_text())
    leptotrichia = _load(Path(p4["genomes"][1]["fasta_path"]))

    pos_set = _select_unique_kmers(segatella, N_UNIQUE)
    neg_set = _select_unique_kmers(leptotrichia, N_UNIQUE)

    seg_scan = _scan(SEGATELLA_R1, pos_set, neg_set)
    cov_scan = _scan(SARSCOV2_R1, pos_set, neg_set)

    phred = seg_scan["phred"]
    phred_dist = {
        "min": min(phred),
        "max": max(phred),
        "mean": round(sum(phred) / len(phred), 2),
        "distinct_values": len(set(phred)),
    }

    checks = {
        "G1_positive_genome_seen": seg_scan["pos"] > 0,
        "G2_negative_genome_absent_in_segatella": seg_scan["neg"] == 0,
        "G3_segatella_absent_in_sarscov2": cov_scan["pos"] == 0,
        "G4_real_quality_variable": phred_dist["min"] < phred_dist["max"],
    }
    payload = {
        "experiment": "production_e3_real_reads",
        "qualification_claimed": False,
        "positive_genome": "GCF_025151535.1 (Segatella copri DSM 18205)",
        "negative_genome": "GCF_041200005.1 (Leptotrichia rugosa)",
        "cross_organism_negative": "SRR14935755 (SARS-CoV-2)",
        "segatella_run": "SRR15171190",
        "segatella_scan": {"reads": seg_scan["reads"], "pos_hits": seg_scan["pos"], "neg_hits": seg_scan["neg"]},
        "sarscov2_scan": {"reads": cov_scan["reads"], "segatella_kmer_hits": cov_scan["pos"]},
        "unique_kmer_count": len(pos_set),
        "phred_distribution": phred_dist,
        "checks": checks,
        "passed": all(checks.values()),
    }
    RESULT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return payload


def main() -> None:
    payload = run()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
