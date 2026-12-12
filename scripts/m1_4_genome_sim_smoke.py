"""Check exact mixing and ART FASTQ/SAM interfaces on 40 synthetic PE150 pairs."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import mean, stdev
import subprocess
from tempfile import TemporaryDirectory
import time

from helixatlas_sphere.fastq import iter_pairs, read_identity, read_record
from scripts.m1_4_genome_sim import PANEL, mix_wgsim
from scripts.m1_4_small_batch.generation import CounterSHA256, reverse_complement


def require(condition, message):
    if not condition:
        raise ValueError(message)


def art_probe(executable, root, mode, coverage, reference, expected_pairs, template_lengths=None):
    args = [str(executable), "--mode", mode, "--lc", "pe", "--i-seed", "123",
            "--parallel", "1", "--i-parser", "memory", "--i-type", "fasta", "--i-file", reference,
            "--i-fcov", coverage, "--read_len", "150", "--builtin_qual_file", "HiSeq2500_150bp",
            "--o-fastq", f"{mode}.fq", "--o-sam", f"{mode}.sam"]
    if mode == "wgs":
        args += ["--pe_frag_dist_mean", "500", "--pe_frag_dist_std_dev", "50"]
    subprocess.run(args, cwd=root, env=os.environ | {"ART_LOG_DIR": str(root / "art-logs")},
                   check=True, capture_output=True)
    reads = {}
    path = root / f"{mode}.fq"
    with path.open() as stream:
        for number in range(1, 2 * expected_pairs + 1):
            record = read_record(stream, path, number)
            require(record is not None and len(record.sequence) == 150, "expected an ART PE150 read")
            identity = read_identity(record.header)
            require(identity not in reads and identity[1] in ("1", "2"), "invalid ART mate identity")
            reads[identity] = record.sequence, record.quality
        require(read_record(stream, path, 2 * expected_pairs + 1) is None, "ART exceeded expected pairs")

    pairs = defaultdict(dict)
    edits = 0
    with (root / f"{mode}.sam").open() as sam:
        for line in sam:
            if line.startswith("@"):
                continue
            qname, flag_text, ref, pos, _, _, _, _, tlen, seq, qual, *tags = line.rstrip().split("\t")
            flag = int(flag_text)
            require(flag in (83, 99, 147, 163), "expected a primary proper inward ART pair")
            mate = "1" if flag & 64 else "2"
            reverse = bool(flag & 16)
            if reverse:
                seq, qual = reverse_complement(seq), qual[::-1]
            require(reads.pop((qname, mate)) == (seq, qual), "ART FASTQ/SAM mismatch")
            pairs[qname][mate] = ref, int(pos), int(tlen), reverse
            edits += int(next(tag[5:] for tag in tags if tag.startswith("NM:i:")))
    require(not reads and len(pairs) == expected_pairs, "incomplete ART FASTQ/SAM inventory")
    spans = []
    seen_templates = set()
    for pair in pairs.values():
        forward, reverse = sorted(pair.values(), key=lambda row: row[3])
        require(forward[0] == reverse[0] and not forward[3] and reverse[3]
                and forward[1] < reverse[1] and forward[2] == -reverse[2] > 0, "invalid ART fragment")
        if template_lengths is not None:
            require(forward[0] not in seen_templates and pair["1"] == forward and forward[1] == 1
                    and forward[2] == template_lengths[forward[0]], "ART changed a registered template")
            seen_templates.add(forward[0])
        spans.append(forward[2])
    return {"pairs": len(spans), "nm_total": edits, "span_mean_bp": mean(spans),
            "span_sample_sd_bp": stdev(spans), "span_min_bp": min(spans), "span_max_bp": max(spans)}


def smoke(wgsim, art, root):
    started = time.monotonic()
    rng = CounterSHA256(sha256(b"helixatlas-183-synthetic-smoke").digest())
    sequences = {name: rng.sequence(720) for name in ("synthetic_a", "synthetic_b")}
    sources = []
    for name, sequence in sequences.items():
        fasta = root / f"{name}.fa"
        fasta.write_text(f">{name}\n{sequence}\n")
        sources.append({"id": name, "fasta": fasta.name, "start0": 0,
                        "sha256": sha256(fasta.read_bytes()).hexdigest()})
    manifest = root / "mix.json"
    manifest.write_text(json.dumps({"library_id": "smoke", "condition": "A", "sources": sources}))
    mixed = root / "mixed"
    panel = json.loads(PANEL.read_text())
    mix_wgsim(panel, manifest, wgsim, bytes(32), mixed)

    private, public = mixed / "scoring", mixed / "prediction"
    truth = [json.loads(line) for line in (private / "truth.jsonl").read_text().splitlines()]
    pairs = list(iter_pairs(public / "1.fq", public / "2.fq"))
    require(len(pairs) == len(truth) == 24, "expected 24 exact mixed pairs")
    require([row[1] for row in pairs] == [row["molecule"] for row in truth], "unpaired truth")
    require({1, 2} <= {row["forward_mate"] for row in truth}, "expected both known orientations")
    exact = {identity: (first.sequence, second.sequence) for _, identity, first, second in pairs}

    # The first eight shuffled molecules are fixed before any ART output is observed.
    lengths = {}
    with (root / "templates.fa").open("w") as stream:
        for row in truth[:8]:
            require(row["forward_mate"] is not None, "selected ART template has ambiguous orientation")
            segment = sequences[row["source"]][row["start0"]:row["end0"]]
            if row["forward_mate"] == 2:
                segment = reverse_complement(segment)
            identity = row["molecule"]
            require(exact[identity] == (segment[:150], reverse_complement(segment[-150:])),
                    "template does not match the exact FASTQ pair")
            stream.write(f">{identity}\n{segment}\n")
            lengths[identity] = len(segment)
    (root / "wgs.fa").write_text(f">synthetic_wgs\n{rng.sequence(3000)}\n")

    receipt = json.loads((private / "receipt.json").read_text())
    return {"wgsim": {key: receipt[key] for key in ("pairs", "error_bases", "fragment_span_mean_bp",
                                                   "fragment_span_sample_sd_bp", "wgsim_sha256")},
            "art_sha256": sha256(art.read_bytes()).hexdigest(),
            "art_wgs": art_probe(art, root, "wgs", "0.8", "wgs.fa", 8),
            "art_template": art_probe(art, root, "template", "1", "templates.fa", 8, lengths),
            "wall_seconds": round(time.monotonic() - started, 3)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wgsim", required=True, type=Path)
    parser.add_argument("--art", required=True, type=Path)
    parser.add_argument("--scratch", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory(dir=args.scratch) as directory:
        result = smoke(args.wgsim.resolve(strict=True), args.art.resolve(strict=True), Path(directory))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
