"""Private post-seal comparison. Do not mount this side during observation."""
import json

import numpy as np

from helixatlas_sphere.fastq import iter_pairs
from helixatlas_sphere.flow import _oriented_codes
from helixatlas_sphere.morphology import digest, histogram
from scripts.m1_4_e1_check import require, verify
from scripts.m1_4_genome_sim import fragment_truth
from scripts.m1_4_small_batch.generation import reverse_complement


def score(left, right, out, seal, truth_file, genomes):
    require(digest(out / "report.json") == seal, "seal changed")
    checked = verify(left, right, out)
    require(checked["report_sha256"] == seal, "seal changed")
    require(len(genomes) == 2, "expected two sources")
    origins = []
    seen = set()  # Scoped to this library. Coordinates alone do not identify a draw.
    with truth_file.open() as truth:
        for (_, name, a, b), line in zip(iter_pairs(left, right), truth, strict=True):
            row = json.loads(line)
            source = row["source"]
            identity = source, row["raw_id"]
            require(identity not in seen, "duplicate physical molecule")
            seen.add(identity)
            expected = fragment_truth(row["raw_id"], source, genomes[source], 0, a, b)
            require(name == row["molecule"] and all(row[k] == v for k, v in expected.items()),
                    "truth mismatch")
            origins.append(list(genomes).index(source))
    result = {"verified": checked}
    for width, label in ((31, "nodes"), (32, "edges")):
        codes = np.load(out / f"{label}.npz")["code"]
        membership = np.zeros(len(codes), np.uint8)
        witnessed = np.zeros_like(membership)
        missing = {}
        repeats = {}
        for i, (source, genome) in enumerate(genomes.items()):
            ref, copies = np.unique(np.concatenate([
                _oriented_codes(np.frombuffer(seq.encode(), np.uint8), width)
                for seq in (genome, reverse_complement(genome))]), return_counts=True)
            present = np.isin(codes, ref, assume_unique=True)
            membership[present] |= 1 << i
            missing[source] = len(ref) - int(present.sum())
            repeats[source] = int((copies > 1).sum())
        for index, _, a, b in iter_pairs(left, right):
            for read in (a, b):
                values = _oriented_codes(np.frombuffer(read.sequence.encode(), np.uint8), width)
                witnessed[np.searchsorted(codes, values)] |= 1 << origins[index]
        require(np.all(witnessed) and not np.any(witnessed & ~membership), "unsupported observation")
        result[label] = dict(reference_mask=histogram(membership), observed_mask=histogram(witnessed),
                             missing=missing, multi_position_or_strand=repeats)
    return result
