"""Scoring side only. CLI prints quotas without reading FASTA or invoking wgsim."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from Bio import SeqIO

from scripts.m1_4_genome_sim import CounterSHA256, requested_pairs, seed_bytes, simulate_source

LEDGER = Path(__file__).resolve().parents[1] / "docs/m1-4-genome-sim/pilot-7666348104/ledger.json"
IDS = ("NC_004567.2", "NC_012984.1")
DEPTHS = {"E1-S1": (10, 0), "E1-S2": (0, 10), "E1-M1": (5, 5), "E1-M2": (9, 1)}
SEED = sha256(b"helixatlas-188-E1-pool-v1").digest()
STEPS = {"fragment_bp": [500, 50], "scope": "chromosome"}


def sources():
    events = json.loads(LEDGER.read_text())["screen_events"]
    return [next(row for row in events if row.get("accession") == name) for name in IDS]


def plan():
    lengths = [row["length_bp"] for row in sources()]
    quotas = {slot: [requested_pairs(d, n) for d, n in zip(depths, lengths, strict=True)]
              for slot, depths in DEPTHS.items()}
    total = sum(map(sum, quotas.values()))
    pool = sum(quotas["E1-S1"]) + sum(quotas["E1-S2"])
    if pool > 220000 or total > 440000:
        raise ValueError("panel over budget")
    return dict(quotas=quotas, pool=pool, total=total, reused=total-pool,
                sources=sources(), status="proposed_not_run")


def references(directory):
    result = {}
    for row in sources():
        name = row["accession"]
        file = directory / f"{name}.fa"
        record = SeqIO.read(file, "fasta")
        bases = str(record.seq).upper()
        if (record.id != name or len(bases) != row["length_bp"]
                or sha256(file.read_bytes()).hexdigest() != row["fasta_sha256"]
                or sha256(bases.encode()).hexdigest() != row["sequence_sha256"]):
            raise ValueError(f"source mismatch {name}")
        result[name] = bases
    return result


def slice_pool(pools, quotas, key, slot):
    pairs = []
    for pool, n in zip(pools, quotas, strict=True):
        if len(pool) < n:
            raise ValueError("pool shortfall")
        pairs.extend(pool[:n])
    CounterSHA256(seed_bytes(key, "shuffle", slot)).shuffle(pairs)
    return pairs


def prepare(directory, executable, key, stage):
    """For a future authorized, externally guarded scoring job. Never overwrite partial work."""
    if len(key) != 32:
        raise ValueError("need a separate 32-byte private anonymization key")
    panel = plan()
    references(directory)
    stage.mkdir(mode=0o700)
    pools = []
    receipts = []
    unique = set()
    for row in sources():
        name = row["accession"]
        source = dict(id=name, fasta=f"{name}.fa", start0=0, sha256=row["fasta_sha256"])
        rows, receipt = simulate_source(source, directory, STEPS, 10, executable.resolve(),
                                        stage, SEED, "E1", 3308273, 300)
        pool = []
        for i, (truth, a, b) in enumerate(rows):
            molecule = "m" + seed_bytes(key, "id", name, i).hex()[:16]
            if molecule in unique:
                raise ValueError("ID collision")
            unique.add(molecule)
            pool.append((truth | dict(molecule=molecule), a, b))
        CounterSHA256(seed_bytes(SEED, "pool", name)).shuffle(pool)
        pools.append(pool)
        receipts.append(receipt)
    for slot, quotas in panel["quotas"].items():
        rows = slice_pool(pools, quotas, key, slot)
        folder = stage / slot
        folder.mkdir()
        with ((folder / "1.fq").open("w") as left, (folder / "2.fq").open("w") as right,
              (stage / f"{slot}.truth").open("w") as truth_file):
            for truth, a, b in rows:
                for mate, seq, stream in ((1, a, left), (2, b, right)):
                    stream.write(f"@{truth['molecule']}/{mate}\n{seq}\n+\n{'I'*150}\n")
                truth_file.write(json.dumps(truth) + "\n")
        spans = Counter(t["end0"]-t["start0"] for t, _, _ in rows)
        stats = dict(span_bp=spans, pairs=len(rows), forward_unknown=sum(
            t["forward_mate"] is None for t, _, _ in rows), sources=[
                dict(pairs=n, share=n/len(rows), depth=n*300/s["length_bp"])
                for n, s in zip(quotas, sources(), strict=True)])
        (stage / f"{slot}.json").write_text(json.dumps(stats))
    (stage / "pool.json").write_text(json.dumps(dict(pools=receipts,
        wgsim_sha256=sha256(executable.read_bytes()).hexdigest())))


if __name__ == "__main__":
    print(json.dumps(plan(), indent=2))
