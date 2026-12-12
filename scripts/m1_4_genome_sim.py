"""Plan the issue #183 panel and materialize one exact PE150 mixed library."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import file_digest, sha256
import hmac
import json
from pathlib import Path
import re
from statistics import mean, stdev
import subprocess
from tempfile import TemporaryDirectory

from Bio import SeqIO

from helixatlas_sphere.errors import ValidationError
from helixatlas_sphere.fastq import iter_pairs
from scripts.m1_4_small_batch.generation import CounterSHA256, reverse_complement

PANEL = Path(__file__).resolve().parents[1] / "docs/m1-4-genome-sim/panel.json"
READ_LENGTH = 150
PAIRED_BASES = 2 * READ_LENGTH
DEFAULT_WGSIM_TIMEOUT_SECONDS = 60
WGSIM_ID = re.compile(r"(.+)_([1-9][0-9]*)_([1-9][0-9]*)_0:0:0_0:0:0_([0-9a-f]+)")
UNAMBIGUOUS_MATE = re.compile(rf"[ACGT]{{{READ_LENGTH}}}")


def requested_pairs(depth, length):
    return round(Fraction(str(depth)) * length / PAIRED_BASES)


def plan(panel):
    limits = panel["proposed_limits"]
    slots = []
    for family in panel["families"]:
        for condition in panel["conditions"]:
            scope = condition["scope"]
            if scope == "control":
                upper = condition["max_pairs"]
                missing = "control_not_registered"
            else:
                length = panel[f"max_{scope}_bp_per_source"]
                upper = sum(requested_pairs(depth, length) for depth in condition["depth"])
                missing = "family_not_registered" if scope == "chromosome" else "target_not_registered"
            slots.append({"family": family["id"], "condition": condition["id"],
                          "status": "unregistered", "reason": missing, "upper_pairs": upper})
    pairs = sum(row["upper_pairs"] for row in slots) + limits["calibration_pairs"] + limits["smoke_pairs"]
    if pairs > limits["total_pairs"]:
        raise ValueError("planned pairs exceed the proposed total budget")
    return {"slots": slots, "upper_pairs_including_calibration_and_smoke": pairs}


def seed_bytes(key, *fields):
    context = json.dumps(["helixatlas-183-v1", *fields], separators=(",", ":")).encode()
    return hmac.digest(key, context, "sha256")


def fragment_truth(raw_id, contig, bases, start0, first, second):
    match = WGSIM_ID.fullmatch(raw_id)
    if not match or match[1] != contig:
        raise ValueError("unrecognized exact wgsim identifier or nonzero error/mutation count")
    left, end = int(match[2]) - 1, int(match[3])
    if not 0 <= left <= end - READ_LENGTH <= len(bases) - READ_LENGTH:
        raise ValueError("wgsim fragment outside the input")
    forward = bases[left:left + READ_LENGTH]
    reverse = reverse_complement(bases[end - READ_LENGTH:end])
    observed = first.sequence, second.sequence
    if observed not in ((forward, reverse), (reverse, forward)):
        raise ValueError("wgsim reads do not match the reference fragment")
    forward_mate = None
    if forward != reverse:
        forward_mate = 1 if observed == (forward, reverse) else 2
    return {"start0": start0 + left, "end0": start0 + end, "forward_mate": forward_mate}


def simulate_source(source, manifest_dir, steps, count, executable, stage, key, library_id, limit,
                    timeout_seconds):
    fasta = (manifest_dir / source["fasta"]).resolve(strict=True)
    fasta_digest = sha256(fasta.read_bytes()).hexdigest()
    if fasta_digest != source["sha256"]:
        raise ValueError("FASTA SHA-256 differs from the source manifest")
    reference = SeqIO.read(fasta, "fasta")
    bases = str(reference.seq).upper()
    offset = source["start0"]
    mean_bp, sd_bp = steps["fragment_bp"]
    if (type(offset) is not int or offset < 0 or offset + len(bases) > 6000000
            or set(bases) - set("ACGTN") or not mean_bp + 3 * sd_bp <= len(bases) <= limit):
        raise ValueError("invalid source bounds, length or nucleotide alphabet")
    if steps["scope"] == "chromosome" and (offset or reference.id != source["id"]):
        raise ValueError("chromosome input must start at zero and match the source identifier")
    n = requested_pairs(count, len(bases))
    seed = 1 + int.from_bytes(seed_bytes(key, "wgsim", library_id, source["id"])[:8], "big") % 2147483647
    rows = []
    if n:
        if not UNAMBIGUOUS_MATE.search(bases):
            raise ValueError(f"wgsim library {library_id!r}, source {source['id']!r}: "
                             f"no N-free {READ_LENGTH} bp mate is possible with -A 0")
        r1, r2 = stage / "raw.1.fq", stage / "raw.2.fq"
        command = [str(executable), "-e", "0", "-r", "0", "-R", "0", "-X", "0", "-A", "0",
                   "-N", str(n), "-1", str(READ_LENGTH), "-2", str(READ_LENGTH),
                   "-d", str(mean_bp), "-s", str(sd_bp), "-S", str(seed),
                   str(fasta), str(r1), str(r2)]
        try:
            result = subprocess.run(command, check=True, capture_output=True, timeout=timeout_seconds)
        except subprocess.TimeoutExpired as error:
            raise ValueError(f"wgsim library {library_id!r}, source {source['id']!r}: "
                             f"timed out after {timeout_seconds} s") from error
        if result.stdout:
            raise ValueError("wgsim reported changes to the input reference")
        seen = set()
        for _, raw_id, first, second in iter_pairs(r1, r2):
            if raw_id in seen or len(first.sequence) != READ_LENGTH or len(second.sequence) != READ_LENGTH:
                raise ValueError("duplicate simulator molecule ID or unexpected read length")
            if first.quality != "I" * READ_LENGTH or second.quality != "I" * READ_LENGTH:
                raise ValueError("unexpected exact wgsim FASTQ qualities")
            seen.add(raw_id)
            truth = fragment_truth(raw_id, reference.id, bases, offset, first, second)
            truth.update(source=source["id"], raw_id=raw_id)
            rows.append((truth, first.sequence, second.sequence))
        if len(rows) != n:
            raise ValueError(f"wgsim produced {len(rows)} pairs, expected {n}")
        r1.unlink()
        r2.unlink()
    receipt = {"source": source["id"], "fasta_sha256": fasta_digest, "window_start0": offset,
               "input_length_bp": len(bases), "target_depth": count, "pairs": n,
               "actual_depth": n * PAIRED_BASES / len(bases), "wgsim_seed": seed}
    return rows, receipt


def mix_wgsim(panel, manifest_path, executable, key, output, *,
              timeout_seconds=DEFAULT_WGSIM_TIMEOUT_SECONDS):
    if type(timeout_seconds) is not int or timeout_seconds <= 0:
        raise ValueError("wgsim timeout must be a positive integer number of seconds")
    manifest = json.loads(manifest_path.read_text())
    library_id, condition = manifest["library_id"], manifest["condition"]
    steps = next((row for row in panel["conditions"] if row["id"] == condition), None)
    if steps is None or steps["tool"] != "wgsim" or steps["errors"] != "none":
        raise ValueError("select a registered zero-error wgsim condition")
    sources = manifest["sources"]
    if len(sources) != 2 or len({source["id"] for source in sources}) != 2:
        raise ValueError("a mixed library requires two distinct sources")
    if len(key) != 32 or not library_id:
        raise ValueError("supply a 32-byte scoring key and a library ID")
    if output.exists() or output.is_symlink():
        raise ValueError("output directory already exists")
    executable = executable.resolve(strict=True)
    limit = panel[f"max_{steps['scope']}_bp_per_source"]
    with TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary)
        public = stage / "prediction"
        private = stage / "scoring"
        public.mkdir()
        private.mkdir(mode=0o700)
        pairs, sources_receipt = [], []
        for source, depth in zip(sources, steps["depth"], strict=True):
            rows, receipt = simulate_source(source, manifest_path.parent, steps, depth,
                                            executable, stage, key, library_id, limit, timeout_seconds)
            pairs.extend(rows)
            sources_receipt.append(receipt)

        rng = CounterSHA256(seed_bytes(key, "shuffle", library_id))
        rng.shuffle(pairs)
        with ((public / "1.fq").open("w", encoding="ascii") as r1,
              (public / "2.fq").open("w", encoding="ascii") as r2,
              (private / "truth.jsonl").open("w", encoding="utf-8") as truth_file):
            for index, (truth, first, second) in enumerate(pairs):
                molecule = f"m{index:09x}"
                for mate, seq, stream in ((1, first, r1), (2, second, r2)):
                    stream.write(f"@{molecule}/{mate}\n{seq}\n+\n{'I' * READ_LENGTH}\n")
                truth_file.write(json.dumps(truth | {"molecule": molecule}, sort_keys=True) + "\n")

        spans = Counter(truth["end0"] - truth["start0"] for truth, _, _ in pairs)
        for source in sources_receipt:
            source["pair_share"] = source["pairs"] / len(pairs)
        receipt = {"condition": condition, "library_id": library_id, "sources": sources_receipt,
                   "wgsim_sha256": sha256(executable.read_bytes()).hexdigest(),
                   "manifest_sha256": sha256(manifest_path.read_bytes()).hexdigest(),
                   "pairs": len(pairs), "fragment_span_histogram_bp": dict(sorted(spans.items())),
                   "fragment_span_mean_bp": mean(spans.elements()),
                   "fragment_span_sample_sd_bp": stdev(spans.elements()) if len(pairs) > 1 else None,
                   "ambiguous_orientation_pairs": sum(truth["forward_mate"] is None for truth, _, _ in pairs),
                   "wgsim_timeout_seconds_per_source": timeout_seconds,
                   "error_bases": 0, "effective_molecules": None}
        for name, path in (("r1", public / "1.fq"), ("r2", public / "2.fq"),
                           ("truth", private / "truth.jsonl")):
            with path.open("rb") as stream:
                receipt[f"{name}_sha256"] = file_digest(stream, "sha256").hexdigest()
        (private / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
        stage.rename(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("plan", help="print all proposed slots and their maximum pair counts")
    mix = commands.add_parser("mix-wgsim", help="produce one exact PE150 mixed library")
    for kind in ("manifest", "wgsim", "key", "output"):
        mix.add_argument(f"--{kind}", type=Path, required=True)
    mix.add_argument("--timeout-seconds", type=int, default=DEFAULT_WGSIM_TIMEOUT_SECONDS,
                     help="wall-clock limit for each wgsim invocation in seconds (default: %(default)s)")
    args = parser.parse_args()
    try:
        panel = json.loads(PANEL.read_text())
        if args.command == "plan":
            print(json.dumps(plan(panel), indent=2))
        else:
            mix_wgsim(panel, args.manifest, args.wgsim, args.key.read_bytes(), args.output,
                      timeout_seconds=args.timeout_seconds)
    except (OSError, ValueError, KeyError, TypeError, ValidationError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
