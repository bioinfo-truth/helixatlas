"""Remove paired FASTQ adapters before constructing a fixed-length discovery input."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
import gzip
from itertools import islice
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from Bio.SeqIO.QualityIO import FastqGeneralIterator

from helixatlas_caller.caller import _open_text, _read_identity


TRUSEQ = ("AGATCGGAAGAGCACACGTCTGAACTCCAGTCA", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT")
LENGTH, MINIMUM_OVERLAP = 150, 12


def mate_paths(directory):
    return tuple(Path(directory) / f"reads_{mate}.fastq.gz" for mate in (1, 2))


def pair_records(paths):
    """Yield the original titles with mate roles checked; allow an empty trimmed read."""
    with _open_text(paths[0]) as left, _open_text(paths[1]) as right:
        for mates in zip(FastqGeneralIterator(left), FastqGeneralIterator(right), strict=True):
            (id1, mate1), (id2, mate2) = (_read_identity("@" + row[0]) for row in mates)
            if id1 != id2 or mate1 not in (None, "1") or mate2 not in (None, "2"):
                raise ValueError(f"unmatched mate identity for {id1!r}")
            yield id1, mates


def write_mate(handle, record, length=None):
    title, sequence, quality = record
    handle.write(f"@{title}\n{sequence[:length]}\n+\n{quality[:length]}\n")


def clip_exact_prefix(record, motifs):
    title, sequence, quality = record
    searchable = sequence.upper()
    end = min((offset for key in motifs if (offset := searchable.find(key)) >= 0), default=len(sequence))
    return title, sequence[:end], quality[:end]


def copy_slice(original, sliced, skip, count, earlier_fixed):
    rows = islice(pair_records(original), skip, None if count is None else skip + count)
    prior = pair_records(earlier_fixed) if earlier_fixed is not None else None
    seen = 0
    with gzip.open(sliced[0], "wt", compresslevel=1) as left, gzip.open(sliced[1], "wt", compresslevel=1) as right:
        for identifier, mates in rows:
            if prior is not None:
                older = next(prior, None)
                if older is None or older[0] != identifier or any(
                        (now[1][:LENGTH], now[2][:LENGTH]) != (before[1], before[2])
                        for now, before in zip(mates, older[1], strict=True)):
                    raise ValueError(f"raw slice disagrees with frozen fixed-length input at {identifier}")
            for handle, mate in zip((left, right), mates, strict=True):
                write_mate(handle, mate)
            seen += 1
    if (count is not None and seen != count) or (prior is not None and next(prior, None) is not None):
        raise ValueError("the selected raw slice is incomplete or differs in size from the frozen input")


def split_trimmed(source, trimmed, output, adapters):
    for name in ("pe150", "short"):
        (output / name).mkdir()
    summaries = Counter()
    lengths = Counter()
    motifs = tuple(adapter[:25] for adapter in adapters if len(adapter) >= 25)
    with ExitStack() as stack:
        writers = {label: tuple(stack.enter_context(gzip.open(path, "wt", compresslevel=1))
                                for path in mate_paths(output / label)) for label in ("pe150", "short")}
        ledger = stack.enter_context(gzip.open(output / "short_fragments.tsv.gz", "wt", compresslevel=1))
        ledger.write("fragment_id\traw_r1\traw_r2\teffective_r1\teffective_r2\n")
        for (raw_id, original), (trim_id, first_pass) in zip(pair_records(source), pair_records(trimmed), strict=True):
            if raw_id != trim_id or any(a[0] != b[0] or not a[1].startswith(b[1]) or not a[2].startswith(b[2])
                                     for a, b in zip(original, first_pass, strict=True)):
                raise ValueError(f"trimming changed mate identity, direction, or quality prefix for {raw_id}")
            cleaned = tuple(clip_exact_prefix(mate, motifs) for mate in first_pass)
            original_lengths = tuple(len(row[1]) for row in original)
            effective_lengths = tuple(len(row[1]) for row in cleaned)
            retained = min(effective_lengths) >= LENGTH
            lengths[effective_lengths] += 1
            summaries["input_pairs"] += 1
            summaries["pe150_pairs" if retained else "short_pairs"] += 1
            for mate, original_length, length in zip((1, 2), original_lengths, effective_lengths, strict=True):
                summaries[f"trimmed_r{mate}"] += length < original_length
                summaries[f"exact_prefix_fallback_r{mate}"] += length < len(first_pass[mate - 1][1])
            if not retained:
                fields = "\t".join(map(str, original_lengths + effective_lengths))
                ledger.write(f"{raw_id}\t{fields}\n")
            output_length = LENGTH if retained else None
            for raw, clean in zip(original, cleaned, strict=True):
                summaries["raw_mates_with_exact_adapter_25mer"] += any(key in raw[1].upper() for key in motifs)
                if retained:
                    summaries["pe150_mates_with_exact_adapter_25mer"] += any(
                        key in clean[1][:LENGTH].upper() for key in motifs)
            for handle, mate in zip(writers["pe150" if retained else "short"], cleaned, strict=True):
                write_mate(handle, mate, output_length)
    return {"counts": dict(summaries),
            "effective_lengths": [[left, right, count] for (left, right), count in sorted(lengths.items())]}


def clean_pe150(original, output, *, cutadapt, adapters=TRUSEQ, skip=0, count=None, earlier_fixed=None, threads=2):
    """Atomically publish normalized clean pairs and an auditable trimmed short-pair set."""
    if skip < 0 or count is not None and count < 1 or threads < 1:
        raise ValueError("expected a nonnegative skip and positive pair count and thread count")
    if len(adapters) != 2 or any(len(item) < MINIMUM_OVERLAP or set(item) - set("ACGT") for item in adapters):
        raise ValueError("supply two 3-prime DNA adapters of at least 12 bases")
    if output.exists():
        raise FileExistsError(output)
    version = subprocess.check_output([cutadapt, "--version"], text=True).strip()
    with TemporaryDirectory(dir=output.parent, prefix=".adapter_qc_") as directory:
        work = Path(directory)
        product = work / "complete"
        product.mkdir()
        source = original
        if skip or count is not None or earlier_fixed is not None:
            (work / "slice").mkdir()
            source = mate_paths(work / "slice")
            copy_slice(original, source, skip, count, earlier_fixed)
        (work / "trimmed").mkdir()
        trimmed = mate_paths(work / "trimmed")
        with (product / "cutadapt.log").open("w") as log:
            subprocess.run([cutadapt, "-j", str(threads), "--no-indels", "-O", str(MINIMUM_OVERLAP), "-e", "0.10",
                            "-a", adapters[0], "-A", adapters[1], "-o", str(trimmed[0]), "-p", str(trimmed[1]),
                            "--json", str(product / "cutadapt.json"), *map(str, source)],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        report = split_trimmed(source, trimmed, product, adapters)
        if report["counts"].get("pe150_mates_with_exact_adapter_25mer", 0):
            raise ValueError("exact adapter 25-mers remain in the eligible PE150 data")
        report.update(cutadapt_version=version, adapters=adapters, minimum_overlap=MINIMUM_OVERLAP, exact_prefix_fallback=25,
                      maximum_error_rate=0.10, allow_indels=False, native_paths=list(map(str, original)),
                      skip_pairs=skip, expected_pairs=count, compared_frozen_fixed_input=earlier_fixed is not None)
        (product / "adapter_qc.json").write_text(json.dumps(report, indent=2) + "\n")
        product.rename(output)
    return report


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("r1", type=Path)
    parser.add_argument("r2", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cutadapt", default="cutadapt")
    parser.add_argument("--skip-pairs", type=int, default=0)
    parser.add_argument("--pairs", type=int)
    parser.add_argument("--earlier-fixed", nargs=2, type=Path)
    parser.add_argument("--adapters", nargs=2, default=TRUSEQ)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    report = clean_pe150((args.r1, args.r2), args.output, cutadapt=args.cutadapt, skip=args.skip_pairs,
                         count=args.pairs, earlier_fixed=args.earlier_fixed, adapters=tuple(args.adapters),
                         threads=args.threads)
    print(json.dumps(report["counts"], indent=2))
