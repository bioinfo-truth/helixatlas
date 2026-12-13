"""Screen the preregistered #183 pilot pairs in a guarded public-data workspace."""

import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import tarfile


PAIRS = (
    ("NC_004567.2", "NC_012984.1"),
    ("NC_013198.1", "NC_013199.1"),
    ("NC_004307.2", "NC_010816.1"),
    ("NC_012815.1", "NC_012814.1"),
)
SKANI = (
    "https://github.com/bluenote-1577/skani/releases/download/latest/skani",
    "1482c7d1cf35210bf73c6d06c1b1fc97659dec18194c5355a31af672b6b03c0b",
)
MINIMAP2 = (
    "https://github.com/lh3/minimap2/releases/download/v2.31/minimap2-2.31_x64-linux.tar.bz2",
    "300bc287f05eb890c6211fa7db043ce98320a401621fadd1cfdbeabd1a6e4ab5",
)
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="


def emit(event, **fields):
    print(json.dumps({"event": event, **fields}, sort_keys=True), flush=True)


def run(argv, *, timeout=90):
    return subprocess.run(argv, check=True, capture_output=True, timeout=timeout).stdout


def download(url, destination, digest=None):
    run(["curl", "-q", "--proto", "=https", "--proto-redir", "=https", "-fLsS",
         "--connect-timeout", "8", "--max-time", "35", "--max-filesize", "10000000",
         "-o", destination, url], timeout=40)
    checksum = sha256(destination.read_bytes()).hexdigest()
    if digest and checksum != digest:
        raise ValueError("tool archive SHA-256 mismatch")
    return checksum


def chromosome(root, accession):
    path = root / f"{accession}.fa"
    digest = download(EFETCH + accession, path)
    header, *lines = path.read_text(encoding="ascii").splitlines()
    bases = "".join(lines).upper()
    if (header.split()[0] != f">{accession}" or not 0 < len(bases) <= 6000000
            or set(bases) - set("ACGTN")):
        raise ValueError(f"{accession}: unexpected FASTA accession, size or alphabet")
    emit("source", accession=accession, length_bp=len(bases), ambiguous_bases=bases.count("N"),
         fasta_sha256=digest, sequence_sha256=sha256(bases.encode("ascii")).hexdigest())
    return len(bases), path


def ani(executable, reference, query):
    output = run([executable, "dist", "--slow", "-t", "1", "-r", reference, "-q", query])
    rows = list(csv.DictReader(io.StringIO(output.decode("ascii")), delimiter="\t"))
    if not rows:
        return None
    if len(rows) != 1:
        raise ValueError("skani did not report exactly one accession pair")
    row = rows[0]
    return {"identity_pct": float(row["ANI"]), "reference_coverage_pct": float(row["Align_fraction_ref"]),
            "query_coverage_pct": float(row["Align_fraction_query"])}


def repeats(executable, path):
    output = run([executable, "-t", "1", "-DP", "-k19", "-w19", "-m200", path, path])
    intervals = set()
    for line in output.decode("ascii").splitlines():
        fields = line.split("\t")
        left, right = sorted(((int(fields[2]), int(fields[3])), (int(fields[7]), int(fields[8]))))
        if left != right and min(left[1]-left[0], right[1]-right[0]) >= 200:
            intervals.add((left, right, fields[4]))
    return {
        "chain_count": len(intervals),
        "longest_chain_bp": max((min(left[1]-left[0], right[1]-right[0])
                                 for left, right, _ in intervals), default=0),
        "paf_sha256": sha256(output).hexdigest(),
    }


def screen(root):
    skani = root / "skani"
    download(SKANI[0], skani, SKANI[1])
    skani.chmod(0o700)
    archive = root / "minimap2.tar.bz2"
    download(MINIMAP2[0], archive, MINIMAP2[1])
    minimap = root / "minimap2"
    with tarfile.open(archive, "r:bz2") as bundle:
        with bundle.extractfile("minimap2-2.31_x64-linux/minimap2") as stream:
            minimap.write_bytes(stream.read())
    minimap.chmod(0o700)
    emit("tools", skani=run([skani, "--version"]).decode("ascii").strip(), skani_sha256=SKANI[1],
         minimap2=run([minimap, "--version"]).decode("ascii").strip(),
         minimap2_binary_sha256=sha256(minimap.read_bytes()).hexdigest(),
         minimap2_archive_sha256=MINIMAP2[1])

    for pair in PAIRS:
        genomes = [chromosome(root, accession) for accession in pair]
        (_, first), (_, second) = genomes
        directions = [ani(skani, first, second), ani(skani, second, first)]
        emit("ani", sources=pair, directions=directions)
        if all(row and row["identity_pct"] >= 99 and row["reference_coverage_pct"] >= 90
               and row["query_coverage_pct"] >= 90 for row in directions):
            for accession, (_, path) in zip(pair, genomes, strict=True):
                emit("repeat_prescreen", accession=accession, **repeats(minimap, path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    args = parser.parse_args()
    try:
        screen(args.scratch.resolve(strict=True))
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        # Only public endpoint and exit diagnostics go to the pilot ledger.
        fields = {"kind": type(error).__name__}
        if isinstance(error, subprocess.CalledProcessError):
            fields.update(tool=Path(error.cmd[0]).name, exit_status=error.returncode,
                          detail=error.stderr.decode("utf-8", errors="replace").strip().splitlines()[-1:])
        elif isinstance(error, subprocess.TimeoutExpired):
            fields.update(tool=Path(error.cmd[0]).name, timeout_seconds=error.timeout)
        else:
            fields["detail"] = str(error)
        emit("screening_interrupted", **fields)
        raise SystemExit(1) from None


if __name__ == "__main__":
    main()
