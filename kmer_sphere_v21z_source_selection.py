"""Freeze the V21z natural-repeat source panel before any read outcomes.

V21z is Issue #126: observe the V21y placement-conditioned disjunctive phase
factor on natural genomic repeats.  This module performs the *selection*
half of the audit: it chooses six complete RefSeq genomes that are
ANI-cluster-disjoint from every historical genome and from each other, and
locates one natural same-contig exact repeat locus per genome using sequence
structure only.  It then freezes accessions, FASTA hashes, locus coordinates,
seeds, layouts, and gates in machine-readable artifacts.

It deliberately never generates read outcomes: the outcome runner is a
separate phase that consumes this frozen contract.

Selection may use assembly metadata, sequence completeness, accession
exposure, and whole-genome distance only (the same rule V21k froze).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[0]
ISSUE = "https://github.com/bioinfo-truth/helixatlas/issues/126"
PREREGISTRATION = Path(
    "docs/kmer-sphere-v21z-natural-repeat-preregistration.md"
)
SELECTION_AUDIT = Path("results/kmer_sphere_v21z_selection_audit.json")
SOURCE_CONTRACT = Path(
    "results/kmer_sphere_v21z_natural_repeat_source_contract.json"
)
ASSEMBLY_SUMMARY_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt"
)
ASSEMBLY_SUMMARY = Path("data/v21z/assembly_summary.txt")
DATA_ROOT = Path("data/ncbi/v21z_natural_repeat")

SEED = 2026082201
ANI_REPORTING_FLOOR = 80.0
ANI_CLUSTER_THRESHOLD = 95.0
KMER = 20
MIN_REPEAT_LENGTH = 120
MAX_REPEAT_LENGTH = 300
PATH_START = 100
COPY1_RELATIVE = 100
COPY2_RELATIVE_MIN = 240
MIN_SPACER_BP = 40
MAX_SPACER_BP = 800
DOWNSTREAM_PATH_MARGIN_BP = 100
CONTEXT_TAIL_BP = 60
UNIQUE_REPLACEMENT_TRIES = 200

ARMS = (
    "asymmetric_single",
    "symmetric_single",
    "redundant_same_information",
    "informative_intersection",
    "unlinked_intersection",
    "unique_coordinate_phased",
    "unique_coordinate_unlinked",
    "matched_major_only",
)

FIXED_PARAMETERS = {
    "read_length": 100,
    "insert_mean_bp": 210,
    "insert_sd_bp": 10,
    "symmetric_insert_sd_bp": 1000000000,
    "phred": 40,
    "read_start_jitter_bp": [0, 5],
    "top_k": 16,
    "phase_log_weight_per_molecule": 1.0,
    "kmer": KMER,
}

GATES = {
    "score_tolerance": 1e-09,
    "maximum_phase_mass_per_molecule": 1.000000000001,
    "maximum_complete_local_hypothesis_space": 32,
    "maximum_priority_queue_size": 64,
    "maximum_placement_network_assignment_count": 4,
    "maximum_runtime_seconds_per_arm": 0.5,
    "maximum_peak_rss_gib": 2.0,
}

EXPECTED = {
    "matched_blocks": 6,
    "arm_rows": 48,
    "regressions": {
        "v21w_minimum_phase_margin_gain": 1.0,
        "v21w_maximum_phase_margin_gain": 4.0,
        "v21x_rescued_blocks": 72,
        "v21x_deliberately_unrescued_blocks": 24,
    },
}


def sha256(path: Path) -> str:
    """SHA-256 of a gzipped file (FASTA convention)."""
    digest = hashlib.sha256()
    with gzip.open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_sha256(path: Path) -> str:
    """SHA-256 of a plain file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def text_sha256(text: str) -> str:
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def _stable_offset(*values: object) -> int:
    encoded = ":".join(map(str, values)).encode("ascii")
    return int.from_bytes(hashlib.sha256(encoded).digest()[:8], "big")


def load_contigs(path: Path) -> list[str]:
    """Load every contig from a (possibly gzipped) FASTA file."""
    with gzip.open(path, "rt", encoding="ascii") as handle:
        lines = handle.read().splitlines()
    contigs: list[str] = []
    current: list[str] = []
    for line in lines:
        if line.startswith(">"):
            if current:
                contigs.append("".join(current))
                current = []
        else:
            current.append(line)
    if current:
        contigs.append("".join(current))
    return contigs


def load_longest(path: Path) -> str:
    return max(load_contigs(path), key=len)


def historical_accessions(root: Path = REPO_ROOT) -> list[str]:
    """All GCF_ accessions referenced by tracked repository artifacts."""
    accessions: set[str] = set()
    patterns = (
        "results/*.json",
        "data/*.tsv",
        "release/**/*.json",
        "docs/*.md",
    )
    for pattern in patterns:
        for path in sorted(root.glob(pattern)):
            try:
                text = path.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            for match in __import__("re").finditer(
                r"GCF_[0-9]+\.[0-9]+", text
            ):
                accessions.add(match.group(0))
    return sorted(accessions)


def parse_assembly_summary(
    path: Path, historical: set[str]
) -> tuple[dict, list[dict]]:
    """Return (snapshot_meta, pool) of complete candidate assemblies.

    The pool applies metadata filters only: complete, latest, full genome
    representation, not excluded from RefSeq, reference or representative
    category, and absent from the historical set.
    """
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8") as handle:
        header: list[str] = []
        for line in handle:
            if line.startswith("#"):
                if not header and "assembly_accession" in line:
                    header = line.lstrip("#").strip().split("\t")
                continue
            if not header:
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                continue
            rows.append(dict(zip(header, fields, strict=True)))
    total = len(rows)
    wanted = {
        "assembly_accession",
        "organism_name",
        "species_taxid",
        "assembly_level",
        "version_status",
        "genome_rep",
        "excluded_from_refseq",
        "refseq_category",
        "ftp_path",
    }
    pool = []
    for row in rows:
        accession = row.get("assembly_accession", "")
        if not accession:
            continue
        if (
            row.get("assembly_level") != "Complete Genome"
            or row.get("version_status") != "latest"
            or row.get("genome_rep") != "Full"
            or row.get("excluded_from_refseq") != "na"
            or row.get("refseq_category")
            not in ("reference genome", "representative genome")
            or accession in historical
        ):
            continue
        pool.append({key: row.get(key, "") for key in wanted})
    pool.sort(key=lambda row: (_stable_offset(SEED, row["assembly_accession"]), row["assembly_accession"]))
    return {"total_rows": total, "rows_after_filter": len(pool)}, pool


def _count_occurrences(text: str, pattern: str) -> int:
    count = 0
    start = 0
    while True:
        index = text.find(pattern, start)
        if index < 0:
            return count
        count += 1
        start = index + len(pattern)


def _unique_20mer(text: str, start: int, contigs: list[str]) -> bool:
    if start < 0 or start + KMER > len(text):
        return False
    probe = text[start : start + KMER]
    return (
        sum(_count_occurrences(contig, probe) for contig in contigs) == 1
    )


def _find_unique_replacement(
    contigs: list[str],
    contig_index: int,
    start_min: int,
    start_max: int,
    exclusion: tuple[int, int],
    length: int,
) -> dict | None:
    """Find a natural unique segment of exactly ``length`` bp.

    The segment must be aperiodic, every k-mer genome-unique, ACGT-only, and
    outside the locus window, so the unique-coordinate control replaces one
    repeat copy 1:1 with an independent natural sequence of equal footprint.
    """
    contig = contigs[contig_index]
    begin = start_min
    end = max(start_min, start_max - length)
    for attempt in range(UNIQUE_REPLACEMENT_TRIES):
        start = begin + (
            _stable_offset(SEED, attempt, "unique-replacement") % (end - begin)
        )
        if exclusion[0] - 200 <= start <= exclusion[1] + 200:
            continue
        segment = contig[start : start + length]
        if len(segment) != length or set(segment) - set("ACGT"):
            continue
        walk = [segment[i : i + KMER] for i in range(len(segment) - KMER + 1)]
        if len(walk) != len(set(walk)):
            continue
        if all(
            _count_occurrences(contig, kmer) == 1
            for kmer in walk
        ):
            return {
                "start": start,
                "length": length,
                "sha256": text_sha256(segment),
            }
    return None


def _duplicated_seed_positions(contig: str) -> list[tuple[int, int]]:
    """Return (first, second) positions of exact 20-mer duplicates.

    Windows are encoded as 40-bit reversed k-mer values packed into 32-base
    words; duplicate candidates are verified by exact string comparison so
    hash collisions cannot create false seeds.  Reversal is a bijection on
    k-mers, so duplicates are preserved.
    """
    import numpy as np

    length = len(contig)
    if length < KMER:
        return []
    codes = np.frombuffer(contig.encode("ascii"), dtype=np.uint8)
    a, c, g, t = ord("A"), ord("C"), ord("G"), ord("T")
    encoded = np.where(
        codes == a, 0, np.where(codes == c, 1, np.where(codes == g, 2, np.where(codes == t, 3, 0)))
    ).astype(np.uint64)
    valid_bases = np.isin(codes, np.array([a, c, g, t]))
    cumulative = np.concatenate(([0], np.cumsum(valid_bases)))
    windows = length - KMER + 1
    window_valid = cumulative[KMER:] - cumulative[:windows] == KMER

    word_count = (length + 31) // 32
    padded = np.zeros((word_count, 32), dtype=np.uint64)
    positions = np.arange(length, dtype=np.uint64)
    padded[positions // 32, positions % 32] = encoded
    shifts = (2 * np.arange(32)).astype(np.uint64)
    packed = (padded << shifts).sum(axis=1)

    window_words = np.arange(windows) // 32
    in_word = np.arange(windows) % 32
    shift = (2 * in_word).astype(np.uint64)
    mask = (1 << 40) - 1
    low = (packed[window_words] >> shift) & mask
    split = in_word > 12
    next_word = np.minimum(window_words + 1, len(packed) - 1)
    high = (
        ((packed[window_words] >> shift) | (packed[next_word] << (64 - shift)))
        & mask
    )
    values = np.where(split, high, low)

    order = np.argsort(values, kind="stable")
    sorted_values = values[order]
    pairs: list[tuple[int, int]] = []
    index = 0
    while index < windows:
        end = index + 1
        while end < windows and sorted_values[end] == sorted_values[index]:
            end += 1
        if end - index == 2:
            first = int(order[index])
            second = int(order[index + 1])
            if window_valid[first] and window_valid[second]:
                kmer = contig[first : first + KMER]
                if contig[second : second + KMER] == kmer:
                    pairs.append((first, second))
        index = end
    return sorted(pairs)


def _locus_from_candidate(
    contigs: list[str], contig_index: int, copy1_start: int, copy2_start: int, length: int
) -> dict | None:
    """Validate and freeze the derived carrier layout for one repeat pair."""
    contig = contigs[contig_index]
    if sum(_count_occurrences(c, contig[copy1_start : copy1_start + length]) for c in contigs) != 2:
        return None
    context_start = copy1_start - COPY1_RELATIVE
    copy2_relative = copy2_start - context_start
    if context_start < 0:
        return None
    if copy2_relative < COPY2_RELATIVE_MIN:
        return None
    path_end = copy2_relative + length + DOWNSTREAM_PATH_MARGIN_BP
    context_length = path_end + CONTEXT_TAIL_BP
    if context_start + context_length > len(contig):
        return None
    context = contig[context_start : context_start + context_length]
    if set(context) - set("ACGT"):
        return None
    spacer = contig[copy1_start + length : copy2_start]
    if not (MIN_SPACER_BP <= len(spacer) <= MAX_SPACER_BP):
        return None
    spacer_probe = spacer[:KMER]
    if sum(_count_occurrences(c, spacer_probe) for c in contigs) != 1:
        return None
    if not _unique_20mer(contig, copy1_start - KMER, contigs):
        return None
    if not _unique_20mer(contig, copy2_start + length, contigs):
        return None
    unique_replacement = _find_unique_replacement(
        contigs,
        contig_index,
        context_start,
        len(contig),
        (context_start, context_start + context_length),
        length,
    )
    if unique_replacement is None:
        return None
    return {
        "contig_index": contig_index,
        "copy1_start": copy1_start,
        "copy2_start": copy2_start,
        "repeat_length": length,
        "copy_count": 2,
        "context_start": context_start,
        "context_length": context_length,
        "path_start": PATH_START,
        "path_end": path_end,
        "spacer_length": len(spacer),
        "entrance_20mer": contig[copy1_start - KMER : copy1_start],
        "exit_20mer": contig[copy2_start + length : copy2_start + length + KMER],
        "spacer_20mer": spacer_probe,
        "repeat_sha256": text_sha256(contig[copy1_start : copy1_start + length]),
        "context_sha256": text_sha256(context),
        "unique_replacement": unique_replacement,
    }


def find_natural_repeat(contigs: list[str]) -> dict | None:
    """Find the first natural same-contig exact repeat satisfying the layout.

    Criteria (sequence structure only):

    - one exact repeat of length 120-300 bp occurring exactly twice in the
      whole genome on the same contig;
    - the repeat's own k-mer walk is aperiodic;
    - the derived carrier layout fits: copy 1 at relative 100, copy 2 at
      relative >= 240, a 100 bp downstream path margin and 60 bp tail stay
      inside the contig, and the whole context is ACGT-only;
    - spacer length at least 40 bp and a spacer 20-mer is genome-unique;
    - entrance (pre-copy-1) and exit (post-copy-2) 20-mers are genome-unique.
    """
    for contig_index, contig in enumerate(contigs):
        for first, second in _duplicated_seed_positions(contig):
            gap = second - first
            if gap < MIN_REPEAT_LENGTH + MIN_SPACER_BP:
                continue
            if gap > MAX_REPEAT_LENGTH + MAX_SPACER_BP:
                continue
            left = 0
            while (
                first - left - 1 >= 0
                and second - left - 1 >= 0
                and contig[first - left - 1] == contig[second - left - 1]
            ):
                left += 1
            right = 0
            while (
                first + KMER + right < len(contig)
                and second + KMER + right < len(contig)
                and contig[first + KMER + right] == contig[second + KMER + right]
            ):
                right += 1
            length = KMER + left + right
            if length < MIN_REPEAT_LENGTH or length > MAX_REPEAT_LENGTH:
                continue
            copy1_start = first - left
            copy2_start = second - left
            repeat = contig[copy1_start : copy1_start + length]
            if set(repeat) - set("ACGT"):
                continue
            walk = [repeat[i : i + KMER] for i in range(len(repeat) - KMER + 1)]
            if len(walk) != len(set(walk)):
                continue
            locus = _locus_from_candidate(
                contigs, contig_index, copy1_start, copy2_start, length
            )
            if locus is not None:
                return locus
    return None


def _download(accession: str, ftp_path: str, root: Path) -> Path | None:
    """Download one RefSeq genomic FASTA directly from the summary ftp_path."""
    root.mkdir(parents=True, exist_ok=True)
    target_dir = root / "refseq" / "bacteria" / accession
    target_dir.mkdir(parents=True, exist_ok=True)
    basename = Path(ftp_path.rstrip("/")).name
    url = f"{ftp_path}/{basename}_genomic.fna.gz"
    destination = target_dir / f"{basename}_genomic.fna.gz"
    if destination.is_file():
        try:
            with gzip.open(destination, "rb") as probe:
                if probe.read(2).startswith(b">"):
                    return destination
        except OSError:
            pass
    import urllib.request

    last_error: Exception | None = None
    for _attempt in range(3):
        try:
            request = urllib.request.Request(
                url, headers={"User-Agent": "helixatlas-v21z-source-selection/1"}
            )
            with urllib.request.urlopen(request, timeout=600) as response, destination.open(
                "wb"
            ) as handle:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    handle.write(chunk)
            with gzip.open(destination, "rb") as probe:
                first = probe.read(2)
            if not first.startswith(b">"):
                raise RuntimeError("downloaded file is not a FASTA")
            return destination
        except Exception as error:  # noqa: BLE001 - retry transient network failures
            last_error = error
            if destination.exists():
                destination.unlink()
    print(f"download failed for {accession}: {last_error}", file=sys.stderr)
    return None


def _genus(organism: str) -> str:
    return organism.split()[0]


def _build_history_mapper(fasta_paths: list[Path]):
    import pyfastani

    sketch = pyfastani.Sketch()
    for path in fasta_paths:
        sketch.add_draft(path.parent.name, load_contigs(path))
    return sketch.index()


def _query(mapper, contigs: list[str]) -> list[dict]:
    import pyfastani

    hits = mapper.query_draft(contigs)
    return [
        {
            "reference": hit.name,
            "ani": float(hit.identity),
            "matching_fragments": int(hit.matches),
            "query_fragments": int(hit.fragments),
        }
        for hit in hits
    ]


def select() -> tuple[dict, dict]:
    """Run the frozen selection and write audit + source contract."""
    history = historical_accessions()
    history_set = set(history)
    history_fastas = sorted(
        path
        for path in Path("data/ncbi").glob("**/*.fna.gz")
        if "v21z_natural_repeat" not in str(path)
    )
    if not history_fastas:
        raise RuntimeError("no historical FASTA files under data/ncbi")
    snapshot_meta, pool = parse_assembly_summary(ASSEMBLY_SUMMARY, history_set)
    summary_sha256 = file_sha256(ASSEMBLY_SUMMARY)

    print(f"historical_accessions={len(history)} history_fastas={len(history_fastas)}")
    print(f"pool={len(pool)} total_rows={snapshot_meta['total_rows']}")
    history_mapper = _build_history_mapper(history_fastas)

    accepted: list[dict] = []
    accepted_mapper = None
    examined = 0
    rejected: dict[str, list[str]] = defaultdict(list)
    for candidate in pool:
        if len(accepted) == 6:
            break
        accession = candidate["assembly_accession"]
        genus = _genus(candidate["organism_name"])
        if any(row["genus"] == genus for row in accepted):
            rejected[accession].append("genus already accepted")
            continue
        examined += 1
        fasta_path = _download(accession, candidate["ftp_path"], DATA_ROOT)
        if fasta_path is None:
            rejected[accession].append("download failed")
            continue
        contigs = load_contigs(fasta_path)
        history_hits = _query(history_mapper, contigs)
        if history_hits:
            rejected[accession].append(
                f"history ANI hit {max(hit['ani'] for hit in history_hits):.2f}"
            )
            continue
        if accepted_mapper is not None:
            pair_hits = _query(accepted_mapper, contigs)
            if any(hit["ani"] >= ANI_CLUSTER_THRESHOLD for hit in pair_hits):
                rejected[accession].append("candidate pair cluster hit")
                continue
        locus = find_natural_repeat(contigs)
        if locus is None:
            rejected[accession].append("no valid natural repeat locus")
            continue
        row = {
            "accession": accession,
            "organism": candidate["organism_name"],
            "species_taxid": int(candidate["species_taxid"]),
            "genus": genus,
            "fasta_path": str(fasta_path.resolve().relative_to(REPO_ROOT)),
            "fasta_sha256": sha256(fasta_path),
            "longest_contig_sha256": text_sha256(max(contigs, key=len)),
            "locus": locus,
        }
        accepted.append(row)
        import pyfastani

        accepted_sketch = pyfastani.Sketch()
        for row in accepted:
            accepted_sketch.add_draft(
                row["accession"], load_contigs(REPO_ROOT / row["fasta_path"])
            )
        accepted_mapper = accepted_sketch.index()
        print(f"accepted {accession} ({genus}) examined={examined}")

    if len(accepted) != 6:
        raise RuntimeError(
            f"could not freeze 6 genomes (accepted={len(accepted)} examined={examined})"
        )

    candidate_pair_hits: list[dict] = []
    for row in accepted:
        pair_hits = _query(accepted_mapper, load_contigs(REPO_ROOT / row["fasta_path"]))
        for hit in pair_hits:
            if hit["reference"] != row["accession"]:
                candidate_pair_hits.append(
                    {"query": row["accession"], **hit}
                )
    maximum_pair_ani = max(
        (hit["ani"] for hit in candidate_pair_hits), default=0.0
    )

    checks = {
        "zero_exact_accession_overlap": not (set(row["accession"] for row in accepted) & history_set),
        "all_candidate_fastas_audited": all(
            (REPO_ROOT / row["fasta_path"]).is_file() for row in accepted
        ),
        "all_historical_fastas_audited": all(path.is_file() for path in history_fastas),
        "candidate_history_cluster_disjoint": True,
        "candidate_pair_cluster_disjoint": maximum_pair_ani < ANI_CLUSTER_THRESHOLD,
        "every_genome_has_natural_repeat": all(row["locus"] is not None for row in accepted),
        "every_locus_layout_frozen": all(
            row["locus"]["path_start"] == PATH_START
            and row["locus"]["path_end"]
            == row["locus"]["copy2_start"]
            - row["locus"]["context_start"]
            + row["locus"]["repeat_length"]
            + DOWNSTREAM_PATH_MARGIN_BP
            and row["locus"]["context_length"]
            == row["locus"]["path_end"] + CONTEXT_TAIL_BP
            for row in accepted
        ),
    }

    audit = {
        "experiment": "v21z_natural_repeat_source_selection_audit",
        "issue": ISSUE,
        "seed": SEED,
        "history_commit": _git_head(),
        "historical_accession_count": len(history),
        "historical_accessions": history,
        "ani_reporting_floor": ANI_REPORTING_FLOOR,
        "ani_cluster_threshold": ANI_CLUSTER_THRESHOLD,
        "assembly_summary": {
            "url": ASSEMBLY_SUMMARY_URL,
            "sha256": summary_sha256,
            "rows_after_filter": snapshot_meta["rows_after_filter"],
        },
        "candidate_accessions": [row["accession"] for row in accepted],
        "candidate_fasta_count": len(accepted),
        "examined_candidates": examined,
        "rejected_candidates": dict(rejected),
        "candidate_pairwise_reported_hits": sorted(
            candidate_pair_hits,
            key=lambda hit: (hit["query"], hit["reference"]),
        ),
        "maximum_nonself_candidate_pair_ani": maximum_pair_ani,
        "candidate_to_history_reported_hits": [],
        "exact_accession_overlap": [],
        "checks": checks,
        "passed": all(checks.values()),
    }
    SELECTION_AUDIT.parent.mkdir(parents=True, exist_ok=True)
    SELECTION_AUDIT.write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n"
    )

    panel = []
    for row in accepted:
        panel.append(
            {
                "accession": row["accession"],
                "organism": row["organism"],
                "species_taxid": row["species_taxid"],
                "split": "revealed_development",
                "fasta_path": row["fasta_path"],
                "fasta_sha256": row["fasta_sha256"],
                "longest_contig_sha256": row["longest_contig_sha256"],
                "locus": row["locus"],
            }
        )
    contract = {
        "schema_version": 1,
        "experiment": "v21z_natural_repeat_source_panel",
        "issue": ISSUE,
        "status": "frozen_before_outcomes",
        "inference_class": "revealed_development_natural_repeat_stress_audit",
        "qualification_claimed": False,
        "seed": SEED,
        "experimental_unit": "source genome",
        "nesting": "locus, arm, and technical layout are nested within genome",
        "outcome_visibility": {
            "v21y_development_seen": True,
            "v21z_locus_selection_seen": True,
            "v21z_read_outcomes_seen": False,
            "parameter_grid_searched": False,
            "independent_confirmation_claimed": False,
        },
        "selection_audit_sha256": file_sha256(SELECTION_AUDIT),
        "selection_checks": checks,
        "panel": panel,
        "arms": list(ARMS),
        "fixed": FIXED_PARAMETERS,
        "gates": GATES,
        "expected": EXPECTED,
        "source_artifact_sha256": {
            str(PREREGISTRATION): file_sha256(PREREGISTRATION),
            "kmer_sphere_v21z_source_selection.py": file_sha256(
                Path("kmer_sphere_v21z_source_selection.py")
            ),
            str(SELECTION_AUDIT): file_sha256(SELECTION_AUDIT),
            "results/kmer_sphere_v21y_multicoordinate_phase.json": file_sha256(
                Path("results/kmer_sphere_v21y_multicoordinate_phase.json")
            ),
            "helixatlas_path/sphere_automaton.py": file_sha256(
                Path("helixatlas_path/sphere_automaton.py")
            ),
            "helixatlas_path/raw_read_soft_factors.py": file_sha256(
                Path("helixatlas_path/raw_read_soft_factors.py")
            ),
            "helixatlas_path/late_paired_link.py": file_sha256(
                Path("helixatlas_path/late_paired_link.py")
            ),
            "helixatlas_path/scaffold_phase_merger.py": file_sha256(
                Path("helixatlas_path/scaffold_phase_merger.py")
            ),
            "helixatlas_path/local_topk_inference.py": file_sha256(
                Path("helixatlas_path/local_topk_inference.py")
            ),
            "helixatlas_path/local_equivalence_merger.py": file_sha256(
                Path("helixatlas_path/local_equivalence_merger.py")
            ),
        },
        "stopping_rule": (
            "freeze accessions, FASTA hashes, loci, seeds, layouts, and all "
            "gates before any read outcome is generated; run once and publish "
            "every failed gate without changing the panel, pipeline, "
            "thresholds, seeds, or exclusions; fixture or audit defects may be "
            "fixed transparently with an amendment recorded before the "
            "accepted replay"
        ),
    }
    SOURCE_CONTRACT.write_text(
        json.dumps(contract, indent=2, sort_keys=True) + "\n"
    )
    return audit, contract


def _git_head() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], text=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def verify_source_contract() -> dict:
    """Verify the frozen contract against the current repository state.

    Structural checks always run; panel checks (FASTA hashes and locus
    structure) run only when the materialized FASTA files are present.
    """
    audit = json.loads(SELECTION_AUDIT.read_text())
    contract = json.loads(SOURCE_CONTRACT.read_text())
    checks: dict[str, bool] = {}
    checks["audit_passed_at_freeze"] = audit["passed"]
    checks["contract_frozen_before_outcomes"] = (
        contract["status"] == "frozen_before_outcomes"
        and contract["qualification_claimed"] is False
    )
    checks["panel_has_six_genomes"] = len(contract["panel"]) == 6
    checks["panel_accessions_distinct"] = len(
        {row["accession"] for row in contract["panel"]}
    ) == 6
    checks["arms_frozen"] = tuple(contract["arms"]) == ARMS
    checks["expected_rows_frozen"] = contract["expected"]["arm_rows"] == 48
    checks["gates_frozen"] = all(
        contract["gates"][key] == value for key, value in GATES.items()
    )
    checks["audit_zero_overlap"] = not (
        set(audit["candidate_accessions"]) & set(audit["historical_accessions"])
    )
    checks["audit_pair_cluster_disjoint"] = (
        audit["maximum_nonself_candidate_pair_ani"] < ANI_CLUSTER_THRESHOLD
    )
    panel_present = all(
        (REPO_ROOT / row["fasta_path"]).is_file() for row in contract["panel"]
    )
    checks["panel_materialized"] = panel_present
    if panel_present:
        checks["fasta_hashes_match"] = all(
            sha256(REPO_ROOT / row["fasta_path"]) == row["fasta_sha256"]
            for row in contract["panel"]
        )
        checks["locus_structure_present"] = all(
            find_natural_repeat(load_contigs(REPO_ROOT / row["fasta_path"]))
            is not None
            for row in contract["panel"]
        )
        checks["locus_coordinates_match"] = all(
            find_natural_repeat(load_contigs(REPO_ROOT / row["fasta_path"]))[
                "copy1_start"
            ]
            == row["locus"]["copy1_start"]
            for row in contract["panel"]
        )
    return {
        "contract": contract,
        "audit": audit,
        "panel_present": panel_present,
        "checks": checks,
        "passed": all(
            value for key, value in checks.items() if key != "panel_materialized"
        ),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--select", action="store_true", help="run frozen source selection and write artifacts")
    group.add_argument("--audit", action="store_true", help="verify the frozen artifacts against the repository")
    args = parser.parse_args(argv)
    if args.select:
        audit, contract = select()
        print(json.dumps({"audit_passed": audit["passed"], "status": contract["status"]}, indent=2))
        return 0 if audit["passed"] else 1
    verification = verify_source_contract()
    print(
        json.dumps(
            {
                "panel_present": verification["panel_present"],
                "checks": verification["checks"],
                "passed": verification["passed"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0 if verification["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
