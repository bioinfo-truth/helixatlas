"""Replay paired observations and index their exact, oriented path segments."""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

from Bio.Seq import reverse_complement

from .codec import oriented_code, walk_segments
from .errors import SphereFlowError, ValidationError
from .fastq import FastqRecord, iter_pairs
from .schema import validate_k

BASES = "ACGT"
Start = tuple[int, int]  # Read row, oriented base offset.
Pair = tuple[FastqRecord, FastqRecord]


def _read_pairs(r1: Path, r2: Path) -> tuple[dict[str, Pair], dict[str, list[int]]]:
    pairs: dict[str, Pair] = {}
    ordinals: dict[str, list[int]] = defaultdict(list)
    for ordinal, pair_id, first, second in iter_pairs(r1, r2):
        if not pair_id:
            raise ValidationError(f"empty pair identifier at input ordinal {ordinal}")
        pair = first, second
        if pairs.setdefault(pair_id, pair) != pair:
            raise ValidationError(f"conflicting records for pair identifier {pair_id!r}")
        ordinals[pair_id].append(ordinal)
    if not pairs:
        raise ValidationError("paired FASTQ input contains no records")
    return pairs, ordinals


def _original_start(length: int, offset: int, width: int, strand: str) -> int:
    return offset if strand == "+" else length - offset - width


def exact_segment_starts(
    literal: str, starts: dict[str, list[Start]], sequences: list[str], k: int
) -> list[Start]:
    """Return every oriented occurrence using a k-mer prefix index."""
    return [
        (row, offset)
        for row, offset in starts.get(literal[:k], ())
        if sequences[row].startswith(literal, offset)
    ]


def _segment_occurrences(
    starts: dict[str, list[Start]], sequences: list[str], k: int, queries: set[str],
    *, extend_shared: bool = True,
) -> dict[str, list[Start]]:
    """Extend observed prefixes, retaining every placement at each shared length."""
    segments = dict(starts)
    pending = list(starts.items())
    while pending:
        literal, positions = pending.pop()
        extensions: dict[str, list[Start]] = defaultdict(list)
        for read, offset in positions:
            next_offset = offset + len(literal)
            sequence = sequences[read]
            if next_offset < len(sequence) and sequence[next_offset] in BASES:
                extensions[sequence[next_offset]].append((read, offset))
        for base, placements in extensions.items():
            extended = literal + base
            if len(literal) == k or len(placements) >= 2:
                segments[extended] = placements
            if extend_shared and len(placements) >= 2:
                pending.append((extended, placements))

    for literal in queries - segments.keys():
        segments[literal] = exact_segment_starts(literal, starts, sequences, k)
    return segments


def _replay_view(pairs: dict[str, Pair], k: int, reverse_mates: str, queries: set[str],
                 *, extend_shared: bool = True) -> dict:
    reads = []
    starts: dict[str, list[Start]] = defaultdict(list)
    mask = (1 << (2 * k)) - 1
    for pair_id, pair in pairs.items():
        for mate, record in enumerate(pair, 1):
            reverse = str(mate) in reverse_mates
            sequence = reverse_complement(record.sequence) if reverse else record.sequence
            quality = record.quality[::-1] if reverse else record.quality
            strand = "-" if reverse else "+"
            positions = []
            transitions = []
            for start, end, first, _ in walk_segments(sequence, k):
                code = first
                for offset in range(start, end - k + 1):
                    literal = sequence[offset : offset + k]
                    starts[literal].append((len(reads), offset))
                    positions.append({
                        "offset": offset,
                        "original_offset": _original_start(len(sequence), offset, k, strand),
                        "state": code,
                        "segment_starts": [],
                    })
                    if offset + k < end:
                        successor = ((code << 2) | oriented_code(sequence[offset + k])) & mask
                        transitions.append({
                            "offset": offset,
                            "original_offset": _original_start(len(sequence), offset, k + 1, strand),
                            "source": code,
                            "target": successor,
                            "segment": sequence[offset : offset + k + 1],
                        })
                        code = successor
            reads.append({
                "fragment_id": pair_id,
                "mate": mate,
                "read_id": record.header[1:].split()[0],
                "header": record.header,
                "strand": strand,
                "sequence": sequence,
                "quality": quality,
                "positions": positions,
                "transitions": transitions,
            })

    sequences = [read["sequence"] for read in reads]
    positions_by_offset = [{p["offset"]: p for p in read["positions"]} for read in reads]
    occurrences = _segment_occurrences(starts, sequences, k, queries, extend_shared=extend_shared)
    segments = {}
    for literal, matches in sorted(occurrences.items()):
        width = len(literal)
        placements = []
        for read_index, offset in matches:
            read = reads[read_index]
            original = _original_start(len(sequences[read_index]), offset, width, read["strand"])
            placements.append({
                "read_index": read_index,
                "fragment_id": read["fragment_id"],
                "mate": read["mate"],
                "read_id": read["read_id"],
                "interval": [offset, offset + width],
                "original_interval": [original, original + width],
            })
            positions_by_offset[read_index][offset]["segment_starts"].append(literal)

        fragments = sorted({placement["fragment_id"] for placement in placements})
        segment = {
            "visit_count": len(placements),
            "read_count": len({read_index for read_index, _ in matches}),
            "fragment_count": len(fragments),
            "fragment_ids": fragments,
            "placements": placements,
        }
        if width == k:
            segment["state"] = oriented_code(literal)
            segment["legal_successors"] = [
                {
                    "target": oriented_code(literal[1:] + base),
                    "segment": literal + base,
                    "observed_visits": len(occurrences.get(literal + base, ())),
                }
                for base in BASES
            ]
        segments[literal] = segment
    return {"reads": reads, "segments": segments}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r1", required=True, type=Path)
    parser.add_argument("--r2", required=True, type=Path)
    parser.add_argument("--k", required=True, type=int)
    parser.add_argument("--reverse-mates", choices=("1", "2", "12"), default="2",
                        help="mates reverse-complemented in the comparison view (default: 2)")
    parser.add_argument("--segment", action="append", default=[], metavar="ACGT",
                        help="also return an explicit support row, including for zero visits (repeatable)")
    args = parser.parse_args()
    queries = set(args.segment)
    try:
        validate_k(args.k)
        for literal in sorted(queries):
            if len(literal) < args.k or set(literal) - set(BASES):
                raise ValidationError(f"segment must be uppercase ACGT and at least k bases: {literal!r}")
        pairs, ordinals = _read_pairs(args.r1, args.r2)
        output = {
            "schema": "helixatlas.directed-path-replay/1.0",
            "k": args.k,
            "fragments": [
                {"fragment_id": pair_id, "input_ordinals": offsets}
                for pair_id, offsets in ordinals.items()
            ],
            "reverse_mates": [int(mate) for mate in args.reverse_mates],
            "views": {
                "raw": _replay_view(pairs, args.k, "", queries),
                "comparison": _replay_view(pairs, args.k, args.reverse_mates, queries),
            },
        }
    except (SphereFlowError, ValueError, OSError, EOFError) as error:
        parser.error(str(error))
    json.dump(output, sys.stdout, separators=(",", ":"))
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
