"""Strict streaming paired-FASTQ reader retaining exact record fields."""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

from .errors import ValidationError
from .schema import IUPAC


@dataclass(frozen=True)
class FastqRecord:
    header: str
    sequence: str
    plus: str
    quality: str


def open_text(path: Path) -> TextIO:
    try:
        with path.open("rb") as probe:
            compressed = probe.read(2) == b"\x1f\x8b"
        return gzip.open(path, "rt", encoding="ascii", newline="") if compressed else path.open(
            "rt", encoding="ascii", newline=""
        )
    except OSError as error:
        raise ValidationError(f"cannot open FASTQ {path}: {error}") from error


def read_record(handle: TextIO, path: Path, number: int) -> FastqRecord | None:
    try:
        lines = [handle.readline() for _ in range(4)]
    except (OSError, UnicodeError) as error:
        raise ValidationError(f"cannot read FASTQ {path} at record {number}: {error}") from error
    if not lines[0]:
        if any(lines[1:]):
            raise ValidationError(f"{path}: trailing data after FASTQ EOF")
        return None
    if not all(lines):
        raise ValidationError(f"{path}: truncated FASTQ record {number}")
    header, sequence, plus, quality = (line.rstrip("\r\n") for line in lines)
    if not header.startswith("@") or not plus.startswith("+"):
        raise ValidationError(f"{path}: malformed FASTQ record {number}")
    if not sequence or len(sequence) != len(quality):
        raise ValidationError(f"{path}: sequence/quality length mismatch at record {number}")
    invalid = sorted(set(sequence) - IUPAC)
    if invalid:
        raise ValidationError(f"{path}: invalid bases {''.join(invalid)} at record {number}")
    if any(ord(char) < 33 or ord(char) > 126 for char in quality):
        raise ValidationError(f"{path}: invalid quality character at record {number}")
    return FastqRecord(header, sequence, plus, quality)


def read_identity(header: str) -> tuple[str, str | None]:
    fields = header[1:].split()
    if not fields:
        raise ValidationError("empty FASTQ identifier")
    token = fields[0]
    whitespace_mate = (
        fields[1][0]
        if len(fields) > 1 and len(fields[1]) > 1 and fields[1][0] in "12" and fields[1][1] == ":"
        else None
    )
    if token.endswith("/1"):
        return token[:-2], "1" if whitespace_mate in (None, "1") else "invalid"
    if token.endswith("/2"):
        return token[:-2], "2" if whitespace_mate in (None, "2") else "invalid"
    return token, whitespace_mate


def iter_pairs(
    r1_path: Path, r2_path: Path, max_pairs: int | None = None
) -> Iterator[tuple[int, str, FastqRecord, FastqRecord]]:
    if r1_path.resolve() == r2_path.resolve():
        raise ValidationError("R1 and R2 must be different files")
    if max_pairs is not None and (isinstance(max_pairs, bool) or max_pairs <= 0):
        raise ValidationError("max_pairs must be a positive integer")
    with open_text(r1_path) as left, open_text(r2_path) as right:
        number = 1
        while max_pairs is None or number <= max_pairs:
            first = read_record(left, r1_path, number)
            second = read_record(right, r2_path, number)
            if first is None and second is None:
                break
            if first is None or second is None:
                raise ValidationError(f"R1/R2 record count mismatch at record {number}")
            first_id, first_mate = read_identity(first.header)
            second_id, second_mate = read_identity(second.header)
            if first_id != second_id:
                raise ValidationError(f"R1/R2 read identifiers differ at record {number}")
            if first_mate not in (None, "1") or second_mate not in (None, "2"):
                raise ValidationError(f"R1/R2 mate suffixes are invalid at record {number}")
            yield number - 1, first_id, first, second
            number += 1
