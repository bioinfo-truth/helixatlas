"""Reversible sequence packing and oriented walk coordinates."""

from __future__ import annotations

import base64
from typing import Any

from .errors import IntegrityError, ValidationError
from .schema import IUPAC, validate_k

_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
_BASE = "ACGT"


def encode_sequence(sequence: str) -> dict[str, Any]:
    """Pack uppercase ACGT into two bits and retain every exact exception."""
    try:
        sequence.encode("ascii")
    except UnicodeEncodeError as error:
        raise ValidationError("sequence contains non-ASCII characters") from error
    invalid = sorted(set(sequence) - IUPAC)
    if invalid:
        raise ValidationError(f"sequence contains unsupported IUPAC characters: {''.join(invalid)}")
    packed = bytearray((len(sequence) + 3) // 4)
    exceptions: list[list[int | str]] = []
    for position, base in enumerate(sequence):
        code = _CODE.get(base)
        if code is None:
            exceptions.append([position, base])
            code = 0
        packed[position // 4] |= code << (6 - 2 * (position % 4))
    return {
        "length": len(sequence),
        "packed": base64.b64encode(packed).decode("ascii"),
        "exceptions": exceptions,
    }


def decode_sequence(payload: dict[str, Any]) -> str:
    try:
        length = payload["length"]
        packed = base64.b64decode(payload["packed"], validate=True)
        exceptions = payload["exceptions"]
    except (KeyError, TypeError, ValueError) as error:
        raise IntegrityError("invalid packed-sequence payload") from error
    if isinstance(length, bool) or not isinstance(length, int) or length < 0:
        raise IntegrityError("invalid packed-sequence length")
    if len(packed) != (length + 3) // 4:
        raise IntegrityError("packed-sequence byte length mismatch")
    if packed and length % 4 and packed[-1] & ((1 << (2 * (4 - length % 4))) - 1):
        raise IntegrityError("nonzero packed-sequence padding")
    bases = [_BASE[(packed[i // 4] >> (6 - 2 * (i % 4))) & 3] for i in range(length)]
    seen: set[int] = set()
    try:
        for item in exceptions:
            if not isinstance(item, list) or len(item) != 2:
                raise IntegrityError("invalid sequence exception")
            position, base = item
            if (
                isinstance(position, bool)
                or not isinstance(position, int)
                or not 0 <= position < length
                or position in seen
                or not isinstance(base, str)
                or len(base) != 1
                or base not in IUPAC
                or base in _CODE
            ):
                raise IntegrityError("invalid sequence exception")
            seen.add(position)
            bases[position] = base
    except TypeError as error:
        raise IntegrityError("invalid sequence exceptions") from error
    return "".join(bases)


def oriented_code(sequence: str) -> int:
    code = 0
    for base in sequence:
        try:
            code = (code << 2) | _CODE[base]
        except KeyError as error:
            raise ValueError("oriented coordinates require uppercase ACGT") from error
    return code


def walk_segments(sequence: str, k: int) -> list[list[int]]:
    """Return [start, end, first-node, last-node] for each unambiguous run."""
    validate_k(k)
    output: list[list[int]] = []
    start = 0
    while start < len(sequence):
        while start < len(sequence) and sequence[start] not in _CODE:
            start += 1
        end = start
        while end < len(sequence) and sequence[end] in _CODE:
            end += 1
        if end - start >= k:
            output.append(
                [
                    start,
                    end,
                    oriented_code(sequence[start : start + k]),
                    oriented_code(sequence[end - k : end]),
                ]
            )
        start = end + 1
    return output
