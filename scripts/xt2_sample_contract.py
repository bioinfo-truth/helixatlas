"""Frozen observation and resource contract for public synthetic Issue #141."""

import hashlib
import json
import re

SCHEMA = "xt2-sample-m1b-v1"
PROTOTYPE = "60fa7d7f9b9603d8d7fb1ec827a18034554ff8f5"
LEFT = "GACTCGAATGACCTAGTTCA"
RIGHT = "CCTGATACAGTGCGAATCAT"
READ = 150
INSERT = 280
K = 31
MIN_STARTS = 2
MAX_PAIRS = 320
MAX_REGIONS = 64
MAX_CHECKS = 4800
MAX_PLACEMENTS = 64
GAP = 40
REPEATS = 3
CASE_SECONDS = 30
CASE_RSS_KIB = 1024 * 1024
TOTAL_SECONDS = 2100
RUN_BYTES = 96 * 1024 * 1024
INPUT_BYTES = 400_000
REFERENCE_SECONDS = 15
MIN_COVERAGE = 1.0
MAX_ERRORS = 0
CASE_COUNT = 11


def encoded(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def decode_observation(data):
    def object_pairs(pairs):
        fields = {}
        for key, value in pairs:
            if key in fields:
                raise ValueError("duplicate observation field")
            fields[key] = value
        return fields

    return json.loads(data, object_pairs_hook=object_pairs)


def validate(payload):
    """Only per-molecule opaque identity, pairs and qualities reach the worker."""
    if type(payload) is not dict or set(payload) != {"schema", "fragments"} or payload["schema"] != SCHEMA:
        raise ValueError("unexpected input fields or schema")
    rows = payload["fragments"]
    if type(rows) is not list or not 1 <= len(rows) <= MAX_PAIRS:
        raise ValueError("invalid input size")
    molecules = {}
    for row in rows:
        if type(row) is not dict or set(row) != {"fragment_id", "r1", "r2", "q1", "q2"}:
            raise ValueError("unexpected fragment fields")
        if any(type(value) is not str for value in row.values()):
            raise ValueError("fragment fields must be strings")
        identity = row["fragment_id"]
        if not re.fullmatch("[0-9a-f]{32}", identity):
            raise ValueError("invalid opaque fragment identity")
        for read, quality in (("r1", "q1"), ("r2", "q2")):
            if not re.fullmatch("[ACGT]{150}", row[read]) or row[quality] != "I" * READ:
                raise ValueError("expected PE150 ACGT with frozen Q40")
        if identity in molecules and molecules[identity] != row:
            raise ValueError("conflicting fragment replay")
        molecules[identity] = row
    return tuple(sorted(molecules.values(), key=lambda row: (row["r1"], row["r2"], row["fragment_id"])))
