"""Lossless, oriented k-mer sphere-flow observation primitives."""

from .errors import IntegrityError, SphereFlowError, ValidationError
from .flow import build_flow, validate_flow
from .store import decode_store, encode_fastq, iter_observations, validate_store

__all__ = [
    "IntegrityError",
    "SphereFlowError",
    "ValidationError",
    "build_flow",
    "decode_store",
    "encode_fastq",
    "iter_observations",
    "validate_flow",
    "validate_store",
]

__version__ = "0.1.0"
