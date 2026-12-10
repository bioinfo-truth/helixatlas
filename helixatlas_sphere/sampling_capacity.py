"""Sampling policies for the registered local path assay."""

from enum import StrEnum


class SamplingCapacity(StrEnum):
    ONE_PER_SLOT = "one-per-slot"
    UNLIMITED = "unlimited"
