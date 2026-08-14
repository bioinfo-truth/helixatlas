"""Fail-closed exception hierarchy for sphere-flow operations."""


class SphereFlowError(RuntimeError):
    """Base class for an operation that cannot safely publish a result."""


class ValidationError(SphereFlowError):
    """Input FASTQ or caller-supplied metadata is invalid."""


class IntegrityError(SphereFlowError):
    """A stored artifact is corrupt, incomplete, or incompatible."""
