"""Aggregate caller JSON records and flag operational drift."""

from __future__ import annotations

from collections import Counter
from typing import Any


def summarize_results(
    records: list[dict[str, Any]],
    *,
    baseline: dict[str, Any] | None = None,
    maximum_unsupported_fraction: float = 0.10,
    maximum_absolute_call_rate_shift: float = 0.20,
) -> dict[str, Any]:
    if not records:
        raise ValueError("monitoring requires at least one result")
    statuses = Counter(row.get("status", "missing") for row in records)
    labels = sorted({label for row in records for label in row.get("calls", [])})
    if baseline:
        labels = sorted(set(labels) | set(baseline.get("call_rates", {})))
    call_rates = {
        label: sum(label in row.get("calls", []) for row in records) / len(records)
        for label in labels
    }
    unsupported = statuses["abstain_unsupported"] / len(records)
    alerts = []
    if unsupported > maximum_unsupported_fraction:
        alerts.append("unsupported_fraction_above_limit")
    shifts = {}
    if baseline:
        for label, expected in baseline.get("call_rates", {}).items():
            shift = call_rates.get(label, 0.0) - float(expected)
            shifts[label] = shift
            if abs(shift) > maximum_absolute_call_rate_shift:
                alerts.append(f"call_rate_shift:{label}")
    reason_counts = Counter(
        reason
        for row in records
        for reason in row.get("qc", {}).get("unsupported_reasons", [])
    )
    return {
        "schema_version": "1.0",
        "records": len(records),
        "status_counts": dict(sorted(statuses.items())),
        "unsupported_fraction": unsupported,
        "unsupported_reason_counts": dict(sorted(reason_counts.items())),
        "call_rates": call_rates,
        "call_rate_shifts": shifts,
        "alerts": sorted(alerts),
        "healthy": not alerts,
    }
