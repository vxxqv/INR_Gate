"""Negative controls for outcome labels and patient-sample pairing."""

from __future__ import annotations

import random
from collections import defaultdict

from .io import DataContractError, parse_int


def _risk_difference(certified_by_patient: dict[str, bool], outcome_by_patient: dict[str, int]) -> float | None:
    positive = [outcome_by_patient[p] for p, flag in certified_by_patient.items() if flag and p in outcome_by_patient]
    negative = [
        outcome_by_patient[p]
        for p, flag in certified_by_patient.items()
        if not flag and p in outcome_by_patient
    ]
    if not positive or not negative:
        return None
    return sum(positive) / len(positive) - sum(negative) / len(negative)


def outcome_permutation_test(
    certificates: list[dict], outcomes: list[dict], *, outcome_column: str,
    iterations: int, seed: int,
) -> dict:
    """Break certificate-outcome association by seeded outcome permutation."""
    certified = {
        str(row["patient_id"]): (
            row["certified"]
            if isinstance(row["certified"], bool)
            else str(row["certified"]).lower() in {"true", "1", "yes"}
        )
        for row in certificates
    }
    outcome_map: dict[str, int] = {}
    for row in outcomes:
        patient = str(row["patient_id"])
        value = parse_int(row[outcome_column], f"{patient}.{outcome_column}")
        if value not in {0, 1}:
            raise DataContractError("permutation outcome must be binary")
        if patient in certified:
            outcome_map[patient] = value
    observed = _risk_difference(certified, outcome_map)
    if observed is None:
        return {"status": "INSUFFICIENT_GROUPS", "iterations": 0}
    rng = random.Random(seed)
    patients = sorted(outcome_map)
    labels = [outcome_map[p] for p in patients]
    null_values: list[float] = []
    for _ in range(iterations):
        shuffled = labels[:]
        rng.shuffle(shuffled)
        value = _risk_difference(certified, dict(zip(patients, shuffled)))
        if value is not None:
            null_values.append(value)
    extreme = sum(abs(v) >= abs(observed) - 1e-15 for v in null_values)
    return {
        "status": "NEGATIVE_CONTROL",
        "observed_risk_difference": observed,
        "iterations": len(null_values),
        "two_sided_permutation_p": (extreme + 1) / (len(null_values) + 1),
        "seed": seed,
    }


def shuffle_patient_pairing(
    shedding_rows: list[dict], patient_to_sample: dict[str, str], *, seed: int
) -> list[dict]:
    """Reassign complete shedding-marker groups to different patients."""
    groups: dict[str, list[dict]] = defaultdict(list)
    for row in shedding_rows:
        groups[str(row["patient_id"])].append(row)
    patients = sorted(patient_to_sample)
    if set(groups) != set(patients):
        raise DataContractError("pairing control requires shedding rows for every patient")
    sources = patients[:]
    random.Random(seed).shuffle(sources)
    if len(sources) > 1 and all(a == b for a, b in zip(patients, sources)):
        sources = sources[1:] + sources[:1]
    output: list[dict] = []
    for destination, source in zip(patients, sources):
        for row in groups[source]:
            changed = dict(row)
            changed["patient_id"] = destination
            changed["sample_id"] = patient_to_sample[destination]
            changed["pairing_control_source_patient"] = source
            output.append(changed)
    return output
