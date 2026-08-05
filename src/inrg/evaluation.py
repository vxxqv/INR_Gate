"""Descriptive binary-response evaluation with exact and Wilson summaries."""

from __future__ import annotations

import math
from statistics import NormalDist

from .io import DataContractError, parse_int


def wilson_interval(successes: int, total: int, confidence_level: float = 0.95) -> tuple[float, float]:
    """Return a two-sided Wilson interval for a binomial proportion."""
    if total <= 0 or successes < 0 or successes > total:
        raise ValueError("invalid binomial counts")
    z = NormalDist().inv_cdf(0.5 + confidence_level / 2.0)
    p = successes / total
    z2 = z * z
    denominator = 1.0 + z2 / total
    center = (p + z2 / (2.0 * total)) / denominator
    half = z * math.sqrt(p * (1.0 - p) / total + z2 / (4.0 * total * total)) / denominator
    return max(0.0, center - half), min(1.0, center + half)


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact p-value using fixed margins."""
    if min(a, b, c, d) < 0:
        raise ValueError("contingency counts must be non-negative")
    row1, row2 = a + b, c + d
    col1 = a + c
    total = row1 + row2
    if total == 0:
        return 1.0

    def probability(x: int) -> float:
        return math.comb(col1, x) * math.comb(total - col1, row1 - x) / math.comb(total, row1)

    lower = max(0, row1 - (total - col1))
    upper = min(row1, col1)
    observed = probability(a)
    return min(1.0, sum(probability(x) for x in range(lower, upper + 1) if probability(x) <= observed + 1e-15))


def evaluate_binary_response(
    certificates: list[dict],
    outcomes: list[dict],
    outcome_column: str = "objective_response",
    confidence_level: float = 0.95,
) -> dict:
    """Compare response descriptively after certificates have been frozen."""
    certificate_map: dict[str, bool] = {}
    for row in certificates:
        patient_id = str(row.get("patient_id", "")).strip()
        if not patient_id or patient_id in certificate_map:
            raise DataContractError(f"blank or duplicate certificate patient: {patient_id!r}")
        value = row.get("certified")
        certificate_map[patient_id] = (
            value
            if isinstance(value, bool)
            else str(value).strip().lower() in {"true", "1", "yes"}
        )

    group = {True: [], False: []}
    seen: set[str] = set()
    for row in outcomes:
        patient_id = str(row.get("patient_id", "")).strip()
        if patient_id in seen:
            raise DataContractError(f"duplicate outcome patient: {patient_id}")
        seen.add(patient_id)
        if patient_id not in certificate_map:
            continue
        raw = str(row.get(outcome_column, "")).strip()
        if raw == "":
            continue
        outcome = parse_int(raw, f"{patient_id}.{outcome_column}")
        if outcome not in {0, 1}:
            raise DataContractError(f"{outcome_column} must be binary")
        group[certificate_map[patient_id]].append(outcome)

    certified, uncertified = group[True], group[False]
    if not certified or not uncertified:
        return {
            "status": "INSUFFICIENT_GROUPS",
            "n_certified": len(certified),
            "n_uncertified": len(uncertified),
            "interpretation": "No comparative estimate is available because one group is empty.",
        }
    r1, n1 = sum(certified), len(certified)
    r0, n0 = sum(uncertified), len(uncertified)
    p1, p0 = r1 / n1, r0 / n0
    l1, u1 = wilson_interval(r1, n1, confidence_level)
    l0, u0 = wilson_interval(r0, n0, confidence_level)
    return {
        "status": "DESCRIPTIVE_SINGLE_ARM_ASSOCIATION_ONLY",
        "n_certified": n1,
        "responders_certified": r1,
        "response_rate_certified": p1,
        "response_rate_certified_ci": [l1, u1],
        "n_uncertified": n0,
        "responders_uncertified": r0,
        "response_rate_uncertified": p0,
        "response_rate_uncertified_ci": [l0, u0],
        "risk_difference": p1 - p0,
        "risk_difference_newcombe_ci": [l1 - u0, u1 - l0],
        "fisher_exact_two_sided_p": fisher_exact_two_sided(r1, n1 - r1, r0, n0 - r0),
        "interpretation": (
            "Association among rechallenged patients; not comparative treatment benefit "
            "or a causal effect."
        ),
    }
