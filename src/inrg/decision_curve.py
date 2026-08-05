"""Descriptive decision-curve calculations for binary outcomes."""

from __future__ import annotations

from .io import DataContractError, parse_float, parse_int


def decision_curve(rows: list[dict], thresholds: list[float] | tuple[float, ...]) -> list[dict]:
    """Compute standard binary-outcome decision-curve net benefit."""
    if not rows:
        raise DataContractError("decision-curve input is empty")
    required = {"patient_id", "observed_outcome", "predicted_probability"}
    missing = required - set(rows[0])
    if missing:
        raise DataContractError(f"decision-curve input missing: {', '.join(sorted(missing))}")
    parsed: list[tuple[int, float]] = []
    for row in rows:
        patient = str(row["patient_id"]).strip()
        outcome = parse_int(row["observed_outcome"], f"{patient}.observed_outcome")
        probability = parse_float(row["predicted_probability"], f"{patient}.predicted_probability", 0.0, 1.0)
        if outcome not in {0, 1}:
            raise DataContractError("observed_outcome must be binary")
        parsed.append((outcome, probability))
    n = len(parsed)
    prevalence = sum(y for y, _ in parsed) / n
    output: list[dict] = []
    for threshold in thresholds:
        if not 0.0 < threshold < 1.0:
            raise DataContractError("decision thresholds must be in (0, 1)")
        tp = sum(1 for y, p in parsed if p >= threshold and y == 1)
        fp = sum(1 for y, p in parsed if p >= threshold and y == 0)
        weight = threshold / (1.0 - threshold)
        output.append({
            "threshold": threshold,
            "n": n,
            "true_positives": tp,
            "false_positives": fp,
            "net_benefit_model": tp / n - fp / n * weight,
            "net_benefit_treat_all": prevalence - (1.0 - prevalence) * weight,
            "net_benefit_treat_none": 0.0,
            "interpretation": (
                "Descriptive binary-outcome DCA; not comparative treatment benefit "
                "in a single-arm cohort."
            ),
        })
    return output
