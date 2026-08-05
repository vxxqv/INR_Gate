"""Analytical spike-in and down-sampling calibration summaries."""

from __future__ import annotations

import math
from statistics import NormalDist

from .bounds import nondetection_probability, upper_confidence_bound_zero
from .config import RunConfig
from .io import DataContractError, parse_float, parse_int


REQUIRED_COLUMNS = {
    "replicate_id", "unique_duplex_molecules", "true_clone_fraction", "tumor_fraction",
    "allelic_factor", "observed_mutant_molecules", "detection_efficiency", "essential_locus_count",
}


def _wilson(successes: int, total: int, confidence_level: float) -> tuple[float, float]:
    if total == 0:
        return 0.0, 1.0
    z = NormalDist().inv_cdf(0.5 + confidence_level / 2.0)
    p = successes / total
    z2 = z * z
    den = 1.0 + z2 / total
    center = (p + z2 / (2 * total)) / den
    half = z * math.sqrt(p * (1 - p) / total + z2 / (4 * total * total)) / den
    return max(0.0, center - half), min(1.0, center + half)


def assess_spikeins(rows: list[dict], config: RunConfig) -> tuple[dict, list[dict], list[dict]]:
    """Summarize conditional calibration and bound violations in spike-in rows."""
    if not rows:
        raise DataContractError("spike-in table is empty")
    missing = REQUIRED_COLUMNS - set(rows[0])
    if missing:
        raise DataContractError(f"spike-in table missing columns: {', '.join(sorted(missing))}")
    cfg = config.certificate
    details: list[dict] = []
    squared_errors: list[float] = []
    violations = 0
    for row in rows:
        replicate_id = str(row["replicate_id"]).strip()
        n = parse_int(row["unique_duplex_molecules"], f"{replicate_id}.unique_duplex_molecules")
        clone_fraction = parse_float(row["true_clone_fraction"], f"{replicate_id}.true_clone_fraction", 0.0, 1.0)
        tumor_fraction = parse_float(row["tumor_fraction"], f"{replicate_id}.tumor_fraction", 0.0, 1.0)
        allelic_factor = parse_float(row["allelic_factor"], f"{replicate_id}.allelic_factor", 0.0, 1.0)
        efficiency = parse_float(row["detection_efficiency"], f"{replicate_id}.detection_efficiency", 0.0, 1.0)
        mutants = parse_int(row["observed_mutant_molecules"], f"{replicate_id}.observed_mutant_molecules")
        locus_count = parse_int(row["essential_locus_count"], f"{replicate_id}.essential_locus_count", 1)
        denominator = tumor_fraction * allelic_factor * efficiency
        if denominator <= 0.0 or mutants > n:
            raise DataContractError(f"invalid spike-in evidence for {replicate_id}")
        detected_probability = min(1.0, clone_fraction * denominator)
        predicted_miss = nondetection_probability(
            n,
            detected_probability,
            1.0,
            model=cfg.model,
            rho=cfg.beta_binomial_rho,
        )
        observed_nondetection = int(mutants == 0)
        locus_alpha = cfg.locus_alpha(locus_count)
        detected_probability_upper = upper_confidence_bound_zero(
            n, 1.0 - locus_alpha, 1.0, model=cfg.model, rho=cfg.beta_binomial_rho
        )
        clone_upper = min(1.0, detected_probability_upper / denominator)
        violation = bool(observed_nondetection and clone_fraction > clone_upper + 1e-12)
        violations += int(violation)
        squared_errors.append((predicted_miss - observed_nondetection) ** 2)
        details.append({
            "replicate_id": replicate_id,
            "unique_duplex_molecules": n,
            "true_clone_fraction": clone_fraction,
            "tumor_fraction": tumor_fraction,
            "allelic_factor": allelic_factor,
            "detection_efficiency": efficiency,
            "essential_locus_count": locus_count,
            "locus_alpha": locus_alpha,
            "observed_mutant_molecules": mutants,
            "predicted_nondetection_probability": predicted_miss,
            "observed_nondetection": observed_nondetection,
            "detected_probability_upper_bound": detected_probability_upper,
            "clone_fraction_upper_bound": clone_upper,
            "bound_violation": violation,
        })

    total = len(details)
    violation_ci = _wilson(violations, total, cfg.simultaneous_confidence_level)
    bins: list[dict] = []
    for lower in (0.0, 0.2, 0.4, 0.6, 0.8):
        upper = lower + 0.2
        selected = [
            d for d in details
            if lower <= d["predicted_nondetection_probability"] < upper
            or (upper == 1.0 and d["predicted_nondetection_probability"] == 1.0)
        ]
        if selected:
            bins.append({
                "bin_lower": lower,
                "bin_upper": upper,
                "n": len(selected),
                "mean_predicted_nondetection": sum(
                    d["predicted_nondetection_probability"] for d in selected
                )
                / len(selected),
                "observed_nondetection_rate": sum(d["observed_nondetection"] for d in selected) / len(selected),
            })
    summary = {
        "synthetic_data": config.project.synthetic_data,
        "n_replicates": total,
        "family_wise_alpha": round(cfg.alpha, 12),
        "bound_violations": violations,
        "bound_violation_rate": violations / total,
        "bound_violation_rate_wilson_ci": list(violation_ci),
        "brier_score_nondetection": sum(squared_errors) / total,
        "point_estimate_within_family_wise_alpha": violations / total <= cfg.alpha,
        "interpretation": (
            "Analytical simulation/spike-in calibration conditional on valid tumor-fraction "
            "and mapping bounds; clinical calibration is not assessed."
        ),
    }
    return summary, details, bins
