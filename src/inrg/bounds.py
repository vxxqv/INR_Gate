"""Exact and sensitivity-model bounds for mutant-molecule non-detection."""

from __future__ import annotations

import math


class BoundInputError(ValueError):
    """Raised for invalid molecule-count or probability inputs."""


def _validate(n: int, clone_fraction: float, efficiency: float, rho: float) -> None:
    if isinstance(n, bool) or int(n) != n or n < 0:
        raise BoundInputError("n must be a non-negative integer")
    if not 0.0 <= clone_fraction <= 1.0:
        raise BoundInputError("clone_fraction must be in [0, 1]")
    if not 0.0 < efficiency <= 1.0:
        raise BoundInputError("efficiency must be in (0, 1]")
    if not 0.0 <= rho < 1.0:
        raise BoundInputError("rho must be in [0, 1)")


def _log_beta(a: float, b: float) -> float:
    return math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)


def nondetection_probability(
    n: int,
    clone_fraction: float,
    efficiency: float = 1.0,
    *,
    model: str = "binomial",
    rho: float = 0.0,
) -> float:
    """Probability of zero detected mutant molecules at a specified allele fraction."""
    _validate(n, clone_fraction, efficiency, rho)
    n = int(n)
    if n == 0:
        return 1.0
    p = efficiency * clone_fraction
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0
    if model == "binomial":
        return math.exp(n * math.log1p(-p))
    if model != "beta_binomial":
        raise BoundInputError("model must be binomial or beta_binomial")
    if rho <= 0.0:
        return math.exp(n * math.log1p(-p))
    concentration = 1.0 / rho - 1.0
    a = p * concentration
    b = (1.0 - p) * concentration
    value = math.exp(_log_beta(a, b + n) - _log_beta(a, b))
    return min(1.0, max(0.0, value))


def upper_confidence_bound_zero(
    n: int,
    confidence_level: float = 0.95,
    efficiency: float = 1.0,
    *,
    model: str = "binomial",
    rho: float = 0.0,
    tolerance: float = 1e-12,
) -> float:
    """One-sided upper allele-fraction bound after observing zero mutants."""
    if not 0.0 < confidence_level < 1.0:
        raise BoundInputError("confidence_level must be in (0, 1)")
    _validate(n, 0.0, efficiency, rho)
    n = int(n)
    if n == 0:
        return 1.0
    alpha = 1.0 - confidence_level
    if model == "binomial":
        return min(1.0, (1.0 - alpha ** (1.0 / n)) / efficiency)
    if model != "beta_binomial":
        raise BoundInputError("model must be binomial or beta_binomial")
    if nondetection_probability(n, 1.0, efficiency, model=model, rho=rho) > alpha:
        return 1.0
    low, high = 0.0, 1.0
    for _ in range(200):
        mid = (low + high) / 2.0
        if nondetection_probability(n, mid, efficiency, model=model, rho=rho) > alpha:
            low = mid
        else:
            high = mid
        if high - low <= tolerance:
            break
    return high


def binomial_probability_at_least(k: int, n: int, probability: float) -> float:
    """P(X >= k) for X~Binomial(n, probability), evaluated without SciPy."""
    if n < 0 or k < 0 or k > n or not 0.0 <= probability <= 1.0:
        raise BoundInputError("invalid binomial-tail inputs")
    if k == 0:
        return 1.0
    if probability == 0.0:
        return 0.0
    if probability == 1.0:
        return 1.0
    term = math.exp(n * math.log1p(-probability))
    cumulative = term
    ratio = probability / (1.0 - probability)
    for x in range(0, k - 1):
        term *= (n - x) / (x + 1) * ratio
        cumulative += term
    return min(1.0, max(0.0, 1.0 - cumulative))


def one_sided_binomial_lower_bound(successes: int, total: int, alpha: float) -> float:
    """Exact one-sided Clopper-Pearson lower bound on a binomial probability."""
    if total <= 0 or successes < 0 or successes > total:
        raise BoundInputError("invalid binomial counts")
    if not 0.0 < alpha < 1.0:
        raise BoundInputError("alpha must be in (0, 1)")
    if successes == 0:
        return 0.0
    low, high = 0.0, successes / total
    if binomial_probability_at_least(successes, total, high) < alpha:
        high = 1.0
    for _ in range(200):
        mid = (low + high) / 2.0
        if binomial_probability_at_least(successes, total, mid) < alpha:
            low = mid
        else:
            high = mid
        if high - low <= 1e-12:
            break
    return high
