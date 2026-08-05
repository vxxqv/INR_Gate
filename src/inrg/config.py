"""Typed configuration loading and fail-closed validation."""

from __future__ import annotations

import tomllib
from dataclasses import dataclass
from pathlib import Path


class ConfigurationError(ValueError):
    """Raised when a configuration is incomplete or internally inconsistent."""


@dataclass(frozen=True)
class ProjectConfig:
    """Project identity and synthetic-data declaration."""
    analysis_id: str
    synthetic_data: bool
    reference_build: str


@dataclass(frozen=True)
class CertificateConfig:
    """Locked statistical and analytical prerequisites for certification."""
    simultaneous_confidence_level: float
    illustrative_clone_fraction_threshold: float
    alpha_allocation: str
    tumor_fraction_alpha_share: float
    model: str
    beta_binomial_rho: float
    min_unique_molecules: int
    min_shedding_markers: int
    min_shedding_unique_molecules: int
    min_shedding_mutant_molecules: int
    require_all_essential_loci: bool

    @property
    def alpha(self) -> float:
        return 1.0 - self.simultaneous_confidence_level

    @property
    def tumor_fraction_alpha(self) -> float:
        return self.alpha * self.tumor_fraction_alpha_share

    @property
    def locus_family_alpha(self) -> float:
        return self.alpha - self.tumor_fraction_alpha

    def locus_alpha(self, essential_locus_count: int) -> float:
        if essential_locus_count <= 0:
            raise ConfigurationError("essential_locus_count must be positive")
        if self.alpha_allocation != "bonferroni":
            raise ConfigurationError("Only bonferroni alpha allocation is implemented")
        return self.locus_family_alpha / essential_locus_count


@dataclass(frozen=True)
class AnalysisConfig:
    """Outcome-analysis settings that never enter certificate construction."""
    outcome_column: str
    permutation_iterations: int
    random_seed: int
    decision_thresholds: tuple[float, ...]


@dataclass(frozen=True)
class RunConfig:
    """Complete immutable analysis configuration."""
    project: ProjectConfig
    certificate: CertificateConfig
    analysis: AnalysisConfig


def _section(data: dict, name: str) -> dict:
    value = data.get(name)
    if not isinstance(value, dict):
        raise ConfigurationError(f"Missing [{name}] section")
    return value


def load_config(path: str | Path) -> RunConfig:
    """Load TOML into immutable typed sections and validate every field."""
    path = Path(path)
    with path.open("rb") as handle:
        raw = tomllib.load(handle)
    p = _section(raw, "project")
    c = _section(raw, "certificate")
    a = _section(raw, "analysis")
    deprecated_threshold_key = "clinically_relevant_clone_fraction"
    if deprecated_threshold_key in c:
        raise ConfigurationError(
            f"certificate.{deprecated_threshold_key} is no longer accepted; "
            "use certificate.illustrative_clone_fraction_threshold"
        )

    project = ProjectConfig(
        analysis_id=str(p.get("analysis_id", "")).strip(),
        synthetic_data=p.get("synthetic_data"),
        reference_build=str(p.get("reference_build", "")).strip(),
    )
    certificate = CertificateConfig(
        simultaneous_confidence_level=float(c.get("simultaneous_confidence_level", 0.0)),
        illustrative_clone_fraction_threshold=float(c.get("illustrative_clone_fraction_threshold", 0.0)),
        alpha_allocation=str(c.get("alpha_allocation", "")).strip(),
        tumor_fraction_alpha_share=float(c.get("tumor_fraction_alpha_share", 0.0)),
        model=str(c.get("model", "")).strip(),
        beta_binomial_rho=float(c.get("beta_binomial_rho", 0.0)),
        min_unique_molecules=int(c.get("min_unique_molecules", 0)),
        min_shedding_markers=int(c.get("min_shedding_markers", 0)),
        min_shedding_unique_molecules=int(c.get("min_shedding_unique_molecules", 0)),
        min_shedding_mutant_molecules=int(c.get("min_shedding_mutant_molecules", 0)),
        require_all_essential_loci=bool(c.get("require_all_essential_loci", True)),
    )
    thresholds = tuple(float(x) for x in a.get("decision_thresholds", []))
    analysis = AnalysisConfig(
        outcome_column=str(a.get("outcome_column", "objective_response")).strip(),
        permutation_iterations=int(a.get("permutation_iterations", 0)),
        random_seed=int(a.get("random_seed", 0)),
        decision_thresholds=thresholds,
    )
    validate_config(RunConfig(project, certificate, analysis))
    return RunConfig(project, certificate, analysis)


def validate_config(config: RunConfig) -> None:
    """Reject incomplete, unsupported, or unsafe configurations."""
    p, c, a = config.project, config.certificate, config.analysis
    if not p.analysis_id or p.analysis_id.startswith("REPLACE_"):
        raise ConfigurationError("project.analysis_id must be frozen")
    if not isinstance(p.synthetic_data, bool):
        raise ConfigurationError("project.synthetic_data must be true or false")
    if not p.reference_build or p.reference_build.startswith("REPLACE_"):
        raise ConfigurationError("project.reference_build must be declared")
    if not 0.0 < c.simultaneous_confidence_level < 1.0:
        raise ConfigurationError("certificate.simultaneous_confidence_level must be in (0, 1)")
    if not 0.0 < c.illustrative_clone_fraction_threshold <= 1.0:
        raise ConfigurationError("certificate.illustrative_clone_fraction_threshold must be in (0, 1]")
    if c.alpha_allocation != "bonferroni":
        raise ConfigurationError("certificate.alpha_allocation must be bonferroni")
    if not 0.0 < c.tumor_fraction_alpha_share < 1.0:
        raise ConfigurationError("certificate.tumor_fraction_alpha_share must be in (0, 1)")
    if c.model not in {"binomial", "beta_binomial"}:
        raise ConfigurationError("certificate.model must be binomial or beta_binomial")
    if not 0.0 <= c.beta_binomial_rho < 1.0:
        raise ConfigurationError("certificate.beta_binomial_rho must be in [0, 1)")
    if c.model == "beta_binomial" and c.beta_binomial_rho <= 0.0:
        raise ConfigurationError("beta_binomial requires beta_binomial_rho > 0")
    positive_integer_fields = {
        "min_unique_molecules": c.min_unique_molecules,
        "min_shedding_markers": c.min_shedding_markers,
        "min_shedding_unique_molecules": c.min_shedding_unique_molecules,
        "min_shedding_mutant_molecules": c.min_shedding_mutant_molecules,
    }
    for name, value in positive_integer_fields.items():
        if value <= 0:
            raise ConfigurationError(f"certificate.{name} must be > 0")
    if not c.require_all_essential_loci:
        raise ConfigurationError("require_all_essential_loci=false is not permitted for INR-Gate")
    if not a.outcome_column:
        raise ConfigurationError("analysis.outcome_column is required")
    if a.permutation_iterations <= 0:
        raise ConfigurationError("analysis.permutation_iterations must be > 0")
    if not a.decision_thresholds or any(not 0.0 < x < 1.0 for x in a.decision_thresholds):
        raise ConfigurationError("decision thresholds must all be in (0, 1)")
