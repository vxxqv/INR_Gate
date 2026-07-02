"""Deterministic source-table generation for manuscript figures."""

from __future__ import annotations

import math
import random
from pathlib import Path
from statistics import NormalDist

from .bounds import nondetection_probability, upper_confidence_bound_zero
from .certificate import (
    QUALIFIED_ANCHOR_ORIGIN,
    QUALIFIED_TUMOR_FRACTION_ORIGIN,
    SUPPORTED_OBSERVATION_TYPE,
    SUPPORTED_VARIANT_CLASSES,
)
from .config import RunConfig
from .io import write_csv_rows, write_json


NAVY = "#17324D"
COPPER = "#B46A3C"
CHARCOAL = "#2E2E2E"
MID_GRAY = "#7D8790"
LIGHT_GRAY = "#E9EDF0"
WHITE = "#FFFFFF"


def minimum_effective_molecules(
    tau_lower: float,
    clone_fraction: float,
    allelic_factor_lower: float,
    efficiency_lower: float,
    locus_alpha: float,
) -> int:
    """Solve the zero-count inequality for the minimum independent molecules."""
    detected = tau_lower * clone_fraction * allelic_factor_lower * efficiency_lower
    if detected <= 0.0:
        return 0
    if detected >= 1.0:
        return 1
    return max(1, math.ceil(math.log(locus_alpha) / math.log1p(-detected)))


def _wilson(successes: int, total: int, confidence: float = 0.95) -> tuple[float, float]:
    z = NormalDist().inv_cdf(0.5 + confidence / 2.0)
    p = successes / total
    z2 = z * z
    den = 1.0 + z2 / total
    center = (p + z2 / (2 * total)) / den
    half = z * math.sqrt(p * (1 - p) / total + z2 / (4 * total * total)) / den
    return max(0.0, center - half), min(1.0, center + half)


def _gate(
    n_used: int,
    tau_used: float,
    clone_threshold: float,
    locus_alpha: float,
    *,
    allelic: float = 0.50,
    efficiency: float = 0.90,
    rho_assumed: float = 0.0,
) -> bool:
    if n_used <= 0 or tau_used <= 0.0 or allelic <= 0.0 or efficiency <= 0.0:
        return False
    p_upper = upper_confidence_bound_zero(
        n_used, 1.0 - locus_alpha, 1.0,
        model="beta_binomial" if rho_assumed > 0 else "binomial", rho=rho_assumed,
    )
    return p_upper / (tau_used * allelic * efficiency) <= clone_threshold


def _population(size: int, seed: int) -> list[dict]:
    rng = random.Random(seed)
    rows = []
    for index in range(size):
        tau = 10 ** rng.uniform(math.log10(0.015), math.log10(0.35))
        tau_lower = tau * rng.uniform(0.60, 0.90)
        effective = int(10 ** rng.uniform(math.log10(100), math.log10(4000)))
        raw = int(effective * rng.uniform(4.0, 25.0))
        rows.append({
            "id": index,
            "tau": tau,
            "tau_lower": tau_lower,
            "effective_molecules": effective,
            "raw_reads": raw,
        })
    return rows


def _method_performance(
    population: list[dict],
    method: str,
    family_alpha: float,
    clone_threshold: float,
    locus_count: int,
    seed: int,
    *,
    dependence_rho: float = 0.0,
    tumor_fraction_alpha_share: float = 0.20,
) -> tuple[float, float, float, int, int]:
    rng = random.Random(seed)
    locus_family_alpha = family_alpha * (1.0 - tumor_fraction_alpha_share)
    locus_alpha = locus_family_alpha / locus_count
    tau_values = [r["tau_lower"] for r in population]
    n_values = [r["effective_molecules"] for r in population]
    shuffled_tau = tau_values[:]
    shuffled_n = n_values[:]
    rng.shuffle(shuffled_tau)
    rng.shuffle(shuffled_n)
    false_certifications = 0
    covered_negatives = 0
    for i, row in enumerate(population):
        if method == "INR-Gate locked":
            gate = _gate(row["effective_molecules"], row["tau_lower"], clone_threshold, locus_alpha)
            p_miss = nondetection_probability(
                row["effective_molecules"], row["tau"] * 0.50 * 0.90 * clone_threshold,
                model="binomial", rho=0.0,
            )
        elif method == "Naive negative=absent":
            gate = True
            p_miss = nondetection_probability(
                row["effective_molecules"], row["tau"] * 0.50 * 0.90 * clone_threshold,
                model="binomial", rho=0.0,
            )
        elif method == "Fixed molecule depth":
            gate = row["effective_molecules"] >= 800
            p_miss = nondetection_probability(
                row["effective_molecules"], row["tau"] * 0.50 * 0.90 * clone_threshold,
                model="binomial", rho=0.0,
            )
        elif method == "Total read depth":
            gate = _gate(row["raw_reads"], row["tau_lower"], clone_threshold, locus_alpha)
            p_miss = nondetection_probability(
                row["effective_molecules"], row["tau"] * 0.50 * 0.90 * clone_threshold,
                model="binomial", rho=0.0,
            )
        elif method == "Shuffled tumor fraction":
            gate = _gate(row["effective_molecules"], shuffled_tau[i], clone_threshold, locus_alpha)
            p_miss = nondetection_probability(
                row["effective_molecules"], row["tau"] * 0.50 * 0.90 * clone_threshold,
                model="binomial", rho=0.0,
            )
        elif method == "Randomized coverage":
            gate = _gate(shuffled_n[i], row["tau_lower"], clone_threshold, locus_alpha)
            p_miss = nondetection_probability(
                row["effective_molecules"], row["tau"] * 0.50 * 0.90 * clone_threshold,
                model="binomial", rho=0.0,
            )
        elif method == "No tumor-fraction qualification":
            gate = _gate(row["effective_molecules"], 1.0, clone_threshold, locus_alpha)
            p_miss = nondetection_probability(
                row["effective_molecules"], row["tau"] * 0.50 * 0.90 * clone_threshold,
                model="binomial", rho=0.0,
            )
        elif method == "Misspecified dependence":
            gate = _gate(row["effective_molecules"], row["tau_lower"], clone_threshold, locus_alpha)
            p_miss = nondetection_probability(
                row["effective_molecules"], row["tau"] * 0.50 * 0.90 * clone_threshold,
                model="beta_binomial", rho=dependence_rho,
            )
        else:
            raise ValueError(f"unknown method: {method}")
        covered_negatives += int(gate)
        false_certifications += int(gate and rng.random() < p_miss)
    n = len(population)
    unconditional_event_rate = false_certifications / n
    conditional_risk = false_certifications / covered_negatives if covered_negatives else 0.0
    decision_coverage = covered_negatives / n
    return (
        unconditional_event_rate,
        conditional_risk,
        decision_coverage,
        false_certifications,
        covered_negatives,
    )


def generate_figure_tables(config: RunConfig, output_dir: str | Path) -> dict:
    """Generate every locked CSV and JSON source used by the four figures."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    seed = config.analysis.random_seed
    cfg = config.certificate
    k = 3
    locus_alpha = cfg.locus_alpha(k)

    manifest = [
        {
            "figure": 1,
            "panel": "A",
            "table": "figure1A_decision_nodes.csv",
            "simulated": False,
            "required_label": "",
        },
        {
            "figure": 1,
            "panel": "B",
            "table": "figure1B_certificate.csv",
            "simulated": True,
            "required_label": "SIMULATION",
        },
        {
            "figure": 2,
            "panel": "A",
            "table": "figure2A_calibration.csv",
            "simulated": True,
            "required_label": "SIMULATION",
        },
        {
            "figure": 2,
            "panel": "B",
            "table": "figure2B_comparators.csv",
            "simulated": True,
            "required_label": "SIMULATION",
        },
        {
            "figure": 3,
            "panel": "A",
            "table": "figure3A_operating_region.csv",
            "simulated": True,
            "required_label": "SIMULATION",
        },
        {
            "figure": 3,
            "panel": "B",
            "table": "figure3B_failure_region.csv",
            "simulated": True,
            "required_label": "SIMULATION",
        },
        {
            "figure": 4,
            "panel": "A",
            "table": "figure4A_sensitivity.csv",
            "simulated": True,
            "required_label": "SIMULATION",
        },
        {
            "figure": 4,
            "panel": "B",
            "table": "figure4B_risk_coverage.csv",
            "simulated": True,
            "required_label": "SIMULATION",
        },
    ]
    write_csv_rows(output_dir / "figure_manifest.csv", manifest)

    nodes = [
        {
            "node_id": "entry", "x": 0.08, "y": 0.62,
            "label": "No covered\nsequence variant\ndetected", "kind": "entry",
        },
        {"node_id": "coverage", "x": 0.29, "y": 0.62, "label": "Complete\nmolecule\nevidence?", "kind": "decision"},
        {
            "node_id": "shedding", "x": 0.50, "y": 0.62,
            "label": "Tumor-fraction\nlower bound\nvalid?", "kind": "decision",
        },
        {
            "node_id": "bound", "x": 0.71, "y": 0.62,
            "label": "Plasma-\nrepresented\nclone bound <=\nthreshold?", "kind": "decision",
        },
        {"node_id": "certify", "x": 0.91, "y": 0.76, "label": "CERTIFY", "kind": "certify"},
        {"node_id": "abstain", "x": 0.91, "y": 0.38, "label": "ABSTAIN", "kind": "abstain"},
        {
            "node_id": "false_harm",
            "x": 0.79,
            "y": 0.94,
            "label": "Potential false-certification harms:\nineffective therapy, toxicity, delay",
            "kind": "harm",
        },
        {
            "node_id": "abstain_harm",
            "x": 0.78,
            "y": 0.12,
            "label": "Potential abstention harm:\nsensitive patient delayed or denied",
            "kind": "harm",
        },
    ]
    edges = [
        {"source": "entry", "target": "coverage", "label": "entry condition"},
        {"source": "coverage", "target": "shedding", "label": "yes"},
        {"source": "shedding", "target": "bound", "label": "yes"},
        {"source": "bound", "target": "certify", "label": "yes"},
        {"source": "coverage", "target": "abstain", "label": "no"},
        {"source": "shedding", "target": "abstain", "label": "no"},
        {"source": "bound", "target": "abstain", "label": "no"},
    ]
    write_csv_rows(output_dir / "figure1A_decision_nodes.csv", nodes)
    write_csv_rows(output_dir / "figure1A_decision_edges.csv", edges)

    tau = 0.22
    figure1b = []
    for locus, n, allele, efficiency in (
        ("SYN_KRAS_G12", 1000, 0.50, 0.85),
        ("SYN_BRAF_V600", 1200, 0.50, 0.90),
        ("SYN_EGFR_ECD", 1500, 0.45, 0.80),
    ):
        p_upper = upper_confidence_bound_zero(n, 1.0 - locus_alpha)
        clone_upper = min(1.0, p_upper / (tau * allele * efficiency))
        figure1b.append({
            "locus": locus, "effective_molecules": n, "mutant_molecules": 0,
            "tumor_fraction_lower_bound": tau, "allelic_factor_lower_bound": allele,
            "detection_efficiency_lower_bound": efficiency, "locus_alpha": locus_alpha,
            "clone_fraction_upper_bound": clone_upper,
            "illustrative_locked_clone_fraction_threshold": cfg.illustrative_clone_fraction_threshold,
            "threshold_validation_status": "illustrative_not_clinically_validated",
            "passes": clone_upper <= cfg.illustrative_clone_fraction_threshold,
            "synthetic_data": True,
        })
    write_csv_rows(output_dir / "figure1B_certificate.csv", figure1b)

    figure2a = []
    replicates = 20000
    rng = random.Random(seed + 201)
    for family_alpha in (0.01, 0.025, 0.05, 0.10):
        tumor_fraction_alpha = family_alpha * cfg.tumor_fraction_alpha_share
        locus_family_alpha = family_alpha - tumor_fraction_alpha
        per_locus_alpha = locus_family_alpha / k
        q = 0.01
        n = minimum_effective_molecules(1.0, q, 1.0, 1.0, per_locus_alpha)
        p_false = nondetection_probability(n, q)
        false_count = sum(rng.random() < p_false for _ in range(replicates))
        lower, upper = _wilson(false_count, replicates)
        figure2a.append({
            "nominal_total_family_wise_alpha": family_alpha,
            "allocated_tumor_fraction_alpha": tumor_fraction_alpha,
            "allocated_locus_family_alpha": locus_family_alpha,
            "allocated_per_locus_alpha": per_locus_alpha,
            "empirical_false_certification_rate": false_count / replicates,
            "ci_lower": lower, "ci_upper": upper, "replicates": replicates,
            "essential_loci": k,
            "boundary_challenge_effective_molecules": n, "seed": seed + 201,
            "simulation_definition": (
                "one hidden boundary clone at one essential locus; empirical rate is calibrated "
                "against that locus's allocated alpha, while total familywise alpha also includes "
                "the tumor-fraction allocation"
            ),
        })
    write_csv_rows(output_dir / "figure2A_calibration.csv", figure2a)

    population = _population(12000, seed + 202)
    figure2b = []
    for method in ("INR-Gate locked", "Naive negative=absent", "Fixed molecule depth", "Total read depth"):
        unconditional_rate, conditional_risk, coverage, false_count, covered = _method_performance(
            population, method, cfg.alpha, cfg.illustrative_clone_fraction_threshold, k, seed + 203,
            tumor_fraction_alpha_share=cfg.tumor_fraction_alpha_share,
        )
        figure2b.append({
            "method": method,
            "conditional_false_certification_risk_among_eligible": conditional_risk,
            "unconditional_false_certification_event_rate": unconditional_rate,
            "decision_coverage_in_true_negative_state": coverage,
            "false_certifications": false_count, "covered_negatives": covered,
            "replicates_per_state": len(population), "seed": seed + 203,
            "risk_denominator_definition": (
                "boundary-positive simulations passing the method's analytic eligibility gate"
            ),
            "event_rate_denominator_definition": "all boundary-positive simulations",
            "coverage_denominator_definition": "all true-negative simulations",
        })
    write_csv_rows(output_dir / "figure2B_comparators.csv", figure2b)

    figure3a = []
    tau_values = (0.01, 0.02, 0.04, 0.08, 0.12, 0.18, 0.20, 0.25, 0.35)
    clone_values = (0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.20, 0.30)
    for tau_lower in tau_values:
        for clone_fraction in clone_values:
            figure3a.append({
                "tumor_fraction_lower_bound": tau_lower,
                "illustrative_clone_fraction_threshold": clone_fraction,
                "minimum_effective_molecules": minimum_effective_molecules(
                    tau_lower, clone_fraction, 0.50, 0.90, locus_alpha
                ),
                "allelic_factor_lower_bound": 0.50,
                "detection_efficiency_lower_bound": 0.90,
                "locus_alpha": locus_alpha,
            })
    write_csv_rows(output_dir / "figure3A_operating_region.csv", figure3a)

    figure3b = []
    n = 1200
    q = 0.20 * 0.50 * 0.90 * cfg.illustrative_clone_fraction_threshold
    for dropout_index in range(11):
        dropout = dropout_index * 0.02
        for rho_index in range(9):
            rho = rho_index * 0.005
            p0 = nondetection_probability(
                n, q, model="beta_binomial" if rho > 0 else "binomial", rho=rho
            )
            false_rate = dropout + (1.0 - dropout) * p0
            figure3b.append({
                "locus_dropout_probability": dropout,
                "umi_family_dependence_rho": rho,
                "false_certification_probability_if_ignored": false_rate,
                "prespecified_boundary": round(cfg.alpha, 12),
                "effective_molecules_assumed": n,
                "simulation_definition": "dropout or zero detection under beta-binomial dependence",
            })
    write_csv_rows(output_dir / "figure3B_failure_region.csv", figure3b)

    baseline = minimum_effective_molecules(
        0.20,
        cfg.illustrative_clone_fraction_threshold,
        0.50,
        0.90,
        locus_alpha,
    )
    scenarios = [
        (
            "Tumor-fraction lower bound",
            [0.10, 0.20, 0.30],
            lambda x: minimum_effective_molecules(
                x,
                cfg.illustrative_clone_fraction_threshold,
                0.50,
                0.90,
                locus_alpha,
            ),
            "Global plasma shedding; does not cover a non-shedding lesion",
        ),
        (
            "Allele/copy-number factor",
            [0.25, 0.50, 0.75],
            lambda x: minimum_effective_molecules(
                0.20,
                cfg.illustrative_clone_fraction_threshold,
                x,
                0.90,
                locus_alpha,
            ),
            "Unsupported mapping forces abstention",
        ),
        (
            "Locus sensitivity",
            [0.65, 0.90, 0.98],
            lambda x: minimum_effective_molecules(
                0.20,
                cfg.illustrative_clone_fraction_threshold,
                0.50,
                x,
                locus_alpha,
            ),
            "Assay-validated lower bound",
        ),
        (
            "Panel multiplicity",
            [1, 3, 10],
            lambda x: minimum_effective_molecules(
                0.20,
                cfg.illustrative_clone_fraction_threshold,
                0.50,
                0.90,
                cfg.locus_family_alpha / x,
            ),
            "Bonferroni allocation",
        ),
        (
            "Sequencing-error filter retention",
            [0.60, 0.85, 1.00],
            lambda x: minimum_effective_molecules(
                0.20,
                cfg.illustrative_clone_fraction_threshold,
                0.50,
                0.90 * x,
                locus_alpha,
            ),
            "Sequencing error acts through validated effective molecules",
        ),
        (
            "Relative resistant-compartment representation",
            [0.25, 0.60, 1.00],
            lambda x: minimum_effective_molecules(
                0.20 * x,
                cfg.illustrative_clone_fraction_threshold,
                0.50,
                0.90,
                locus_alpha,
            ),
            "Relative-representation stress test; not a direct lesion shedding-rate estimate",
        ),
    ]
    figure4a = []
    for factor, values, function, note in scenarios:
        depths = [function(value) for value in values]
        figure4a.append({
            "factor": factor, "low_setting": values[0], "reference_setting": values[1], "high_setting": values[2],
            "minimum_depth_at_low": depths[0],
            "minimum_depth_at_reference": depths[1],
            "minimum_depth_at_high": depths[2],
            "minimum_depth_interval_low": min(depths), "minimum_depth_interval_high": max(depths),
            "reference_depth_ratio": depths[1] / baseline, "note": note,
        })
    write_csv_rows(output_dir / "figure4A_sensitivity.csv", figure4a)

    figure4b = []
    methods = (
        "INR-Gate locked", "Shuffled tumor fraction", "Randomized coverage", "Total read depth",
        "No tumor-fraction qualification", "Misspecified dependence",
    )
    population4 = _population(10000, seed + 401)
    for method in methods:
        for family_alpha in (0.005, 0.01, 0.025, 0.05, 0.10):
            unconditional_rate, conditional_risk, coverage, false_count, covered = _method_performance(
                population4, method, family_alpha, cfg.illustrative_clone_fraction_threshold, k,
                seed + 402 + int(family_alpha * 10000), dependence_rho=0.02,
                tumor_fraction_alpha_share=cfg.tumor_fraction_alpha_share,
            )
            figure4b.append({
                "method": method, "family_wise_alpha_setting": family_alpha,
                "conditional_false_certification_risk_among_eligible": conditional_risk,
                "unconditional_false_certification_event_rate": unconditional_rate,
                "decision_coverage_in_true_negative_state": coverage,
                "false_certifications": false_count, "covered_negatives": covered,
                "replicates_per_state": len(population4), "seed": seed + 402 + int(family_alpha * 10000),
                "safety_boundary": round(cfg.alpha, 12),
                "risk_denominator_definition": (
                    "boundary-positive simulations passing the method's analytic eligibility gate"
                ),
                "event_rate_denominator_definition": "all boundary-positive simulations",
                "coverage_denominator_definition": "all true-negative simulations",
            })
    write_csv_rows(output_dir / "figure4B_risk_coverage.csv", figure4b)

    metadata = {
        "synthetic_data": True,
        "simulation_seed": seed,
        "figure_count": 4,
        "panel_count": 8,
        "simulated_panel_count": 7,
        "palette": {
            "navy": NAVY,
            "copper": COPPER,
            "charcoal": CHARCOAL,
            "mid_gray": MID_GRAY,
            "light_gray": LIGHT_GRAY,
        },
        "clone_fraction_definition": (
            "fraction represented among tumor-derived plasma molecules; "
            "not whole-body resistant-cell fraction"
        ),
        "unresolved_biological_limit": (
            "a global ctDNA tumor-fraction bound cannot exclude a non-shedding resistant lesion"
        ),
        "certificate_scope": {
            "supported_variant_classes": sorted(SUPPORTED_VARIANT_CLASSES),
            "supported_observation_type": SUPPORTED_OBSERVATION_TYPE,
            "required_anchor_origin": QUALIFIED_ANCHOR_ORIGIN,
            "required_anchor_clonality_copy_number_supported": True,
            "required_supplied_tumor_fraction_origin": QUALIFIED_TUMOR_FRACTION_ORIGIN,
            "unsupported_variant_classes": ["cnv", "amplification", "fusion", "structural_variant"],
        },
        "illustrative_parameters_not_clinically_validated": {
            "illustrative_clone_fraction_threshold": cfg.illustrative_clone_fraction_threshold,
            "tumor_fraction_alpha_share": cfg.tumor_fraction_alpha_share,
            "locus_family_alpha_share": 1.0 - cfg.tumor_fraction_alpha_share,
        },
        "risk_definition": (
            "conditional false-certification risk is false certifications divided by analytically "
            "eligible boundary-positive simulations; unconditional event rate uses all "
            "boundary-positive simulations; coverage uses all true-negative simulations"
        ),
        "patient_level_data_included": False,
        "figure_source_tables": {
            "figure_1": ["figure1A_decision_nodes.csv", "figure1A_decision_edges.csv", "figure1B_certificate.csv"],
            "figure_2": ["figure2A_calibration.csv", "figure2B_comparators.csv"],
            "figure_3": ["figure3A_operating_region.csv", "figure3B_failure_region.csv"],
            "figure_4": ["figure4A_sensitivity.csv", "figure4B_risk_coverage.csv"],
        },
    }
    write_json(output_dir / "figure_metadata.json", metadata)
    hostile_methods = [method for method in methods if method != "INR-Gate locked"]
    results = {
        "synthetic_data": True,
        "clinical_use": "PROHIBITED_RESEARCH_ONLY",
        "simulation_seed": seed,
        "claim_boundary": {
            "clone_fraction_definition": metadata["clone_fraction_definition"],
            "non_shedding_lesion_limitation": metadata["unresolved_biological_limit"],
            "illustrative_not_clinically_validated": metadata["illustrative_parameters_not_clinically_validated"],
            "certificate_scope": metadata["certificate_scope"],
        },
        "calibration": figure2a,
        "comparators": figure2b,
        "operating_region": {
            "minimum_effective_molecules_min": min(row["minimum_effective_molecules"] for row in figure3a),
            "minimum_effective_molecules_max": max(row["minimum_effective_molecules"] for row in figure3a),
            "grid_cells": len(figure3a),
        },
        "failure_region": {
            "grid_cells": len(figure3b),
            "cells_above_safety_boundary": sum(
                row["false_certification_probability_if_ignored"] > row["prespecified_boundary"]
                for row in figure3b
            ),
            "risk_definition": (
                "conditional probability of false certification for an otherwise eligible "
                "boundary-positive locus if dropout/dependence is ignored"
            ),
        },
        "sensitivity": figure4a,
        "hostile_controls": {
            "risk_definition": metadata["risk_definition"],
            "methods_designed_to_fail": hostile_methods,
            "methods_crossing_safety_boundary_at_one_or_more_settings": [
                method for method in hostile_methods
                if any(
                    row["method"] == method
                    and row["conditional_false_certification_risk_among_eligible"] > row["safety_boundary"]
                    for row in figure4b
                )
            ],
            "rows": figure4b,
        },
        "unavailable_results_without_verified_patient_level_inputs": [
            "CHRONOS certificate count or coverage",
            "real-patient response or progression-free-survival association",
            "real assay calibration",
            "clinical decision-curve net benefit",
            "external or prospective validation",
        ],
    }
    write_json(output_dir / "manuscript_results.json", results)
    return metadata
