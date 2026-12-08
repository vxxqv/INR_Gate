"""Fail-closed construction of patient-level informative-negative certificates."""

from __future__ import annotations

from collections import defaultdict

from .bounds import (
    nondetection_probability,
    one_sided_binomial_lower_bound,
    upper_confidence_bound_zero,
)
from .config import RunConfig
from .io import DataContractError, parse_bool, parse_float, parse_int


PATIENT_COLUMNS = {
    "patient_id", "sample_id", "baseline_flag", "plasma_resistance_negative", "assay_qc_pass",
    "tumor_fraction_lower_bound", "tumor_fraction_bound_alpha", "tumor_fraction_provenance",
    "tumor_fraction_origin",
}
MANIFEST_COLUMNS = {"locus_id", "gene", "essential", "role", "variant_class"}
LOCUS_COLUMNS = {
    "patient_id", "sample_id", "locus_id", "unique_duplex_molecules",
    "mutant_duplex_molecules", "detection_efficiency_lower_bound",
    "allelic_factor_lower_bound", "allelic_mapping_supported", "locus_qc_pass",
    "subthreshold_evidence_present",
}
SHEDDING_COLUMNS = {
    "patient_id", "sample_id", "marker_id", "unique_duplex_molecules",
    "mutant_duplex_molecules", "marker_qc_pass", "tissue_marker_confidence",
    "anchor_allelic_factor_upper_bound", "anchor_detection_efficiency_upper_bound",
    "anchor_variant_class", "anchor_origin", "anchor_origin_provenance",
    "anchor_clonality_copy_number_supported",
}

SUPPORTED_VARIANT_CLASSES = frozenset({"snv", "indel"})
QUALIFIED_ANCHOR_ORIGIN = "tumor_somatic"
QUALIFIED_TUMOR_FRACTION_ORIGIN = "tumor_somatic_qualified"
SUPPORTED_OBSERVATION_TYPE = "mutant_duplex_molecule_count"


def _require_columns(rows: list[dict], required: set[str], label: str) -> None:
    fields = set(rows[0]) if rows else set()
    missing = sorted(required - fields)
    if missing:
        raise DataContractError(f"{label} missing columns: {', '.join(missing)}")


def _optional_float(value: object, field: str) -> float | None:
    if value is None or str(value).strip() == "":
        return None
    return parse_float(value, field)


def _derive_tumor_fraction_lower_bound(
    patient_id: str,
    sample_id: str,
    marker_rows: list[dict],
    config: RunConfig,
) -> tuple[float | None, float | None, str, str, int, list[str]]:
    """Derive a shedding lower bound from the complete prespecified anchor set."""
    cfg = config.certificate
    reasons: list[str] = []
    eligible: list[dict] = []
    anchor_ids: set[str] = set()
    for row in marker_rows:
        marker_id = str(row["marker_id"]).strip()
        if str(row["sample_id"]).strip() != sample_id:
            reasons.append(f"{marker_id}:sample_mismatch")
            continue
        if not marker_id or marker_id in anchor_ids:
            reasons.append("missing_or_duplicate_prespecified_anchor_id")
            return None, None, "unavailable", "unavailable", 0, reasons
        anchor_ids.add(marker_id)
        marker_qc = parse_bool(row["marker_qc_pass"], f"{patient_id}.{marker_id}.marker_qc_pass")
        confidence = str(row["tissue_marker_confidence"]).strip().lower()
        variant_class = str(row["anchor_variant_class"]).strip().lower()
        anchor_origin = str(row["anchor_origin"]).strip().lower()
        anchor_origin_provenance = str(row["anchor_origin_provenance"]).strip()
        clonality_copy_number_supported = parse_bool(
            row["anchor_clonality_copy_number_supported"],
            f"{patient_id}.{marker_id}.anchor_clonality_copy_number_supported",
        )
        n = parse_int(
            row["unique_duplex_molecules"],
            f"{patient_id}.{marker_id}.unique_duplex_molecules",
        )
        mutants = parse_int(
            row["mutant_duplex_molecules"],
            f"{patient_id}.{marker_id}.mutant_duplex_molecules",
        )
        if mutants > n:
            raise DataContractError(f"{patient_id}: anchor mutants exceed molecules")
        if variant_class not in SUPPORTED_VARIANT_CLASSES:
            reasons.append(f"{marker_id}:unsupported_anchor_variant_class")
            continue
        if anchor_origin != QUALIFIED_ANCHOR_ORIGIN:
            reasons.append(f"{marker_id}:anchor_not_tumor_somatic")
            continue
        if not anchor_origin_provenance:
            reasons.append(f"{marker_id}:anchor_origin_provenance_missing")
            continue
        if not clonality_copy_number_supported:
            reasons.append(f"{marker_id}:anchor_clonality_copy_number_not_supported")
            continue
        if (
            marker_qc and confidence == "high" and n >= cfg.min_shedding_unique_molecules
            and mutants >= cfg.min_shedding_mutant_molecules
        ):
            eligible.append(row)
    if len(eligible) < cfg.min_shedding_markers:
        reasons.append("insufficient_tumor_informed_anchor_evidence")
        return None, None, "unavailable", "unavailable", len(eligible), reasons

    # Keep the full same-specimen anchor family in the denominator, even
    # when an anchor is later excluded for QC or low mutant support.
    per_anchor_alpha = cfg.tumor_fraction_alpha / len(anchor_ids)
    lower_bounds: list[float] = []
    for row in eligible:
        marker_id = str(row["marker_id"]).strip()
        n = parse_int(row["unique_duplex_molecules"], f"{patient_id}.{marker_id}.unique_duplex_molecules")
        mutants = parse_int(row["mutant_duplex_molecules"], f"{patient_id}.{marker_id}.mutant_duplex_molecules")
        allele_upper = parse_float(
            row["anchor_allelic_factor_upper_bound"],
            f"{patient_id}.{marker_id}.anchor_allelic_factor_upper_bound", 0.0, 1.0,
        )
        efficiency_upper = parse_float(
            row["anchor_detection_efficiency_upper_bound"],
            f"{patient_id}.{marker_id}.anchor_detection_efficiency_upper_bound", 0.0, 1.0,
        )
        if allele_upper <= 0.0 or efficiency_upper <= 0.0:
            reasons.append(f"{marker_id}:unsupported_anchor_mapping")
            continue
        detected_probability_lower = one_sided_binomial_lower_bound(mutants, n, per_anchor_alpha)
        tau_lower = min(1.0, detected_probability_lower / (allele_upper * efficiency_upper))
        if tau_lower > 0.0:
            lower_bounds.append(tau_lower)
    if not lower_bounds:
        reasons.append("tumor_fraction_lower_bound_not_derivable")
        return None, None, "unavailable", "unavailable", len(eligible), reasons
    return (
        max(lower_bounds),
        cfg.tumor_fraction_alpha,
        "derived_from_qualified_tumor_somatic_snv_indel_anchor_with_bonferroni_control",
        QUALIFIED_TUMOR_FRACTION_ORIGIN,
        len(eligible),
        reasons,
    )


def certify_patients(
    patients: list[dict],
    locus_counts: list[dict],
    shedding_markers: list[dict],
    target_manifest: list[dict],
    config: RunConfig,
) -> tuple[list[dict], list[dict]]:
    """Create simultaneous clone-fraction certificates without consulting outcomes."""
    for rows, columns, label in (
        (patients, PATIENT_COLUMNS, "patients"),
        (locus_counts, LOCUS_COLUMNS, "locus_counts"),
        (shedding_markers, SHEDDING_COLUMNS, "shedding_markers"),
        (target_manifest, MANIFEST_COLUMNS, "target_manifest"),
    ):
        if not rows:
            raise DataContractError(f"{label} is empty")
        _require_columns(rows, columns, label)

    patient_map: dict[str, dict] = {}
    for row in patients:
        patient_id = str(row["patient_id"]).strip()
        sample_id = str(row["sample_id"]).strip()
        if not patient_id or not sample_id:
            raise DataContractError("patient_id and sample_id must be non-empty")
        if patient_id in patient_map:
            raise DataContractError(f"Duplicate patient row: {patient_id}")
        patient_map[patient_id] = row

    manifest_map: dict[str, dict] = {}
    essential_loci: list[str] = []
    for row in target_manifest:
        locus_id = str(row["locus_id"]).strip()
        if not locus_id or locus_id in manifest_map:
            raise DataContractError(f"Blank or duplicate manifest locus: {locus_id!r}")
        role = str(row["role"]).strip().lower()
        variant_class = str(row["variant_class"]).strip().lower()
        if role == "resistance" and variant_class not in SUPPORTED_VARIANT_CLASSES:
            supported = ", ".join(sorted(SUPPORTED_VARIANT_CLASSES))
            raise DataContractError(
                f"manifest.{locus_id}.variant_class must be one of {supported} for resistance targets; "
                f"got {row['variant_class']!r}"
            )
        manifest_map[locus_id] = row
        if role == "resistance" and parse_bool(row["essential"], f"manifest.{locus_id}.essential"):
            essential_loci.append(locus_id)
    if not essential_loci:
        raise DataContractError("Manifest contains no essential resistance loci")

    loci_by_patient: dict[str, list[dict]] = defaultdict(list)
    for row in locus_counts:
        patient_id = str(row["patient_id"]).strip()
        if patient_id not in patient_map:
            raise DataContractError(f"Locus row references unknown patient: {patient_id}")
        loci_by_patient[patient_id].append(row)
    shedding_by_patient: dict[str, list[dict]] = defaultdict(list)
    for row in shedding_markers:
        patient_id = str(row["patient_id"]).strip()
        if patient_id not in patient_map:
            raise DataContractError(f"Shedding row references unknown patient: {patient_id}")
        shedding_by_patient[patient_id].append(row)

    cfg = config.certificate
    locus_alpha = cfg.locus_alpha(len(essential_loci))
    patient_results: list[dict] = []
    locus_results: list[dict] = []
    for patient_id in sorted(patient_map):
        patient = patient_map[patient_id]
        sample_id = str(patient["sample_id"]).strip()
        reasons: list[str] = []
        baseline = parse_bool(patient["baseline_flag"], f"{patient_id}.baseline_flag")
        plasma_negative = parse_bool(patient["plasma_resistance_negative"], f"{patient_id}.plasma_resistance_negative")
        assay_qc = parse_bool(patient["assay_qc_pass"], f"{patient_id}.assay_qc_pass")
        if not baseline:
            reasons.append("not_baseline")
        if not plasma_negative:
            reasons.append("plasma_resistance_not_negative")
        if not assay_qc:
            reasons.append("assay_qc_failed")

        supplied_tau = _optional_float(
            patient.get("tumor_fraction_lower_bound"),
            f"{patient_id}.tumor_fraction_lower_bound",
        )
        supplied_tau_alpha = _optional_float(
            patient.get("tumor_fraction_bound_alpha"),
            f"{patient_id}.tumor_fraction_bound_alpha",
        )
        supplied_provenance = str(patient.get("tumor_fraction_provenance", "")).strip()
        supplied_origin = str(patient.get("tumor_fraction_origin", "")).strip().lower()
        detected_shedding_markers = 0
        if supplied_tau is not None:
            tau_lower = supplied_tau
            tau_alpha = supplied_tau_alpha
            tau_provenance = supplied_provenance
            tau_origin = supplied_origin
            if not 0.0 < tau_lower <= 1.0:
                reasons.append("tumor_fraction_lower_bound_nonpositive")
            if tau_alpha is None or tau_alpha <= 0.0 or tau_alpha > cfg.tumor_fraction_alpha + 1e-15:
                reasons.append("tumor_fraction_bound_alpha_not_supported")
            if not tau_provenance:
                reasons.append("tumor_fraction_provenance_missing")
            if tau_origin != QUALIFIED_TUMOR_FRACTION_ORIGIN:
                reasons.append("supplied_tumor_fraction_origin_not_qualified")
        else:
            (
                tau_lower,
                tau_alpha,
                tau_provenance,
                tau_origin,
                detected_shedding_markers,
                tau_reasons,
            ) = _derive_tumor_fraction_lower_bound(
                patient_id,
                sample_id,
                shedding_by_patient.get(patient_id, []),
                config,
            )
            reasons.extend(tau_reasons)
        tau_valid = bool(
            tau_lower is not None and tau_lower > 0.0 and tau_alpha is not None
            and 0.0 < tau_alpha <= cfg.tumor_fraction_alpha + 1e-15 and tau_provenance
            and tau_origin == QUALIFIED_TUMOR_FRACTION_ORIGIN
        )
        if not tau_valid:
            reasons.append("valid_tumor_fraction_lower_bound_unavailable")

        patient_locus_rows: dict[str, list[dict]] = defaultdict(list)
        for row in loci_by_patient.get(patient_id, []):
            patient_locus_rows[str(row["locus_id"]).strip()].append(row)

        locus_clone_bounds: list[float] = []
        locus_miss_probabilities: list[float] = []
        resistance_detected = False
        patient_locus_details: list[dict] = []
        for locus_id in essential_loci:
            rows = patient_locus_rows.get(locus_id, [])
            if len(rows) != 1:
                reasons.append(f"{locus_id}:{'missing' if not rows else 'duplicate'}")
                detail = {
                    "patient_id": patient_id, "sample_id": sample_id, "locus_id": locus_id,
                    "gene": manifest_map[locus_id].get("gene", ""), "status": "MISSING" if not rows else "DUPLICATE",
                    "variant_class": str(manifest_map[locus_id]["variant_class"]).strip().lower(),
                    "unique_duplex_molecules": None, "mutant_duplex_molecules": None,
                    "tumor_fraction_lower_bound": tau_lower,
                    "allelic_factor_lower_bound": None, "detection_efficiency_lower_bound": None,
                    "subthreshold_evidence_present": None,
                    "locus_alpha": locus_alpha, "detected_probability_upper_bound": None,
                    "clone_fraction_upper_bound": None,
                    "nondetection_probability_at_clone_threshold": None, "passes_bound": False,
                }
                locus_results.append(detail)
                patient_locus_details.append(detail)
                continue
            row = rows[0]
            if str(row["sample_id"]).strip() != sample_id:
                reasons.append(f"{locus_id}:sample_mismatch")
            n = parse_int(row["unique_duplex_molecules"], f"{patient_id}.{locus_id}.unique_duplex_molecules")
            mutants = parse_int(row["mutant_duplex_molecules"], f"{patient_id}.{locus_id}.mutant_duplex_molecules")
            if mutants > n:
                raise DataContractError(f"{patient_id}.{locus_id}: mutant molecules exceed unique molecules")
            mapping_supported = parse_bool(
                row["allelic_mapping_supported"],
                f"{patient_id}.{locus_id}.allelic_mapping_supported",
            )
            allele_lower = _optional_float(
                row.get("allelic_factor_lower_bound"),
                f"{patient_id}.{locus_id}.allelic_factor_lower_bound",
            )
            efficiency_lower = _optional_float(
                row.get("detection_efficiency_lower_bound"),
                f"{patient_id}.{locus_id}.detection_efficiency_lower_bound",
            )
            locus_qc = parse_bool(row["locus_qc_pass"], f"{patient_id}.{locus_id}.locus_qc_pass")
            subthreshold_evidence = parse_bool(
                row["subthreshold_evidence_present"],
                f"{patient_id}.{locus_id}.subthreshold_evidence_present",
            )
            mapping_valid = bool(
                mapping_supported and allele_lower is not None and efficiency_lower is not None
                and 0.0 < allele_lower <= 1.0 and 0.0 < efficiency_lower <= 1.0
            )
            if not mapping_valid:
                reasons.append(f"{locus_id}:unsupported_allelic_or_efficiency_mapping")
            if mutants > 0:
                resistance_detected = True
                reasons.append(f"{locus_id}:mutant_detected")
            if subthreshold_evidence:
                reasons.append(f"{locus_id}:subthreshold_evidence_present")
            if not locus_qc:
                reasons.append(f"{locus_id}:qc_failed")
            if n < cfg.min_unique_molecules:
                reasons.append(f"{locus_id}:insufficient_effective_molecules")

            detected_probability_upper = upper_confidence_bound_zero(
                n, 1.0 - locus_alpha, 1.0, model=cfg.model, rho=cfg.beta_binomial_rho
            ) if mutants == 0 else None
            denominator = (
                tau_lower * allele_lower * efficiency_lower
                if (
                    tau_valid
                    and mapping_valid
                    and tau_lower is not None
                    and allele_lower is not None
                    and efficiency_lower is not None
                )
                else None
            )
            clone_upper = (
                min(1.0, detected_probability_upper / denominator)
                if detected_probability_upper is not None
                and denominator
                and denominator > 0.0
                else None
            )
            detected_probability_at_threshold = (
                min(1.0, denominator * cfg.illustrative_clone_fraction_threshold)
                if denominator is not None else None
            )
            p_miss = (
                nondetection_probability(
                    n,
                    detected_probability_at_threshold,
                    1.0,
                    model=cfg.model,
                    rho=cfg.beta_binomial_rho,
                )
                if detected_probability_at_threshold is not None else None
            )
            passes_bound = bool(
                mutants == 0 and not subthreshold_evidence and locus_qc and mapping_valid and tau_valid
                and n >= cfg.min_unique_molecules and clone_upper is not None
                and clone_upper <= cfg.illustrative_clone_fraction_threshold
            )
            if clone_upper is not None and clone_upper > cfg.illustrative_clone_fraction_threshold:
                reasons.append(f"{locus_id}:clone_bound_above_threshold")
            if clone_upper is not None:
                locus_clone_bounds.append(clone_upper)
            if p_miss is not None:
                locus_miss_probabilities.append(p_miss)
            detail = {
                "patient_id": patient_id, "sample_id": sample_id, "locus_id": locus_id,
                "gene": manifest_map[locus_id].get("gene", ""), "status": "OBSERVED",
                "variant_class": str(manifest_map[locus_id]["variant_class"]).strip().lower(),
                "unique_duplex_molecules": n, "mutant_duplex_molecules": mutants,
                "tumor_fraction_lower_bound": tau_lower,
                "allelic_factor_lower_bound": allele_lower,
                "detection_efficiency_lower_bound": efficiency_lower,
                "subthreshold_evidence_present": subthreshold_evidence,
                "locus_alpha": locus_alpha,
                "detected_probability_upper_bound": detected_probability_upper,
                "clone_fraction_upper_bound": clone_upper,
                "nondetection_probability_at_clone_threshold": p_miss,
                "passes_bound": passes_bound,
            }
            locus_results.append(detail)
            patient_locus_details.append(detail)

        complete_loci = all(len(patient_locus_rows.get(locus_id, [])) == 1 for locus_id in essential_loci)
        all_loci_pass = (
            complete_loci
            and len(patient_locus_details) == len(essential_loci)
            and all(detail["passes_bound"] for detail in patient_locus_details)
        )
        simultaneous_union_error_bound = (
            round((tau_alpha or 0.0) + len(essential_loci) * locus_alpha, 12)
            if tau_alpha is not None else None
        )
        error_budget_valid = bool(
            simultaneous_union_error_bound is not None and simultaneous_union_error_bound <= cfg.alpha + 1e-12
        )
        if not error_budget_valid:
            reasons.append("simultaneous_error_budget_exceeded")
        certified = bool(
            baseline and plasma_negative and assay_qc and not resistance_detected and tau_valid
            and complete_loci and all_loci_pass and error_budget_valid
        )
        if resistance_detected or not plasma_negative:
            classification = "NOT_ELIGIBLE_RESISTANCE_DETECTED"
        elif certified:
            classification = "CERTIFIED_INFORMATIVE_NEGATIVE"
        else:
            classification = "UNCERTIFIED_NEGATIVE"
        patient_results.append({
            "patient_id": patient_id,
            "sample_id": sample_id,
            "synthetic_data": config.project.synthetic_data,
            "classification": classification,
            "certified": certified,
            "tumor_fraction_lower_bound": tau_lower,
            "tumor_fraction_bound_alpha": tau_alpha,
            "tumor_fraction_provenance": tau_provenance,
            "tumor_fraction_origin": tau_origin,
            "detected_shedding_markers": detected_shedding_markers,
            "essential_loci_expected": len(essential_loci),
            "essential_loci_complete": complete_loci,
            "locus_alpha": locus_alpha,
            "simultaneous_union_error_bound": simultaneous_union_error_bound,
            "worst_locus_clone_fraction_upper_bound": (
                max(locus_clone_bounds)
                if len(locus_clone_bounds) == len(essential_loci)
                else None
            ),
            "worst_locus_miss_probability": (
                max(locus_miss_probabilities)
                if len(locus_miss_probabilities) == len(essential_loci)
                else None
            ),
            "illustrative_clone_fraction_threshold": cfg.illustrative_clone_fraction_threshold,
            "clone_fraction_definition": (
                "fraction among tumor-derived plasma molecules; "
                "not whole-body resistant-cell fraction"
            ),
            "simultaneous_confidence_level": cfg.simultaneous_confidence_level,
            "alpha_allocation": cfg.alpha_allocation,
            "tumor_fraction_alpha_share": cfg.tumor_fraction_alpha_share,
            "parameter_validation_status": (
                "ILLUSTRATIVE_NOT_CLINICALLY_VALIDATED"
                if config.project.synthetic_data else "REQUIRES_PROTOCOL_JUSTIFICATION"
            ),
            "non_shedding_lesion_limitation": (
                "A global plasma tumor-fraction bound cannot exclude a resistant lesion that does not shed."
            ),
            "model": cfg.model,
            "reasons": "|".join(sorted(set(reasons))),
        })
    return patient_results, locus_results
