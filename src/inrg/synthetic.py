"""Deterministic generation of clearly labeled synthetic demonstration data."""

from __future__ import annotations

import random
from pathlib import Path

from .io import write_csv_rows


def generate_synthetic_dataset(output_dir: str | Path, seed: int = 20260721) -> dict[str, Path]:
    """Generate deterministic demonstration data with no real patient records."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    manifest = [
        {
            "locus_id": "SYN_KRAS_G12", "gene": "KRAS", "essential": True,
            "role": "resistance", "variant_class": "snv",
        },
        {
            "locus_id": "SYN_BRAF_V600", "gene": "BRAF", "essential": True,
            "role": "resistance", "variant_class": "snv",
        },
        {
            "locus_id": "SYN_EGFR_ECD", "gene": "EGFR", "essential": True,
            "role": "resistance", "variant_class": "snv",
        },
        {
            "locus_id": "SYN_CONTROL_01", "gene": "CONTROL", "essential": False,
            "role": "negative_control", "variant_class": "not_applicable",
        },
    ]
    patients: list[dict] = []
    loci: list[dict] = []
    shedding: list[dict] = []
    outcomes: list[dict] = []
    scores: list[dict] = []
    for index in range(1, 49):
        patient = f"SYN_P{index:03d}"
        sample = f"SYN_BASELINE_{index:03d}"
        high_depth = index % 3 != 0
        shedding_detected = index % 4 != 0
        assay_qc = index != 47
        resistance_negative = index != 45
        subthreshold_patient = index == 43
        expected_certified = (
            high_depth and shedding_detected and assay_qc and resistance_negative
            and index != 46 and not subthreshold_patient
        )
        patients.append({
            "patient_id": patient, "sample_id": sample, "baseline_flag": True,
            "plasma_resistance_negative": resistance_negative, "assay_qc_pass": assay_qc,
            "tumor_fraction_lower_bound": "", "tumor_fraction_bound_alpha": "",
            "tumor_fraction_provenance": "",
            "tumor_fraction_origin": "",
            "synthetic_label": "SYNTHETIC_DATA_ONLY",
        })
        depth = 1200 if high_depth else 180
        for target in manifest:
            if target["role"] == "resistance" and index == 46 and target["locus_id"] == "SYN_EGFR_ECD":
                continue
            mutant = 3 if (not resistance_negative and target["locus_id"] == "SYN_KRAS_G12") else 0
            loci.append({
                "patient_id": patient, "sample_id": sample, "locus_id": target["locus_id"],
                "unique_duplex_molecules": depth if target["role"] == "resistance" else 500,
                "mutant_duplex_molecules": mutant,
                "detection_efficiency_lower_bound": 0.90,
                "allelic_factor_lower_bound": 0.50,
                "allelic_mapping_supported": True,
                "locus_qc_pass": True,
                "subthreshold_evidence_present": bool(
                    subthreshold_patient and target["locus_id"] == "SYN_KRAS_G12"
                ),
                "synthetic_label": "SYNTHETIC_DATA_ONLY",
            })
        shedding.append({
            "patient_id": patient, "sample_id": sample, "marker_id": f"SYN_TISSUE_MARKER_{index:03d}",
            "unique_duplex_molecules": 500,
            "mutant_duplex_molecules": 70 if shedding_detected else 0,
            "marker_qc_pass": True, "tissue_marker_confidence": "high",
            "anchor_allelic_factor_upper_bound": 0.50,
            "anchor_detection_efficiency_upper_bound": 0.95,
            "anchor_variant_class": "snv",
            "anchor_origin": "tumor_somatic",
            "anchor_origin_provenance": "SYNTHETIC_TUMOR_INFORMED_ONLY",
            "anchor_clonality_copy_number_supported": True,
            "synthetic_label": "SYNTHETIC_DATA_ONLY",
        })
        response_probability = 0.55 if expected_certified else 0.25
        outcome = int(rng.random() < response_probability)
        outcomes.append({
            "patient_id": patient, "objective_response": outcome,
            "synthetic_label": "SYNTHETIC_DATA_ONLY",
        })
        scores.append({
            "patient_id": patient, "observed_outcome": outcome,
            "predicted_probability": 0.60 if expected_certified else 0.25,
            "synthetic_label": "SYNTHETIC_DATA_ONLY",
        })

    spikeins: list[dict] = []
    fractions = (0.02, 0.05, 0.10, 0.20)
    depths = (100, 300, 800)
    for index in range(1, 241):
        fraction = fractions[(index - 1) % len(fractions)]
        depth = depths[(index - 1) % len(depths)]
        tumor_fraction = 0.20
        allelic_factor = 0.50
        efficiency = 0.90
        detected_probability = fraction * tumor_fraction * allelic_factor * efficiency
        detected = sum(rng.random() < detected_probability for _ in range(depth))
        spikeins.append({
            "replicate_id": f"SYN_SPIKE_{index:04d}",
            "unique_duplex_molecules": depth,
            "true_clone_fraction": fraction,
            "tumor_fraction": tumor_fraction,
            "allelic_factor": allelic_factor,
            "observed_mutant_molecules": detected,
            "detection_efficiency": efficiency,
            "essential_locus_count": 3,
            "synthetic_label": "SYNTHETIC_DATA_ONLY",
        })

    paths = {
        "patients": output_dir / "SYNTHETIC_patients.csv",
        "manifest": output_dir / "SYNTHETIC_target_manifest.csv",
        "loci": output_dir / "SYNTHETIC_locus_counts.csv",
        "shedding": output_dir / "SYNTHETIC_shedding_markers.csv",
        "outcomes": output_dir / "SYNTHETIC_outcomes.csv",
        "scores": output_dir / "SYNTHETIC_decision_scores.csv",
        "spikeins": output_dir / "SYNTHETIC_spikeins.csv",
    }
    write_csv_rows(paths["patients"], patients)
    write_csv_rows(paths["manifest"], manifest)
    write_csv_rows(paths["loci"], loci)
    write_csv_rows(paths["shedding"], shedding)
    write_csv_rows(paths["outcomes"], outcomes)
    write_csv_rows(paths["scores"], scores)
    write_csv_rows(paths["spikeins"], spikeins)
    (output_dir / "SYNTHETIC_DATA_ONLY.txt").write_text(
        "All records in this directory are deterministic synthetic examples.\n"
        "They are not CHRONOS patients and cannot support a clinical result.\n",
        encoding="utf-8",
    )
    return paths
