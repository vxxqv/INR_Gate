"""Command-line interface for reproducible INR-Gate analyses."""

from __future__ import annotations

import argparse
import sys
from datetime import datetime, timezone
from pathlib import Path

from . import __version__
from .calibration import assess_spikeins
from .certificate import (
    LOCUS_COLUMNS,
    MANIFEST_COLUMNS,
    PATIENT_COLUMNS,
    QUALIFIED_ANCHOR_ORIGIN,
    QUALIFIED_TUMOR_FRACTION_ORIGIN,
    SHEDDING_COLUMNS,
    SUPPORTED_OBSERVATION_TYPE,
    SUPPORTED_VARIANT_CLASSES,
    certify_patients,
)
from .config import RunConfig, load_config
from .controls import outcome_permutation_test, shuffle_patient_pairing
from .decision_curve import decision_curve
from .evaluation import evaluate_binary_response
from .figure_data import generate_figure_tables
from .io import file_sha256, read_csv_rows, write_csv_rows, write_json
from .synthetic import generate_synthetic_dataset


def _load_certificate_inputs(
    args: argparse.Namespace,
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    patients = read_csv_rows(args.patients, PATIENT_COLUMNS)
    loci = read_csv_rows(args.loci, LOCUS_COLUMNS)
    shedding = read_csv_rows(args.shedding, SHEDDING_COLUMNS)
    manifest = read_csv_rows(args.manifest, MANIFEST_COLUMNS)
    return patients, loci, shedding, manifest


def _metadata(config: RunConfig, input_paths: dict[str, str]) -> dict:
    return {
        "analysis_id": config.project.analysis_id,
        "synthetic_data": config.project.synthetic_data,
        "reference_build": config.project.reference_build,
        "software_version": __version__,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "input_sha256": {name: file_sha256(path) for name, path in input_paths.items()},
        "clinical_use": "PROHIBITED_RESEARCH_ONLY",
        "certificate_scope": {
            "supported_variant_classes": sorted(SUPPORTED_VARIANT_CLASSES),
            "supported_observation_type": SUPPORTED_OBSERVATION_TYPE,
            "required_anchor_origin": QUALIFIED_ANCHOR_ORIGIN,
            "required_anchor_clonality_copy_number_supported": True,
            "required_supplied_tumor_fraction_origin": QUALIFIED_TUMOR_FRACTION_ORIGIN,
        },
    }


def command_certify(args: argparse.Namespace) -> None:
    """Create patient-level certificates and locus-level audit tables."""
    config = load_config(args.config)
    patients, loci, shedding, manifest = _load_certificate_inputs(args)
    results, locus_details = certify_patients(patients, loci, shedding, manifest, config)
    out = Path(args.output_dir)
    write_csv_rows(out / "certificates.csv", results)
    write_csv_rows(out / "locus_audit.csv", locus_details)
    write_json(out / "run_metadata.json", _metadata(config, {
        "config": args.config, "patients": args.patients, "loci": args.loci,
        "shedding": args.shedding, "manifest": args.manifest,
    }))


def command_evaluate(args: argparse.Namespace) -> None:
    """Link frozen certificates to binary outcomes for descriptive analysis."""
    config = load_config(args.config)
    certificates = read_csv_rows(args.certificates, {"patient_id", "certified"})
    outcomes = read_csv_rows(args.outcomes, {"patient_id", config.analysis.outcome_column})
    result = evaluate_binary_response(
        certificates,
        outcomes,
        config.analysis.outcome_column,
        config.certificate.simultaneous_confidence_level,
    )
    result["synthetic_data"] = config.project.synthetic_data
    write_json(args.output, result)


def command_calibrate(args: argparse.Namespace) -> None:
    """Assess spike-in or down-sampling calibration."""
    config = load_config(args.config)
    rows = read_csv_rows(args.spikeins)
    summary, details, bins = assess_spikeins(rows, config)
    out = Path(args.output_dir)
    write_json(out / "calibration_summary.json", summary)
    write_csv_rows(out / "calibration_replicates.csv", details)
    write_csv_rows(out / "calibration_bins.csv", bins)


def command_decision_curve(args: argparse.Namespace) -> None:
    """Calculate descriptive decision-curve net benefit."""
    config = load_config(args.config)
    rows = read_csv_rows(args.scores, {"patient_id", "observed_outcome", "predicted_probability"})
    output = decision_curve(rows, config.analysis.decision_thresholds)
    for row in output:
        row["synthetic_data"] = config.project.synthetic_data
    write_csv_rows(args.output, output)


def command_controls(args: argparse.Namespace) -> None:
    """Run the seeded outcome-label permutation control."""
    config = load_config(args.config)
    certificates = read_csv_rows(args.certificates, {"patient_id", "certified"})
    outcomes = read_csv_rows(args.outcomes, {"patient_id", config.analysis.outcome_column})
    result = outcome_permutation_test(
        certificates, outcomes, outcome_column=config.analysis.outcome_column,
        iterations=config.analysis.permutation_iterations, seed=config.analysis.random_seed,
    )
    result["synthetic_data"] = config.project.synthetic_data
    write_json(args.output, result)


def command_synthetic_demo(args: argparse.Namespace) -> None:
    """Generate and analyze the deterministic synthetic demonstration."""
    config = load_config(args.config)
    if not config.project.synthetic_data:
        raise ValueError("synthetic-demo requires project.synthetic_data=true")
    out = Path(args.output_dir)
    input_dir = out / "inputs"
    analysis_dir = out / "analysis"
    paths = generate_synthetic_dataset(input_dir, config.analysis.random_seed)
    patients = read_csv_rows(paths["patients"], PATIENT_COLUMNS)
    loci = read_csv_rows(paths["loci"], LOCUS_COLUMNS)
    shedding = read_csv_rows(paths["shedding"], SHEDDING_COLUMNS)
    manifest = read_csv_rows(paths["manifest"], MANIFEST_COLUMNS)
    certificates, locus_details = certify_patients(patients, loci, shedding, manifest, config)
    write_csv_rows(analysis_dir / "SYNTHETIC_certificates.csv", certificates)
    write_csv_rows(analysis_dir / "SYNTHETIC_locus_audit.csv", locus_details)
    outcomes = read_csv_rows(paths["outcomes"], {"patient_id", config.analysis.outcome_column})
    evaluation = evaluate_binary_response(
        certificates,
        outcomes,
        config.analysis.outcome_column,
        config.certificate.simultaneous_confidence_level,
    )
    evaluation["synthetic_data"] = True
    write_json(analysis_dir / "SYNTHETIC_response_association.json", evaluation)
    spikeins = read_csv_rows(paths["spikeins"])
    calibration, calibration_details, calibration_bins = assess_spikeins(spikeins, config)
    write_json(analysis_dir / "SYNTHETIC_calibration_summary.json", calibration)
    write_csv_rows(analysis_dir / "SYNTHETIC_calibration_replicates.csv", calibration_details)
    write_csv_rows(analysis_dir / "SYNTHETIC_calibration_bins.csv", calibration_bins)
    scores = read_csv_rows(paths["scores"], {"patient_id", "observed_outcome", "predicted_probability"})
    dca = decision_curve(scores, config.analysis.decision_thresholds)
    for row in dca:
        row["synthetic_data"] = True
    write_csv_rows(analysis_dir / "SYNTHETIC_decision_curve.csv", dca)
    permutation = outcome_permutation_test(
        certificates, outcomes, outcome_column=config.analysis.outcome_column,
        iterations=config.analysis.permutation_iterations, seed=config.analysis.random_seed,
    )
    permutation["synthetic_data"] = True
    write_json(analysis_dir / "SYNTHETIC_outcome_permutation.json", permutation)

    patient_to_sample = {str(r["patient_id"]): str(r["sample_id"]) for r in patients}
    shuffled_shedding = shuffle_patient_pairing(shedding, patient_to_sample, seed=config.analysis.random_seed + 1)
    shuffled_certificates, _ = certify_patients(patients, loci, shuffled_shedding, manifest, config)
    shuffled_evaluation = evaluate_binary_response(
        shuffled_certificates,
        outcomes,
        config.analysis.outcome_column,
        config.certificate.simultaneous_confidence_level,
    )
    shuffled_evaluation["synthetic_data"] = True
    shuffled_evaluation["negative_control"] = "patient_pairing_shuffle"
    write_json(analysis_dir / "SYNTHETIC_pairing_shuffle.json", shuffled_evaluation)
    write_json(analysis_dir / "SYNTHETIC_run_metadata.json", _metadata(config, {
        "config": args.config, **{name: str(path) for name, path in paths.items()}
    }))
    print(f"Synthetic demonstration completed: {out}")


def command_figures(args: argparse.Namespace) -> None:
    """Generate locked simulation tables and four Matplotlib composites."""
    config = load_config(args.config)
    if not config.project.synthetic_data:
        raise ValueError("figures requires project.synthetic_data=true because every numeric panel is simulated")
    out = Path(args.output_dir)
    table_dir = out / "tables"
    figure_dir = out / "figures"
    generate_figure_tables(config, table_dir)
    from .figures_matplotlib import render_matplotlib_figures
    rendered = render_matplotlib_figures(table_dir, figure_dir)
    print(f"Generated {len(rendered)} locked figure files and their CSV source tables: {out}")


def build_parser() -> argparse.ArgumentParser:
    """Build the stable public command-line interface."""
    parser = argparse.ArgumentParser(description="Research-only INR-Gate certificate analysis")
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)

    certify = sub.add_parser("certify", help="Create certificate and locus audit tables")
    certify.add_argument("--config", required=True)
    certify.add_argument("--patients", required=True)
    certify.add_argument("--loci", required=True)
    certify.add_argument("--shedding", required=True)
    certify.add_argument("--manifest", required=True)
    certify.add_argument("--output-dir", required=True)
    certify.set_defaults(func=command_certify)

    evaluate = sub.add_parser("evaluate", help="Link frozen certificates to binary outcomes")
    evaluate.add_argument("--config", required=True)
    evaluate.add_argument("--certificates", required=True)
    evaluate.add_argument("--outcomes", required=True)
    evaluate.add_argument("--output", required=True)
    evaluate.set_defaults(func=command_evaluate)

    calibrate = sub.add_parser("calibrate", help="Assess spike-in/down-sampling calibration")
    calibrate.add_argument("--config", required=True)
    calibrate.add_argument("--spikeins", required=True)
    calibrate.add_argument("--output-dir", required=True)
    calibrate.set_defaults(func=command_calibrate)

    dca = sub.add_parser("decision-curve", help="Calculate descriptive binary-outcome net benefit")
    dca.add_argument("--config", required=True)
    dca.add_argument("--scores", required=True)
    dca.add_argument("--output", required=True)
    dca.set_defaults(func=command_decision_curve)

    controls = sub.add_parser("controls", help="Run outcome-label permutation control")
    controls.add_argument("--config", required=True)
    controls.add_argument("--certificates", required=True)
    controls.add_argument("--outcomes", required=True)
    controls.add_argument("--output", required=True)
    controls.set_defaults(func=command_controls)

    demo = sub.add_parser("synthetic-demo", help="Generate and analyze clearly labeled synthetic data")
    demo.add_argument("--config", required=True)
    demo.add_argument("--output-dir", required=True)
    demo.set_defaults(func=command_synthetic_demo)

    figures = sub.add_parser("figures", help="Create four locked two-panel simulation figures and source CSVs")
    figures.add_argument("--config", required=True)
    figures.add_argument("--output-dir", required=True)
    figures.set_defaults(func=command_figures)
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run the CLI and convert fail-closed exceptions to a nonzero exit code."""
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        args.func(args)
    except Exception as exc:  # CLI boundary: preserve fail-closed behavior with a concise error.
        print(f"INR-GATE ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
