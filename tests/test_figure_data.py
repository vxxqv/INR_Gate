import csv
import json
from pathlib import Path
import tempfile
import unittest

from inrg.config import load_config
from inrg.figure_data import generate_figure_tables
from inrg.figures_svg import render_svg_previews


ROOT = Path(__file__).resolve().parents[1]


def rows(path):
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


class FigureDataTests(unittest.TestCase):
    def setUp(self):
        self.config = load_config(ROOT / "configs" / "synthetic_demo.toml")

    def test_manifest_has_eight_panels_and_every_simulation_is_labeled(self):
        with tempfile.TemporaryDirectory() as directory:
            generate_figure_tables(self.config, directory)
            manifest = rows(Path(directory) / "figure_manifest.csv")
        self.assertEqual(len(manifest), 8)
        simulated = [row for row in manifest if row["simulated"].lower() == "true"]
        self.assertEqual(len(simulated), 7)
        self.assertTrue(all(row["required_label"] == "SIMULATION" for row in simulated))

    def test_calibration_uses_allocated_locus_alpha(self):
        with tempfile.TemporaryDirectory() as directory:
            generate_figure_tables(self.config, directory)
            calibration = rows(Path(directory) / "figure2A_calibration.csv")
        for row in calibration:
            total_alpha = float(row["nominal_total_family_wise_alpha"])
            expected = total_alpha * (1.0 - self.config.certificate.tumor_fraction_alpha_share) / 3
            self.assertAlmostEqual(float(row["allocated_per_locus_alpha"]), expected)
            self.assertLessEqual(float(row["ci_lower"]), float(row["empirical_false_certification_rate"]))
            self.assertGreaterEqual(float(row["ci_upper"]), float(row["empirical_false_certification_rate"]))

    def test_risk_denominators_are_explicit_and_hostile_controls_cross(self):
        with tempfile.TemporaryDirectory() as directory:
            generate_figure_tables(self.config, directory)
            frontier = rows(Path(directory) / "figure4B_risk_coverage.csv")
            sensitivity = rows(Path(directory) / "figure4A_sensitivity.csv")
            result = json.loads((Path(directory) / "manuscript_results.json").read_text(encoding="utf-8"))
        for row in frontier:
            false_count = int(row["false_certifications"])
            covered = int(row["covered_negatives"])
            total = int(row["replicates_per_state"])
            self.assertAlmostEqual(
                float(row["conditional_false_certification_risk_among_eligible"]),
                false_count / covered if covered else 0.0,
            )
            self.assertAlmostEqual(float(row["unconditional_false_certification_event_rate"]), false_count / total)
            self.assertAlmostEqual(float(row["decision_coverage_in_true_negative_state"]), covered / total)
            self.assertIn("passing", row["risk_denominator_definition"])
        expected_hostile = {
            "Shuffled tumor fraction", "Randomized coverage", "Total read depth",
            "No tumor-fraction qualification", "Misspecified dependence",
        }
        self.assertEqual(
            set(result["hostile_controls"]["methods_crossing_safety_boundary_at_one_or_more_settings"]),
            expected_hostile,
        )
        self.assertIn(
            "Relative resistant-compartment representation",
            {row["factor"] for row in sensitivity},
        )

    def test_operating_grid_contains_reference_tau_and_no_patient_records(self):
        with tempfile.TemporaryDirectory() as directory:
            generate_figure_tables(self.config, directory)
            operating = rows(Path(directory) / "figure3A_operating_region.csv")
            csv_files = list(Path(directory).glob("*.csv"))
            self.assertIn(0.20, {float(row["tumor_fraction_lower_bound"]) for row in operating})
            for csv_path in csv_files:
                for row in rows(csv_path):
                    self.assertNotIn("patient_id", row)
                    self.assertNotIn("sample_id", row)

    def test_illustrative_settings_and_non_shedding_limit_are_machine_readable(self):
        with tempfile.TemporaryDirectory() as directory:
            generate_figure_tables(self.config, directory)
            metadata = json.loads((Path(directory) / "figure_metadata.json").read_text(encoding="utf-8"))
        illustrative = metadata["illustrative_parameters_not_clinically_validated"]
        self.assertEqual(illustrative["illustrative_clone_fraction_threshold"], 0.10)
        self.assertEqual(illustrative["tumor_fraction_alpha_share"], 0.20)
        self.assertIn("non-shedding", metadata["unresolved_biological_limit"])
        self.assertEqual(metadata["certificate_scope"]["supported_variant_classes"], ["indel", "snv"])
        self.assertEqual(metadata["certificate_scope"]["required_anchor_origin"], "tumor_somatic")
        self.assertTrue(metadata["certificate_scope"]["required_anchor_clonality_copy_number_supported"])
        self.assertIn("fusion", metadata["certificate_scope"]["unsupported_variant_classes"])

    def test_svg_previews_have_clean_aliases_and_required_stamps(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tables, previews = root / "tables", root / "previews"
            generate_figure_tables(self.config, tables)
            render_svg_previews(tables, previews)
            metadata = json.loads((previews / "FALLBACK_PREVIEW_metadata.json").read_text(encoding="utf-8"))
            expected_stamps = {
                "figure_1_decision_certificate.svg": 1,
                "figure_2_calibration_comparators.svg": 2,
                "figure_3_operating_failures.svg": 2,
                "figure_4_sensitivity_controls.svg": 2,
            }
            for name, count in expected_stamps.items():
                source = (previews / name).read_text(encoding="utf-8")
                self.assertEqual(source.count("SIMULATION"), count)
                self.assertIn("A   ", source)
                self.assertIn("B   ", source)
            figure1 = (previews / "figure_1_decision_certificate.svg").read_text(encoding="utf-8")
            figure4 = (previews / "figure_4_sensitivity_controls.svg").read_text(encoding="utf-8")
            self.assertIn("Tumor-fraction", figure1)
            self.assertIn("lower bound", figure1)
            self.assertIn("valid?", figure1)
            self.assertNotIn("Valid shedding", figure1)
            self.assertIn("No covered", figure1)
            self.assertIn("sequence variant", figure1)
            self.assertIn("Plasma-", figure1)
            self.assertIn(">represented<", figure1)
            self.assertIn("clone bound", figure1)
            self.assertIn("Potential false-certification harms", figure1)
            self.assertIn("Potential abstention harm", figure1)
            self.assertIn(">ABSTAIN<", figure1)
            self.assertNotIn("CONFIRM", figure1)
            self.assertIn("Relative resistant-compartment", figure4)
            self.assertIn("No tumor-fraction qualification", figure4)
        self.assertFalse(metadata["matplotlib_output"])
        self.assertFalse(metadata["patient_level_data_included"])
        self.assertEqual(len(metadata["production_friendly_aliases_to_provenance_files"]), 4)


if __name__ == "__main__":
    unittest.main()
