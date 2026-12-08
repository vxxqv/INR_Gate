from copy import deepcopy
from pathlib import Path
import tempfile
import unittest

from inrg.bounds import one_sided_binomial_lower_bound
from inrg.certificate import certify_patients
from inrg.config import load_config
from inrg.io import DataContractError, read_csv_rows
from inrg.synthetic import generate_synthetic_dataset


ROOT = Path(__file__).resolve().parents[1]


class CertificateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = load_config(ROOT / "configs" / "synthetic_demo.toml")

    def _inputs(self, directory):
        paths = generate_synthetic_dataset(directory, self.config.analysis.random_seed)
        return (
            read_csv_rows(paths["patients"]),
            read_csv_rows(paths["loci"]),
            read_csv_rows(paths["shedding"]),
            read_csv_rows(paths["manifest"]),
        )

    def test_synthetic_certificate_fails_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            results, details = certify_patients(patients, loci, shedding, manifest, self.config)
        by_patient = {row["patient_id"]: row for row in results}
        self.assertEqual(len(results), 48)
        self.assertTrue(by_patient["SYN_P001"]["certified"])
        self.assertFalse(by_patient["SYN_P046"]["certified"])
        self.assertIn("SYN_EGFR_ECD:missing", by_patient["SYN_P046"]["reasons"])
        self.assertAlmostEqual(by_patient["SYN_P001"]["simultaneous_union_error_bound"], 0.05)
        self.assertEqual(by_patient["SYN_P001"]["tumor_fraction_origin"], "tumor_somatic_qualified")
        self.assertTrue(all(row["patient_id"].startswith("SYN_") for row in details))
        self.assertTrue(all(row["variant_class"] in {"snv", "indel"} for row in details))

    def test_unsupported_resistance_variant_classes_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            for unsupported in ("cnv", "amplification", "fusion", "sv", "", "unknown"):
                with self.subTest(variant_class=unsupported):
                    changed = deepcopy(manifest)
                    changed[0]["variant_class"] = unsupported
                    with self.assertRaisesRegex(DataContractError, "variant_class"):
                        certify_patients(patients, loci, shedding, changed, self.config)

    def test_snv_and_indel_targets_and_anchors_are_accepted(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            manifest[0]["variant_class"] = "snv"
            manifest[1]["variant_class"] = "indel"
            shedding[0]["anchor_variant_class"] = "indel"
            results, _ = certify_patients(patients, loci, shedding, manifest, self.config)
        patient = next(row for row in results if row["patient_id"] == "SYN_P001")
        self.assertTrue(patient["certified"])

    def test_anchor_with_zero_support_still_counts_toward_multiplicity(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            first = shedding[0]
            patient_id = first["patient_id"]
            first.update(
                unique_duplex_molecules="100",
                mutant_duplex_molecules="3",
                anchor_allelic_factor_upper_bound="1",
                anchor_detection_efficiency_upper_bound="1",
            )
            second = dict(first, marker_id="SYN_ANCHOR_OTHER", mutant_duplex_molecules="0")
            others = [row for row in shedding if row["patient_id"] != patient_id]
            for ordered in ([first, second], [second, first]):
                with self.subTest(order=[row["marker_id"] for row in ordered]):
                    results, _ = certify_patients(patients, loci, [*others, *ordered], manifest, self.config)
                    patient = next(row for row in results if row["patient_id"] == patient_id)
                    expected = one_sided_binomial_lower_bound(
                        3, 100, self.config.certificate.tumor_fraction_alpha / 2
                    )
                    self.assertAlmostEqual(patient["tumor_fraction_lower_bound"], expected, places=11)
                    self.assertLess(patient["tumor_fraction_lower_bound"], 0.004)

    def test_duplicate_anchor_id_forces_abstention(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            first = shedding[0]
            results, _ = certify_patients(patients, loci, [*shedding, dict(first)], manifest, self.config)
        patient = next(row for row in results if row["patient_id"] == first["patient_id"])
        self.assertFalse(patient["certified"])
        self.assertIn("missing_or_duplicate_prespecified_anchor_id", patient["reasons"])

    def test_unsupported_anchor_variant_class_forces_abstention(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            marker = shedding[0]
            marker["anchor_variant_class"] = "fusion"
            results, _ = certify_patients(patients, loci, shedding, manifest, self.config)
        patient = next(row for row in results if row["patient_id"] == marker["patient_id"])
        self.assertFalse(patient["certified"])
        self.assertIn("unsupported_anchor_variant_class", patient["reasons"])
        self.assertIn("insufficient_tumor_informed_anchor_evidence", patient["reasons"])

    def test_non_tumor_anchor_origins_force_abstention(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            patient_id = shedding[0]["patient_id"]
            for origin in ("germline", "clonal_hematopoiesis", "mosaic", "unknown", ""):
                with self.subTest(anchor_origin=origin):
                    changed = deepcopy(shedding)
                    changed[0]["anchor_origin"] = origin
                    results, _ = certify_patients(patients, loci, changed, manifest, self.config)
                    patient = next(row for row in results if row["patient_id"] == patient_id)
                    self.assertFalse(patient["certified"])
                    self.assertIn("anchor_not_tumor_somatic", patient["reasons"])

    def test_anchor_origin_provenance_is_required(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            marker = shedding[0]
            marker["anchor_origin_provenance"] = ""
            results, _ = certify_patients(patients, loci, shedding, manifest, self.config)
        patient = next(row for row in results if row["patient_id"] == marker["patient_id"])
        self.assertFalse(patient["certified"])
        self.assertIn("anchor_origin_provenance_missing", patient["reasons"])

    def test_anchor_clonality_copy_number_support_is_required(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            marker = shedding[0]
            marker["anchor_clonality_copy_number_supported"] = "false"
            results, _ = certify_patients(patients, loci, shedding, manifest, self.config)
        patient = next(row for row in results if row["patient_id"] == marker["patient_id"])
        self.assertFalse(patient["certified"])
        self.assertIn("anchor_clonality_copy_number_not_supported", patient["reasons"])

    def test_supplied_tumor_fraction_requires_qualified_origin(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            patient_id = patients[0]["patient_id"]
            patients[0]["tumor_fraction_lower_bound"] = "0.30"
            patients[0]["tumor_fraction_bound_alpha"] = "0.01"
            patients[0]["tumor_fraction_provenance"] = "SYNTHETIC_EXTERNAL_METHOD"
            for origin in ("", "unknown", "germline"):
                with self.subTest(tumor_fraction_origin=origin):
                    patients[0]["tumor_fraction_origin"] = origin
                    invalid, _ = certify_patients(patients, loci, shedding, manifest, self.config)
                    invalid_patient = next(row for row in invalid if row["patient_id"] == patient_id)
                    self.assertFalse(invalid_patient["certified"])
                    self.assertIn("supplied_tumor_fraction_origin_not_qualified", invalid_patient["reasons"])
            patients[0]["tumor_fraction_origin"] = "tumor_somatic_qualified"
            valid, _ = certify_patients(patients, loci, shedding, manifest, self.config)
        valid_patient = next(row for row in valid if row["patient_id"] == patient_id)
        self.assertTrue(valid_patient["certified"])

    def test_subthreshold_evidence_forces_abstention(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs = self._inputs(directory)
            results, details = certify_patients(*inputs, self.config)
        patient = next(row for row in results if row["patient_id"] == "SYN_P043")
        locus = next(
            row for row in details
            if row["patient_id"] == "SYN_P043" and row["locus_id"] == "SYN_KRAS_G12"
        )
        self.assertEqual(patient["classification"], "UNCERTIFIED_NEGATIVE")
        self.assertIn("subthreshold_evidence_present", patient["reasons"])
        self.assertTrue(locus["subthreshold_evidence_present"])
        self.assertFalse(locus["passes_bound"])

    def test_outcomes_cannot_change_certificate(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            baseline, _ = certify_patients(patients, loci, shedding, manifest, self.config)
            changed = deepcopy(patients)
            for index, row in enumerate(changed):
                row["post_hoc_outcome"] = index % 2
            repeated, _ = certify_patients(changed, loci, shedding, manifest, self.config)
        self.assertEqual(baseline, repeated)

    def test_nonpositive_tau_and_unsupported_mapping_abstain(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            patients[0]["tumor_fraction_lower_bound"] = "0"
            patients[0]["tumor_fraction_bound_alpha"] = "0.01"
            patients[0]["tumor_fraction_provenance"] = "SYNTHETIC_INVALID_ZERO"
            patients[0]["tumor_fraction_origin"] = "tumor_somatic_qualified"
            patient_id = patients[1]["patient_id"]
            target_row = next(
                row
                for row in loci
                if row["patient_id"] == patient_id and row["locus_id"] == "SYN_KRAS_G12"
            )
            target_row["allelic_mapping_supported"] = "false"
            results, _ = certify_patients(patients, loci, shedding, manifest, self.config)
        by_patient = {row["patient_id"]: row for row in results}
        self.assertFalse(by_patient[patients[0]["patient_id"]]["certified"])
        self.assertIn("tumor_fraction_lower_bound_nonpositive", by_patient[patients[0]["patient_id"]]["reasons"])
        self.assertFalse(by_patient[patient_id]["certified"])
        self.assertIn("unsupported_allelic_or_efficiency_mapping", by_patient[patient_id]["reasons"])

    def test_subthreshold_column_is_required(self):
        with tempfile.TemporaryDirectory() as directory:
            patients, loci, shedding, manifest = self._inputs(directory)
            loci[0].pop("subthreshold_evidence_present")
            with self.assertRaises(DataContractError):
                certify_patients(patients, loci, shedding, manifest, self.config)

    def test_biological_scope_columns_are_required(self):
        cases = (
            ("patients", "tumor_fraction_origin"),
            ("shedding", "anchor_variant_class"),
            ("shedding", "anchor_origin"),
            ("shedding", "anchor_origin_provenance"),
            ("shedding", "anchor_clonality_copy_number_supported"),
            ("manifest", "variant_class"),
        )
        with tempfile.TemporaryDirectory() as directory:
            inputs = self._inputs(directory)
            positions = {"patients": 0, "loci": 1, "shedding": 2, "manifest": 3}
            for table, column in cases:
                with self.subTest(table=table, column=column):
                    changed = deepcopy(inputs)
                    changed[positions[table]][0].pop(column)
                    with self.assertRaisesRegex(DataContractError, column):
                        certify_patients(*changed, self.config)


if __name__ == "__main__":
    unittest.main()
