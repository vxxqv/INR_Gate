import csv
import json
from pathlib import Path
import tempfile
import unittest

from inrg.cli import main


ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "configs" / "synthetic_demo.toml"


def read_rows(path):
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


class EndToEndTests(unittest.TestCase):
    def test_synthetic_demo_is_deterministic_and_contains_no_real_ids(self):
        with tempfile.TemporaryDirectory() as first, tempfile.TemporaryDirectory() as second:
            self.assertEqual(main(["synthetic-demo", "--config", str(CONFIG), "--output-dir", first]), 0)
            self.assertEqual(main(["synthetic-demo", "--config", str(CONFIG), "--output-dir", second]), 0)
            cert_a = Path(first) / "analysis" / "SYNTHETIC_certificates.csv"
            cert_b = Path(second) / "analysis" / "SYNTHETIC_certificates.csv"
            self.assertEqual(cert_a.read_bytes(), cert_b.read_bytes())
            rows = read_rows(cert_a)
            metadata = json.loads(
                (Path(first) / "analysis" / "SYNTHETIC_run_metadata.json").read_text(encoding="utf-8")
            )
            manifest = read_rows(Path(first) / "inputs" / "SYNTHETIC_target_manifest.csv")
            anchors = read_rows(Path(first) / "inputs" / "SYNTHETIC_shedding_markers.csv")
        self.assertEqual(len(rows), 48)
        self.assertTrue(all(row["patient_id"].startswith("SYN_") for row in rows))
        self.assertTrue(metadata["synthetic_data"])
        self.assertEqual(metadata["software_version"], "1.0.1")
        self.assertEqual(metadata["certificate_scope"]["supported_variant_classes"], ["indel", "snv"])
        self.assertTrue(metadata["certificate_scope"]["required_anchor_clonality_copy_number_supported"])
        self.assertTrue(
            all(row["variant_class"] in {"snv", "indel"} for row in manifest if row["role"] == "resistance")
        )
        self.assertTrue(all(row["anchor_origin"] == "tumor_somatic" for row in anchors))
        self.assertTrue(all(row["anchor_variant_class"] in {"snv", "indel"} for row in anchors))
        self.assertTrue(all(row["anchor_origin_provenance"] for row in anchors))
        self.assertTrue(all(row["anchor_clonality_copy_number_supported"].lower() == "true" for row in anchors))
        counts = {}
        for row in rows:
            counts[row["classification"]] = counts.get(row["classification"], 0) + 1
        self.assertEqual(counts["CERTIFIED_INFORMATIVE_NEGATIVE"], 21)
        self.assertEqual(counts["NOT_ELIGIBLE_RESISTANCE_DETECTED"], 1)
        self.assertEqual(counts["UNCERTIFIED_NEGATIVE"], 26)


if __name__ == "__main__":
    unittest.main()
