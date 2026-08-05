from pathlib import Path
import tempfile
import unittest

from inrg.calibration import assess_spikeins
from inrg.config import load_config
from inrg.io import read_csv_rows
from inrg.synthetic import generate_synthetic_dataset


ROOT = Path(__file__).resolve().parents[1]


class CalibrationTests(unittest.TestCase):
    def test_synthetic_spikein_summary_is_bounded_and_deterministic(self):
        config = load_config(ROOT / "configs" / "synthetic_demo.toml")
        with tempfile.TemporaryDirectory() as first, tempfile.TemporaryDirectory() as second:
            a = read_csv_rows(generate_synthetic_dataset(first, config.analysis.random_seed)["spikeins"])
            b = read_csv_rows(generate_synthetic_dataset(second, config.analysis.random_seed)["spikeins"])
            summary_a, details_a, bins_a = assess_spikeins(a, config)
            summary_b, details_b, bins_b = assess_spikeins(b, config)
        self.assertEqual(summary_a, summary_b)
        self.assertEqual(details_a, details_b)
        self.assertEqual(bins_a, bins_b)
        self.assertEqual(summary_a["n_replicates"], 240)
        self.assertTrue(summary_a["synthetic_data"])
        self.assertGreaterEqual(summary_a["bound_violation_rate"], 0.0)
        self.assertLessEqual(summary_a["bound_violation_rate"], 1.0)
        self.assertGreaterEqual(summary_a["brier_score_nondetection"], 0.0)
        self.assertLessEqual(summary_a["brier_score_nondetection"], 1.0)


if __name__ == "__main__":
    unittest.main()
