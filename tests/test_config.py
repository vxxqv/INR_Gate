from pathlib import Path
import tempfile
import unittest

from inrg.config import ConfigurationError, load_config


ROOT = Path(__file__).resolve().parents[1]


class ConfigTests(unittest.TestCase):
    def test_locked_synthetic_allocation(self):
        config = load_config(ROOT / "configs" / "synthetic_demo.toml")
        self.assertAlmostEqual(config.certificate.alpha, 0.05)
        self.assertAlmostEqual(config.certificate.tumor_fraction_alpha, 0.01)
        self.assertAlmostEqual(config.certificate.locus_family_alpha, 0.04)
        self.assertAlmostEqual(config.certificate.locus_alpha(3), 0.04 / 3)
        self.assertEqual(config.certificate.illustrative_clone_fraction_threshold, 0.10)

    def test_deprecated_clinical_threshold_key_fails_loudly(self):
        source = (ROOT / "configs" / "synthetic_demo.toml").read_text(encoding="utf-8")
        deprecated = source.replace(
            "illustrative_clone_fraction_threshold",
            "clinically_relevant_clone_fraction",
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "deprecated.toml"
            path.write_text(deprecated, encoding="utf-8")
            with self.assertRaisesRegex(ConfigurationError, "no longer accepted"):
                load_config(path)

    def test_real_template_is_deliberately_rejected(self):
        with self.assertRaises(ConfigurationError):
            load_config(ROOT / "configs" / "real_data_template.toml")


if __name__ == "__main__":
    unittest.main()
