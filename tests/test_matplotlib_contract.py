from pathlib import Path
import re
import unittest


ROOT = Path(__file__).resolve().parents[1]


class MatplotlibSourceContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = (ROOT / "src" / "inrg" / "figures_matplotlib.py").read_text(encoding="utf-8")

    def test_four_two_panel_composites_and_two_formats(self):
        self.assertEqual(self.source.count("plt.subplots(1, 2"), 3)
        self.assertEqual(self.source.count("fig.add_axes"), 2)
        self.assertIn("_figure_panel_header", self.source)
        self.assertEqual(self.source.count("_save(fig, output_dir"), 4)
        self.assertIn("dpi=600", self.source)
        self.assertIn('f"{stem}.pdf"', self.source)

    def test_simulation_stamp_and_locked_palette(self):
        self.assertIn('"SIMULATION"', self.source)
        self.assertNotRegex(self.source, r"fontsize=(?:[0-7](?:\.\d+)?)\b")
        self.assertIn("NAVY", self.source)
        self.assertIn("COPPER", self.source)
        self.assertIn("Required molecules/locus (log10)", self.source)
        self.assertIn("False-certification probability", self.source)


if __name__ == "__main__":
    unittest.main()
