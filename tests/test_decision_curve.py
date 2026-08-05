import unittest

from inrg.decision_curve import decision_curve
from inrg.io import DataContractError


class DecisionCurveTests(unittest.TestCase):
    def test_known_net_benefit(self):
        rows = [
            {"patient_id": "SYN_1", "observed_outcome": 1, "predicted_probability": 0.8},
            {"patient_id": "SYN_2", "observed_outcome": 0, "predicted_probability": 0.7},
            {"patient_id": "SYN_3", "observed_outcome": 1, "predicted_probability": 0.2},
            {"patient_id": "SYN_4", "observed_outcome": 0, "predicted_probability": 0.1},
        ]
        result = decision_curve(rows, [0.5])[0]
        self.assertEqual(result["true_positives"], 1)
        self.assertEqual(result["false_positives"], 1)
        self.assertAlmostEqual(result["net_benefit_model"], 0.0)
        self.assertIn("not comparative treatment benefit", result["interpretation"])

    def test_invalid_threshold_rejected(self):
        rows = [{"patient_id": "SYN_1", "observed_outcome": 1, "predicted_probability": 0.8}]
        with self.assertRaises(DataContractError):
            decision_curve(rows, [1.0])


if __name__ == "__main__":
    unittest.main()
