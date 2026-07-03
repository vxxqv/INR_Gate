import unittest

from inrg.controls import outcome_permutation_test, shuffle_patient_pairing


class ControlTests(unittest.TestCase):
    def test_outcome_permutation_is_seeded(self):
        certificates = [
            {"patient_id": f"SYN_{index}", "certified": index < 5}
            for index in range(10)
        ]
        outcomes = [
            {"patient_id": f"SYN_{index}", "objective_response": int(index < 3 or index >= 8)}
            for index in range(10)
        ]
        first = outcome_permutation_test(
            certificates, outcomes, outcome_column="objective_response", iterations=100, seed=7
        )
        second = outcome_permutation_test(
            certificates, outcomes, outcome_column="objective_response", iterations=100, seed=7
        )
        self.assertEqual(first, second)
        self.assertEqual(first["status"], "NEGATIVE_CONTROL")

    def test_pairing_shuffle_preserves_destination_sample_ids(self):
        shedding = [
            {"patient_id": "SYN_A", "sample_id": "SYN_SA", "marker_id": "M_A"},
            {"patient_id": "SYN_B", "sample_id": "SYN_SB", "marker_id": "M_B"},
        ]
        mapping = {"SYN_A": "SYN_SA", "SYN_B": "SYN_SB"}
        output = shuffle_patient_pairing(shedding, mapping, seed=2)
        self.assertEqual({row["sample_id"] for row in output}, {"SYN_SA", "SYN_SB"})
        self.assertTrue(all(row["pairing_control_source_patient"] != row["patient_id"] for row in output))


if __name__ == "__main__":
    unittest.main()
