import math
import unittest

from inrg.bounds import (
    binomial_probability_at_least,
    nondetection_probability,
    one_sided_binomial_lower_bound,
    upper_confidence_bound_zero,
)


class BoundTests(unittest.TestCase):
    def test_binomial_zero_probability_matches_closed_form(self):
        self.assertAlmostEqual(nondetection_probability(10, 0.1), 0.9 ** 10, places=14)

    def test_zero_count_upper_bound_inverts_non_detection_tail(self):
        alpha = 0.013333333333333334
        upper = upper_confidence_bound_zero(1200, 1.0 - alpha)
        self.assertAlmostEqual(nondetection_probability(1200, upper), alpha, places=11)

    def test_more_independent_molecules_tighten_bound(self):
        shallow = upper_confidence_bound_zero(100, 0.99)
        deep = upper_confidence_bound_zero(1000, 0.99)
        self.assertLess(deep, shallow)

    def test_beta_binomial_dependence_increases_miss_probability(self):
        binomial = nondetection_probability(1000, 0.01)
        dependent = nondetection_probability(1000, 0.01, model="beta_binomial", rho=0.01)
        self.assertGreater(dependent, binomial)

    def test_exact_one_sided_lower_bound_has_requested_tail(self):
        alpha = 0.01
        lower = one_sided_binomial_lower_bound(20, 200, alpha)
        self.assertGreater(lower, 0.0)
        self.assertAlmostEqual(binomial_probability_at_least(20, 200, lower), alpha, places=8)

    def test_high_depth_lower_bound_matches_independent_reference(self):
        # Reference values from high-precision inversion of the binomial upper tail.
        for successes, total, expected in (
            (800, 4000, 0.185465071438882),
            (2000, 10000, 0.190764771871400),
        ):
            with self.subTest(successes=successes, total=total):
                self.assertAlmostEqual(
                    one_sided_binomial_lower_bound(successes, total, 0.01), expected, places=10
                )

    def test_binomial_tail_preserves_small_probabilities(self):
        self.assertAlmostEqual(binomial_probability_at_least(1, 100, 1e-20) / 1e-18, 1.0, places=13)
        self.assertAlmostEqual(binomial_probability_at_least(8, 8, 0.1) / 1e-8, 1.0, places=13)
        self.assertAlmostEqual(binomial_probability_at_least(800, 4000, 0.2), 0.506307614400190, places=9)


if __name__ == "__main__":
    unittest.main()
