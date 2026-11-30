"""Normalization checks for an explicitly supplied three-body amplitude."""

import math
import unittest

from derive_alp_pqcd_three_body_width import PairEdgeInput, integrate_classified_widths, integrate_three_body_width, unavailable_pairs


class ThreeBodyWidthTests(unittest.TestCase):
    def test_missing_edge_inputs_and_sources_are_reported(self):
        supplied = {
            (0, 1): PairEdgeInput(lambda *_: 1.0, lambda *_: 1.0, "Chen:2002th"),
            (0, 2): PairEdgeInput(None, lambda *_: 1.0, None),
        }
        missing = unavailable_pairs(supplied)
        self.assertNotIn((0, 1), missing)
        self.assertEqual(missing[(0, 2)], ("ALP-to-bachelor/pair amplitude", "form-factor source"))
        self.assertEqual(len(missing[(1, 2)]), 3)

    def test_constant_massless_amplitude_and_symmetry_factor(self):
        alp_mass = 2.0
        width = integrate_three_body_width(alp_mass, (0.0, 0.0, 0.0), lambda _s12, _s23: 2j)
        expected = 4 * alp_mass / (512 * math.pi**3)
        self.assertAlmostEqual(width, expected, places=13)
        identical = integrate_three_body_width(alp_mass, (0.0, 0.0, 0.0),
                                                lambda _s12, _s23: 2j, identical_factor=6)
        self.assertAlmostEqual(identical, expected / 6, places=13)

    def test_dalitz_dependent_amplitude(self):
        # For massless daughters, integral over the unit triangle of s12^2 is 1/12.
        width = integrate_three_body_width(1.0, (0.0, 0.0, 0.0), lambda s12, _s23: s12)
        self.assertAlmostEqual(width, 1 / (3072 * math.pi**3), places=13)

    def test_region_fractions_for_constant_amplitude(self):
        widths, fractions = integrate_classified_widths(
            1.0, (0.0, 0.0, 0.0), lambda _s12, _s23: 1.0,
            lambda s12, _s23: "low" if s12 < 0.5 else "high", ("low", "high"),
        )
        self.assertAlmostEqual(fractions["low"], 0.75, places=8)
        self.assertAlmostEqual(fractions["high"], 0.25, places=8)
        self.assertAlmostEqual(sum(widths.values()), 1 / (512 * math.pi**3), places=13)

    def test_threshold_and_rescaling(self):
        self.assertEqual(integrate_three_body_width(3.0, (1.0, 1.0, 1.0), lambda _s12, _s23: 1), 0)
        width = integrate_three_body_width(5.0, (1.0, 1.0, 1.0), lambda _s12, _s23: 1)
        scaled = integrate_three_body_width(10.0, (2.0, 2.0, 2.0), lambda _s12, _s23: 1)
        self.assertAlmostEqual(scaled, 2 * width, places=12)


if __name__ == "__main__":
    unittest.main()
