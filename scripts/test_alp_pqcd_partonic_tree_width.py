"""Tests of conditional tree widths and the comparison predicate."""
import unittest
import sympy as sp
from derive_alp_pqcd_partonic_tree_width import (
    compare_exclusive_widths, derive_widths, effective_gluon_coefficient,
    gluon_two_body_width, inclusive_hadronic_width, flavour_changing_tree_width,
    derive_flavour_changing_spin_traces,
)


class PartonicTreeWidthTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mass, cls.quark_mass, cls.trace, cls.tensor_square, cls.quark_width, cls.gluon_width = derive_widths()

    def test_spin_and_gluon_contractions(self):
        self.assertEqual(sp.simplify(self.trace - 2 * self.mass**2), 0)
        self.assertEqual(sp.simplify(self.tensor_square - self.mass**4 / 2), 0)

    def test_tree_threshold(self):
        self.assertEqual(sp.simplify(self.quark_width.subs(self.mass, 2 * self.quark_mass)), 0)

    def test_tree_scaling(self):
        self.assertEqual(sp.simplify(self.mass * sp.diff(self.gluon_width, self.mass) / self.gluon_width - 3), 0)

    def test_exclusive_comparison(self):
        self.assertTrue(compare_exclusive_widths([0.6, 0.5], 1.0))
        self.assertFalse(compare_exclusive_widths([0.6, 0.4], 1.0))

    def test_one_loop_zero_mass_and_heavy_mass(self):
        self.assertEqual(effective_gluon_coefficient(1.0, 2.0, [0.0], [0.4]), 2.0)
        self.assertAlmostEqual(effective_gluon_coefficient(1.0, 2.0, [500.0], [0.4]).real, 1.6, places=6)

    def test_one_loop_threshold_continuity(self):
        below = effective_gluon_coefficient(1.0, 1.0, [0.5 * (1 - 1e-9)], [0.2])
        above = effective_gluon_coefficient(1.0, 1.0, [0.5 * (1 + 1e-9)], [0.2])
        self.assertLess(abs(above - below), 5e-5)

    def test_coherent_gluon_interference(self):
        coefficient = effective_gluon_coefficient(1.0, 2.0, [500.0], [0.4])
        width = gluon_two_body_width(1.0, 10.0, 0.2, coefficient)
        local_width = gluon_two_body_width(1.0, 10.0, 0.2, 2.0)
        self.assertLess(width, local_width)

    def test_inclusive_quark_width_at_zero_alpha_s(self):
        import math
        actual = inclusive_hadronic_width(3.0, 10.0, 0.0, 0.0, [0.5, 2.0], [0.3, 0.7], 1)
        expected = 3 * 3.0 * 0.5**2 * 0.3**2 * math.sqrt(1 - 1 / 9) / (2 * math.pi * 10**2)
        self.assertAlmostEqual(actual, expected)

    def test_inclusive_gluon_correction(self):
        import math
        value = inclusive_hadronic_width(3.0, 10.0, 0.2, 1.0, [], [], 3)
        expected = gluon_two_body_width(3.0, 10.0, 0.2, 1.0) * (1 + (97 / 4 - 7 * 3 / 6) * 0.2 / math.pi)
        self.assertAlmostEqual(value, expected)

    def test_inclusive_exclusive_flag(self):
        inclusive = inclusive_hadronic_width(3.0, 10.0, 0.2, 1.0, [], [], 3)
        self.assertTrue(compare_exclusive_widths([0.6 * inclusive, 0.5 * inclusive], inclusive))

    def test_flavour_changing_traces(self):
        mass, quark_mass, antiquark_mass, scalar, pseudoscalar, mixed = derive_flavour_changing_spin_traces()
        self.assertEqual(sp.simplify(scalar - 2 * (mass**2 - (quark_mass + antiquark_mass)**2)), 0)
        self.assertEqual(sp.simplify(pseudoscalar - 2 * (mass**2 - (quark_mass - antiquark_mass)**2)), 0)
        self.assertEqual(mixed, 0)

    def test_flavour_changing_equal_mass_matches_diagonal(self):
        diagonal = inclusive_hadronic_width(3., 10., 0., 0., [0.4], [0.2], 1)
        off_diagonal_one_charge = flavour_changing_tree_width(3., 10., 0.4, 0.4, 0.2, 1.)
        self.assertAlmostEqual(off_diagonal_one_charge, diagonal)

    def test_flavour_changing_threshold_and_conjugate(self):
        self.assertEqual(flavour_changing_tree_width(1., 10., 0.5, 0.5, 1., 1.), 0.)
        one_charge = flavour_changing_tree_width(3., 10., 0.1, 0.3, 0.2, 0.1j)
        inclusive = inclusive_hadronic_width(3., 10., 0., 0., [], [], 0, [(0.1, 0.3, 0.2, 0.1j)])
        self.assertAlmostEqual(inclusive, 2 * one_charge)


if __name__ == '__main__':
    unittest.main()
