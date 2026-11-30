"""Tests of hard-tree coupling counting and SU(3) color contractions."""
import unittest
import sympy as sp
from derive_alp_pqcd_baryon_coupling_order import color_generators, color_factors, derive


class BaryonCouplingOrderTest(unittest.TestCase):
    def test_generator_normalization(self):
        generators = color_generators()
        for index, first in enumerate(generators):
            for other_index, second in enumerate(generators):
                self.assertEqual(sp.simplify(sp.trace(first * second)),
                                 sp.Rational(1, 2) if index == other_index else 0)

    def test_representative_color_contractions(self):
        self.assertEqual(color_factors(), (-sp.Rational(2, 3), sp.Rational(4, 9)))

    def test_graph_coupling_powers_and_operator_normalization(self):
        quark_power, gluon_power, quark_factor, gluon_factor, _, _ = derive()
        alpha_s = sp.Symbol('alpha_s', positive=True)
        self.assertEqual(quark_power, 4)
        self.assertEqual(gluon_power, 4)
        self.assertEqual(quark_factor, 16 * sp.pi**2 * alpha_s**2)
        self.assertEqual(gluon_factor, 4 * sp.pi * alpha_s**3)
        self.assertEqual(sp.simplify(gluon_factor / quark_factor), alpha_s / (4 * sp.pi))


if __name__ == '__main__':
    unittest.main()
