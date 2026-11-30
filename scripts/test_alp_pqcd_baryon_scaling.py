"""Tests of the mass powers of the two candidate amplitudes."""
import unittest
import sympy as sp
from derive_alp_pqcd_baryon_scaling import derive


class BaryonAmplitudeScalingTest(unittest.TestCase):
    def test_mass_dimensions_and_one_flip(self):
        before_flip, after_flip, _, _ = derive()
        self.assertEqual(before_flip, -2)
        self.assertEqual(after_flip, -3)

    def test_running_coupling_and_mass_factors(self):
        _, _, gluon_factor, quark_factor = derive()
        alp_mass = sp.Symbol('m_a', positive=True)
        strong_coupling = sp.Function(r'\alpha_s')(alp_mass)
        self.assertEqual(gluon_factor, strong_coupling**3 / alp_mass**3)
        self.assertEqual(quark_factor, strong_coupling**2 / alp_mass**3)


if __name__ == '__main__':
    unittest.main()
