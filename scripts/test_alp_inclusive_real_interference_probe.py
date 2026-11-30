"""Checks on the coupling-stripped real-emission interference diagnostic."""
import unittest
import math
import sympy as sp
from scipy.integrate import dblquad
from derive_alp_inclusive_real_interference_probe import calculate, sourced_heavy_light_subtraction, leading_log_matching, source_running_expansion, source_dual_and_threshold_check, integrated_stripped_interference, angular_integral, colour_trace


class RealInterferenceProbeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.quark_energy, cls.quark_mass, cls.longitudinal_momentum, cls.gluon_energy, cls.quark_ward, cls.gluon_ward, cls.trace = calculate()

    def test_ward_identities(self):
        self.assertEqual(self.quark_ward, 0)
        self.assertEqual(self.gluon_ward, sp.zeros(4))

    def test_massless_limit(self):
        self.assertEqual(self.trace.subs(self.quark_mass, 0), 0)

    def test_nonzero_and_parity(self):
        value = self.trace.subs({self.quark_energy: 2, self.quark_mass: 1, self.longitudinal_momentum: 1, self.gluon_energy: 1})
        self.assertEqual(value, 16 * sp.I / 3)
        self.assertEqual(sp.simplify(self.trace.subs(self.longitudinal_momentum, -self.longitudinal_momentum) - self.trace), 0)

    def test_integrated_trace_against_two_dimensional_phase_space(self):
        alp_mass, quark_mass = 5.0, 1.0

        def integrand(angle_cosine, invariant_mass_squared):
            energy = math.sqrt(invariant_mass_squared) / 2
            momentum = math.sqrt(energy**2 - quark_mass**2) * angle_cosine
            gluon_energy = (alp_mass**2 - invariant_mass_squared) / (2 * math.sqrt(invariant_mass_squared))
            trace = 8 * gluon_energy * energy * quark_mass / (energy**2 - momentum**2)
            velocity = math.sqrt(1 - 4 * quark_mass**2 / invariant_mass_squared)
            return trace * (alp_mass**2 - invariant_mass_squared) * velocity / (256 * math.pi**3 * alp_mass**2)

        direct, _ = dblquad(integrand, 4 * quark_mass**2, alp_mass**2,
                            -1, 1, epsabs=1e-10, epsrel=1e-9)
        self.assertAlmostEqual(integrated_stripped_interference(alp_mass, quark_mass), direct, places=11)

    def test_angular_antiderivative(self):
        angle, integrand, antiderivative, _ = angular_integral()
        self.assertEqual(sp.simplify(sp.diff(antiderivative, angle) - integrand), 0)

    def test_colour_generators_and_sum(self):
        generators, colour_sum = colour_trace()
        for index, first in enumerate(generators):
            for other_index, second in enumerate(generators):
                self.assertEqual(sp.simplify(sp.trace(first * second)),
                                 sp.Rational(1, 2) if index == other_index else 0)
        self.assertEqual(colour_sum, 4)

    def test_integrated_trace_mass_dimension_and_threshold(self):
        reference = integrated_stripped_interference(5.0, 1.0)
        self.assertAlmostEqual(integrated_stripped_interference(10.0, 2.0), 8 * reference, places=11)
        self.assertLess(integrated_stripped_interference(2.01, 1.0), reference * 1e-5)

    def test_literature_gluon_subtraction(self):
        mass, heavy_mass, light_mass, all_cuts, gluon_cut, quark_cuts = sourced_heavy_light_subtraction()
        expected = sp.Rational(23, 6) - sp.log(mass**2 / heavy_mass**2) + sp.log(light_mass**2 / mass**2)**2 / 6
        self.assertEqual(sp.simplify(quark_cuts - expected), 0)
        self.assertEqual(sp.simplify(all_cuts - gluon_cut - quark_cuts), 0)

    def test_heavy_scale_cancels_after_running(self):
        mass, heavy_mass, light_mass, _, c_ga, c_ap, coefficient = leading_log_matching()
        expected = -c_ga * c_ap * (sp.Rational(23, 6) + sp.log(light_mass**2 / mass**2)**2 / 6) / sp.pi**2
        self.assertEqual(sp.simplify(sp.expand_log(coefficient - expected, force=True)), 0)
        self.assertEqual(sp.diff(coefficient, heavy_mass), 0)

    def test_bauer_running_sign_and_flavour_count(self):
        alpha_s, c_ga, nf, logarithm, _, shift = source_running_expansion()
        self.assertEqual(sp.simplify(shift - c_ga * alpha_s**2 * logarithm / sp.pi**2), 0)
        self.assertEqual(sp.diff(shift, nf), 0)

    def test_conditional_dual_and_threshold(self):
        _, compatible_dual, alpha_s, c_ga, finite_threshold = source_dual_and_threshold_check()
        self.assertEqual(compatible_dual, -2)
        self.assertEqual(sp.simplify(finite_threshold + c_ga * alpha_s**2 / (4 * sp.pi**2)), 0)


if __name__ == '__main__':
    unittest.main()
