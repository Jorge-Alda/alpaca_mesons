"""Unit tests of the pQCD-like power counting and crossing scale of sigma -> P_i P_j.

Run: .venv/bin/python -m unittest scripts.test_derive_sigma_pp_pqcd_scaling
"""
import math
import unittest

import sympy as sp

from scripts.derive_sigma_pp_pqcd_scaling import (
    ALTERNATIVES, B_0, asymptotic_width, chiral_asymptotic_width, crossing_mass,
    crossing_numbers, crossing_sensitivity, exact_charged_width, f_a, f_pi, first_mass,
    kappa_u, large_mass_expansion, mass_dimension, maximum_radial_mass_numbers,
    maximum_radial_mass_squared, momentum_power, neutral_expansions, neutral_vertex,
    neutral_width_ratio_limit, normalization, power_of_sigma_mass, pqcd_form_factor,
    scalar_source_term_frames, scale_factor, second_mass, second_normalization,
    first_normalization, sigma_mass, strong_coupling, up_mass, vector_form_factor_cross_check)

EXPECTED = {'i': (2, -5), "i'": (2, -5), 'iii': (4, -9)}


class PowerCountingTest(unittest.TestCase):
    def test_momentum_and_width_powers(self):
        for name, (n_value, width_power) in EXPECTED.items():
            numerator = ALTERNATIVES[name]['numerator']
            self.assertEqual(momentum_power(numerator), n_value, name)
            form_factor = pqcd_form_factor(name)
            self.assertEqual(mass_dimension(form_factor), 1, name)
            width = asymptotic_width(form_factor)
            self.assertEqual(mass_dimension(width), 1, name)
            self.assertEqual(power_of_sigma_mass(width), width_power, name)
            self.assertEqual(width_power, -(1 + 2*n_value))

    def test_main_alternative_width(self):
        width = asymptotic_width(pqcd_form_factor('i'))
        expected = (normalization**2*strong_coupling**2*B_0**2*up_mass**2*f_pi**4
                    / (16*sp.pi*f_a**2*sigma_mass**5))
        self.assertEqual(sp.simplify(width - expected), 0)
        leading, power, _ = large_mass_expansion(
            exact_charged_width(pqcd_form_factor('i')).subs(second_mass, first_mass))
        self.assertEqual(power, -5)
        self.assertEqual(sp.simplify(leading - expected), 0)

    def test_fallback_is_suppressed_by_quark_mass(self):
        ratio = sp.simplify(pqcd_form_factor("i'")/pqcd_form_factor('i'))
        self.assertEqual(ratio, up_mass/B_0)

    def test_vector_form_factor_cross_check(self):
        product, dimension, vector_dimension = vector_form_factor_cross_check()
        self.assertEqual(dimension, 1)
        self.assertEqual(vector_dimension, 0)
        reference = pqcd_form_factor('i').subs(normalization, 16*sp.pi)
        self.assertEqual(sp.simplify(product.subs(sp.Symbol('q', positive=True), sigma_mass)
                                     - reference), 0)

    def test_chiral_width_power(self):
        self.assertEqual(power_of_sigma_mass(chiral_asymptotic_width()), -1)
        self.assertEqual(mass_dimension(chiral_asymptotic_width()), 1)


class CrossingTest(unittest.TestCase):
    def test_solution_by_substitution(self):
        for name in ALTERNATIVES:
            crossing = crossing_mass(name)
            difference = (asymptotic_width(pqcd_form_factor(name))
                          - chiral_asymptotic_width()).subs(sigma_mass, crossing)
            self.assertEqual(sp.simplify(difference), 0, name)
            self.assertNotIn(f_a, crossing.free_symbols)
            self.assertNotIn(kappa_u, crossing.free_symbols)

    def test_closed_forms(self):
        self.assertEqual(sp.simplify(crossing_mass('i')
                                     - sp.sqrt(normalization*strong_coupling)*f_pi), 0)
        self.assertEqual(sp.simplify(crossing_mass("i'")
                                     - sp.sqrt(normalization*strong_coupling*up_mass/B_0)*f_pi), 0)
        self.assertEqual(sp.simplify(crossing_mass('iii')**4
                                     - normalization*strong_coupling*up_mass*B_0*f_pi**2), 0)

    def test_ratio_is_fourth_power(self):
        crossing = crossing_mass('i')
        ratio = asymptotic_width(pqcd_form_factor('i'))/chiral_asymptotic_width()
        self.assertEqual(sp.simplify(ratio - (crossing/sigma_mass)**4), 0)

    def test_sensitivity(self):
        self.assertEqual(crossing_sensitivity('i'), sp.sqrt(scale_factor))
        self.assertEqual(crossing_sensitivity("i'"), sp.sqrt(scale_factor))
        self.assertEqual(crossing_sensitivity('iii'), scale_factor**sp.Rational(1, 4))

    def test_numbers(self):
        numbers = crossing_numbers('i')
        for value, mass in numbers.items():
            self.assertAlmostEqual(mass, math.sqrt(16*math.pi*value)*0.0923, places=12)
        self.assertLess(numbers[0.1180], 2*0.13957061)
        self.assertGreater(numbers[0.3], 2*0.13957061)

    def test_unitarity_mass(self):
        expression = maximum_radial_mass_squared()
        direct = (4*sp.pi*f_a**2 + B_0*up_mass*f_pi**2/f_a**2).subs(f_a, sp.sqrt(2)*up_mass/kappa_u)
        self.assertEqual(sp.simplify(expression - direct), 0)
        values, bound = maximum_radial_mass_numbers()
        self.assertAlmostEqual(values[1e-3], math.sqrt(4*math.pi)*math.sqrt(2)*2.2, places=1)
        self.assertAlmostEqual(bound, 16*math.pi*0.0923/(0.13957061**2/6.89e-3), places=12)


class NeutralTest(unittest.TestCase):
    def test_split_reproduces_closed_form(self):
        closed = ((sigma_mass**2 - first_mass**2 - second_mass**2
                   + first_mass**2*second_mass**2*f_a**2/(B_0*up_mass*f_pi**2))
                  / (f_a*sp.sqrt(first_normalization*second_normalization)))
        self.assertEqual(sp.simplify(neutral_vertex(1) - closed), 0)

    def test_leading_term_unchanged(self):
        for identical in (False, True):
            chiral, pqcd = neutral_expansions(identical)
            self.assertEqual(chiral[1], 3)
            self.assertEqual(pqcd[1], 3)
            self.assertEqual(sp.simplify(chiral[0] - pqcd[0]), 0)
            self.assertEqual(sp.simplify(pqcd[2][0] - (-2*B_0*up_mass*f_pi**2/f_a**2
                                                       - first_mass**2 - second_mass**2)), 0)
        self.assertEqual(neutral_width_ratio_limit(), 1)

    def test_frame_independence_of_scalar_source_term(self):
        for pair, polar, cartesian, closed, angular in scalar_source_term_frames():
            self.assertAlmostEqual(cartesian/polar, 1., delta=1e-9, msg=str(pair))
            self.assertAlmostEqual(closed/polar, 1., delta=1e-8, msg=str(pair))
            self.assertLess(max(abs(value) for value in angular), 1e-12)


if __name__ == '__main__':
    unittest.main()
