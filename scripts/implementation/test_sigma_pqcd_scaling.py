"""Unit tests of the pQCD-like scaling estimate of sigma -> P_i P_j.

Run: .venv/bin/python -m unittest scripts.implementation.test_sigma_pqcd_scaling
"""
import math
import unittest

import sympy as sp

from scripts.implementation.only_up_decays import sigma_two_pseudoscalar_width
from scripts.implementation.only_up_inputs import B_ZERO, PION_DECAY_CONSTANT, UP_MASS
from scripts.implementation.sigma_pqcd_scaling import (
    charged_pqcd_asymptotic_width, form_factor_ratio, maximum_radial_mass, radial_mass,
    sigma_two_pseudoscalar_pqcd_width, vertex_terms)


class SymbolicFormTest(unittest.TestCase):
    def test_dimension_and_power(self):
        energy_unit = sp.Symbol('GeV', positive=True)
        sigma_mass, f_a, f_pi, up_mass, B_0 = sp.symbols('m_sigma f_a f_pi m_u B_0', positive=True)
        normalization, strong_coupling = sp.symbols('C alpha_s', positive=True)
        width = (normalization**2*strong_coupling**2*B_0**2*up_mass**2*f_pi**4
                 / (16*sp.pi*f_a**2*sigma_mass**5))
        in_units = width.subs({symbol: symbol*energy_unit
                               for symbol in (sigma_mass, f_a, f_pi, up_mass, B_0)})
        self.assertEqual(sp.simplify(in_units/width), energy_unit)
        self.assertEqual(sp.simplify(sigma_mass*sp.diff(sp.log(width), sigma_mass)), -5)
        values = {normalization: 16*math.pi, strong_coupling: 0.118, B_0: B_ZERO,
                  up_mass: UP_MASS, f_pi: PION_DECAY_CONSTANT,
                  f_a: math.sqrt(2)*UP_MASS/0.5, sigma_mass: radial_mass(0.5, 0.3)}
        self.assertAlmostEqual(float(width.subs(values))/charged_pqcd_asymptotic_width(
            0.5, 0.3, 16*math.pi, 0.118), 1., places=12)


class NumericalWidthTest(unittest.TestCase):
    def test_unit_ratio_reproduces_chiral_width(self):
        for pair in (('pi+', 'pi-'), ('K+', 'K-'), ('a', 'a'), ('a', 'pi0'), ('eta', 'eta_prime')):
            terms = vertex_terms(0.05, 1e4, pair)
            vertex = terms['scalar_source_term'] + terms['potential_term']
            mass = terms['sigma_mass']
            first, second = terms['masses']
            phase_space = math.sqrt((mass**2 - (first + second)**2)*(mass**2 - (first - second)**2))
            width = abs(vertex)**2*phase_space/(16*math.pi*mass**3*(1 + (pair[0] == pair[1])))
            self.assertAlmostEqual(width/sigma_two_pseudoscalar_width(0.05, 1e4, pair), 1.,
                                   places=12, msg=str(pair))

    def test_charged_pqcd_width(self):
        kappa, coupling = 1.0, 1.0
        mass = radial_mass(kappa, coupling)
        chiral = sigma_two_pseudoscalar_width(kappa, coupling, ['pi+', 'pi-'])
        pqcd = sigma_two_pseudoscalar_pqcd_width(kappa, coupling, ['pi+', 'pi-'])
        self.assertAlmostEqual(pqcd/chiral, form_factor_ratio(mass)**2, places=12)
        pion_mass = 0.13957061
        self.assertAlmostEqual(pqcd/charged_pqcd_asymptotic_width(kappa, coupling),
                               math.sqrt(1 - 4*pion_mass**2/mass**2), places=10)
        self.assertEqual(sigma_two_pseudoscalar_pqcd_width(kappa, coupling, ['K0', 'K0bar']), 0.)
        scaled = sigma_two_pseudoscalar_pqcd_width(kappa, coupling, ['pi+', 'pi-'],
                                                   normalization=4*16*math.pi)
        self.assertAlmostEqual(scaled/pqcd, 16., places=10)

    def test_neutral_leading_behaviour_unchanged(self):
        kappa = 0.05
        for coupling in (1e2, 1e4):
            ratio = (sigma_two_pseudoscalar_pqcd_width(kappa, coupling, ['a', 'a'])
                     / sigma_two_pseudoscalar_width(kappa, coupling, ['a', 'a']))
            self.assertAlmostEqual(ratio, 1., delta=1e-2)

    def test_maximum_radial_mass(self):
        self.assertAlmostEqual(radial_mass(0.01, 2*math.pi), maximum_radial_mass(0.01), places=12)


if __name__ == '__main__':
    unittest.main()
