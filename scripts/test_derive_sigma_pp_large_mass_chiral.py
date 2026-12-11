"""Unit tests of the large-m_sigma expansion of the LO chiral sigma -> P_i P_j width.

Run: .venv/bin/python -m unittest scripts.test_derive_sigma_pp_large_mass_chiral
"""
import math
import unittest

import sympy as sp

from scripts.derive_sigma_pp_large_mass_chiral import (
    B_0, charged_expansion, f_a, f_pi, first_mass, first_normalization, in_terms_of_kappa_u,
    kappa_u, neutral_expansion, quartic_coupling_for_mass, second_mass, second_normalization,
    sigma_mass, up_mass, width_numerical)
from scripts.implementation.only_up_decays import sigma_two_pseudoscalar_width, spectrum
from scripts.implementation.only_up_inputs import only_up_inputs
from calculate_alp_three_pseudoscalar_finite import prepare_amplitude  # path set by only_up_decays

CHARGED_KAON_MASS = 0.493677
TEST_CONSTANTS = {'B_0': 2.83, 'm_u': 2.2e-3, 'f_pi': 0.0923, 'f_a': 1.0,
                  'N_i': 1.2, 'N_j': 3.5}
LARGE_MASS_FACTORS = (1e3, 1e4)


class SymbolicExpansionTest(unittest.TestCase):
    def test_charged(self):
        leading, power, corrections = charged_expansion()
        self.assertEqual(power, -1)
        self.assertEqual(sp.simplify(leading - B_0**2*up_mass**2/(16*sp.pi*f_a**2*sigma_mass)), 0)
        self.assertEqual(sp.simplify(corrections[0] + first_mass**2 + second_mass**2), 0)
        self.assertEqual(sp.simplify(corrections[0].subs(second_mass, first_mass)
                                     + 2*first_mass**2), 0)
        self.assertEqual(sp.simplify(in_terms_of_kappa_u(leading)
                                     - B_0**2*kappa_u**2/(32*sp.pi*sigma_mass)), 0)

    def test_neutral(self):
        contact = first_mass**2*second_mass**2*f_a**2/(B_0*up_mass*f_pi**2)
        for identical, symmetry in ((False, 1), (True, 2)):
            leading, power, corrections = neutral_expansion(identical)
            self.assertEqual(power, 3)
            expected = sigma_mass**3/(16*sp.pi*f_a**2*first_normalization*second_normalization*symmetry)
            self.assertEqual(sp.simplify(leading - expected), 0)
            self.assertEqual(sp.simplify(corrections[0]
                                         - (2*contact - 3*(first_mass**2 + second_mass**2))), 0)
            self.assertEqual(sp.simplify(
                in_terms_of_kappa_u(leading)
                - kappa_u**2*sigma_mass**3/(32*sp.pi*up_mass**2*first_normalization
                                            *second_normalization*symmetry)), 0)
            self.assertEqual(sp.simplify(
                in_terms_of_kappa_u(corrections[0])
                - (4*up_mass*first_mass**2*second_mass**2/(kappa_u**2*B_0*f_pi**2)
                   - 3*(first_mass**2 + second_mass**2))), 0)


def relative_residuals(kind, masses, identical=False):
    """Return [((exact - leading (1 + r_1/m_sigma^2))/leading, r_2/m_sigma^4 + r_3/m_sigma^6)].

    The residual is normalized to the leading term (not to the truncated
    series), so that it is directly the remainder of the relative series.
    The r_3 term is kept in the prediction because for neutral pairs the
    expansion parameter m_i^2 m_j^2 f_a^2/(B_0 m_u f_pi^2 m_sigma^2) is of
    order 10^-2 at m_sigma = 10^3 m_K+ for eta-like masses and f_a = 1 GeV.
    """
    _, _, corrections = (charged_expansion(order=3) if kind == 'charged'
                         else neutral_expansion(identical, order=3))
    results = []
    for factor in LARGE_MASS_FACTORS:
        values = dict(TEST_CONSTANTS, m_sigma=factor*CHARGED_KAON_MASS, m_i=masses[0], m_j=masses[1])
        exact = width_numerical(kind, values, identical, digits=60)
        leading = width_numerical(kind, values, identical, truncation=0, digits=60)
        truncated = width_numerical(kind, values, identical, truncation=1, digits=60)
        exact_values = {symbol: sp.Rational(value) for symbol_name, value in values.items()
                        for symbol in [sp.Symbol(symbol_name, positive=True)]}
        predicted = (corrections[1]/sigma_mass**4 + corrections[2]/sigma_mass**6).subs(exact_values)
        results.append((float((exact - truncated)/leading), float(sp.N(predicted, 60))))
    return results


class HighPrecisionNumericalTest(unittest.TestCase):
    """Residual of leading x (1 + first correction) is the O(1/m_sigma^4) term."""

    def check(self, kind, masses, identical=False):
        residuals = relative_residuals(kind, masses, identical)
        for residual, predicted in residuals:
            self.assertAlmostEqual(residual/predicted, 1.0, delta=1e-3)
        # Scaling with m_sigma^-4 between the two masses (up to the r_3 term).
        ratio = residuals[1][0]/residuals[0][0]
        expected_ratio = residuals[1][1]/residuals[0][1]
        self.assertAlmostEqual(ratio/expected_ratio, 1.0, delta=1e-3)
        self.assertAlmostEqual(expected_ratio*(LARGE_MASS_FACTORS[1]/LARGE_MASS_FACTORS[0])**4,
                               1.0, delta=5e-2)

    def test_charged(self):
        self.check('charged', (0.13957061, 0.13957061))
        self.check('charged', (CHARGED_KAON_MASS, CHARGED_KAON_MASS))

    def test_neutral(self):
        self.check('neutral', (0.1349768, 0.547862))
        self.check('neutral', (0.1349768, 0.1349768), identical=True)
        self.check('neutral', (0.547862, 0.547862), identical=True)


def neutral_poles(inputs):
    """Return {name: (pole mass, N)} with N = 1/(angular component)^2."""
    amplitude = prepare_amplitude(inputs['f_a'], inputs['m_a0'], inputs['hat_S'], inputs['hat_P'],
                                  inputs['hat_Theta'], ['pi0', 'eta', 'eta_prime'],
                                  f_pi=inputs['f_pi'], B_0=inputs['B_0'],
                                  m_0_squared=inputs['m_0_squared'])
    names = ('a', 'pi0', 'eta', 'eta_prime')
    return {name: (amplitude.masses[name], 1/leg[1]**2)
            for name, leg in zip(names, amplitude.external)}


def model_values(inputs, sigma_mass_value, first, second):
    return {'B_0': inputs['B_0'], 'm_u': inputs['hat_S'][0][0, 0], 'f_pi': inputs['f_pi'],
            'f_a': inputs['f_a'], 'm_sigma': sigma_mass_value, 'm_i': first[0], 'm_j': second[0],
            'N_i': first[1], 'N_j': second[1]}


class ExistingWidthFunctionTest(unittest.TestCase):
    """Compare with scripts/implementation/only_up_decays.sigma_two_pseudoscalar_width.

    The quartic coupling is chosen so that m_sigma = 10^3 and 10^4 m_K+; the
    pole masses and N = 1/(angular component)^2 come from the repository's
    finite-mixing calculator.  The closed-form exact width must agree with the
    reference to 1e-9.  The truncated series is compared only where its
    expansion parameter |r_1|/m_sigma^2 is below 0.1: for small kappa_u the
    neutral term m_i^2 m_j^2 f_a^2/(B_0 m_u f_pi^2) grows as 1/kappa_u^2 and
    can exceed m_sigma^2 (eta eta_prime at kappa_u = 1e-4: r_1/m_sigma^2 = 40 and 0.4).
    """

    def compare(self, kappa, pair, poles, sigma_mass_value):
        inputs = only_up_inputs(kappa)
        identical = pair[0] == pair[1]
        values = model_values(inputs, sigma_mass_value, poles[pair[0]], poles[pair[1]])
        quartic = quartic_coupling_for_mass(sigma_mass_value, values['f_a'], values['B_0'],
                                            values['m_u'], values['f_pi'])
        reference = sigma_two_pseudoscalar_width(kappa, quartic, pair)
        kind = 'charged' if pair[0] in ('pi+', 'pi-', 'K+', 'K-') else 'neutral'
        self.assertAlmostEqual(width_numerical(kind, values, identical)/reference, 1.0, delta=1e-9)
        _, _, corrections = (charged_expansion(order=3) if kind == 'charged'
                             else neutral_expansion(identical, order=3))
        numbers = [float(correction.subs({symbol: values[symbol.name]
                                          for symbol in correction.free_symbols}))
                   for correction in corrections]
        if abs(numbers[0])/sigma_mass_value**2 >= 0.1:
            return False
        leading = width_numerical(kind, values, identical, truncation=0)
        truncated = width_numerical(kind, values, identical, truncation=1)
        predicted = numbers[1]/sigma_mass_value**4 + numbers[2]/sigma_mass_value**6
        self.assertLessEqual(abs((reference - truncated)/leading - predicted),
                             1e-2*abs(predicted) + 1e-13)
        return True

    def test_charged(self):
        for kappa in (1e-2, 1e-4):
            masses = spectrum(only_up_inputs(kappa))
            poles = {name: (masses[name], 1.0) for name in ('pi+', 'pi-', 'K+', 'K-')}
            for factor in LARGE_MASS_FACTORS:
                self.assertTrue(self.compare(kappa, ('pi+', 'pi-'), poles, factor*CHARGED_KAON_MASS))
                self.assertTrue(self.compare(kappa, ('K+', 'K-'), poles, factor*CHARGED_KAON_MASS))

    def test_neutral(self):
        series_checked = 0
        for kappa in (1e-2, 1e-4):
            poles = neutral_poles(only_up_inputs(kappa))
            for factor in LARGE_MASS_FACTORS:
                for pair in (('pi0', 'pi0'), ('a', 'a'), ('a', 'pi0'), ('eta', 'eta_prime')):
                    series_checked += self.compare(kappa, pair, poles, factor*CHARGED_KAON_MASS)
        # Only eta eta_prime at kappa_u = 1e-4 (both masses) lies outside the series range.
        self.assertEqual(series_checked, 14)


if __name__ == '__main__':
    unittest.main()
