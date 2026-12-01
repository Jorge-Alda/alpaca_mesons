#!/usr/bin/env python3
"""Derive the strong K+ -> pi+ pi0 a width; run with .venv/bin/python.

Natural units; a massless ALP, equal pion masses and a nonzero pion mass.
The dimensionless pion speed beta is strictly between zero and one.
"""
import sys
import unittest
import sympy as sp


def calculate():
    beta, z = sp.symbols('beta z', positive=True)
    pion_mass_ratio = 1 - beta**2
    # s/m_K^2 = (1-beta^2)/(1-z^2), z=sqrt(1-4m_pi^2/s).
    dipion_mass_squared = pion_mass_ratio / (1-z**2)
    integrand = (1-dipion_mass_squared)**3 * z**3 * sp.diff(dipion_mass_squared, z)
    primitive = sp.integrate(sp.factor(integrand), z, risch=True)
    # Real branch for 0 < beta < 1: log(beta-1)-i*pi=log(1-beta).
    definite = sp.expand(sp.simplify(primitive.subs(z, beta)-primitive.subs(z, 0)))
    definite = definite.subs(sp.log(beta-1), sp.log(1-beta)+sp.I*sp.pi)
    definite = sp.expand(definite).collect([sp.log(1-beta), sp.log(beta+1)]).factor()
    return beta, z, dipion_mass_squared, sp.factor(integrand), definite


def show(label, expression):
    print(f'{label}:\n{sp.latex(expression)}\n')


class WidthTests(unittest.TestCase):
    def test_integral_and_boundaries(self):
        beta, z, _, integrand, definite = calculate()
        from scipy.integrate import quad
        for speed in (0.4, 0.7, 0.82, (1-4*(140/494)**2)**0.5, 0.9):
            expected = quad(sp.lambdify(z, integrand.subs(beta, speed), 'numpy'), 0, speed)[0]
            actual = float(definite.subs(beta, speed).evalf(30))
            self.assertAlmostEqual(actual, expected, delta=max(1e-12, abs(expected)*1e-8))
            self.assertGreater(actual, 0)
        self.assertEqual(sp.limit(definite, beta, 0, dir='+'), 0)
        self.assertEqual(sp.limit(definite, beta, 1, dir='-'), sp.Rational(1, 4))

    def test_angular_integral(self):
        t, width = sp.symbols('t width', positive=True)
        self.assertEqual(sp.integrate((2*t)**2, (t, -width/2, width/2)), width**3/3)


if __name__ == '__main__':
    if '--test' in sys.argv:
        sys.argv.remove('--test')
        unittest.main()
    else:
        beta, z, dipion_mass_squared, integrand, definite = calculate()
        print('Massless ALP; equal pion masses; natural units; 0 < beta < 1.')
        show('Dipion invariant divided by kaon mass squared', dipion_mass_squared)
        show('Transformed phase-space integrand', integrand)
        show('Dimensionless phase-space integral', definite)
        coupling_squared, kaon_mass, fa, fpi = sp.symbols('Abs_c_AP_sd_squared m_K f_a f_pi', positive=True)
        show('Integrated width', coupling_squared*kaon_mass**5*definite/(3072*sp.pi**3*fa**2*fpi**2))
