"""Physical C-even charged-pair projection and massive-angle checks."""
import unittest
import sympy as sp
from derive_c_even_two_pion_da_moments import derive


class TwoPionMomentsTest(unittest.TestCase):
    def test_reflections_and_zeroth_moment(self):
        _, projected, zeroth, _, _ = derive()
        z, zeta = sp.symbols('z zeta', real=True)
        self.assertEqual(sp.simplify(projected + projected.subs(z, 1-z)), 0)
        self.assertEqual(sp.simplify(projected - projected.subs(zeta, 1-zeta)), 0)
        self.assertEqual(zeroth, 0)

    def test_first_moment_physical_partial_waves(self):
        _, _, _, first, waves = derive()
        zeta, beta, cos_theta = sp.symbols('zeta beta cos_theta', real=True)
        physical_first = first.subs(zeta, (1+beta*cos_theta)/2)
        self.assertEqual(sp.simplify(physical_first-waves[0]-waves[1]*sp.legendre(2, cos_theta)), 0)
        B10, B12 = sp.symbols('B_10 B_12')
        self.assertEqual(sp.simplify(waves[0]-sp.sqrt(6)/20*(B10+(beta**2-1)*B12/2)), 0)
        self.assertEqual(sp.simplify(waves[1]-sp.sqrt(6)/20*beta**2*B12), 0)

    def test_flavours_are_not_linked(self):
        _, projected, _, _, _ = derive()
        symbols = sorted(projected.free_symbols, key=str)
        coefficients = [symbol for symbol in symbols if str(symbol).startswith('B_')]
        up = projected.subs({symbol: sp.Symbol(str(symbol)+'_u') for symbol in coefficients})
        down = projected.subs({symbol: sp.Symbol(str(symbol)+'_d') for symbol in coefficients})
        self.assertNotEqual(sp.simplify(up-down), 0)


if __name__ == '__main__':
    unittest.main()
