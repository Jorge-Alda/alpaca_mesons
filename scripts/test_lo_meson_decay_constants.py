"""Checks on the LO meson axial currents and their normalization."""
import unittest
import sympy as sp
from derive_lo_meson_decay_constants import derive


class TestMesonDecayConstants(unittest.TestCase):
    def test_generic_current(self):
        f_pi, derivative_meson, axial_source, _, current = derive()
        zero_source = {source: 0 for source in axial_source}
        self.assertEqual(current.subs(zero_source), -f_pi * derivative_meson)

    def test_charged_and_mixed_neutral(self):
        charged = sp.sqrt(2) * sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])
        angle = sp.symbols('theta', real=True)
        lambda_3 = sp.diag(1, -1, 0)
        lambda_8 = sp.diag(1, 1, -2) / sp.sqrt(3)
        neutral = sp.cos(angle) * lambda_3 + sp.sin(angle) * lambda_8
        for generator in (charged, neutral):
            self.assertEqual(sp.simplify(sp.trace(generator.H * generator)), 2)
            f_pi, _, _, _, _ = derive()
            self.assertEqual(sp.simplify(sp.trace(generator.H * f_pi * generator) / 2), f_pi)


if __name__ == '__main__':
    unittest.main()
