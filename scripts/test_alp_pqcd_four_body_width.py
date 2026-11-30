"""Independent phase-space checks for supplied four-pseudoscalar amplitudes."""

import math
import unittest

import numpy as np
from scipy.integrate import dblquad

from derive_alp_pqcd_four_body_width import (
    SuppliedFourPseudoscalarAmplitude, integrate_four_body_width,
)


class FourBodyWidthTests(unittest.TestCase):
    @staticmethod
    def constant_scalar(invariants):
        return np.ones(invariants.shape[:-1])

    def test_massless_constant_scalar_against_angular_integral(self):
        # Integrate the three angles analytically, then the pair masses
        # independently using adaptive two-dimensional quadrature.
        def invariant_integrand(second_pair, first_pair):
            kallen = (1 - first_pair - second_pair)**2 - 4 * first_pair * second_pair
            return first_pair * second_pair * max(0.0, kallen)**1.5

        integral, _ = dblquad(invariant_integrand, 0, 1, 0,
                              lambda first_pair: (1 - math.sqrt(first_pair))**2,
                              epsabs=1e-9, epsrel=1e-9)
        expected = integral / (1179648 * math.pi**5)
        amplitude = SuppliedFourPseudoscalarAmplitude(
            1.0, (0.0, 0.0, 0.0, 0.0), 1, self.constant_scalar,
        )
        width, result = integrate_four_body_width(amplitude, relative_tolerance=2e-4)
        self.assertEqual(result.status, "converged")
        self.assertAlmostEqual(width / expected, 1.0, delta=6e-4)

    def test_threshold(self):
        amplitude = SuppliedFourPseudoscalarAmplitude(
            4.0, (1.0, 1.0, 1.0, 1.0), 1, self.constant_scalar,
        )
        self.assertEqual(integrate_four_body_width(amplitude), (0.0, None))


if __name__ == "__main__":
    unittest.main()
