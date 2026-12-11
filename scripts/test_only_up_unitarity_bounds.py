"""Checks of the only-up high-energy unitarity bounds."""
import math
import unittest

from scripts.implementation.only_up_decays import unitarity_bounds
from scripts.implementation.only_up_inputs import B_ZERO, PION_DECAY_CONSTANT, UP_MASS


class UnitarityBoundsTest(unittest.TestCase):
    def test_meson_bounds_saturate_primary_partial_wave(self):
        bounds = unitarity_bounds(0.)
        for name, coefficient in [('a_P3_to_P3_P3', math.sqrt(2)/(32*math.pi)),
                                  ('a_P3_to_pi_plus_pi_minus', 1/(48*math.pi))]:
            f_a = math.sqrt(2)*UP_MASS/bounds[name]
            self.assertAlmostEqual(coefficient*B_ZERO*UP_MASS/(f_a*PION_DECAY_CONSTANT), .5)
        self.assertEqual(bounds['combined'], bounds['a_P3_to_P3_P3'])

    def test_radial_channel_limit(self):
        self.assertEqual(unitarity_bounds(4*math.pi)['a_sigma'], math.inf)
        self.assertIsNone(unitarity_bounds(4*math.pi + 0.01)['combined'])


if __name__ == '__main__':
    unittest.main()
