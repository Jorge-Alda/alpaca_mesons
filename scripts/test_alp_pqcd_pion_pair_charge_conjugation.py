"""Checks for the charged-pion vector-current edge parity."""

import unittest
import sympy as sp

from derive_alp_pqcd_pion_pair_charge_conjugation import derive


class PionPairChargeConjugationTests(unittest.TestCase):
    def test_vector_current_is_odd_and_pair_contraction_zero(self):
        s12, s13, bachelor, pair, vector, exchanged, _ = derive()
        self.assertEqual(bachelor, (s12 - s13) / 2)
        self.assertEqual(pair, 0)
        self.assertEqual(sp.simplify(vector + exchanged), 0)

    def test_nonzero_vector_coefficient_conflicts_with_even_amplitude(self):
        *_, condition = derive()
        self.assertEqual(condition, [0])


if __name__ == '__main__':
    unittest.main()
