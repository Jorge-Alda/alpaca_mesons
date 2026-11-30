"""Checks on the charged-pion hard-edge diagnostic."""

import unittest

from derive_alp_pqcd_three_pion_edge_residue import edge_invariants, normalized_residue


class ChargedPionEdgeTests(unittest.TestCase):
    def test_edge_invariants(self):
        s12, s23 = edge_invariants(0.01, 0.2)
        self.assertAlmostEqual(s12, 0.198)
        self.assertAlmostEqual(s23, 0.01)

    def test_nonzero_even_hard_edge(self):
        first = normalized_residue(0.001, 0.3, 16)
        exchanged = normalized_residue(0.001, 0.7, 16)
        self.assertGreater(abs(first), 1e-6)
        self.assertLess(abs(first - exchanged) / abs(first), 1e-9)

    def test_hard_edge_has_nonconstant_even_angular_dependence(self):
        off_center = normalized_residue(0.001, 0.2, 16)
        center = normalized_residue(0.001, 0.5, 16)
        self.assertGreater(abs(off_center - center) / abs(center), 0.15)


if __name__ == '__main__':
    unittest.main()
