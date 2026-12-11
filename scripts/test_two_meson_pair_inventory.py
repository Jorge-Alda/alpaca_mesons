"""Check particle assignments, pair completeness and exact charge filtering."""

import unittest
from collections import Counter

from derive_two_meson_pair_inventory import MESONS, meson_pairs, pair_creation_operators


class TestPhysicalMesonPairs(unittest.TestCase):
    def test_each_unordered_pair_occurs_once(self):
        pairs = meson_pairs()
        self.assertEqual(len(pairs), 45)
        self.assertEqual(len({frozenset((first, second)) for first, second, *_ in pairs}), 45)
        self.assertEqual(sum(first == second for first, second, *_ in pairs), 9)

    def test_charge_conjugation_is_involutive(self):
        for particle, (charge, strangeness, conjugate) in MESONS.items():
            conjugate_charge, conjugate_strangeness, double_conjugate = MESONS[conjugate]
            self.assertEqual((conjugate_charge, conjugate_strangeness), (-charge, -strangeness))
            self.assertEqual(double_conjugate, particle)

    def test_charge_sector_counts(self):
        counts = Counter(charge for _, _, charge, _, _ in meson_pairs())
        self.assertEqual(counts, {-2: 3, -1: 10, 0: 19, 1: 10, 2: 3})

    def test_strange_assignments(self):
        self.assertEqual(MESONS[r"K^+"][1], 1)
        self.assertEqual(MESONS[r"K^0"][1], 1)
        self.assertEqual(MESONS[r"\bar K^0"][1], -1)

    def test_neutral_operators_have_correct_flavour(self):
        self.assertEqual(pair_creation_operators(0, 0), ([('u', 'u'), ('d', 'd'), ('s', 's')], True))
        self.assertEqual(pair_creation_operators(0, 1), ([('d', 's')], False))
        self.assertEqual(pair_creation_operators(0, -1), ([('s', 'd')], False))

    def test_charged_and_exotic_operators(self):
        self.assertEqual(pair_creation_operators(1, 0), ([('u', 'd')], False))
        self.assertEqual(pair_creation_operators(1, 1), ([('u', 's')], False))
        self.assertEqual(pair_creation_operators(-1, -1), ([('s', 'u')], False))
        for charge in (-2, 2):
            for strangeness in range(-2, 3):
                self.assertEqual(pair_creation_operators(charge, strangeness), ([], False))
        for charge in (-1, 0, 1):
            for strangeness in (-2, 2):
                self.assertEqual(pair_creation_operators(charge, strangeness), ([], False))


if __name__ == "__main__":
    unittest.main()
