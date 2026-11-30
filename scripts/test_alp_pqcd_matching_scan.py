"""Checks on supplied-input matching scans and joins."""

import unittest
from dataclasses import replace

from derive_alp_pqcd_matching_scan import MatchingSample, assess_sample, join_amplitudes, join_widths, scan_matching


class MatchingScanTests(unittest.TestCase):
    def setUp(self):
        self.sample = MatchingSample(10.0, True, (1.0, 2.0), (1.5, 2.5), 9.0, 0.9, 0.4)

    def test_each_physical_criterion_can_exclude_a_point(self):
        self.assertEqual(assess_sample(self.sample, 8.0), "overlap")
        for altered in (
            replace(self.sample, low_energy_valid=False),
            replace(self.sample, hard_width_band=(3.0, 4.0)),
            replace(self.sample, minimum_pair_invariant=7.9),
            replace(self.sample, largest_alpha_s=1.0),
            replace(self.sample, large_alpha_s_fraction=0.5),
        ):
            self.assertEqual(assess_sample(altered, 8.0), "no_overlap")

    def test_missing_input_and_lowest_tested_mass(self):
        missing = replace(self.sample, alp_mass=5.0, largest_alpha_s=None)
        later = replace(self.sample, alp_mass=12.0)
        results, lowest = scan_matching([later, missing, self.sample], 8.0)
        self.assertEqual(results, [(5.0, "unavailable"), (10.0, "overlap"), (12.0, "overlap")])
        self.assertEqual(lowest, 10.0)
        self.assertIsNone(scan_matching([missing], 8.0)[1])

    def test_complex_amplitude_and_width_joins_preserve_endpoints(self):
        low, high = 1.0 + 2.0j, 3.0 - 1.0j
        self.assertEqual(join_amplitudes(low, high, 0.0), low)
        self.assertEqual(join_amplitudes(low, high, 1.0), high)
        self.assertEqual(join_amplitudes(low, high, 0.5), 2.0 + 0.5j)
        self.assertEqual(join_widths(1.0, 3.0, 0.5), 2.0)
        with self.assertRaises(ValueError):
            join_amplitudes(low, high, 1.1)


if __name__ == "__main__":
    unittest.main()
