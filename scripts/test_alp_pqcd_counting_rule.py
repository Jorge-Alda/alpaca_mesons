"""Unit tests for the dimensional counting rule of exclusive ALP decays.

Run: .venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_counting_rule.py
"""
import contextlib
import io
import unittest

import sympy as sp

from derive_alp_pqcd_counting_rule import CHANNELS, alp_mass, derive


class CountingRuleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with contextlib.redirect_stdout(io.StringIO()):
            cls.results = derive()
        cls.n = cls.results["symbols"]["n"]
        cls.N = cls.results["symbols"]["N"]

    def test_amplitude_dimension(self):
        self.assertEqual(sp.expand(self.results["amplitude_dimension"] - (3 - self.n)), 0)

    def test_decay_constant_dimension(self):
        valence_number = sp.Symbol("N_i", integer=True, positive=True)
        dimension = self.results["decay_constant_dimension"]
        self.assertEqual(sp.expand(dimension - (valence_number - 1)), 0)
        self.assertEqual(dimension.subs(valence_number, 2), 1)  # f_pi, f_V
        self.assertEqual(dimension.subs(valence_number, 3), 2)  # f_N in GeV^2
        self.assertEqual(dimension.subs(valence_number, 1), 0)  # elementary field

    def test_amplitude_power(self):
        self.assertEqual(sp.expand(self.results["amplitude_power"] - (4 - self.N)), 0)

    def test_width_power(self):
        self.assertEqual(sp.expand(self.results["width_power"] - (3 - 2 * self.N + 2 * self.n)), 0)

    def test_width_dimension_is_one_for_general_n_and_N(self):
        self.assertEqual(self.results["width_dimension"], 1)
        self.assertEqual(self.results["width_dimension_from_monomial"], 1)

    def test_phase_space_power_and_constant(self):
        phase_space = self.results["phase_space"]
        n = phase_space["number_of_final_particles"]
        self.assertEqual(sp.expand(phase_space["mass_power"] - (2 * n - 4)), 0)
        self.assertEqual(sp.expand(phase_space["counting_dimension"] - phase_space["mass_power"]), 0)
        standard = ((2 * sp.pi)**(4 - 3 * n) * (sp.pi / 2)**(n - 1)
                    / (sp.factorial(n - 1) * sp.factorial(n - 2)))
        self.assertEqual(sp.simplify(sp.gammasimp(phase_space["phase_space_constant"] / standard)), 1)
        self.assertEqual(phase_space["two_body_massless"], 1 / (8 * sp.pi))

    def test_three_body_phase_space_matches_repository_normalization(self):
        phase_space = self.results["phase_space"]
        n = phase_space["number_of_final_particles"]
        self.assertEqual(sp.simplify(phase_space["phase_space"].subs(n, 3)
                                     - phase_space["repository_three_body"]), 0)

    def test_every_channel_has_unit_width_dimension(self):
        for name, result in self.results["channels"].items():
            with self.subTest(channel=name):
                self.assertEqual(result["width_dimension"], 1)
                self.assertEqual(result["amplitude_dimension"], result["expected_amplitude_dimension"])
                self.assertEqual(result["width_power"], result["width_power_from_monomial"])

    def test_channel_assignments_and_powers(self):
        expected = {
            "a -> P P P": (3, 6, -3),
            "a -> gamma P P": (3, 5, -1),
            "a -> V P P": (3, 6, -3),
            "a -> P P P P": (4, 8, -5),
            "a -> B Bbar": (2, 6, -5),
            "a -> H_1 H_2 (two mesons)": (2, 4, -1),
            "a -> gamma gamma": (2, 2, 3),
            "a -> l+ l-": (2, 2, 3),
        }
        self.assertEqual(set(expected), set(CHANNELS))
        for name, (n_value, N_value, width_power) in expected.items():
            result = self.results["channels"][name]
            with self.subTest(channel=name):
                self.assertEqual((result["n"], result["N"], result["width_power"]),
                                 (n_value, N_value, width_power))

    def test_photon_pair_matches_existing_width_record(self):
        # memory/alp/lepton-pair/alp-lepton-pair-normalization.md:
        # Gamma(a -> gamma gamma) = pi alpha^2 |F_agg|^2 s^(3/2) / 4, with s = m_a^2.
        form_factor, alpha = sp.symbols("F_agg alpha_em", positive=True)
        record_width = sp.pi * alpha**2 * form_factor**2 * (alp_mass**2)**sp.Rational(3, 2) / 4
        record_power = sp.degree(record_width, alp_mass)
        self.assertEqual(record_power, self.results["channels"]["a -> gamma gamma"]["width_power"])


if __name__ == "__main__":
    unittest.main()
