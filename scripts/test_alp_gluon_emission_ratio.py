#!/usr/bin/env python3
"""Unit tests of derive_alp_gluon_emission_ratio.py.

Invocation (the hadronic tests are skipped without the `parton` package):
    python3 scripts/test_alp_gluon_emission_ratio.py
"""

import importlib.util
import unittest

import numpy as np

import derive_alp_gluon_emission_ratio as calculation
import derive_alp_parton_amplitudes as amplitudes
import evaluate_alp_parton_production_rates as rates


class PartonicRatioTest(unittest.TestCase):
    def test_symbolic_identities(self):
        for name, difference in calculation.symbolic_differences().items():
            with self.subTest(name):
                self.assertEqual(difference, 0)

    def test_ratios_against_diagrams(self):
        """ALP: Feynman diagrams; QCD: closed forms tested in the rates script."""
        for energy, cosine in ((2.0, 0.3), (7.0, -0.85), (40.0, 0.97)):
            p1, p2, alp, _ = amplitudes.two_to_two_momenta(energy, 0.0, cosine)
            s = energy**2
            t, u = (amplitudes.dot(p - alp, p - alp) for p in (p1, p2))
            self.assertAlmostEqual(t * u / s, s * (1 - cosine**2) / 4, places=8)
            qcd = (4 * np.pi) ** 2 * np.array([
                rates.qcd_gluons(s, t, u),
                rates.qcd_quark_gluon(s, u, t),  # squared transfer between the quarks is u
                rates.qcd_annihilation_to_gluons(s, t, u),
            ])
            ratio = amplitudes.numerical_squared_amplitudes(energy, 0.0, cosine) / qcd
            np.testing.assert_allclose(ratio, calculation.emission_ratios(s, t, u), rtol=1e-8)

    def test_ranges_of_denominators(self):
        t = -np.linspace(1e-9, 1 - 1e-9, 2001)
        values = calculation.angular_denominators(1.0, t, -1 - t)
        for value, lower, upper in zip(values, (3 / 4, 4 / 9, 7 / 36), (1, 1, 4 / 9)):
            self.assertAlmostEqual(value.min(), lower, places=6)
            self.assertAlmostEqual(value.max(), upper, places=6)

    def test_mass_correction_of_amplitudes(self):
        s, squared_transverse_momentum, squared_mass = 1.0, 0.15, 1e-5

        def invariants(mass_squared):
            total = mass_squared - s
            root = np.sqrt(total**2 - 4 * s * squared_transverse_momentum)
            return (total + root) / 2, (total - root) / 2

        t, u = invariants(squared_mass)
        t0, u0 = invariants(0.0)
        gluons = amplitudes.squared_gg_to_ag(s, t, u, squared_mass) / amplitudes.squared_gg_to_ag(s, t0, u0, 0)
        quarks = amplitudes.squared_qqbar_to_ag(s, t, u) / amplitudes.squared_qqbar_to_ag(s, t0, u0)
        self.assertAlmostEqual((gluons - 1) / squared_mass, -2 * 0.7 / 0.85**2, places=3)
        self.assertAlmostEqual((quarks - 1) / squared_mass, -2 / 0.7, places=3)


@unittest.skipUnless(importlib.util.find_spec("parton"), "needs the parton package")
class HadronicSpectrumTest(unittest.TestCase):
    points = ((10.0, 0.0), (30.0, 3.0))

    def test_against_existing_code(self):
        for point in self.points:
            np.testing.assert_allclose(
                calculation.hadronic_spectra(*point)[0],
                calculation.spectrum_from_recoil_rapidity(*point),
                rtol=1e-3,
            )

    def test_convergence(self):
        for point in self.points:
            np.testing.assert_allclose(
                calculation.hadronic_spectra(*point, nodes=100),
                calculation.hadronic_spectra(*point, nodes=300),
                rtol=2e-3,
            )

    def test_gluon_spectrum_against_existing_jets(self):
        """The sum of the three channels is the gluon part of the LO jet spectrum."""
        for transverse_momentum, rapidity in self.points:
            jets = rates.transverse_momentum_spectra(
                transverse_momentum, 1.0, rapidity_nodes=(1,), recoil_nodes=200,
                rapidity_intervals=((rapidity - 0.5, rapidity + 0.5),),
            )[0, 0]
            gluon = calculation.hadronic_spectra(transverse_momentum, rapidity)[1].sum()
            self.assertAlmostEqual(gluon / jets, 1, delta=1e-3)

    def test_bounds_on_hadronic_ratio(self):
        for point in self.points:
            means = calculation.mean_inverse_denominators(*point)
            for mean, lower, upper in zip(means, (1, 1, 9 / 4, 1), (4 / 3, 9 / 4, 36 / 7, 36 / 7)):
                self.assertTrue(lower < mean < upper)

    def test_mass_correction_is_quadratic(self):
        massless = calculation.spectrum_from_recoil_rapidity(10.0, 0.0).sum()
        changes = [
            calculation.spectrum_from_recoil_rapidity(10.0, 0.0, mass).sum() / massless - 1
            for mass in (0.5, 1.0)
        ]
        self.assertAlmostEqual(changes[1] / changes[0], 4, delta=0.2)


if __name__ == "__main__":
    unittest.main()
