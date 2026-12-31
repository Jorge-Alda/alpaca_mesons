#!/usr/bin/env python3
"""Unit tests of evaluate_alp_measured_meson_comparison.py.

Invocation (system interpreter that provides the `parton` package), from scripts/:
    python3 -m unittest test_alp_measured_meson_comparison
The classes MeasuredSpectraTest, PartonEmissionTest and ComparisonTest are
independent and can run in parallel, e.g.
    python3 -m unittest test_alp_measured_meson_comparison.ComparisonTest
"""

import re
import unittest
from unittest import mock

import numpy as np
from scipy.integrate import quad
from scipy.special import beta

import evaluate_alp_measured_meson_comparison as calculation
from evaluate_alp_measured_meson_comparison import FORWARD, MIDRAPIDITY, MORE_FORWARD, WINDOWS

LHCB_SOURCE = calculation.REPOSITORY / "memory/sources/LHCb:2023iyw/src/main.tex"


class MeasuredSpectraTest(unittest.TestCase):
    def test_alice_conversion_and_published_fit(self):
        """Values at the measured points and data/fit range quoted in the extract."""
        eta = calculation.measured_spectra(MIDRAPIDITY)[0]
        np.testing.assert_allclose(eta(10.9141), 2 * np.pi * 10.9141 * 16813.3, rtol=1e-12)
        ratio = eta.values / eta.reference(eta.transverse_momenta)
        self.assertGreater(ratio.min(), 0.855)
        self.assertLess(ratio.max(), 1.105)

    def test_thesis_fits(self):
        """Quoted data/fit ranges at the bin midpoints, which test the reading of the formula."""
        table = calculation.read_table("Glimos:2026zko/etaprime-invariant-xsec-13tev.csv")
        momenta = table["pt_centre"]
        ratio = 2 * np.pi * momenta * table["value"] / calculation.thesis_etaprime_fit(momenta)
        np.testing.assert_allclose([ratio.min(), ratio.max()], [0.99, 1.29], atol=0.01)
        eta = calculation.measured_spectra(MIDRAPIDITY)[0]
        fit = calculation.tsallis_spectrum(
            eta.transverse_momenta, 17.13e9, 0.219, 6.22, calculation.ETA_MASS
        )
        np.testing.assert_allclose(
            [(eta.values / fit).min(), (eta.values / fit).max()], [0.69, 1.29], atol=0.01
        )

    def test_tsallis_normalisation(self):
        integral = quad(
            lambda p: calculation.tsallis_spectrum(p, 2.5, 0.2, 6.5, 0.548), 0, np.inf, epsrel=1e-10
        )[0]
        self.assertAlmostEqual(integral, 2.5, places=7)

    def test_bin_averages_are_reproduced(self):
        """The interpolated spectra averaged over each bin give back the tabulated values.

        The interpolation goes through points that scatter, so the deviation is
        compared with the total error of each bin; 0.6 of it is allowed.
        """
        cases = [
            (MIDRAPIDITY, 0, "ALICE:2024vgi/eta-invariant-xsec-13tev.csv", None),
            (MIDRAPIDITY, 1, "Glimos:2026zko/etaprime-invariant-xsec-13tev.csv", None),
        ]
        for window, rapidity_low in ((FORWARD, 2.5), (MORE_FORWARD, 3.0)):
            cases += [
                (window, 0, "LHCb:2023iyw/eta-dsdpt-pp13tev.csv", rapidity_low),
                (window, 1, "LHCb:2023iyw/etaprime-dsdpt-pp13tev.csv", rapidity_low),
            ]
        for window, meson, path, rapidity_low in cases:
            table = calculation.read_table(path, rapidity_low)
            spectrum = calculation.measured_spectra(window)[meson]
            for low, high, value, error in zip(
                table["pt_low"], table["pt_high"], table["value"], spectrum.relative_errors
            ):
                with self.subTest(path=path, window=window, low=low):
                    if window == MIDRAPIDITY:
                        average = calculation.bin_average(
                            lambda p: spectrum(p) / (2 * np.pi * p), low, high, 40
                        )
                    else:
                        average = calculation.bin_average(spectrum, low, high, 40) / 1e9
                    self.assertAlmostEqual(average / value, 1, delta=0.6 * error)

    def test_forward_fit_quality(self):
        for rapidity_low in (2.5, 3.0):
            table = calculation.read_table("LHCb:2023iyw/eta-dsdpt-pp13tev.csv", rapidity_low)
            _, chi_squared = calculation.fit_forward_eta(table)
            self.assertLess(chi_squared, len(table["value"]) - 3)

    def test_forward_eta_over_pion(self):
        """Plateau of LHCb:2023iyw above 3 GeV: 0.407 (2.5 < y < 3.5) and 0.385 (3 < y < 4)."""
        for window, plateau in ((FORWARD, 0.407), (MORE_FORWARD, 0.385)):
            momenta, ratio, _ = calculation.measured_spectra(window)[2]
            numbers = np.array(
                calculation.FORWARD_ETA_OVER_PION[window].split(), float
            ).reshape(-1, 3)
            selected = momenta > 3
            weights = numbers[selected, 1] ** -2
            self.assertAlmostEqual(np.average(ratio[selected], weights=weights), plateau, delta=0.006)

    @unittest.skipUnless(LHCB_SOURCE.exists(), "source of LHCb:2023iyw not downloaded")
    def test_forward_eta_over_pion_transcription(self):
        text = LHCB_SOURCE.read_text()
        for window, label in ((FORWARD, "forward"), (MORE_FORWARD, "backward")):
            before = text[: text.index(r"\label{tab:etapi0_%s}" % label)]
            rows = before[before.rindex(r"\begin{tabular}") :].splitlines()
            values = [
                re.findall(r"\d+\.\d+", row.split("&")[2]) for row in rows if row.count(r"\pm") == 6
            ]
            np.testing.assert_array_equal(
                np.array(values, float).ravel(),
                np.array(calculation.FORWARD_ETA_OVER_PION[window].split(), float),
            )

    def test_comparison_with_8_tev(self):
        """ALICE:2017ryd: the 13 TeV spectrum is larger, increasingly with p_T, by less than 3."""
        table = calculation.read_table("ALICE:2017ryd/eta-invariant-xsec-8tev.csv")
        momenta = table["pt_centre"]
        ratio = calculation.measured_spectra(MIDRAPIDITY)[0](momenta) / (
            2 * np.pi * momenta * table["value"]
        )
        low, high = ratio[(momenta > 2) & (momenta < 5)], ratio[momenta > 10]
        self.assertGreater(low.mean(), 1.0)
        self.assertGreater(high.mean(), low.mean())
        self.assertLess(high.mean(), 3.0)

    def test_etaprime_extrapolation_is_constant_ratio(self):
        for window in WINDOWS:
            first = calculation.measured_spectra(window)[1].transverse_momenta[0]
            momenta = np.array([1.6, 2.0, 0.999999 * first, 1.000001 * first])
            _, eta, etaprime = calculation.meson_spectra(window, momenta)
            np.testing.assert_allclose(etaprime / eta, (etaprime / eta)[0], rtol=1e-4)

    def test_error_shift(self):
        """At a measured point the shift is the total error; pi0 moves with eta and eta/pi0."""
        eta = calculation.measured_spectra(MIDRAPIDITY)[0]
        index = 10
        momentum = eta.transverse_momenta[index]
        expected = np.sqrt((21235.7**2 + 37357**2) / 868446**2 + 0.016**2)
        self.assertAlmostEqual(eta(momentum, 1.0) / eta(momentum) - 1, expected, places=10)
        spectra = [calculation.meson_spectra(MIDRAPIDITY, momentum, shift) for shift in (-1, 0, 1)]
        self.assertTrue(np.all(np.diff(spectra, axis=0) > 0))


class PartonEmissionTest(unittest.TestCase):
    def test_against_integration_over_momentum_fraction(self):
        """d2sigma/(dp_T dy) at sqrt(s) = 13 TeV by adaptive integration over x_1."""
        rates = calculation.parton_rates
        energy = calculation.COLLISION_ENERGY
        for momentum, mass, jets in ((5.0, 0.65, False), (12.0, 0.25, False), (12.0, 0.0, True)):
            transverse_mass = np.hypot(momentum, mass)
            scale = float(rates.allowed_scale(transverse_mass))
            coupling = (
                (4 * np.pi * float(rates.strong_coupling(scale))) ** 2
                if jets
                else float(rates.strong_coupling(scale)) ** 3 / rates.ALP_DECAY_CONSTANT**2
            )

            def integrand(logarithm, rapidity):
                first = np.exp(logarithm)
                denominator = first * energy**2 - energy * transverse_mass * np.exp(rapidity)
                second = (
                    first * energy * transverse_mass * np.exp(-rapidity) - mass**2
                ) / denominator
                if not 0 < second < 1:
                    return 0.0
                s = first * second * energy**2
                t = mass**2 - first * energy * transverse_mass * np.exp(-rapidity)
                u = mass**2 - second * energy * transverse_mass * np.exp(rapidity)
                gluon, quarks, antiquarks = rates.parton_densities(np.array([first, second]), scale)
                densities = [
                    (gluon[[i]], quarks[:, [i]], antiquarks[:, [i]]) for i in range(2)
                ]
                if jets:
                    summed = rates.jet_luminosity_sum(*densities, s, t, u, 5)
                else:
                    summed = rates.alp_luminosity_sum(*densities, s, t, u, mass)
                # f1 f2 dx1 = (x1 f1)(x2 f2) dln(x1) / x2
                return summed.sum() / second * s / denominator / (16 * np.pi * s**2)

            for index, (lower, upper) in enumerate(calculation.INTEGRATION_INTERVALS):
                if index == 1 and jets:
                    continue
                points, weights = np.polynomial.legendre.leggauss(3)
                total = 0.0
                for point, weight in zip(points, weights):
                    rapidity = (lower + upper) / 2 + (upper - lower) / 2 * point
                    smallest = (
                        energy * transverse_mass * np.exp(rapidity) - mass**2
                    ) / (energy**2 - energy * transverse_mass * np.exp(-rapidity))
                    total += weight / 2 * quad(
                        integrand, np.log(smallest), 0, args=(rapidity,), epsrel=1e-4, limit=200
                    )[0]
                expected = rates.PICOBARN * 2 * momentum * coupling * total
                result = calculation.parton_level_spectra(momentum, 1.0, None if jets else mass)[index]
                self.assertAlmostEqual(result / expected, 1, delta=3e-3)

    def test_quadrature_convergence(self):
        for momentum in (1.5, 3.0, 10.0, 50.0):
            for mass in (0.25, None):
                np.testing.assert_allclose(
                    calculation.parton_level_spectra(momentum, 1.0, mass),
                    calculation.parton_level_spectra(momentum, 1.0, mass, 0, 8, 90),
                    rtol=4e-3,
                )

    def test_consistency_with_wide_intervals(self):
        """Windows that tile 0 < y < 5 at 13.6 TeV add up to the default intervals."""
        rates = calculation.parton_rates
        default = rates.transverse_momentum_spectra(7.0, 1.0, 0.25)
        tiles = rates.transverse_momentum_spectra(
            7.0, 1.0, 0.25, rapidity_nodes=(6,) * 5,
            rapidity_intervals=((0, 1), (1, 2), (2, 3), (3, 4), (4, 5)),
        )
        np.testing.assert_allclose(tiles[:2].sum(0), default[0], rtol=2e-3)
        np.testing.assert_allclose(tiles[2:].sum(0), default[1], rtol=2e-3)

    def test_interpolation(self):
        for window in WINDOWS:
            for momentum in (2.37, 4.9, 9.9, 33.0):
                for factor in calculation.parton_rates.SCALE_FACTORS:
                    self.assertAlmostEqual(
                        calculation.interpolated_emission(window, momentum, 0.25, factor)
                        / calculation.parton_emission(window, momentum, 0.25, factor),
                        1,
                        delta=5e-3,
                    )

    def test_mean_of_replicas(self):
        """Member 0 is the average of the replicas; the emission is nearly linear in it."""
        values = np.array(
            [
                calculation.parton_level_spectra(10.0, 1.0, 0.25, member, 2, 24)
                for member in range(101)
            ]
        )
        np.testing.assert_allclose(values[1:].mean(0), values[0], rtol=5e-3)

    def test_integrated_emission(self):
        """Differences between cuts against a quadrature of the interpolated spectrum."""
        results = calculation.integrated_emission(0.25, 1.0)
        for index, window in enumerate(WINDOWS):
            for row, (low, high) in enumerate(zip(calculation.CUTS[:-1], calculation.CUTS[1:])):
                momenta = np.geomspace(low, high, 400)
                expected = calculation.WINDOW_WIDTHS[window] * np.trapezoid(
                    calculation.interpolated_emission(window, momenta, 0.25), momenta
                )
                self.assertAlmostEqual(
                    (results[row, index] - results[row + 1, index]) / expected, 1, delta=5e-3
                )


class ComparisonTest(unittest.TestCase):
    def test_pole_estimate_by_hand(self):
        """eta point at 10.9141 GeV with the contents of the content record."""
        momentum, contents = 10.9141, np.array([0.01361, 1.0351, 0.3642])
        np.testing.assert_allclose(calculation.squared_contents(0.25), contents, rtol=2e-3)
        eta = 2 * np.pi * momentum * 16813.3
        pion_ratio = np.interp(np.log(momentum), np.log([9, 11]), [0.472669, 0.494668])
        etaprime = float(calculation.measured_spectra(MIDRAPIDITY)[1](momentum))
        expected = 9.3e-5**2 * (contents @ [eta / pion_ratio, eta, etaprime])
        self.assertAlmostEqual(
            float(calculation.pole_estimate(MIDRAPIDITY, momentum, 0.25)) / expected, 1, delta=2e-3
        )

    def test_measured_eta_mass(self):
        """Contents of variation (a) in the content record."""
        for mass, content in ((0.05, 0.621), (0.25, 0.778), (0.4, 1.319), (0.65, 1.510), (0.85, 0.438)):
            varied = calculation.squared_contents(mass, True)
            self.assertAlmostEqual(np.sqrt(varied[1]), content, delta=6e-4)
            np.testing.assert_allclose(varied[[0, 2]], calculation.squared_contents(mass)[[0, 2]])

    def test_ratio_independent_of_decay_constant(self):
        def ratio():
            calculation.parton_level_spectra.cache_clear()
            return calculation.parton_emission(FORWARD, 5.0, 0.4) / calculation.pole_estimate(
                FORWARD, 5.0, 0.4
            )

        reference = ratio()
        with mock.patch.object(calculation.parton_rates, "ALP_DECAY_CONSTANT", 37.0):
            self.assertAlmostEqual(ratio() / reference, 1, places=12)
        with mock.patch.object(calculation.parton_rates, "GLUON_COUPLING", 0.3):
            self.assertAlmostEqual(ratio() / reference, 1, places=12)
        calculation.parton_level_spectra.cache_clear()

    def test_crossing(self):
        """Equality at the crossing and larger emission at every higher measured p_T."""
        for window in WINDOWS:
            for mass in (0.25, 0.85):
                crossing = calculation.crossing_momentum(window, mass)
                momenta = np.geomspace(crossing, calculation.largest_measured_momentum(window), 40)
                ratio = calculation.interpolated_emission(window, momenta, mass)
                ratio = ratio / calculation.pole_estimate(window, momenta, mass)
                self.assertAlmostEqual(ratio[0], 1, places=4)
                self.assertTrue(np.all(ratio[1:] > 1))

    def test_least_favourable_combination(self):
        """At its crossing the smallest ratio is 1, and every combination is covered."""
        window, mass = MIDRAPIDITY, 0.65
        options = calculation.unfavourable_options(window, 1.0)
        self.assertEqual(len(options), 12)
        crossings = [calculation.crossing_momentum(window, mass, **option) for option in options]
        highest = max(crossings)
        self.assertAlmostEqual(calculation.smallest_ratio(window, highest, mass, 1.0), 1, places=3)
        self.assertGreater(highest, calculation.crossing_momentum(window, mass, error_shift=1.0))

    def test_pole_dominated_intervals(self):
        """Near the eta pole, against m_a^2 = m_eta^2 -+ residue sqrt((f_pi/f_a)^2 sigma_eta/emission)."""
        momentum = 20.0
        intervals = calculation.pole_dominated_intervals(MIDRAPIDITY, momentum)
        eta = calculation.meson_spectra(MIDRAPIDITY, momentum)[1]
        emission = calculation.parton_emission(MIDRAPIDITY, momentum, 0.25)
        half_width = 0.18480 * np.sqrt(9.3e-5**2 * eta / emission)
        expected = np.sqrt(0.49410**2 + np.array([-half_width, half_width]))
        np.testing.assert_allclose(intervals[1], expected, atol=2e-4)

    def test_integrated_pole_estimate(self):
        """eta part against a sum over the bins of the ALICE and LHCb tables, above 2 GeV."""
        for window, path, rapidity_low in (
            (MIDRAPIDITY, "ALICE:2024vgi/eta-invariant-xsec-13tev.csv", None),
            (FORWARD, "LHCb:2023iyw/eta-dsdpt-pp13tev.csv", 2.5),
        ):
            table = calculation.read_table(path, rapidity_low)
            width = table["pt_high"] - table["pt_low"]
            if window == MIDRAPIDITY:
                middle = (table["pt_high"] + table["pt_low"]) / 2
                contributions = 2 * np.pi * middle * width * table["value"] * 1.6
            else:
                contributions = width * table["value"] * 1e9
            total = contributions[table["pt_low"] >= 2].sum()
            weight = calculation.squared_contents(0.25)[1] * 9.3e-5**2
            result = calculation.integrated_pole_estimate(
                window, 0.25, 2.0, selected_mesons=(0, 1, 0)
            )
            self.assertAlmostEqual(result / (weight * total), 1, delta=0.03)

    def test_fraction_below_cut(self):
        """eta only: against direct integrals of the eta spectrum."""
        fraction, density = calculation.pole_estimate_fraction_below(
            2.0, 0.25, selected_mesons=(0, 1, 0)
        )
        below = calculation.midrapidity_eta_yield(0, 2)
        total = below + calculation.midrapidity_eta_yield(2, 200)
        self.assertAlmostEqual(fraction, below / total, delta=1e-3)
        weight = calculation.squared_contents(0.25)[1] * 9.3e-5**2
        self.assertAlmostEqual(density / (weight * total * 1e9), 1, delta=2e-3)

    def test_fragmentation_of_a_power_law(self):
        """For p_T^-n the convolution is (b + 1) B(n - 1, b + 1) p_T^-n."""
        for power, falloff in ((4.0, 2.0), (5.5, 3.0)):
            result = calculation.unit_fragmentation_spectrum(lambda p: p**-power, 6.0, falloff)
            expected = (falloff + 1) * beta(power - 1, falloff + 1) * 6.0**-power
            self.assertAlmostEqual(result / expected, 1, delta=1e-3)

    def test_momentum_sum_rule(self):
        """pi0+eta+eta' stay below LO jets, also where the bound itself is not derived.

        The derivation needs jets that fall faster than p_T^-2 at all higher p_T. This
        holds from 5 GeV for scale factors 1 and 2, but only from 7 GeV (6 GeV is
        enough) for 0.5: there the PDFs close to their lowest scale flatten the jets.
        """
        for window in WINDOWS:
            for factor in calculation.parton_rates.SCALE_FACTORS:
                for momentum in (1.6, 2.0, 3.0, 5.0, 9.0):
                    self.assertLess(
                        calculation.meson_spectra(window, momentum).sum(),
                        calculation.jet_spectrum(window, momentum, factor),
                    )
                for momentum in (7.0, 9.0, 20.0) if factor == 0.5 else (5.0, 7.0, 9.0, 20.0):
                    self.assertGreater(calculation.jet_spectral_index(window, momentum, factor), 2)
        self.assertLess(calculation.jet_spectral_index(MIDRAPIDITY, 5.0, 0.5), 2)


if __name__ == "__main__":
    unittest.main()
