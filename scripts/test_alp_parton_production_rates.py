#!/usr/bin/env python3
"""Unit tests of evaluate_alp_parton_production_rates.py.

Invocation (system interpreter that provides the `parton` package):
    python3 scripts/test_alp_parton_production_rates.py
"""

import unittest
from itertools import product

import numpy as np
from scipy.integrate import quad
from scipy.stats import qmc

import derive_alp_parton_amplitudes as amplitudes
import evaluate_alp_parton_production_rates as calculation


def quark_line(final, initial):
    return np.einsum(
        "a,ab,mbc,c->m", final.conj(), amplitudes.GAMMAS[0], amplitudes.GAMMAS, initial
    )


class QcdSquaredAmplitudeTest(unittest.TestCase):
    """Closed forms against Feynman diagrams with g_s = 1."""

    def setUp(self):
        self.p1, self.p2, self.p3, self.p4 = amplitudes.two_to_two_momenta(3.0, 0.0, 0.37)
        self.s = amplitudes.dot(self.p1 + self.p2, self.p1 + self.p2)
        self.t = amplitudes.dot(self.p1 - self.p3, self.p1 - self.p3)
        self.u = amplitudes.dot(self.p1 - self.p4, self.p1 - self.p4)
        self.generators, self.structure = amplitudes.gell_mann_matrices()

    def test_quark_scattering(self):
        fierz = np.einsum("aki,alj->kilj", self.generators, self.generators)
        direct_colour = fierz  # T_{31} T_{42}
        exchange_colour = np.einsum("aki,alj->likj", self.generators, self.generators)
        spinors = [amplitudes.massless_spinors(p) for p in (self.p1, self.p2, self.p3, self.p4)]
        different = identical = 0.0
        for u1, u2, u3, u4 in product(*spinors):
            direct = amplitudes.dot(quark_line(u3, u1), quark_line(u4, u2)) / self.t
            exchange = amplitudes.dot(quark_line(u4, u1), quark_line(u3, u2)) / self.u
            # exchange colour T_{41} T_{32}, stored in the index order (3, 1, 4, 2)
            different += np.sum(abs(direct * direct_colour) ** 2)
            identical += np.sum(abs(direct * direct_colour - exchange * exchange_colour) ** 2)
        invariants = self.s, self.t, self.u
        self.assertAlmostEqual(different / 36, calculation.qcd_different_quarks(*invariants), places=9)
        self.assertAlmostEqual(identical / 36, calculation.qcd_identical_quarks(*invariants), places=9)

    def test_annihilation_to_gluons(self):
        total = 0.0
        ordered = np.einsum("aij,bjk->abik", self.generators, self.generators)
        for quark, antiquark in product(
            amplitudes.massless_spinors(self.p1), amplitudes.massless_spinors(self.p2)
        ):
            bar = antiquark.conj() @ amplitudes.GAMMAS[0]
            for e3, e4 in product(
                amplitudes.polarisation_vectors(self.p3), amplitudes.polarisation_vectors(self.p4)
            ):
                slash = amplitudes.slash
                # colour T^4 T^3 and T^3 T^4, respectively
                first = bar @ slash(e4) @ slash(self.p1 - self.p3) @ slash(e3) @ quark / self.t
                second = bar @ slash(e3) @ slash(self.p1 - self.p4) @ slash(e4) @ quark / self.u
                current = (
                    amplitudes.dot(e3, e4) * (self.p4 - self.p3)
                    - 2 * amplitudes.dot(self.p4, e3) * e4
                    + 2 * amplitudes.dot(self.p3, e4) * e3
                )
                third = bar @ slash(current) @ quark / self.s
                matrix = (
                    (first - third) * ordered.transpose(1, 0, 2, 3) + (second + third) * ordered
                )
                total += np.sum(abs(matrix) ** 2)
        self.assertAlmostEqual(
            total / 36, calculation.qcd_annihilation_to_gluons(self.s, self.t, self.u), places=9
        )

    def test_gluon_scattering(self):
        momenta = [self.p1, self.p2, -self.p3, -self.p4]
        channels = ((0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
        colours = [
            np.einsum("abe,cde->abcd", self.structure, self.structure),
            np.einsum("ace,dbe->abcd", self.structure, self.structure),
            np.einsum("ade,bce->abcd", self.structure, self.structure),
        ]

        def amplitude(polarisations):
            total = 0.0
            for (i, j, k, l), colour in zip(channels, colours):
                _, left = amplitudes.two_gluon_field(
                    momenta[i], polarisations[i], momenta[j], polarisations[j]
                )
                _, right = amplitudes.two_gluon_field(
                    momenta[k], polarisations[k], momenta[l], polarisations[l]
                )
                pair = momenta[i] + momenta[j]
                dot = amplitudes.dot
                contact = dot(polarisations[i], polarisations[k]) * dot(
                    polarisations[j], polarisations[l]
                ) - dot(polarisations[i], polarisations[l]) * dot(polarisations[j], polarisations[k])
                total = total + colour * (dot(left, right) * dot(pair, pair) - contact)
            return total

        choices = [amplitudes.polarisation_vectors(p) for p in momenta]
        squared = sum(np.sum(abs(amplitude(choice)) ** 2) for choice in product(*choices))
        self.assertAlmostEqual(
            squared / 256, calculation.qcd_gluons(self.s, self.t, self.u), places=9
        )
        replaced = [momenta[0], *(choice[0] for choice in choices[1:])]
        self.assertLess(np.max(abs(amplitude(replaced))), 1e-10)

    def test_crossing(self):
        s, t, u = self.s, self.t, self.u
        self.assertAlmostEqual(
            calculation.qcd_annihilation_to_other_quarks(s, t, u),
            calculation.qcd_different_quarks(t, s, u),
        )
        self.assertAlmostEqual(
            calculation.qcd_quark_antiquark(s, t, u), calculation.qcd_identical_quarks(u, t, s)
        )
        self.assertAlmostEqual(
            calculation.qcd_gluons_to_quarks(s, t, u) * 64,
            calculation.qcd_annihilation_to_gluons(s, t, u) * 9,
        )
        self.assertAlmostEqual(
            calculation.qcd_quark_gluon(s, t, u) * 24,
            -calculation.qcd_annihilation_to_gluons(t, s, u) * 9,
        )


class HadronicRateTest(unittest.TestCase):
    def test_parton_densities_and_coupling(self):
        """Momentum sum rule and alpha_s(m_Z)."""
        logarithms, weights = calculation.gauss_legendre(np.log(1e-8), 0.0, 300)
        fraction = np.exp(logarithms)
        for scale in (1.65, 10.0, 100.0):
            gluon, quarks, antiquarks = calculation.parton_densities(fraction, scale)
            total = gluon + quarks.sum(0) + antiquarks.sum(0)
            self.assertAlmostEqual(np.sum(weights * fraction * total), 1, delta=5e-3)
        self.assertAlmostEqual(float(calculation.strong_coupling(91.1876)), 0.1180, delta=1e-4)
        self.assertAlmostEqual(float(calculation.allowed_scale(1.0)), 1.65)

    def test_jet_flavour_sum(self):
        """Compare with an explicit enumeration of the partonic channels."""
        random = np.random.default_rng(11)
        densities = [
            (random.uniform(size=1), random.uniform(size=(5, 1)), random.uniform(size=(5, 1)))
            for _ in range(2)
        ]
        s, t = 1.0, -0.23
        u = -s - t
        lists = []
        for gluon, quarks, antiquarks in densities:
            values = {0: gluon[0]}
            values |= {flavour + 1: quarks[flavour, 0] for flavour in range(5)}
            values |= {-flavour - 1: antiquarks[flavour, 0] for flavour in range(5)}
            lists.append(values)
        total = 0.0
        for (first, f1), (second, f2) in product(lists[0].items(), lists[1].items()):
            for observed, other in ((t, u), (u, t)):  # observed jet is parton 3 or parton 4
                args = s, observed, other
                if first == second == 0:
                    value = calculation.qcd_gluons(*args) / 2 + 5 * calculation.qcd_gluons_to_quarks(*args)
                elif 0 in (first, second):
                    value = calculation.qcd_quark_gluon(*args)
                elif first == second:
                    value = calculation.qcd_identical_quarks(*args) / 2
                elif first == -second:
                    value = (
                        calculation.qcd_quark_antiquark(*args)
                        + 4 * calculation.qcd_annihilation_to_other_quarks(*args)
                        + calculation.qcd_annihilation_to_gluons(*args) / 2
                    )
                else:
                    value = calculation.qcd_different_quarks(*args)
                total += f1 * f2 * value
        result = calculation.jet_luminosity_sum(*densities, s, t, u, 5)
        self.assertAlmostEqual(result.sum() / total, 1, places=12)

    def test_cross_section_with_independent_integration(self):
        """Quasi-random integration over x1, x2 and the scattering angle, p_T > 30 GeV."""
        mass, cut = 1.0, 30.0
        points = qmc.Sobol(3, seed=5).random_base2(17)
        energy = calculation.COLLISION_ENERGY
        smallest = (cut + np.hypot(cut, mass)) ** 2 / energy**2
        range_tau = -np.log(smallest)
        tau = smallest * np.exp(range_tau * points[:, 0])
        boost = -0.5 * np.log(tau) * (2 * points[:, 1] - 1)
        x1, x2 = np.sqrt(tau) * np.exp(boost), np.sqrt(tau) * np.exp(-boost)
        s = tau * energy**2
        size = (s - mass**2) / (2 * np.sqrt(s))
        largest_cosine = np.sqrt(1 - (cut / size) ** 2)
        cosine = largest_cosine * (2 * points[:, 2] - 1)
        t = -(s - mass**2) * (1 - cosine) / 2
        u = -(s - mass**2) * (1 + cosine) / 2
        transverse_momentum = size * np.sqrt(1 - cosine**2)
        alp_energy = np.hypot(size, mass)
        rapidity = boost + np.arctanh(size * cosine / alp_energy)
        scale = calculation.allowed_scale(np.hypot(transverse_momentum, mass))
        densities = calculation.parton_densities(x1, scale), calculation.parton_densities(x2, scale)
        summed = calculation.alp_luminosity_sum(*densities, s, t, u, mass).sum(0)
        # dx1 dx2/(x1 x2) = dln(tau) dY; dsigma/dt = |M|^2/(16 pi s^2)
        jacobian = range_tau * -np.log(tau) * (s - mass**2) * largest_cosine
        coupling = calculation.strong_coupling(scale) ** 3 / calculation.ALP_DECAY_CONSTANT**2
        integrand = calculation.PICOBARN * jacobian * coupling * summed / (16 * np.pi * s**2)
        totals, _, _ = calculation.cross_sections_above_cuts(mass, 1.0)
        index = calculation.TRANSVERSE_MOMENTUM_CUTS.index(cut)
        self.assertAlmostEqual(
            np.mean(integrand * (abs(rapidity) < 5)) / totals[index, 0], 1, delta=0.01
        )
        self.assertAlmostEqual(
            np.mean(integrand * ((rapidity > 2) & (rapidity < 5))) / totals[index, 1], 1, delta=0.01
        )

    def test_quadrature_convergence(self):
        for factor in (0.5, 1.0):
            standard = calculation.cross_sections_above_cuts(0.3, factor)[0]
            finer = calculation.cross_sections_above_cuts(
                0.3, factor, nodes=9, rapidity_nodes=(16, 20), recoil_nodes=70
            )[0]
            np.testing.assert_allclose(standard, finer, rtol=3e-3)
        for transverse_momentum in (3.0, 20.0, 100.0):
            np.testing.assert_allclose(
                calculation.transverse_momentum_spectra(transverse_momentum, 1.0),
                calculation.transverse_momentum_spectra(
                    transverse_momentum, 1.0, rapidity_nodes=(20, 24), recoil_nodes=90
                ),
                rtol=3e-3,
            )

    def test_alp_mass_independence(self):
        light, heavier = (
            calculation.cross_sections_above_cuts(mass, 1.0)[0] for mass in (0.05, 1.0)
        )
        np.testing.assert_allclose(light, heavier, rtol=1e-2)

    def test_inclusive_gluon_fusion(self):
        """Integration over x1 instead of the rapidity."""
        mass, scale = 3.0, 3.0
        tau = (mass / calculation.COLLISION_ENERGY) ** 2
        member = calculation.pdf_member()

        def integrand(logarithm):
            fraction = np.exp(logarithm)
            pair = np.array([fraction, tau / fraction])
            return np.prod(member.xfxQ2(21, pair, scale**2, grid=False))

        # half of the symmetric range
        integral = 2 * quad(integrand, np.log(tau) / 2, 0, epsrel=1e-5, limit=200)[0]
        expected = calculation.PICOBARN * integral * amplitudes.gluon_fusion_strength(
            float(calculation.strong_coupling(scale)), 1.0, calculation.ALP_DECAY_CONSTANT
        )
        self.assertAlmostEqual(
            calculation.inclusive_gluon_fusion(mass, 1.0)[0] / expected, 1, delta=2e-3
        )

    def test_pole_estimate(self):
        content = calculation.gluonic_meson_content(0.25)
        np.testing.assert_allclose(content, [0.1167, -1.0174, -0.6035], atol=1e-4)
        expected = (0.093 / 1000) ** 2 * (33 * content[0] ** 2 + 3.8 * content[1] ** 2 + 0.48 * content[2] ** 2)
        self.assertAlmostEqual(calculation.pole_estimate_per_collision(0.25) / expected, 1, places=12)
        self.assertAlmostEqual(
            calculation.critical_meson_to_jet_ratio(1e-9, 0.25) * (0.093 / 1000 * content[1]) ** 2 / 1e-9,
            1,
            places=12,
        )

    def test_equal_probability_virtuality(self):
        """Closed form sqrt(t) = 8 pi^2 f_pi sqrt(sum n_P content_P^2)/alpha_s for the metric sum."""
        virtuality = calculation.equal_probability_virtuality(0.25, "metric sum")
        weighted = calculation.MESONS_PER_COLLISION @ calculation.gluonic_meson_content(0.25) ** 2
        closed = 8 * np.pi**2 * 0.093 * np.sqrt(weighted) / float(calculation.strong_coupling(virtuality))
        self.assertAlmostEqual(virtuality / closed, 1, places=9)

    def test_jet_spectrum_slope_for_momentum_sum_rule(self):
        """The bound needs gluon and quark spectra that both fall faster than p_T^-2."""
        for scale_factor in calculation.SCALE_FACTORS:
            previous = None
            for transverse_momentum in (8.0, 16.0, 32.0, 64.0, 128.0, 512.0, 2048.0):
                values = calculation.transverse_momentum_spectra(transverse_momentum, scale_factor)
                if previous is not None:
                    self.assertTrue(np.all((values < previous / 4) | (previous == 0)))
                previous = values


if __name__ == "__main__":
    unittest.main()
