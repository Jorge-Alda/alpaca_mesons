#!/usr/bin/env python3
"""Unit tests of derive_alp_parton_amplitudes.py.

Invocation:
    .venv/bin/python scripts/test_alp_parton_amplitudes.py
"""

import unittest
from itertools import product

import numpy as np

import derive_alp_parton_amplitudes as calculation


class PartonAmplitudeTest(unittest.TestCase):
    def setUp(self):
        self.random = np.random.default_rng(7)

    def random_point(self):
        energy = self.random.uniform(1, 9)
        alp_mass = energy * self.random.uniform(0, 0.95)
        cosine = self.random.uniform(-0.98, 0.98)
        return energy, alp_mass, cosine

    def test_squared_amplitudes(self):
        for _ in range(20):
            energy, alp_mass, cosine = self.random_point()
            p1, p2, alp, _ = calculation.two_to_two_momenta(energy, alp_mass, cosine)
            s = energy**2
            t, u = calculation.dot(p1 - alp, p1 - alp), calculation.dot(p2 - alp, p2 - alp)
            self.assertAlmostEqual(s + t + u, alp_mass**2, places=9)
            closed = [
                calculation.squared_gg_to_ag(s, t, u, alp_mass**2),
                calculation.squared_qg_to_aq(s, u, t),
                calculation.squared_qqbar_to_ag(s, t, u),
            ]
            np.testing.assert_allclose(
                calculation.numerical_squared_amplitudes(energy, alp_mass, cosine), closed, rtol=1e-8
            )

    def test_gauge_invariance(self):
        """Replacing a polarisation vector by its momentum gives zero."""
        for _ in range(5):
            energy, alp_mass, cosine = self.random_point()
            p1, p2, _, p4 = calculation.two_to_two_momenta(energy, alp_mass, cosine)
            momenta = (p1, p2, -p4)
            choices = [calculation.polarisation_vectors(p) for p in momenta]
            size = max(
                abs(calculation.three_gluon_alp_amplitude(momenta, choice))
                for choice in product(*choices)
            )
            for replaced in range(3):
                for choice in product(*choices):
                    polarisations = list(choice)
                    polarisations[replaced] = momenta[replaced] / energy
                    self.assertLess(
                        abs(calculation.three_gluon_alp_amplitude(momenta, polarisations)), 1e-9 * size
                    )
            for quark, final in product(
                calculation.massless_spinors(p1), calculation.massless_spinors(p4)
            ):
                self.assertLess(
                    abs(calculation.quark_gluon_alp_amplitude(final, quark, p1 - p4, p2, p2)),
                    1e-9 * size,
                )

    def test_colour_and_spin_sums(self):
        generators, structure = calculation.gell_mann_matrices()
        self.assertAlmostEqual(np.sum(structure**2), 24)
        np.testing.assert_allclose(
            np.einsum("aij,bji->ab", generators, generators), np.eye(8) / 2, atol=1e-14
        )
        momentum = np.array([3.0, 1.0, 2.0, 2.0])
        total = sum(
            np.outer(spinor, spinor.conj() @ calculation.GAMMAS[0])
            for spinor in calculation.massless_spinors(momentum)
        )
        np.testing.assert_allclose(total, calculation.slash(momentum), atol=1e-12)

    def test_decay_width_and_fusion_normalisation(self):
        """a -> gg width of Alda:2026nrd and gg -> a from the same vertex."""
        mass, size = 1.7, 0.85
        k1, k2 = np.array([size, 0, 0, size]), np.array([size, 0, 0, -size])
        squared = 8 / (4 * np.pi) ** 2 * sum(
            abs(2 * calculation.dual_contraction(
                calculation.field_tensor(k1, e1), calculation.field_tensor(k2, e2)
            )) ** 2
            for e1 in calculation.polarisation_vectors(k1)
            for e2 in calculation.polarisation_vectors(k2)
        )
        width = squared / 2 / (16 * np.pi * mass)
        self.assertAlmostEqual(width, 8 * mass**3 / (4 * np.pi) ** 3, places=12)
        # sigma = |M|^2/(4*64) * 2 pi delta(s - m^2)/(2 s)
        self.assertAlmostEqual(
            squared / 256 * np.pi / mass**2 / mass**2,
            calculation.gluon_fusion_strength(1, 1, 1),
            places=12,
        )

    def test_collinear_limits(self):
        """|t| dsigma/dt -> (alpha_s/2 pi) P(z) z sigma-strength, with z = m_a^2/s."""
        mass_squared = 2.0
        for fraction in (0.1, 0.45, 0.8):
            s = mass_squared / fraction
            t = -1e-9 * s
            u = mass_squared - s - t
            strength = calculation.gluon_fusion_strength(1, 1, 1) * fraction / (2 * np.pi)
            gluon_splitting = 6 * (fraction / (1 - fraction) + (1 - fraction) / fraction + fraction * (1 - fraction))
            quark_splitting = 4 / 3 * (1 + (1 - fraction) ** 2) / fraction
            for squared, splitting in (
                (calculation.squared_gg_to_ag(s, t, u, mass_squared), gluon_splitting),
                (calculation.squared_qg_to_aq(s, t, u), quark_splitting),
            ):
                self.assertAlmostEqual(
                    -t * squared / (16 * np.pi * s**2) / (strength * splitting), 1, places=6
                )

    def test_annihilation_from_splitting_vertex(self):
        """q qbar -> g* -> a g at t = s is the splitting vertex with transverse g*."""
        s, alp_mass = 9.0, 1.2
        minimum = alp_mass**2 / s
        for fraction in (0.3, 0.7):
            rescaled = (fraction - minimum) / (1 - minimum)
            t, u = -(s - alp_mass**2) * (1 - rescaled), -(s - alp_mass**2) * rescaled
            density = calculation.splitting_density(s, fraction, alp_mass)
            # dP = dt/(2 pi t^2) dPhi_2 <|V|^2>, dPhi_2/dz = 1/(8 pi). The averaged quark
            # current contributes g_s^2 (4/9) s, and the propagator 1/s^2.
            vertex = density * (2 * np.pi * s**2) * 8 * np.pi
            ratio = calculation.squared_qqbar_to_ag(s, t, u) / vertex
            reference = 4 * np.pi * (4 / 9) / s
            self.assertAlmostEqual(ratio / reference, 1, places=10)

    def test_splitting_density(self):
        for virtuality, alp_mass in ((1.0, 0.0), (4.0, 0.8), (50.0, 3.0)):
            minimum = alp_mass**2 / virtuality
            for kind in ("transverse", "metric sum"):
                for rescaled in (0.1, 0.5, 0.95):
                    fraction = minimum + (1 - minimum) * rescaled
                    self.assertAlmostEqual(
                        calculation.numerical_splitting_density(virtuality, fraction, alp_mass, kind)
                        / float(calculation.splitting_density(virtuality, fraction, alp_mass, kind)),
                        1,
                        places=10,
                    )

    def test_splitting_probability(self):
        points, weights = np.polynomial.legendre.leggauss(12)
        for kind in ("transverse", "metric sum"):
            integral = sum(
                w1 * w2 / 4 * 9.0 * float(calculation.splitting_density(1 + 4.5 * (x + 1), (y + 1) / 2, 0.0, kind))
                for x, w1 in zip(points, weights) for y, w2 in zip(points, weights)
            )
            self.assertAlmostEqual(
                integral / calculation.splitting_probability(10.0, 1.0, kind), 1, places=10
            )

    def test_comparison_with_codexb(self):
        """(alpha_s/2 pi) dt/t dz P is 1/8 of the metric sum, 3/16 of the transverse average."""
        virtuality, alp_mass = 30.0, 0.7
        standard = calculation.codexb_splitting(virtuality, alp_mass) / (2 * np.pi * virtuality)
        flat = calculation.splitting_density(virtuality, 0.5, alp_mass, "metric sum")
        self.assertAlmostEqual(standard / flat, 1 / 8, places=12)
        self.assertAlmostEqual(standard / (2 / 3 * flat), 3 / 16, places=12)

    def test_colour_singlet_decay(self):
        """One diagram reproduces the splitting for t -> 0; the complete rate is 5/2 of it."""
        distribution = calculation.colour_singlet_distribution(1e-6)
        normalised = distribution / calculation.splitting_probability(1.0)
        np.testing.assert_allclose(normalised[:2], [2.5, 1.0], rtol=1e-4)
        complete, separate = calculation.colour_singlet_decay_ratio(nodes=20)
        self.assertAlmostEqual(complete * 64 * np.pi**4, 5 / 12, places=8)
        self.assertAlmostEqual(separate * 64 * np.pi**4, 1 / 3, places=8)


if __name__ == "__main__":
    unittest.main()
