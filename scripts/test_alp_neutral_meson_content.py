#!/usr/bin/env python3
"""Unit tests of evaluate_alp_neutral_meson_content.py.

Invocation:
    .venv/bin/python scripts/test_alp_neutral_meson_content.py
"""

import unittest

import numpy as np
import sympy as sp
from scipy.linalg import eigh

import evaluate_alp_neutral_meson_content as calculation

NO_QUARK_COUPLINGS = np.zeros(3)
GENERAL_QUARK_COUPLINGS = np.array([0.7, -0.3, 0.45])


class NeutralMesonContentTest(unittest.TestCase):
    def setUp(self):
        self.masses, self.generators = calculation.neutral_mesons()
        self.gluonic = calculation.invariant_coupling_matrix(1.0, NO_QUARK_COUPLINGS)

    def test_spectrum_and_generators_of_reference(self):
        np.testing.assert_allclose(1e3 * self.masses, [134.9768, 494.10, 957.78], atol=0.01)
        quoted_generators = [
            [1.01707, -0.98257, -0.01140],
            [0.79999, 0.83749, -0.81156],
            [0.57061, 0.57721, 1.15812],
        ]
        np.testing.assert_allclose(self.generators, quoted_generators, atol=1e-4)

    def test_mass_matrix_in_octet_singlet_basis(self):
        up, down, strange = calculation.B0_QUARK_MASSES
        octet_singlet_generators = np.array(
            [
                [1, -1, 0],
                np.array([1, 1, -2]) / np.sqrt(3),
                np.sqrt(2 / 3) * np.ones(3),
            ]
        )
        obtained = (
            octet_singlet_generators
            @ calculation.meson_mass_matrix()
            @ octet_singlet_generators.T
            / 2
        )
        pion_octet = (up - down) / np.sqrt(3)
        pion_singlet = np.sqrt(2 / 3) * (up - down)
        octet_singlet = np.sqrt(2) / 3 * (up + down - 2 * strange)
        singlet = 2 / 3 * (up + down + strange) + calculation.SINGLET_MASS_SQUARED
        expected = [
            [up + down, pion_octet, pion_singlet],
            [pion_octet, (up + down + 4 * strange) / 3, octet_singlet],
            [pion_singlet, octet_singlet, singlet],
        ]
        np.testing.assert_allclose(obtained, expected, atol=1e-14)

    def test_content_solves_inverse_operator_equation(self):
        coupling = calculation.invariant_coupling_matrix(0.8, GENERAL_QUARK_COUPLINGS)
        for alp_mass in calculation.ALP_MASSES:
            inverse = calculation.flavour_content(
                alp_mass, coupling, self.masses, self.generators
            )
            operator = calculation.meson_mass_matrix() - alp_mass**2 * np.eye(3)
            np.testing.assert_allclose(operator @ inverse, coupling, atol=1e-12)

    def test_gluonic_closed_form(self):
        """M_a^{-1}(C)_q = -(1/d_q) / (3/m0^2 + sum_k 1/d_k), d_q = 2 B0 m_q - m_a^2."""
        denominators = sp.symbols("d_u d_d d_s", nonzero=True)
        singlet = sp.symbols("m0sq", positive=True)
        inverse_sum = sum(1 / denominator for denominator in denominators)
        solution = sp.Matrix([-1 / d / (3 / singlet + inverse_sum) for d in denominators])
        operator = sp.diag(*denominators) + singlet / 3 * sp.ones(3, 3)
        residual = operator * solution + singlet / 3 * sp.ones(3, 1)
        self.assertEqual(residual.applyfunc(sp.simplify), sp.zeros(3, 1))

        alp_mass = 0.65
        numerical = 2 * calculation.B0_QUARK_MASSES - alp_mass**2
        expected = -1 / numerical / (
            3 / calculation.SINGLET_MASS_SQUARED + np.sum(1 / numerical)
        )
        np.testing.assert_allclose(
            calculation.flavour_content(alp_mass, self.gluonic, self.masses, self.generators),
            expected,
            rtol=1e-10,
        )

    def test_single_flavour_points(self):
        for flavour in range(3):
            alp_mass = np.sqrt(2 * calculation.B0_QUARK_MASSES[flavour])
            np.testing.assert_allclose(
                calculation.flavour_content(
                    alp_mass, self.gluonic, self.masses, self.generators
                ),
                -np.eye(3)[flavour],
                atol=1e-10,
            )

    def test_light_and_heavy_limits_of_reference(self):
        gluon = 0.8
        coupling = calculation.invariant_coupling_matrix(gluon, GENERAL_QUARK_COUPLINGS)
        gluon_pseudoscalar = gluon - GENERAL_QUARK_COUPLINGS.sum()  # c_GP
        inverse_masses = 1 / calculation.B0_QUARK_MASSES
        light = -GENERAL_QUARK_COUPLINGS - gluon_pseudoscalar * inverse_masses / (
            inverse_masses.sum() + 6 / calculation.SINGLET_MASS_SQUARED
        )
        np.testing.assert_allclose(
            calculation.flavour_content(0.0, coupling, self.masses, self.generators),
            light,
            rtol=1e-10,
        )
        np.testing.assert_allclose(
            calculation.flavour_content(1e4, coupling, self.masses, self.generators),
            -coupling / 1e8,
            rtol=1e-7,
        )

    def test_exact_quadratic_diagonalisation_and_invariance(self):
        """Compare with the 4x4 kinetic/mass matrices of eq:KandM at small f_pi/f_a.

        The physical state gives w_P; w_P - tr(c_q^A lambda_P) must equal the
        invariant content for every quark-field parametrisation kappa.
        """
        ratio = 1e-6  # f_pi / f_a
        gluon, axial, pseudoscalar = 0.4, np.array([0.2, 0.5, -0.1]), np.array([-0.5, 0.8, -0.55])
        coupling = calculation.invariant_coupling_matrix(
            gluon + axial.sum(), axial - pseudoscalar
        )
        for alp_mass in calculation.ALP_MASSES:
            expected = calculation.meson_content(
                alp_mass, coupling, self.masses, self.generators
            )
            for shift in (np.zeros(3), -axial, np.array([0.3, -0.6, 0.9])):
                kinetic, mass_squared = np.eye(4), np.zeros((4, 4))
                mass_squared[:3, :3] = np.diag(self.masses**2)
                mass_squared[3, 3] = alp_mass**2
                kinetic[3, :3] = kinetic[:3, 3] = -ratio * self.generators @ (axial + shift)
                mass_squared[3, :3] = mass_squared[:3, 3] = -ratio * self.generators @ (
                    2 * calculation.B0_QUARK_MASSES * (pseudoscalar + shift)
                    - calculation.SINGLET_MASS_SQUARED / 3 * (gluon - shift.sum())
                )
                _, states = eigh(mass_squared, kinetic)
                alp_state = states[:, np.argmax(np.abs(states[3]))]
                overlap = alp_state[:3] / alp_state[3] / ratio
                np.testing.assert_allclose(
                    overlap - self.generators @ (axial + shift), expected, atol=1e-6
                )

    def test_excluded_interval_boundary(self):
        trace = self.generators[1] @ self.gluonic
        for bound in calculation.excluded_mass_interval(self.masses[1], trace, 10.0):
            content = trace / (self.masses[1] ** 2 - bound**2)
            self.assertAlmostEqual(
                calculation.PION_DECAY_CONSTANT / 10.0 * abs(content), 0.1, places=10
            )

    def test_changed_singlet_mass_reproduces_measured_eta(self):
        singlet = calculation.singlet_mass_squared_for_eta_mass()
        self.assertAlmostEqual(
            calculation.neutral_mesons(singlet)[0][1], calculation.MEASURED_ETA_MASS, places=10
        )


if __name__ == "__main__":
    unittest.main()
