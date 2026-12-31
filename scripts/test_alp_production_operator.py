#!/usr/bin/env python3
"""Unit tests of derive_alp_production_operator.py.

Invocation:
    .venv/bin/python scripts/test_alp_production_operator.py
"""

import unittest

import numpy as np
import sympy as sp

import derive_alp_production_operator as calculation
import evaluate_alp_neutral_meson_content as neutral

GLUON, PSEUDOSCALAR, AXIAL = 0.9, np.array([0.2, 0.5, -0.6]), np.array([0.7, -0.4, 0.3])


def vertices(kappa, pseudoscalar=PSEUDOSCALAR):
    return calculation.ChiralVertices(
        GLUON - np.sum(kappa), pseudoscalar + kappa, AXIAL + kappa
    )


class ProductionOperatorTest(unittest.TestCase):
    def setUp(self):
        self.names = ("S", "P", "V", "A")
        self.couplings = {name: calculation.hermitian_matrix(name) for name in self.names}
        self.quark_masses = sp.diag(*sp.symbols("m_u m_d", positive=True))

    def assertZeroMatrix(self, matrix):
        self.assertEqual(matrix.applyfunc(sp.expand), sp.zeros(*matrix.shape))

    def test_shifts_of_reference(self):
        """q = g^dagger q' adds delta to c_q^S, c_q^V and kappa to c_q^P, c_q^A."""
        delta, kappa = calculation.hermitian_matrix("d"), calculation.hermitian_matrix("k")
        scalar, pseudoscalar, vector, axial = (self.couplings[name] for name in self.names)
        original = calculation.quark_bilinears(
            scalar, pseudoscalar, vector, axial, self.quark_masses
        )
        shifted = calculation.quark_bilinears(
            scalar + delta, pseudoscalar + kappa, vector + delta, axial + kappa, self.quark_masses
        )
        generated = calculation.redefinition_terms(delta, kappa, self.quark_masses)
        for before, after, change in zip(original, shifted, generated):
            self.assertZeroMatrix(after - before - change)

    def test_invariant_operator(self):
        """No derivative terms; qbar_L q_R coefficient i[c^VS, m] - i{c^AP, m}."""
        scalar, pseudoscalar, vector, axial = (self.couplings[name] for name in self.names)
        gluon, *others = calculation.invariant_operator_couplings(
            sp.symbols("c_G"), scalar, pseudoscalar, vector, axial
        )
        left, right, mass_part = calculation.quark_bilinears(*others, self.quark_masses)
        self.assertZeroMatrix(left)
        self.assertZeroMatrix(right)
        masses = self.quark_masses
        vector_scalar, axial_pseudoscalar = vector - scalar, axial - pseudoscalar
        expected = sp.I * (vector_scalar * masses - masses * vector_scalar) - sp.I * (
            axial_pseudoscalar * masses + masses * axial_pseudoscalar
        )
        self.assertZeroMatrix(mass_part - expected)
        self.assertEqual(sp.expand(gluon - sp.symbols("c_G") - sp.trace(axial)), 0)

    def test_anomaly_sign_from_heavy_quark(self):
        """d.J5 = 2 i m P - (alpha_s/4 pi) G Gtilde must vanish for a heavy quark.

        This is the sign needed for c_G -> c_G - tr(kappa).
        """
        random = np.random.default_rng(3)
        for _ in range(3):
            field = random.normal(size=(4, 4))
            field -= field.T
            self.assertAlmostEqual(
                calculation.heavy_quark_pseudoscalar_density(field),
                calculation.field_times_dual(field),
                places=10,
            )

    def test_residue_and_constant_term(self):
        limit, residue, slope = calculation.pole_and_constant_terms()
        ratio, coupling = sp.symbols("r C_P", real=True)
        self.assertEqual(sp.simplify(limit - ratio * coupling), 0)
        self.assertEqual((residue, slope), (0, 0))

    def test_meson_masses_from_vertices(self):
        """The two-point vertex vanishes on shell."""
        masses, generators = neutral.neutral_mesons()
        operator = vertices(np.zeros(3))
        for mass, generator in zip(masses, generators):
            momentum = np.array([np.hypot(mass, 0.3), 0.3, 0, 0])
            matrix = np.diag(generator)
            value = operator.vertex([(matrix, momentum), (matrix, -momentum)])
            self.assertAlmostEqual(value, 0, places=12)

    def test_mixing_components_of_reference(self):
        """w_P of eq:mixmesons in several parametrisations."""
        masses, generators = neutral.neutral_mesons()
        coupling = neutral.invariant_coupling_matrix(GLUON + AXIAL.sum(), AXIAL - PSEUDOSCALAR)
        for kappa in (np.zeros(3), -AXIAL, np.array([1.1, -0.8, 0.5])):
            _, components, _ = calculation.alp_scattering_amplitude(vertices(kappa), 0.4)
            expected = calculation.PION_DECAY_CONSTANT * (
                neutral.meson_content(0.4, coupling, masses, generators)
                + generators @ (AXIAL + kappa)
            )
            np.testing.assert_allclose(components, expected, atol=1e-12)

    def test_amplitude_does_not_depend_on_parametrisation(self):
        """kappa only moves an m_a-independent multiple of A_P between the two parts."""
        _, generators = neutral.neutral_mesons()
        kappa = np.array([1.1, -0.8, 0.5])
        for external in (0, 1, 2):
            for alp_mass in (0.05, 0.3, 0.65):
                direct, components, amplitudes = calculation.alp_scattering_amplitude(
                    vertices(np.zeros(3)), alp_mass, external
                )
                new_direct, new_components, new_amplitudes = calculation.alp_scattering_amplitude(
                    vertices(kappa), alp_mass, external
                )
                np.testing.assert_allclose(amplitudes, new_amplitudes, atol=1e-10)
                change = calculation.PION_DECAY_CONSTANT * generators @ kappa
                np.testing.assert_allclose(new_components - components, change, atol=1e-12)
                self.assertAlmostEqual(new_direct - direct, -change @ amplitudes, places=9)
                self.assertGreater(abs(new_direct - direct), 1e-2)

    def test_pole_residue_in_every_parametrisation(self):
        masses, generators = neutral.neutral_mesons()
        coupling = neutral.invariant_coupling_matrix(GLUON + AXIAL.sum(), AXIAL - PSEUDOSCALAR)
        for kappa in (np.zeros(3), np.array([1.1, -0.8, 0.5])):
            for index in (0, 1, 2):
                estimates = []
                for sign in (1, -1):
                    alp_mass = masses[index] * np.sqrt(1 + sign * 1e-5)
                    direct, components, amplitudes = calculation.alp_scattering_amplitude(
                        vertices(kappa), alp_mass
                    )
                    total = direct + components @ amplitudes
                    estimates.append((masses[index] ** 2 - alp_mass**2) * total)
                expected = (
                    calculation.PION_DECAY_CONSTANT * generators[index] @ coupling * amplitudes[index]
                )
                self.assertAlmostEqual(np.mean(estimates), expected, places=5)

    def test_gluonic_alp_has_only_meson_terms_at_leading_order(self):
        """For c_q^AP = 0 and c_q^A = 0 the direct term vanishes."""
        operator = calculation.ChiralVertices(1.0, np.zeros(3), np.zeros(3))
        direct, components, amplitudes = calculation.alp_scattering_amplitude(operator, 0.65)
        self.assertAlmostEqual(direct, 0, places=12)
        self.assertGreater(abs(components @ amplitudes), 1e-2)


if __name__ == "__main__":
    unittest.main()
