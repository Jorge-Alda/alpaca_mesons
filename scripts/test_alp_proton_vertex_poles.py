#!/usr/bin/env python3
"""Unit tests of evaluate_alp_proton_vertex_poles.py.

Invocation:
    .venv/bin/python scripts/test_alp_proton_vertex_poles.py
"""

import unittest
from unittest import mock

import numpy as np
import sympy as sp
from scipy.optimize import brentq

import evaluate_alp_neutral_meson_content as meson_calculation
import evaluate_alp_proton_vertex_poles as calculation

GENERAL_COUPLINGS = (0.8, (0.7, -0.3, 0.45))  # c_GA, c_q^AP
ALL_COUPLINGS = (*calculation.COUPLING_CHOICES.values(), GENERAL_COUPLINGS)
SINGLET_VALUES = (-0.037, 0.025, 0.087)
CHARGES = calculation.PROTON_AXIAL_CHARGES


def coupling_from_inverse(inverse, gluon_coupling, singlet_coefficient, charges=CHARGES):
    """c^A_pp from the diagonal of M_a^{-1}(C)."""
    return -(charges @ inverse + singlet_coefficient * (inverse.sum() + gluon_coupling))


def coupling_by_matrix_inversion(alp_mass, couplings, singlet_coefficient, singlet_mass_squared):
    """c^A_pp from a linear solution of M_a(X) = C, without meson states."""
    operator = meson_calculation.meson_mass_matrix(singlet_mass_squared) - alp_mass**2 * np.eye(3)
    source = meson_calculation.invariant_coupling_matrix(*couplings, singlet_mass_squared)
    return coupling_from_inverse(
        np.linalg.solve(operator, source), couplings[0], singlet_coefficient
    )


class CouplingFormulaTest(unittest.TestCase):
    def test_reduction_of_general_formula_to_proton(self):
        coupling, inverse, charges, singlet, gluon = calculation.derive_proton_axial_coupling()
        expected = -(
            sum(charge * inverse[flavour, flavour] for flavour, charge in enumerate(charges))
            + singlet * (inverse.trace() + gluon)
        )
        self.assertEqual(sp.expand(coupling - expected), 0)

    def test_axial_matching_reproduces_quoted_constants(self):
        up, down, strange = CHARGES
        np.testing.assert_allclose(
            [(up - 2 * down + strange) / 2, (up - strange) / 2, down],
            [0.815, 0.434, -0.417],
            atol=6e-4,
        )

    def test_meson_couplings_of_reference(self):
        """eq:proton_meson_vertex and eq:x8_x0 of Alda:2026nrd: g_P = -f_pi g_PNN/(2 m_N)."""
        up, down, strange = CHARGES
        singlet = 0.025
        octet_singlet_generators = np.array(
            [[1, -1, 0], np.array([1, 1, -2]) / np.sqrt(3), np.sqrt(2 / 3) * np.ones(3)]
        )
        reference = -0.5 * np.array(
            [
                up - down,
                (up + down - 2 * strange) / np.sqrt(3),
                np.sqrt(2 / 3) * (up + down + strange + 3 * singlet),
            ]
        )
        np.testing.assert_allclose(
            calculation.meson_proton_couplings(octet_singlet_generators, CHARGES, singlet),
            reference,
            rtol=1e-12,
        )
        # Physical mesons: rotation of the same couplings.
        generators = meson_calculation.neutral_mesons()[1]
        rotation = generators @ octet_singlet_generators.T / 2
        np.testing.assert_allclose(
            calculation.meson_proton_couplings(generators, CHARGES, singlet),
            rotation @ reference,
            rtol=1e-10,
        )

    def test_sum_of_pole_terms_equals_matrix_inversion(self):
        for couplings in ALL_COUPLINGS:
            for singlet in SINGLET_VALUES:
                for alp_mass in calculation.ALP_MASSES:
                    np.testing.assert_allclose(
                        calculation.proton_axial_coupling(
                            alp_mass, couplings, singlet_coefficient=singlet
                        ),
                        coupling_by_matrix_inversion(
                            alp_mass, couplings, singlet, meson_calculation.SINGLET_MASS_SQUARED
                        ),
                        rtol=1e-9,
                        atol=1e-13,
                    )

    def test_gluonic_single_flavour_points(self):
        """At m_a^2 = 2 B0 m_q the gluonic coupling is Delta q for every S~_B."""
        for flavour in range(3):
            alp_mass = np.sqrt(2 * meson_calculation.B0_QUARK_MASSES[flavour])
            for singlet in SINGLET_VALUES:
                self.assertAlmostEqual(
                    calculation.proton_axial_coupling(alp_mass, singlet_coefficient=singlet),
                    CHARGES[flavour],
                    places=9,
                )

    def test_independence_of_parametrisation(self):
        """Direct coupling plus meson mixing for c_q^A + kappa, c_q^P + kappa, c_G - tr kappa.

        The mixing coefficients w_P solve the pole equation with the kinetic and
        mass mixing of each parametrisation. The invariants are not used.
        """
        gluon, axial = 0.4, np.array([0.2, 0.5, -0.1])
        pseudoscalar = np.array([-0.5, 0.8, -0.55])
        invariant_couplings = (gluon + axial.sum(), axial - pseudoscalar)
        masses, generators = meson_calculation.neutral_mesons()
        singlet = 0.025
        proton_couplings = calculation.meson_proton_couplings(generators, CHARGES, singlet)
        for alp_mass in calculation.ALP_MASSES:
            direct_parts = []
            for kappa in (np.zeros(3), -axial, np.array([0.3, -0.6, 0.9]), np.array([2.0, 1.0, 0.0])):
                shifted_axial = axial + kappa
                shifted_gluon = gluon - kappa.sum()
                kinetic_mixing = -generators @ shifted_axial  # units of f_pi/f_a
                mass_mixing = -generators @ (
                    2 * meson_calculation.B0_QUARK_MASSES * (pseudoscalar + kappa)
                    - meson_calculation.SINGLET_MASS_SQUARED / 3 * shifted_gluon
                )
                mixing = (alp_mass**2 * kinetic_mixing - mass_mixing) / (masses**2 - alp_mass**2)
                # u_mu = 2 c_q^A partial_mu a/f_a, X_TC = -2 c_G a/f_a.
                direct = CHARGES @ shifted_axial - singlet * shifted_gluon
                direct_parts.append(direct)
                np.testing.assert_allclose(
                    direct + mixing @ proton_couplings,
                    calculation.proton_axial_coupling(alp_mass, invariant_couplings),
                    rtol=1e-9,
                )
            self.assertGreater(np.ptp(direct_parts), 0.1)

    def test_reference_values_of_first_estimate(self):
        """Values obtained independently with Delta s = -0.036, S~_B = 0.025."""
        charges = np.array([0.832, -0.417, -0.036])
        totals = [0.392, 0.163, 0.439, -0.092, 0.044, 0.231, -0.853]
        ratios = [2.29, 0.58, 1.14, 0.16, 0.04, 0.46, 1.19]
        for alp_mass, total, ratio in zip(calculation.ALP_MASSES, totals, ratios):
            self.assertAlmostEqual(
                calculation.proton_axial_coupling(alp_mass, charges=charges), total, delta=6e-4
            )
            self.assertAlmostEqual(
                calculation.coherent_to_incoherent_ratio(alp_mass, charges=charges),
                ratio,
                delta=6e-3,
            )


class LightLimitTest(unittest.TestCase):
    def test_singlet_dependence_at_finite_singlet_mass(self):
        """At m_a = 0, d c^A_pp/d S~_B = -c_GP (6/m0^2)/(6/m0^2 + sum_q 1/(B0 m_q))."""
        inverse_singlet = 6 / meson_calculation.SINGLET_MASS_SQUARED
        inverse_quarks = np.sum(1 / meson_calculation.B0_QUARK_MASSES)
        for couplings in ALL_COUPLINGS:
            gluon_pseudoscalar = couplings[0] - np.sum(couplings[1])  # c_GP
            self.assertAlmostEqual(
                calculation.singlet_coefficient_derivative(0.0, couplings),
                -gluon_pseudoscalar * inverse_singlet / (inverse_singlet + inverse_quarks),
                places=10,
            )

    def test_singlet_dependence_vanishes_in_limit_of_reference(self):
        """The dependence on S~_B falls as 1/m0^2 for m_a << m_pi."""
        differences = [
            coupling_by_matrix_inversion(1e-3, GENERAL_COUPLINGS, 1.0, singlet_mass_squared)
            - coupling_by_matrix_inversion(1e-3, GENERAL_COUPLINGS, 0.0, singlet_mass_squared)
            for singlet_mass_squared in (1e2, 1e3)
        ]
        self.assertLess(abs(differences[1]), 1e-4)
        self.assertAlmostEqual(differences[0] / differences[1], 10.0, delta=0.02)

    def test_light_coupling_of_reference(self):
        """eq:effcoupl_fc of Alda:2026nrd for large m0 and m_s >> m_u, m_d."""
        gluon, quarks = GENERAL_COUPLINGS
        light = np.array([6568e-6, 11740e-6])
        expected = (gluon - np.sum(quarks)) * (
            light[0] * CHARGES[1] + light[1] * CHARGES[0]
        ) / light.sum() + CHARGES @ quarks
        with mock.patch.object(
            meson_calculation, "B0_QUARK_MASSES", np.array([*light, 1e3])
        ):
            obtained = coupling_by_matrix_inversion(1e-4, GENERAL_COUPLINGS, 0.025, 1e6)
        self.assertAlmostEqual(obtained, expected, delta=1e-4)


class ResidueTest(unittest.TestCase):
    def test_coupling_near_pole_is_content_times_meson_coupling(self):
        masses, generators = meson_calculation.neutral_mesons()
        proton_couplings = calculation.meson_proton_couplings(generators, CHARGES, 0.025)
        for couplings in ALL_COUPLINGS:
            source = meson_calculation.invariant_coupling_matrix(*couplings)
            for meson in range(3):
                # The next order is half of the slope of the subtracted ratio. Shifts
                # below 1e-6 GeV are avoided: the inversion then loses precision.
                slope = calculation.subtraction_slope(meson, couplings) / 2
                for shift in (1e-4, 1e-5):
                    alp_mass = masses[meson] + shift
                    content = source @ generators[meson] / (masses[meson] ** 2 - alp_mass**2)
                    # The total comes from the matrix inversion, not from the pole terms.
                    total = coupling_by_matrix_inversion(
                        alp_mass, couplings, 0.025, meson_calculation.SINGLET_MASS_SQUARED
                    )
                    deviation = total / content / proton_couplings[meson] - 1
                    np.testing.assert_allclose(deviation, slope * shift, rtol=2e-3)

    def test_eta_mass_changes_only_the_eta_denominator(self):
        lo_mass = meson_calculation.neutral_mesons()[0][1]
        measured = calculation.MEASURED_ETA_MASS
        for alp_mass in calculation.ALP_MASSES:
            changed = calculation.pole_terms(alp_mass, eta_pole_mass=measured)
            factor = (lo_mass**2 - alp_mass**2) / (measured**2 - alp_mass**2)
            np.testing.assert_allclose(
                changed, calculation.pole_terms(alp_mass) * [1, factor, 1], rtol=1e-12
            )


class VanishingMassTest(unittest.TestCase):
    def test_polynomial_roots_against_sign_changes(self):
        """Search between the poles below 2 GeV with the matrix inversion."""
        poles = meson_calculation.neutral_mesons()[0]
        for couplings in ALL_COUPLINGS:
            for singlet in SINGLET_VALUES:

                def coupling(alp_mass):
                    return coupling_by_matrix_inversion(
                        alp_mass, couplings, singlet, meson_calculation.SINGLET_MASS_SQUARED
                    )

                found = []
                boundaries = [0.0, *poles, 2.0]
                for lower, upper in zip(boundaries[:-1], boundaries[1:]):
                    grid = np.linspace(lower + 1e-5, upper - 1e-5, 2001)
                    values = np.array([coupling(alp_mass) for alp_mass in grid])
                    for index in np.flatnonzero(values[:-1] * values[1:] < 0):
                        found.append(brentq(coupling, grid[index], grid[index + 1], xtol=1e-13))
                roots = calculation.vanishing_masses(couplings, singlet_coefficient=singlet)
                np.testing.assert_allclose(roots[roots < 2.0], found, rtol=1e-8)

    def test_errors_of_vanishing_masses(self):
        step = 1e-5
        for index, vanishing_mass in enumerate(calculation.vanishing_masses()):
            charge_error, singlet_slope = calculation.vanishing_mass_errors(vanishing_mass)
            singlet_difference = (
                calculation.vanishing_masses(singlet_coefficient=0.025 + step)[index]
                - calculation.vanishing_masses(singlet_coefficient=0.025 - step)[index]
            ) / (2 * step)
            charge_differences = [
                (
                    calculation.vanishing_masses(charges=CHARGES + step * unit)[index]
                    - calculation.vanishing_masses(charges=CHARGES - step * unit)[index]
                )
                / (2 * step)
                for unit in np.eye(3)
            ]
            np.testing.assert_allclose(singlet_slope, singlet_difference, rtol=1e-5)
            np.testing.assert_allclose(
                charge_error,
                np.linalg.norm(charge_differences * calculation.PROTON_AXIAL_CHARGE_ERRORS),
                rtol=1e-5,
            )


class RatioErrorTest(unittest.TestCase):
    def test_first_order_error_against_finite_differences(self):
        step = 1e-6
        for couplings in ALL_COUPLINGS:
            for alp_mass in calculation.ALP_MASSES:
                gradient = [
                    (
                        calculation.coherent_to_incoherent_ratio(
                            alp_mass, couplings, charges=CHARGES + step * unit
                        )
                        - calculation.coherent_to_incoherent_ratio(
                            alp_mass, couplings, charges=CHARGES - step * unit
                        )
                    )
                    / (2 * step)
                    for unit in np.eye(3)
                ]
                np.testing.assert_allclose(
                    calculation.ratio_charge_error(alp_mass, couplings),
                    np.linalg.norm(gradient * calculation.PROTON_AXIAL_CHARGE_ERRORS),
                    rtol=1e-5,
                )

    def test_sampled_interval_where_first_order_is_sufficient(self):
        lower, upper = calculation.ratio_charge_interval(0.4)
        self.assertAlmostEqual(
            (upper - lower) / 2 / calculation.ratio_charge_error(0.4), 1.0, delta=0.02
        )


class BremsstrahlungTest(unittest.TestCase):
    def test_offshellness_from_four_momenta(self):
        self.assertEqual(calculation.derive_offshellness(), 0)
        # Exact on-shell momenta, collision energy low enough for double precision.
        alp_mass, transverse_momentum, rapidity, energy = 0.5, 0.3, 1.0, 20.0
        beam = np.array([energy / 2, 0, 0, np.sqrt(energy**2 / 4 - calculation.PROTON_MASS**2)])
        transverse_mass = np.hypot(alp_mass, transverse_momentum)
        alp = np.array(
            [
                transverse_mass * np.cosh(rapidity),
                transverse_momentum,
                0,
                transverse_mass * np.sinh(rapidity),
            ]
        )
        difference = beam - alp
        fraction = (alp[0] + alp[3]) / (beam[0] + beam[3])
        self.assertAlmostEqual(
            difference[0] ** 2 - np.sum(difference[1:] ** 2) - calculation.PROTON_MASS**2,
            -calculation.bremsstrahlung_denominator(fraction, transverse_momentum, alp_mass)
            / fraction,
            places=10,
        )

    def test_definitions_of_momentum_fraction(self):
        for transverse_momentum in calculation.TRANSVERSE_MOMENTA:
            for rapidity in calculation.RAPIDITIES:
                fraction = calculation.light_cone_fraction(rapidity, transverse_momentum, 0.5)
                target_frame, centre_of_mass = calculation.longitudinal_fractions(
                    rapidity, transverse_momentum, 0.5
                )
                self.assertAlmostEqual(target_frame / fraction, 1.0, delta=2e-8)
                self.assertAlmostEqual(
                    centre_of_mass / fraction, 1 - np.exp(-2 * rapidity), delta=2e-8
                )

    def test_offshellness_minimum_and_rapidity_condition(self):
        for transverse_momentum in calculation.TRANSVERSE_MOMENTA:
            fractions = np.linspace(1e-3, 1, 200_001)
            offshellness = (
                calculation.bremsstrahlung_denominator(fractions, transverse_momentum, 0.5)
                / fractions
            )
            smallest, best_fraction = calculation.minimal_offshellness(transverse_momentum, 0.5)
            self.assertAlmostEqual(offshellness.min(), smallest, places=8)
            self.assertAlmostEqual(fractions[offshellness.argmin()], best_fraction, delta=1e-4)
            for maximal in (1.0, 2.0, 4.0):
                rapidity = calculation.smallest_rapidity_for_offshellness(
                    maximal, transverse_momentum, 0.5
                )
                if maximal < smallest:
                    self.assertIsNone(rapidity)
                    continue
                fraction = calculation.light_cone_fraction(rapidity, transverse_momentum, 0.5)
                self.assertAlmostEqual(
                    fraction, fractions[np.argmax(offshellness <= maximal)], delta=1e-5
                )

    def test_form_factor(self):
        self.assertEqual(calculation.squared_proton_form_factor(0.0, 1.0), 1.0)
        self.assertAlmostEqual(calculation.squared_proton_form_factor(4.0, 2.0), 0.25)

    def test_subtraction_vanishes_linearly_at_pole(self):
        ratio, value, slope, symbols = calculation.derive_subtraction_near_pole()
        alp_mass, meson_mass, numerator, regular_part = symbols
        self.assertEqual(value, 0)
        self.assertEqual(
            sp.simplify(slope + 4 * meson_mass * regular_part(meson_mass) / numerator), 0
        )
        # The kinematic factors of w_a cancel.
        self.assertEqual(ratio.free_symbols, {alp_mass, meson_mass, numerator})

    def test_subtraction_slope_numerically(self):
        masses = meson_calculation.neutral_mesons()[0]
        for couplings in ALL_COUPLINGS:
            for meson in range(3):

                def subtracted_ratio(shift):
                    terms = calculation.pole_terms(masses[meson] + shift, couplings)
                    total = calculation.proton_axial_coupling(masses[meson] + shift, couplings)
                    return (total**2 - np.sum(terms**2)) / terms[meson] ** 2

                step = 1e-6
                np.testing.assert_allclose(
                    (subtracted_ratio(step) - subtracted_ratio(-step)) / (2 * step),
                    calculation.subtraction_slope(meson, couplings),
                    rtol=1e-4,
                )
                self.assertLess(abs(subtracted_ratio(step)), 1e-2)


if __name__ == "__main__":
    unittest.main()
