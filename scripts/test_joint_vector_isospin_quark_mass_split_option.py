"""Tests of the light-quark mass split option (x_u != x_d) of the joint vector likelihood.

Run: .venv/bin/python -m unittest scripts.test_joint_vector_isospin_quark_mass_split_option
Cheap quadrature orders (1, 3, 4); the point is the best accepted endpoint
basin_probes/even_shared_widths. Reference numbers come from the task-5.1
script derive_rho_omega_mixing_and_phi_channel_split.py.
"""
import sys
import unittest
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import derive_rho_omega_mixing_and_phi_channel_split as mixing_derivation  # noqa: E402
import fit_babar_kkpi_global_vector_sector as joint_fit  # noqa: E402
import joint_vector_isospin_quark_mass_split_option as option  # noqa: E402
import refit_joint_vector_sensitivity as sensitivity  # noqa: E402
import test_joint_vector_double_trace_singlet_source_option as double_trace_tests  # noqa: E402
from fit_babar_kkpi_g_coefficients import CHANNELS  # noqa: E402

ORDERS = (1, 3, 4)
BEST = np.asarray(sensitivity.accepted_context()['accepted'][0]['endpoint'], dtype=float)
DERIVATION = mixing_derivation.derive()
ENDPOINT_NUMBERS = mixing_derivation.evaluate(DERIVATION)


def symbolic_value(expression, model, point, theta=0.):
    """Evaluate a 5.1 SymPy expression at the model spurion and an even-sector point."""
    up, down, strange = model.spurion_diagonal
    splitting = model.mass_splitting_coefficient(point, point[1])
    return complex(sp.N(sp.sympify(expression).subs({
        mixing_derivation.x_u: up, mixing_derivation.x_d: down, mixing_derivation.x_s: strange,
        mixing_derivation.x_l: (up+down)/2, mixing_derivation.mass_splitting_coefficient: splitting,
        mixing_derivation.double_trace_mass_coefficient: point[3], mixing_derivation.singlet_shift: point[2],
        mixing_derivation.vector_mass_squared: point[0]**2+2*splitting*(up+down),
        mixing_derivation.F_V: point[4], mixing_derivation.z_V: point[5], mixing_derivation.y_V: 0,
        mixing_derivation.mixing_angle: theta})))


class OffReproducesBaseline(unittest.TestCase):
    """Option off: residual and Jacobian bitwise equal to the baseline; no coordinate added."""

    def test_blocks_bitwise(self):
        baseline = joint_fit.GlobalLikelihood(*ORDERS, bin_block_size=4)
        model = option.IsospinQuarkMassSplitLikelihood(*ORDERS, bin_block_size=4)
        self.assertTrue(np.array_equal(model.residual(BEST), baseline.residual(BEST)))
        self.assertTrue(np.array_equal(model.jacobian(BEST), baseline.jacobian(BEST)))

    def test_full_grids_bitwise(self):
        baseline = joint_fit.GlobalLikelihood(*ORDERS)
        model = option.IsospinQuarkMassSplitLikelihood(*ORDERS)
        self.assertTrue(np.array_equal(model.residual(BEST), baseline.residual(BEST)))
        self.assertTrue(np.array_equal(model.babar_blocks(BEST, model.unpack(BEST), derivatives=True),
                                       baseline.babar_blocks(BEST, baseline.unpack(BEST), derivatives=True)))

    def test_no_new_coordinate(self):
        for switch in (False, True):
            model = option.IsospinQuarkMassSplitLikelihood(*ORDERS, bin_block_size=4, isospin_quark_mass_split=switch)
            self.assertEqual(tuple(model.parameter_names), joint_fit.PARAMETER_NAMES)
            lower, upper = model.parameter_bounds()
            baseline_lower, baseline_upper = joint_fit.parameter_bounds(model)
            self.assertTrue(np.array_equal(lower, baseline_lower) and np.array_equal(upper, baseline_upper))
            self.assertEqual(model.initial().shape, (32,))
            if switch:
                residual, jacobian = model.residual(BEST), model.jacobian(BEST)
                self.assertEqual(jacobian.shape, (75, 32))
                self.assertEqual(residual.size-jacobian.shape[1], 43)
                self.assertTrue(np.all(np.isfinite(jacobian)))

    def test_incompatible_options_refused(self):
        for options in (dict(source_hypothesis='universal'), dict(regulator_gev=3.),
                        dict(inverse_mass_branch='second')):
            with self.assertRaises(ValueError):
                option.IsospinQuarkMassSplitLikelihood(*ORDERS, bin_block_size=4, isospin_quark_mass_split=True,
                                                       **options)


class MassMatrixAgainstDerivation(unittest.TestCase):
    """Mass entries, mixing components, residues and phi traces equal the 5.1 results."""

    @classmethod
    def setUpClass(cls):
        cls.model = option.IsospinQuarkMassSplitLikelihood(*ORDERS, bin_block_size=4, isospin_quark_mass_split=True)
        cls.state = cls.model.unpack(BEST)
        cls.point, cls.sector, cls.mk = cls.state[:3]
        cls.split = cls.model.isospin_split(cls.state)

    def test_spurion_is_the_5_1_spurion(self):
        np.testing.assert_allclose(self.model.spurion_diagonal, ENDPOINT_NUMBERS['spurion_gev2'], rtol=0, atol=1e-15)
        self.assertLess(abs(self.model.spurion_diagonal[:2].mean()-self.model.assumptions['xl_gev2']), 1e-12)

    def test_symmetric_limit_reproduces_fit_masses(self):
        light = self.model.assumptions['xl_gev2']
        matrix = self.model.neutral_mass_matrix(self.point, self.mk,
                                                (light, light, self.model.assumptions['xs_gev2']))
        self.assertEqual(matrix[0, 1], 0.)
        self.assertEqual(matrix[0, 2], 0.)
        self.assertAlmostEqual(matrix[0, 0], self.point[0]**2, places=13)
        kernel = np.asarray(option.calibration.J.MASS_KERNEL(*self.point[:4], light, self.model.assumptions['xs_gev2']))
        np.testing.assert_allclose(matrix[1:, 1:], kernel, rtol=0, atol=1e-13)
        np.testing.assert_allclose(np.sqrt(np.linalg.eigvalsh(matrix[1:, 1:])), self.sector.masses[1:],
                                   rtol=0, atol=1e-12)

    def test_split_changes_only_rho_offdiagonal_entries(self):
        light = self.model.assumptions['xl_gev2']
        symmetric = self.model.neutral_mass_matrix(self.point, self.mk,
                                                   (light, light, self.model.assumptions['xs_gev2']))
        split = self.model.neutral_mass_matrix(self.point, self.mk)
        difference = split-symmetric
        np.testing.assert_allclose(np.diag(difference), 0., atol=1e-13)
        self.assertLess(abs(difference[1, 2]), 1e-13)
        self.assertAlmostEqual(split[0, 1], ENDPOINT_NUMBERS['rho_omega_ideal_gev2'], places=14)
        self.assertAlmostEqual(split[0, 2], ENDPOINT_NUMBERS['rho_phi_ideal_gev2'], places=14)

    def test_first_order_entries_equal_5_1(self):
        entries = self.split['entries']
        self.assertAlmostEqual(self.split['mass_splitting_coefficient'], ENDPOINT_NUMBERS['mass_splitting_coefficient'],
                               places=13)
        self.assertAlmostEqual(self.split['theta'], ENDPOINT_NUMBERS['mixing_angle_rad'], places=13)
        for key, reference in (('rho_omega_ideal', 'rho_omega_ideal_gev2'), ('rho_phi_ideal', 'rho_phi_ideal_gev2'),
                               ('omega', 'rho_omega_physical_gev2'), ('phi', 'rho_phi_physical_gev2')):
            self.assertAlmostEqual(entries[key], ENDPOINT_NUMBERS[reference], places=14)
        closed_forms = {'rho_omega_ideal': DERIVATION['rho_omega_ideal'], 'rho_phi_ideal': DERIVATION['rho_phi_ideal'],
                        'omega': DERIVATION['rho_omega_physical'], 'phi': DERIVATION['rho_phi_physical']}
        for key, expression in closed_forms.items():
            value = symbolic_value(expression, self.model, self.point, self.split['theta'])
            self.assertAlmostEqual(entries[key], value.real, places=14)

    def test_pole_components_equal_5_1(self):
        np.testing.assert_allclose([self.split['rho_in_omega'].real, self.split['rho_in_omega'].imag],
                                   ENDPOINT_NUMBERS['rho_in_omega'], rtol=1e-12, atol=0)
        np.testing.assert_allclose([self.split['rho_in_phi'].real, self.split['rho_in_phi'].imag],
                                   ENDPOINT_NUMBERS['rho_in_phi'], rtol=1e-12, atol=0)

    def test_rho_state_component_sign(self):
        # Exact residue at the pole a of [[a - s, d], [d, b - s]]^-1: eigenvector v (v^T v = 1) of the
        # complex symmetric matrix; its b-component over its a-component is d/(a - b) at first order.
        a, b, coupling = .60-.11j, .61-.0052j, 1e-5
        values, vectors = np.linalg.eig(np.array([[a, coupling], [coupling, b]]))
        vector = vectors[:, np.argmin(abs(values-a))]
        self.assertAlmostEqual(vector[1]/vector[0], coupling/(a-b), delta=1e-3*abs(coupling/(a-b)))
        component = option.mixing_functions()['pole_component'](a, b, coupling)
        self.assertAlmostEqual(-component, coupling/(a-b), places=15)

    def test_residue_shifts_equal_5_1(self):
        light = self.model.assumptions['xl_gev2']
        basis = option.IDEAL_BASIS
        shifted = option.VECTOR_SECTOR.source_residues(basis, np.diag(self.model.spurion_diagonal),
                                                       self.point[4], self.point[5])
        symmetric = option.VECTOR_SECTOR.source_residues(
            basis, np.diag([light, light, self.model.assumptions['xs_gev2']]), self.point[4], self.point[5])
        for name, after, before in zip(('rho', 'omega_I', 'phi_I'), shifted, symmetric):
            expected = symbolic_value(DERIVATION['residue_isospin_breaking'][name], self.model, self.point).real
            self.assertAlmostEqual(after-before, expected, places=14)
        symbolic = mixing_derivation.photon_residues(mixing_derivation.spurion())
        for name, value in zip(('rho', 'omega_I', 'phi_I'), shifted):
            self.assertAlmostEqual(value, symbolic_value(symbolic[name], self.model, self.point).real, places=14)

    def test_ideal_basis_is_the_5_1_basis(self):
        for matrix, symbolic in zip(option.IDEAL_BASIS, (mixing_derivation.GENERATOR_RHO,
                                                         mixing_derivation.GENERATOR_OMEGA_IDEAL,
                                                         mixing_derivation.GENERATOR_PHI_IDEAL)):
            np.testing.assert_allclose(np.real(matrix), np.array(symbolic, dtype=float), atol=1e-15)

    def test_babar_factors(self):
        isovector, light, strange = self.model.source_factors(self.point)
        up, down, _ = self.model.spurion_diagonal
        light_baseline = self.point[4]+2*self.point[5]*self.model.assumptions['xl_gev2']
        strange_baseline = self.point[4]+2*self.point[5]*self.model.assumptions['xs_gev2']
        self.assertAlmostEqual(isovector, light_baseline+self.point[5]*(up-down)/3, places=13)
        self.assertAlmostEqual(light, light_baseline+3*self.point[5]*(up-down), places=13)
        self.assertAlmostEqual(strange, strange_baseline, places=13)

    def test_omega_leptonic_change_equals_5_1(self):
        relative = abs(self.split['pole_residues'][1])**2/self.sector.residues[1]**2-1
        self.assertAlmostEqual(relative, ENDPOINT_NUMBERS['leptonic_relative_change']['omega'], delta=2e-3)

    def test_phi_rows_equal_5_1(self):
        baseline = joint_fit.GlobalLikelihood(*ORDERS, bin_block_size=4)
        _, _, details = baseline.old_blocks(BEST, baseline.unpack(BEST))
        _, _, option_details = self.model.old_blocks(BEST, self.state)
        ratios = np.array(option_details['phi_branching_predictions'])/np.array(details['phi_branching_predictions'])
        np.testing.assert_allclose(ratios, [ENDPOINT_NUMBERS['phi_charged_factor'], ENDPOINT_NUMBERS['phi_neutral_factor']],
                                   rtol=1e-12)
        residual = self.model.residual(BEST)
        self.assertAlmostEqual(float(residual[26:28]@residual[26:28]), ENDPOINT_NUMBERS['phi_shifted_chi2'], places=10)

    def test_response_first_order_against_exact_inverse(self):
        split = self.split
        masses = np.array([split['masses'][name] for name in ('rho', 'omega', 'phi')])
        matrix = np.diag(masses**2)
        matrix[0, 1] = matrix[1, 0] = split['entries']['omega']
        matrix[0, 2] = matrix[2, 0] = split['entries']['phi']
        exact = split['residues']@np.linalg.inv(matrix)@split['baseline_components']
        first_order = self.model.response(split)
        zeroth_order = (split['residues']/masses**2)@split['baseline_components']
        change = np.linalg.norm(first_order-zeroth_order)
        self.assertGreater(change, 0.)
        # Second-order remainder relative to the first-order change: about |delta|/m_rho^2 = 0.8%.
        self.assertLess(np.linalg.norm(first_order-exact), 2e-2*change)

    def test_offdiagonal_propagator_symbolic(self):
        expression, (a, b, delta, s) = option.first_order_offdiagonal_propagator()
        self.assertEqual(sp.simplify(expression+delta/((a-s)*(b-s))), 0)


class WiringAgainstIndependentAssembly(unittest.TestCase):
    """Symmetric limit gives the baseline rows; BaBar insertions are propagators times shifted residues."""

    def test_symmetric_spurion_reproduces_baseline(self):
        baseline = joint_fit.GlobalLikelihood(*ORDERS, bin_block_size=4)
        model = option.IsospinQuarkMassSplitLikelihood(*ORDERS, bin_block_size=4, isospin_quark_mass_split=True)
        light = model.assumptions['xl_gev2']
        model.spurion_diagonal = np.array([light, light, model.assumptions['xs_gev2']])
        np.testing.assert_allclose(model.residual(BEST), baseline.residual(BEST), rtol=1e-10, atol=1e-10)

    def test_babar_insertions_are_propagators_times_shifted_residues(self):
        model = option.IsospinQuarkMassSplitLikelihood(*ORDERS, isospin_quark_mass_split=True)
        model.residual(BEST)
        state = model.unpack(BEST)
        symbolic = mixing_derivation.photon_residues(mixing_derivation.spurion())
        rho_residue, omega_residue, phi_residue = (symbolic_value(symbolic[name], model, state[0]).real
                                                   for name in ('rho', 'omega_I', 'phi_I'))
        for channel in CHANNELS:
            rho, light_light, strange_strange, light_strange = double_trace_tests.ideal_propagators(
                model, state, channel, BEST)
            _, _, _, _, source_rho, source_light, source_strange = model.babar_cached[channel]
            np.testing.assert_allclose(source_rho/np.sqrt(2), rho*rho_residue, rtol=1e-11, atol=0)
            np.testing.assert_allclose(source_light/(3*np.sqrt(2)),
                                       light_light*omega_residue+light_strange*phi_residue, rtol=1e-11, atol=1e-14)
            np.testing.assert_allclose(-source_strange/3, light_strange*omega_residue+strange_strange*phi_residue,
                                       rtol=1e-11, atol=1e-14)
        self.assertIs(joint_fit.running_propagator, option.RUNNING_PROPAGATOR)

    def test_only_expected_rows_change(self):
        baseline = joint_fit.GlobalLikelihood(*ORDERS, bin_block_size=4).residual(BEST)
        residual = option.IsospinQuarkMassSplitLikelihood(*ORDERS, bin_block_size=4,
                                                          isospin_quark_mass_split=True).residual(BEST)
        unchanged = [*range(12, 16), *range(19, 26), 73, 74]
        self.assertTrue(np.array_equal(residual[unchanged], baseline[unchanged]))
        changed = [*range(0, 12), 16, 17, 18, 26, 27, *range(28, 73)]
        self.assertTrue(np.all(residual[changed] != baseline[changed]))


if __name__ == '__main__':
    unittest.main()
