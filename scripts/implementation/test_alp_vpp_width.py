"""Alda normalization, mass-source, and crossing-symmetry checks for VPP."""
from dataclasses import replace
import importlib.util
import math
import pathlib
import sys
import types
import unittest
from unittest.mock import patch

import numpy as np

from . import alp_vpp_width as implementation
from .alp_vv_width import read_preliminary_fit_parameters

HAS_GVAR = importlib.util.find_spec('gvar') is not None
if HAS_GVAR:
    from alpaca_chiral import vector_two_pseudoscalar as library
else:
    library = None


def _load_library_module_for_test(generators, masses_map, quark_masses_diag):
    """Return alpaca_chiral.vector_two_pseudoscalar, using lightweight stubs if gvar is absent."""
    if library is not None:
        return library, None
    repo_root = pathlib.Path(__file__).resolve().parents[2]
    pkg = types.ModuleType('alpaca_chiral')
    pkg.__path__ = [str(repo_root / 'alpaca_chiral')]
    pseudoscalar_diag = types.ModuleType('alpaca_chiral.pseudoscalar_diag')
    pseudoscalar_diag.ALPcouplings = object
    pseudoscalar_diag._no_mixing_couplings = lambda couplings, ma: None
    pseudoscalar_diag.cqV_no_mixing = lambda couplings, ma: np.zeros((3, 3), dtype=complex)
    pseudoscalar_diag.fit_results = {
        'B0mu': quark_masses_diag[0],
        'B0md': quark_masses_diag[1],
        'B0ms': quark_masses_diag[2],
        'm02': 0.8**2,
        'B0mq': np.diag(quark_masses_diag),
    }
    pseudoscalar_diag.mass_sol = lambda bmu, bmd, bms, m02: (
        np.array([bmu + bmd, (bmu + bmd + 4 * bms) / 3, m02]), np.eye(3))
    three_pseudoscalar = types.ModuleType('alpaca_chiral.three_pseudoscalar')
    three_pseudoscalar.F_PI = 0.093
    three_pseudoscalar._pseudoscalars = lambda: {
        name: (masses_map[name], gen.conj().T) for name, gen in generators.items()
    }
    vector_inputs = types.ModuleType('alpaca_chiral.vector_inputs')
    vector_inputs._read_vector_inputs = lambda: None
    injected = {
        'alpaca_chiral': pkg,
        'alpaca_chiral.pseudoscalar_diag': pseudoscalar_diag,
        'alpaca_chiral.three_pseudoscalar': three_pseudoscalar,
        'alpaca_chiral.vector_inputs': vector_inputs,
    }
    spec = importlib.util.spec_from_file_location(
        'alpaca_chiral.vector_two_pseudoscalar',
        repo_root / 'alpaca_chiral' / 'vector_two_pseudoscalar.py',
    )
    module = importlib.util.module_from_spec(spec)
    with patch.dict(sys.modules, injected):
        spec.loader.exec_module(module)
    return module, injected


class VPPConventionTests(unittest.TestCase):
    """Check generator norms and a pure d2 amplitude against the trace formula."""

    def test_alda_generator_norms(self):
        generator_sets = [implementation._meson_inputs(implementation.EPSILON_K)[0]]
        if library is not None:
            generator_sets.append(library._meson_inputs()[0])
        for generators in generator_sets:
            for name, generator in generators.items():
                with self.subTest(name=name):
                    self.assertAlmostEqual(np.trace(generator.conj().T @ generator).real, 2.)

    def test_crossed_d2_mass_source(self):
        fitted = read_preliminary_fit_parameters()
        fitted = replace(fitted, odd_coefficients=dict(d1=0., d2=1., d3=0., d4=0.),
                         shared_total_widths={**fitted.shared_total_widths, 'rhoplus': .1491})
        axial = np.diag([1., 0., 0.])
        zero = np.zeros((3, 3))
        amplitude = implementation.build_vpp_amplitude(
            1.5, axial, zero, ('omega', 'pi+', 'pi-'), 1000.,
            g_v=.065, fit_parameters=fitted)
        generators, _ = implementation._meson_inputs(implementation.EPSILON_K)
        first, second = (generators[name].conj().T for name in ('pi+', 'pi-'))
        external = fitted.vector_generators['omega']
        s, t = .25, .95
        u = 1.5**2+sum(m*m for m in amplitude.masses)-s-t
        expected = 0j
        mass = fitted.even_parameters['m_rho_GeV']
        width = fitted.shared_total_widths['rhoplus']
        for internal in implementation._real_components(0, 1):
            for emitted, source, virtuality, sign in ((first, second, t, 1),
                                                      (second, first, u, -1)):
                # i chi_- = +{lambda,chi}/f_pi; N(d2)=-8 Tr({TV,TR}Y).
                mass_trace = np.trace((external@internal+internal@external)
                                     @ (source@fitted.quark_mass_matrix
                                        + fitted.quark_mass_matrix@source))/.093
                expected += (sign*math.sqrt(2)*.065/(.093*1000.*.78266)
                             *np.trace(internal@(emitted@axial-axial@emitted))
                             *(-8*mass_trace)/(virtuality-mass**2+1j*mass*width))
        self.assertGreater(abs(expected), 0.)
        np.testing.assert_allclose(amplitude(s, t)[0], expected, rtol=1e-13)
        masses_map = {name: meson.mass for name, meson in implementation._MESONS.items()}
        lib_mod, _ = _load_library_module_for_test(
            generators, masses_map, np.diag(fitted.quark_mass_matrix).real)
        library_fit = dict(vector_generators=fitted.vector_generators,
                           vector_masses=fitted.vector_masses,
                           quark_mass_matrix=fitted.quark_mass_matrix,
                           odd_coefficients=fitted.odd_coefficients,
                           even_parameters={**fitted.even_parameters, 'G_V_GeV': .065})
        with patch.object(lib_mod, '_read_vector_inputs', return_value=library_fit), \
             patch.object(lib_mod, '_no_mixing_couplings', return_value=(axial, zero, zero)), \
             patch.object(lib_mod, 'cqV_no_mixing', return_value=zero):
            library_amplitude = lib_mod.vector_two_pseudoscalar_amplitude(
                1.5, 1000., None, 'omega', 'pi+', 'pi-')
        np.testing.assert_allclose(library_amplitude(s, t)[0], expected, rtol=1e-13)

    def test_s_channel_sign_and_omega_three_pion_crossing_symmetry(self):
        """Verify +s/+t/-u signs and exact s <-> t <-> u crossing via pi^0 -> omega pi^+ pi^-."""
        fitted = read_preliminary_fit_parameters()
        f_pi = 0.093
        f_a = 1000.
        g_v = 0.065
        m_omega = 0.78266
        m_rho = 0.775
        gamma_rho = 0.1491
        generators, tree_masses = implementation._meson_inputs(implementation.EPSILON_K)
        m_pi = tree_masses['pi+']
        chi_iso = np.diag([m_pi**2, m_pi**2, m_pi**2]).astype(complex)
        t_omega = np.diag([1., 1., 0.]) / math.sqrt(2)
        t_rho0 = np.diag([1., -1., 0.]) / math.sqrt(2)
        t_phi = np.diag([0., 0., 1.])
        lam_pi0 = np.diag([1., -1., 0.]).astype(complex)
        # Incoming pi^0 source mapping: 2 c_q^A / f_a = -lam_pi0 / f_pi, -2{c_q^P,chi}/f_a = +{lam_pi0,chi}/f_pi.
        c_pi0 = -f_a / (2 * f_pi) * lam_pi0
        iso_fit = replace(
            fitted,
            vector_generators={'rho0': t_rho0, 'omega': t_omega, 'phi': t_phi},
            vector_masses={'rho0': m_rho, 'omega': m_omega, 'phi': 1.019461},
            even_parameters={**fitted.even_parameters, 'm_rho_GeV': m_rho},
            shared_total_widths={
                **fitted.shared_total_widths,
                'rho0': gamma_rho, 'rhoplus': gamma_rho,
            },
            quark_mass_matrix=chi_iso,
        )
        m_a = 1.5
        s_val, t_val = 0.35, 0.92
        masses_map = {name: meson.mass for name, meson in implementation._MESONS.items()}
        lib_mod, _ = _load_library_module_for_test(
            generators, masses_map, np.array([m_pi**2 / 2, m_pi**2 / 2, m_pi**2 / 2]))

        # Case 1 (d1=1, d2=0, d3=1): m_X^2 cancels in d1*m_X^2 - d3*(m_X^2 - m_omega^2 - r^2) = m_omega^2 + r^2,
        # so the amplitude is identically s <-> t <-> u symmetric at any m_a > m_omega + 2 m_pi.
        # Case 2 (d1=0, d2=1, d3=0): pure mass-source d2 term, also identically s <-> t <-> u symmetric.
        for label, odd_coeffs, axial, pseudoscalar, numerator_fn in (
            ('derivative_d1_eq_d3', dict(d1=1., d2=0., d3=1., d4=0.), c_pi0, np.zeros((3, 3)),
             lambda r2: 8 * g_v * (m_omega**2 + r2) / (f_pi**3 * m_omega)),
            ('mass_source_d2', dict(d1=0., d2=1., d3=0., d4=0.), c_pi0, c_pi0,
             lambda r2: 64 * g_v * m_pi**2 / (f_pi**3 * m_omega)),
        ):
            with self.subTest(case=label):
                case_fit = replace(iso_fit, odd_coefficients=odd_coeffs)
                amp = implementation.build_vpp_amplitude(
                    m_a, axial, pseudoscalar, ('omega', 'pi+', 'pi-'), f_a,
                    g_v=g_v, fit_parameters=case_fit)
                u_val = m_a**2 + sum(m * m for m in amp.masses) - s_val - t_val
                # Check s <-> t <-> u crossing symmetry directly on the callable amplitude:
                f_stu = amp(s_val, t_val)[0]
                f_tsu = amp(t_val, s_val)[0]
                f_ust = amp(u_val, s_val)[0]
                np.testing.assert_allclose(f_stu, f_tsu, rtol=1e-13)
                np.testing.assert_allclose(f_stu, f_ust, rtol=1e-13)
                pole = m_rho**2 - 1j * m_rho * gamma_rho
                expected = sum(numerator_fn(r2) / (r2 - pole) for r2 in (s_val, t_val, u_val))
                np.testing.assert_allclose(f_stu, expected, rtol=1e-13)

                # Verify alpaca_chiral.vector_two_pseudoscalar matches the same crossing-symmetric result
                # (with matched rho0/rho+ widths).
                library_fit = dict(
                    vector_generators=case_fit.vector_generators,
                    vector_masses=case_fit.vector_masses,
                    quark_mass_matrix=case_fit.quark_mass_matrix,
                    odd_coefficients=case_fit.odd_coefficients,
                    even_parameters={**case_fit.even_parameters, 'G_V_GeV': g_v},
                )
                with patch.object(lib_mod, '_read_vector_inputs', return_value=library_fit), \
                     patch.object(lib_mod, '_no_mixing_couplings',
                                  return_value=(axial, pseudoscalar, np.zeros((3, 3)))), \
                     patch.object(lib_mod, 'cqV_no_mixing', return_value=np.zeros((3, 3))):
                    lib_amp = lib_mod.vector_two_pseudoscalar_amplitude(
                        m_a, f_a, None, 'omega', 'pi+', 'pi-')
                # Note: alpaca_chiral uses fixed PDG rho0 width 0.1474 and rho+ width 0.1491;
                # compare against exact analytic sum with those widths.
                pole_s = m_rho**2 - 1j * m_rho * 0.1474
                pole_tu = m_rho**2 - 1j * m_rho * 0.1491
                expected_lib = (numerator_fn(s_val) / (s_val - pole_s)
                                + numerator_fn(t_val) / (t_val - pole_tu)
                                + numerator_fn(u_val) / (u_val - pole_tu))
                np.testing.assert_allclose(lib_amp(s_val, t_val)[0], expected_lib, rtol=1e-13)


class VPPNeutralKaonTests(unittest.TestCase):
    """Compare physical-state coefficients with explicit outgoing flavor bras."""

    @classmethod
    def setUpClass(cls):
        cls.fitted = read_preliminary_fit_parameters()
        cls.epsilon_k = .13+.21j
        normalization = math.sqrt(2*(1+abs(cls.epsilon_k)**2))
        cls.p_mixing = (1+cls.epsilon_k)/normalization
        cls.q_mixing = (1-cls.epsilon_k)/normalization
        cls.axial = np.diag([.2, .4, .8]).astype(complex)
        cls.axial[1, 2] = .31+.17j
        cls.axial[2, 1] = cls.axial[1, 2].conjugate()
        cls.pseudoscalar = np.diag([.9, -.3, .5]).astype(complex)
        cls.pseudoscalar[1, 2] = -.12+.28j
        cls.pseudoscalar[2, 1] = cls.pseudoscalar[1, 2].conjugate()
        cls.vector_source = np.zeros((3, 3), complex)
        cls.vector_source[1, 2] = .7+.4j
        cls.vector_source[2, 1] = .7-.4j

    def amplitude(self, vector, first, second, axial=None, pseudoscalar=None):
        return implementation.build_vpp_amplitude(
            2.5, self.axial if axial is None else axial,
            self.pseudoscalar if pseudoscalar is None else pseudoscalar,
            (vector, first, second), 1000., g_v=.065,
            c_q_VS=self.vector_source, fit_parameters=self.fitted,
            epsilon_k=self.epsilon_k)

    def flavor_weights(self, name):
        if name not in ('KL', 'KS'):
            return ((name, 1.),)
        return (('K0', self.p_mixing.conjugate()),
                ('K0bar', (-1 if name == 'KL' else 1)*self.q_mixing.conjugate()))

    def test_complex_mixing_projects_all_coefficients(self):
        for vector in ('omega', 'phi'):
            for pair in (('KL', 'KL'), ('KL', 'KS'), ('KS', 'KS'),
                         ('pi0', 'KL'), ('KS', 'eta')):
                physical = self.amplitude(vector, *pair)
                flavor_amplitudes = [
                    (first_weight*second_weight,
                     self.amplitude(vector, first_flavor, second_flavor))
                    for first_flavor, first_weight in self.flavor_weights(pair[0])
                    for second_flavor, second_weight in self.flavor_weights(pair[1])]
                for s, t in ((1.2, 2.0), (1.4, 2.2), (1.7, 1.9)):
                    with self.subTest(vector=vector, pair=pair, s=s, t=t):
                        expected = sum((weight*np.asarray(amplitude(s, t))
                                        for weight, amplitude in flavor_amplitudes),
                                       np.zeros(3, complex))
                        np.testing.assert_allclose(physical(s, t), expected,
                                                   rtol=3e-13, atol=1e-16)

    def test_odd_equal_kaons_vanish_and_mixed_kaons_survive(self):
        for vector in ('omega', 'phi'):
            for pair in (('KL', 'KL'), ('KS', 'KS'), ('K0', 'K0'), ('K0bar', 'K0bar')):
                with self.subTest(vector=vector, pair=pair):
                    self.assertEqual(self.amplitude(vector, *pair).terms, ())
            mixed = self.amplitude(vector, 'KL', 'KS')
            flavor = self.amplitude(vector, 'K0', 'K0bar')
            for s, t in ((1.2, 2.), (1.4, 2.2)):
                self.assertGreater(abs(mixed(s, t)[0]), 1e-8)
                np.testing.assert_allclose(mixed(s, t)[0],
                    2*self.p_mixing.conjugate()*self.q_mixing.conjugate()*flavor(s, t)[0],
                    rtol=3e-13)
                reverse = self.amplitude(vector, 'KS', 'KL')
                u = mixed.alp_mass**2+sum(m*m for m in mixed.masses)-s-t
                np.testing.assert_allclose(reverse(s, u)[0], -mixed(s, t)[0], rtol=3e-13)
                self.assertAlmostEqual(reverse.squared(s, u), mixed.squared(s, t), places=14)

    def test_forbidden_equal_kaon_width_skips_quadrature(self):
        with patch.object(implementation, 'quad', side_effect=AssertionError('quadrature called')):
            for vector in ('omega', 'phi'):
                width = implementation.alp_vpp_width(
                    2.5, self.axial, self.pseudoscalar, (vector, 'KL', 'KL'),
                    1000., g_v=.065, c_q_VS=self.vector_source,
                    fit_parameters=self.fitted, epsilon_k=self.epsilon_k)
                self.assertEqual(width, 0.)

    def test_each_odd_source_has_the_neutral_pair_selection_rule(self):
        zero = np.zeros((3, 3))
        for vector in ('omega', 'phi'):
            for axial, pseudoscalar in ((self.axial, zero), (zero, self.pseudoscalar)):
                with self.subTest(vector=vector, axial=bool(np.any(axial))):
                    self.assertEqual(self.amplitude(vector, 'KL', 'KL', axial, pseudoscalar).terms, ())
                    self.assertGreater(abs(self.amplitude(vector, 'KL', 'KS', axial, pseudoscalar)(1.2, 2.)[0]), 1e-8)


if __name__ == '__main__':
    unittest.main()
