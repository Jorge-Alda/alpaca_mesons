"""Physical invariants and pre-integration zeros of the photon PP width."""
import importlib.util
import math
import unittest
from dataclasses import replace
from unittest.mock import patch

import numpy as np

from .alp_photon_pp_width import (
    PhotonPPAmplitude, alp_photon_pp_width, build_photon_pp_amplitude,
    photon_pp_t_limits,
)
from .alp_vv_width import read_preliminary_fit_parameters
from .three_meson_width import _kaon_mixing_coefficients


class PhotonPPTests(unittest.TestCase):
    """Checks independent kinematics, Bose ordering and coherent kaon states."""

    @classmethod
    def setUpClass(cls):
        cls.fit = read_preliminary_fit_parameters()
        cls.axial = np.diag([0.8, -0.3, 0.15])
        cls.pseudoscalar = np.diag([0.1, 0.2, -0.1])

    def build(self, pair, **kwargs):
        return build_photon_pp_amplitude(1.5, self.axial, self.pseudoscalar,
                                         pair, 100., fit_parameters=self.fit, **kwargs)

    def test_gram_determinant(self):
        amplitude = PhotonPPAmplitude(1.5, (0.14, 0.49), ('pi+', 'K-'),
                                      ((0, 0.77, 0.15, 1., 0.),))
        s = 0.9
        lower, upper = photon_pp_t_limits(1.5, 0.14, 0.49, s)
        t = lower+0.37*(upper-lower)
        u = 1.5**2+0.14**2+0.49**2-s-t
        gram = np.array([[0., (u-0.14**2)/2, (t-0.49**2)/2],
                         [(u-0.14**2)/2, 0.14**2, (s-0.14**2-0.49**2)/2],
                         [(t-0.49**2)/2, (s-0.14**2-0.49**2)/2, 0.49**2]])
        self.assertAlmostEqual(amplitude.squared(s, t), np.linalg.det(gram)*abs(amplitude(s,t))**2)
        self.assertEqual(amplitude.squared(s, lower), 0.)
        self.assertEqual(amplitude.squared(s, upper), 0.)

    def test_width_normalization_massless_constant(self):
        # A constant scalar coefficient has integral m_a^10/480.
        class ConstantAmplitude(PhotonPPAmplitude):
            def __call__(self, s, t):
                return 1.+0j
        amplitude = ConstantAmplitude(1.5, (0., 0.), ('pi+', 'pi-'),
                                      ((0, 3., 0., 1., 0.),))
        with patch('scripts.implementation.alp_photon_pp_width.build_photon_pp_amplitude',
                   return_value=amplitude):
            width = alp_photon_pp_width(1.5, self.axial, self.pseudoscalar,
                                       ('pi+', 'pi-'), 100.)
        expected = 1.5**7/(122880*np.pi**3)
        self.assertAlmostEqual(width/expected, 1., places=12)

    def test_ordering(self):
        first, reversed_pair = self.build(('K+', 'K-')), self.build(('K-', 'K+'))
        s, t = 1.2, 0.6
        u = 1.5**2+sum(m*m for m in first.masses)-s-t
        self.assertAlmostEqual(abs(first(s,t)+reversed_pair(s,u)), 0., places=13)

    def test_kaon_bra_projection(self):
        epsilon = 0.12+0.08j  # Resolve conjugation unambiguously.
        flavor = self.build(('K0', 'K0bar'))
        reverse = self.build(('K0bar', 'K0'))
        physical = self.build(('KL', 'KS'), epsilon_k=epsilon)
        p_mixing, q_mixing = _kaon_mixing_coefficients(epsilon)
        expected = (p_mixing*q_mixing).conjugate()*(flavor(1.2,0.6)-reverse(1.2,0.6))
        self.assertAlmostEqual(abs(physical(1.2,0.6)-expected), 0., places=13)
        self.assertTrue(physical.terms)

    def test_forbidden_before_integration(self):
        with patch('scripts.implementation.alp_photon_pp_width.quad', side_effect=AssertionError('quadrature reached')):
            for pair, mass in ((('pi+', 'pi-'), 0.2), (('pi+', 'pi0'), 1.5),
                               (('pi0', 'eta'), 1.5), (('KS', 'KS'), 1.5),
                               (('KL', 'KL'), 1.5), (('K0', 'K0'), 1.5)):
                with self.subTest(pair=pair):
                    self.assertEqual(alp_photon_pp_width(mass, self.axial, self.pseudoscalar,
                        pair, 100., fit_parameters=self.fit), 0.)
        empty = self.build(('KS', 'KS'))
        self.assertEqual(empty(object(), object()), 0j)

    def test_conditional_gv_and_source_scaling(self):
        amplitude = self.build(('pi+', 'pi-'))
        scaled_gv = self.build(('pi+', 'pi-'), g_v=2*self.fit.even_parameters['G_V_GeV'])
        scaled_source = build_photon_pp_amplitude(1.5, 2*self.axial, 2*self.pseudoscalar,
                     ('pi+', 'pi-'), 100., fit_parameters=self.fit)
        self.assertAlmostEqual(abs(scaled_gv(.6,.7)-2*amplitude(.6,.7)), 0., places=13)
        self.assertAlmostEqual(abs(scaled_source(.6,.7)-2*amplitude(.6,.7)), 0., places=13)

    def test_charged_c4_contributes(self):
        coefficients = dict(self.fit.odd_coefficients)
        coefficients['c4'] += 1.
        altered = replace(self.fit, odd_coefficients=coefficients)
        baseline = self.build(('K+', 'K-'))
        changed = build_photon_pp_amplitude(1.5, self.axial, self.pseudoscalar,
                     ('K+', 'K-'), 100., fit_parameters=altered)
        self.assertGreater(abs(changed(1.2,.6)-baseline(1.2,.6)), 1e-8)
        neutral = self.build(('K0', 'K0bar'))
        neutral_changed = build_photon_pp_amplitude(1.5, self.axial, self.pseudoscalar,
                     ('K0', 'K0bar'), 100., fit_parameters=altered)
        self.assertEqual(neutral.terms, neutral_changed.terms)

    def test_chiral_limit_wzw_and_vector_constructive_interference(self):
        """Verify chiral-limit pi^0 and eta_8 -> gamma pi^+ pi^- signs and constructive interference."""
        f_pi = 0.093
        vector_mass = 0.775
        vector_decay = math.sqrt(2) * f_pi
        even_coupling = f_pi**2 / vector_decay
        number_colors = 3
        alpha_em = self.fit.alpha_em
        electric_charge = math.sqrt(4 * math.pi * alpha_em)
        # Double-VMD odd coefficients in canonical epsilon^{0123}=+1 convention.
        odd_dvmd = {
            'c1': 0., 'c2': 0., 'c3': 0., 'c4': 0., 'c5': 0.,
            'c6': number_colors * vector_mass / (64 * math.sqrt(2) * math.pi**2 * vector_decay),
            'c7': 0.,
            'd1': number_colors * vector_mass**2 / (64 * math.pi**2 * vector_decay**2)
                  - f_pi**2 / (8 * vector_decay**2),
            'd2': 0.,
            'd3': number_colors * vector_mass**2 / (64 * math.pi**2 * vector_decay**2),
            'd4': 0.,
        }
        rho_gen = np.diag([1., -1., 0.]) / math.sqrt(2)
        omega_gen = np.diag([1., 1., 0.]) / math.sqrt(2)
        phi_gen = np.diag([0., 0., 1.])
        charge = np.diag([2/3, -1/3, -1/3])
        fitted_dvmd = {
            'alpha_em': alpha_em,
            'operator_mass': vector_mass,
            'quark_mass_matrix': np.zeros((3, 3)),
            'odd_coefficients': odd_dvmd,
            'even_parameters': {
                'G_V_GeV': even_coupling,
                'm_rho_GeV': vector_mass,
                'm_Kstar_GeV': vector_mass,
            },
            'vector_masses': {'rho0': vector_mass, 'omega': vector_mass, 'phi': vector_mass},
            'vector_generators': {'rho0': rho_gen, 'omega': omega_gen, 'phi': phi_gen},
            'photon_vector_residues': {
                'rho0': vector_decay * float(np.trace(rho_gen @ charge)),
                'omega': vector_decay * float(np.trace(omega_gen @ charge)),
                'phi': vector_decay * float(np.trace(phi_gen @ charge)),
            },
        }
        zero_masses = {'pi+': 0., 'pi-': 0., 'pi0': 0., 'K+': 0., 'K-': 0.,
                       'K0': 0., 'K0bar': 0., 'eta': 0., 'eta_prime': 0., 'KS': 0., 'KL': 0.}
        pi_plus_out = np.array([[0., 0., 0.], [math.sqrt(2), 0., 0.], [0., 0., 0.]], dtype=complex)
        pi_minus_out = np.array([[0., math.sqrt(2), 0.], [0., 0., 0.], [0., 0., 0.]], dtype=complex)
        generators = {'pi+': pi_plus_out, 'pi-': pi_minus_out}
        # Evaluate at m_a = 0.5 GeV, s = 0.12 GeV^2, t = 0.08 GeV^2 with zero widths.
        ma = 0.5
        fa = 100.
        s_val, t_val = 0.12, 0.08
        u_val = ma**2 - s_val - t_val
        mass_shift = 4 * math.pi**2 * f_pi**2 * ma**2 / (number_colors * vector_mass**2)
        axial_pi0 = -(fa / (2 * f_pi)) * np.diag([1., -1., 0.])
        axial_eta8 = -(fa / (2 * f_pi * math.sqrt(3))) * np.diag([1., 1., -2.])
        expected_wzw_pi0 = -number_colors * electric_charge / (12 * math.pi**2 * f_pi**3)
        expected_wzw_eta8 = expected_wzw_pi0 / math.sqrt(3)
        expected_res_eta8 = expected_wzw_eta8 * (3 * even_coupling / vector_decay) * (
            (s_val - mass_shift) / (vector_mass**2 - s_val))

        # 1. Verify build_photon_pp_amplitude matches the exact (+, +, -) resonance piece for pi^0 and eta_8.
        zero_widths = dict.fromkeys(('rho0', 'omega', 'phi', 'rhoplus', 'Kstarplus', 'Kstar0'), 0.)
        fit_dvmd = replace(
            self.fit,
            alpha_em=alpha_em,
            operator_mass=vector_mass,
            quark_mass_matrix=np.zeros((3, 3)),
            odd_coefficients=odd_dvmd,
            even_parameters=fitted_dvmd['even_parameters'],
            vector_masses=fitted_dvmd['vector_masses'],
            vector_generators=fitted_dvmd['vector_generators'],
            photon_vector_residues=fitted_dvmd['photon_vector_residues'],
            shared_total_widths=zero_widths,
        )
        with patch('scripts.implementation.alp_photon_pp_width._meson_inputs',
                   return_value=({'pi+': pi_plus_out.conj().T, 'pi-': pi_minus_out.conj().T}, zero_masses)):
            amp_pi0 = build_photon_pp_amplitude(ma, axial_pi0, np.zeros((3, 3)),
                                                ('pi+', 'pi-'), fa, fit_parameters=fit_dvmd)
            amp_eta8 = build_photon_pp_amplitude(ma, axial_eta8, np.zeros((3, 3)),
                                                 ('pi+', 'pi-'), fa, fit_parameters=fit_dvmd)
        m_pi_phys = amp_pi0.masses[0]
        u_phys = ma**2 + 2 * m_pi_phys**2 - s_val - t_val
        expected_res_pi0_phys = expected_wzw_pi0 * (even_coupling / vector_decay) * (
            (s_val - mass_shift) / (vector_mass**2 - s_val)
            + t_val / (vector_mass**2 - t_val)
            + u_phys / (vector_mass**2 - u_phys))
        self.assertAlmostEqual(amp_pi0(s_val, t_val).real, expected_res_pi0_phys, places=12)
        self.assertAlmostEqual(amp_eta8(s_val, t_val).real, expected_res_eta8, places=12)
        self.assertGreater(expected_wzw_pi0 * amp_pi0(s_val, t_val).real, 0.)
        self.assertGreater(expected_wzw_eta8 * amp_eta8(s_val, t_val).real, 0.)

        # 2. If alpaca_chiral (gvar) is available, verify coherent WZW + vector interference in package code.
        if importlib.util.find_spec('gvar') is None:
            return
        from alpaca_chiral.photon_two_pseudoscalar import photon_two_pseudoscalar_amplitude
        from alpaca_chiral.pseudoscalar_diag import ALPcouplings
        dummy_couplings = ALPcouplings(0., np.zeros((3, 3)), np.zeros((3, 3)),
                                       np.zeros((3, 3)), np.zeros((3, 3)))

        def eval_zero_width(axial_matrix):
            with patch('alpaca_chiral.photon_two_pseudoscalar._no_mixing_couplings',
                       return_value=(axial_matrix, np.zeros((3, 3)), 0.)), \
                 patch('alpaca_chiral.photon_two_pseudoscalar._read_vector_inputs',
                       return_value=fitted_dvmd), \
                 patch('alpaca_chiral.photon_two_pseudoscalar._meson_inputs',
                       return_value=(generators, zero_masses)), \
                 patch('alpaca_chiral.photon_two_pseudoscalar._pseudoscalars',
                       return_value={'pi+': (0., pi_plus_out), 'pi-': (0., pi_minus_out)}):
                amp = photon_two_pseudoscalar_amplitude(ma, fa, dummy_couplings, 'pi+', 'pi-')
            invariants = (s_val, t_val, u_val)
            res = sum((c + l * invariants[idx]) / (invariants[idx] - m_v**2)
                      for idx, m_v, _, c, l in amp.terms)
            return amp.wzw_coefficient, res

        wzw_pi0, res_pi0 = eval_zero_width(axial_pi0)
        expected_res_pi0 = expected_wzw_pi0 * (even_coupling / vector_decay) * (
            (s_val - mass_shift) / (vector_mass**2 - s_val)
            + t_val / (vector_mass**2 - t_val)
            + u_val / (vector_mass**2 - u_val))
        self.assertAlmostEqual(wzw_pi0.real, expected_wzw_pi0, places=12)
        self.assertAlmostEqual(res_pi0.real, expected_res_pi0, places=12)
        self.assertGreater(wzw_pi0.real * res_pi0.real, 0.)

        wzw_eta8, res_eta8 = eval_zero_width(axial_eta8)
        self.assertAlmostEqual(wzw_eta8.real, expected_wzw_eta8, places=12)
        self.assertAlmostEqual(res_eta8.real, expected_res_eta8, places=12)
        self.assertGreater(wzw_eta8.real * res_eta8.real, 0.)


if __name__ == '__main__':
    unittest.main()
