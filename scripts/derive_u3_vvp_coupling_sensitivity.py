#!/usr/bin/env python3
"""U(3) VVP coupling sensitivity. Run: .venv/bin/python scripts/derive_u3_vvp_coupling_sensitivity.py [--test].

Uses the existing pole-residue calculation and its O2^VV bare-source difference.
Masses and decay constants are in GeV, form factors in GeV^-1.
"""
import sys
import unittest
import sympy as sp
from derive_alp_kampf_tff_mapping import meson_pole_residue_check


def derive():
    n_c, m_v, f_pi, f_v = sp.symbols('N_c M_V f_pi F_V', positive=True)
    z_p, d1, d2, kappa = sp.symbols('Z_P d_1 d_2 kappa_2_VV', real=True)
    # Linear sources use i chi_- = a Y_a and div(u) = -a m_a^2 U_a.
    a, y_a, u_a, z_a, m_a, chi_minus = sp.symbols('a Y_a U_a Z_a m_a chi_minus', real=True)
    divergence = sp.I * chi_minus / 2 - a * z_a
    divergence_linear = sp.simplify(divergence.subs(chi_minus, -sp.I*a*y_a))
    eom_source_relation = sp.solve(sp.Eq(divergence_linear, -a*m_a**2*u_a), y_a)[0]
    # The previous derivation gives the O2^VV shift in the double-pole coefficient.
    delta_b = 64 * kappa * z_p
    # Sum_i <T_i Q>^2 = Tr(Q^2) = 2/3 for the complete neutral basis.
    delta_f = sp.factor(delta_b * f_v**2 * sp.Rational(2, 3) / m_v**4)
    # kappa = d1/8+d2; holding d1+8 d2 fixed changes its bare fraction by 8 d2/(d1+8 d2).
    d_sum = sp.symbols('d_1_plus_8d_2', nonzero=True)
    d2_delta_f = sp.factor(delta_f.subs(kappa, d_sum / 8) * (8*d2/d_sum))
    # Isolate a multiplicative diagnostic variation of the m_a^2 coefficient.
    c_mass, trace_q2_u = sp.symbols('c_mass tr_Q2_U_a', real=True)
    f_wzw = -n_c * trace_q2_u / (4*sp.pi**2)
    f_real = f_wzw + c_mass * f_pi**2 * m_a**2 * trace_q2_u / m_v**4
    mass_fraction = sp.simplify(1 - f_real.subs(c_mass, 1)/f_wzw)
    relative_mass_slope = sp.factor(sp.diff(f_real, c_mass)/f_real.subs(c_mass, 1))
    # Isospin-limit pi0 pole represents the common unevolved axial normalization.
    q_sq, s_m = sp.symbols('Q_squared s_m', positive=True)
    f_pi_vmd = n_c/(12*sp.pi**2*f_pi) * m_v**2/(m_v**2 + q_sq)
    singly_virtual_coefficient = sp.limit(q_sq*f_pi_vmd, q_sq, sp.oo)
    axial_coefficient = 2*f_pi
    coefficient_ratio = sp.factor(singly_virtual_coefficient/axial_coefficient)
    branch_point = s_m - m_a*sp.sqrt(4*s_m-m_a**2)/2
    threshold_margin = sp.factor((s_m-sp.Rational(5, 4)*m_a**2)/(sp.Rational(5, 4)*m_a**2))
    ope_sum = n_c*m_v**2/(64*sp.pi**2*f_v**2)-f_pi**2/(8*f_v**2)
    patched_baseline = sp.factor(delta_f.subs(kappa, ope_sum/8))
    bare_shift = z_p*(n_c/(4*sp.pi**2*m_v**2)-2*f_pi**2/(3*m_v**4))
    single_shift = sp.factor(bare_shift-patched_baseline)
    return locals()


def calculate():
    expr = derive()
    poles = meson_pole_residue_check()
    substitutions = {expr['n_c']: 3, expr['m_v']: .77526, expr['f_pi']: .093, expr['f_v']: .1463}
    print('singly-virtual coefficient ratio f_pi=0.093 GeV: ' + str(float(expr['coefficient_ratio'].subs(substitutions))))
    print('singly-virtual coefficient ratio f_pi=0.09232 GeV: ' + str(float(expr['coefficient_ratio'].subs({**substitutions, expr['f_pi']: .09232}))))
    for matching_scale in (1.3, 1.5):
        point = {expr['s_m']: matching_scale, expr['m_a']: 1.0}
        print(f's_m={matching_scale} GeV^2: branch energy={float(sp.sqrt(expr["branch_point"]).subs(point)):.8f} GeV, relative margin={100*float(expr["threshold_margin"].subs(point)):.4f}%')
    print('m_a=1 GeV: anomaly reduction=' + str(float(expr['mass_fraction'].subs(substitutions).subs(expr['m_a'], 1))) + ', relative amplitude slope=' + str(float(expr['relative_mass_slope'].subs(substitutions).subs(expr['m_a'], 1))))
    for name in ('pi0', 'eta', 'etap'):
        pole = poles[name]
        substitutions[expr['z_p']] = pole['Z_P_GeV']
        coefficient = float(expr['d2_delta_f'].subs(substitutions).coeff(expr['d2']))
        dsum = float(expr['ope_sum'].subs(substitutions))
        reference = pole['F_U3_degMV_GeV_inv']
        diagnostic = float(expr['patched_baseline'].subs(substitutions))
        print(f"{name}: baseline={reference:.7f}; d1=0 gives {reference+diagnostic:.7f}; "
              f"bare-both={pole['F_bare_degMV_GeV_inv']:.7f}; slope per d2={coefficient:.7f}")
        if name == 'etap':
            target = .3437
            fitted_d2 = (target-reference)/coefficient
            print(f"eta-prime F={target} GeV^-1 requires d2={fitted_d2:.7f}, d1={dsum-8*fitted_d2:.7f}, d1+8d2={dsum:.7f}; F_V=0.1463 GeV")
        mass_fraction = 1-reference/pole['F_WZW_GeV_inv']
        print(f"{name}: mass-term reduction {mass_fraction*100:.5f}%")


class TestDerivation(unittest.TestCase):
    def test_eom_linear_source_factors(self):
        values = derive()
        self.assertEqual(sp.simplify(values['eom_source_relation'] + 2*values['m_a']**2*values['u_a'] - 2*values['z_a']), 0)

    def test_only_double_vector_changes(self):
        values = derive()
        self.assertEqual(sp.simplify(sp.diff(values['d2_delta_f'], values['d2']) - sp.Rational(128, 3)*values['z_p']*values['f_v']**2/values['m_v']**4), 0)
        self.assertNotEqual(values['single_shift'], 0)

    def test_existing_bare_difference_is_sum(self):
        values = derive()
        self.assertEqual(sp.simplify(values['single_shift'] + values['patched_baseline'] - values['bare_shift']), 0)

    def test_singly_virtual_and_branch_point(self):
        values = derive()
        self.assertEqual(sp.simplify(values['coefficient_ratio'] - values['n_c']*values['m_v']**2/(24*sp.pi**2*values['f_pi']**2)), 0)
        self.assertEqual(sp.refine(sp.simplify((values['branch_point']-values['m_a']**2/4).subs(values['s_m'], sp.Rational(5,4)*values['m_a']**2)), sp.Q.positive(values['m_a'])), 0)
        self.assertAlmostEqual(float(values['threshold_margin'].subs({values['s_m']: 1.3, values['m_a']: 1})), .04)

    def test_mass_coefficient_sensitivity(self):
        values = derive()
        self.assertEqual(sp.simplify(values['relative_mass_slope'] + values['mass_fraction']/(1-values['mass_fraction'])), 0)

    def test_double_pole_variations(self):
        import alp_doubly_virtual_tff_library as tff
        params = tff.ALPTFFParameters()
        config = tff.TFFModelConfig(rho_mode='narrow', isoscalar_mode='narrow')
        original = tff.spectral_decomposition(.85, tff.gluophilic_couplings(c_g=1., f_a=1000.), params, config)
        unchanged = shifted_decomposition(original, params, 0, 0)
        self.assertAlmostEqual(unchanged.f_00, original.f_00, places=14)
        changed = shifted_decomposition(original, params, .001, 0)
        for name_i in ('rho', 'omega', 'phi'):
            for name_j in ('rho', 'omega', 'phi'):
                delta = changed.b_double[(name_i, name_j)] - original.b_double[(name_i, name_j)]
                self.assertAlmostEqual(delta, 64*.001*original.sources.z_a*(name_i == name_j), places=14)
        self.assertAlmostEqual(changed.f_00 - original.f_00, sum(new.coeff_phat-old.coeff_phat for new, old in zip(changed.double_terms, original.double_terms)), places=14)

    def test_poles(self):
        poles = meson_pole_residue_check()
        self.assertAlmostEqual(poles['etap']['F_U3_degMV_GeV_inv'], .2593, delta=.0001)
        self.assertAlmostEqual(poles['etap']['F_bare_degMV_GeV_inv'], -.3535, delta=.0001)


def shifted_decomposition(decomposition, params, d2, mass_coefficient_change):
    """Change the VVP d2 and mass-term coefficient, retaining the supplied propagators."""
    from dataclasses import replace
    import numpy as np
    import alp_doubly_virtual_tff_library as tff
    generators = tff.neutral_vector_generators(params.theta_v)
    terms = []
    b_double = dict(decomposition.b_double)
    for term in decomposition.double_terms:
        name_i, name_j = term.channel_1, term.channel_2
        if name_i in generators and name_j in generators:
            delta_b = 64*d2*decomposition.sources.z_a*(name_i == name_j)
            delta_b += (mass_coefficient_change * params.f_pi**2 * decomposition.m_a**2 / params.f_v**2
                        * float(np.dot(generators[name_i] * generators[name_j], decomposition.sources.u_a_diag)))
            b_double[(name_i, name_j)] += delta_b
            terms.append(replace(term, coeff_w=term.coeff_w + delta_b,
                                 coeff_phat=term.coeff_phat + delta_b * decomposition.channels[name_i].w_zero * decomposition.channels[name_j].w_zero))
        else:
            terms.append(term)
    f_00 = decomposition.c_uv + sum(term.coeff_phat for term in terms) + 2*sum(term.coeff_phat for term in decomposition.single_terms)
    return replace(decomposition, double_terms=tuple(terms), b_double=b_double, f_00=f_00)


def loop_sensitivity():
    """Conditional split-vector dispersive H2 loop widths in GeV for c_G=1, f_a=1 TeV."""
    import alp_doubly_virtual_tff_library as tff
    import alp_lepton_pair_loop as loop
    params = tff.ALPTFFParameters()
    loop_config = loop.LoopEvalConfig()
    for mass in ((1.0,) if '--refine' in sys.argv else (0.85, 1.0)):
        cfg = loop._with_compact_quadrature(loop.default_gluophilic_tff_config(mass), loop_config)
        if '--refine' in sys.argv:
            from dataclasses import replace
            cfg = replace(cfg, n_quad_rho=64, n_quad_omega=64, n_quad_phi_panel=24)
        decomp = tff.spectral_decomposition(mass, tff.gluophilic_couplings(c_g=1., f_a=1000.), params, cfg)
        for lepton in (('mu',) if '--refine' in sys.argv else ('e', 'mu')):
            cache = {}
            base = loop.evaluate_loop_from_decomposition(decomp, lepton, loop_config, pair_integral_cache=cache)
            print(f'm={mass:g} {lepton}: baseline Γ={base.gamma_ll_GeV:.8e}', flush=True)
            for label, d2, shift in [('d2=-0.006015', -.006015, 0), ('mass x 0.8', 0, -.2), ('mass x 1.2', 0, .2)]:
                changed = shifted_decomposition(decomp, params, d2, shift)
                result = loop.evaluate_loop_from_decomposition(changed, lepton, loop_config, pair_integral_cache=cache)
                print(f'  {label}: Γ={result.gamma_ll_GeV:.8e}, change={100*(result.gamma_ll_GeV/base.gamma_ll_GeV-1):+.5f}%', flush=True)


def pole_dressing():
    import alp_doubly_virtual_tff_library as tff
    import alp_lepton_pair_loop as loop
    for mode in ('narrow', 'dressed'):
        config = tff.TFFModelConfig(isoscalar_mode=mode, rho_mode='dispersive', matching='A')
        for lepton in ('e', 'mu'):
            result = loop.evaluate_meson_pole_reduced_amplitude('etap', lepton, tff_config=config)
            print(f'eta-prime {mode} {lepton}: F00={result.f_00:.8f}, A={result.a_red}, width={result.gamma_ll_GeV:.8e}', flush=True)


if __name__ == '__main__':
    if '--pole' in sys.argv:
        pole_dressing()
    elif '--loop' in sys.argv:
        loop_sensitivity()
    elif '--test' in sys.argv:
        sys.argv.remove('--test')
        unittest.main()
    else:
        values = derive()
        for label in ('divergence_linear', 'eom_source_relation', 'delta_b', 'delta_f', 'd2_delta_f', 'ope_sum', 'patched_baseline', 'single_shift', 'mass_fraction', 'relative_mass_slope', 'singly_virtual_coefficient', 'axial_coefficient', 'coefficient_ratio', 'branch_point', 'threshold_margin'):
            print(f"{label}:\n{sp.latex(values[label])}")
        calculate()
