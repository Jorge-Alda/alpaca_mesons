"""Spinor trace diagnostic of quark/gluon interference in real emission.

Run: .venv/bin/python scripts/derive_alp_inclusive_real_interference_probe.py
Pair-rest kinematics and all stripped couplings are documented in the record.
This does not calculate the physical width, overall relative phase, or loops.
"""
import sympy as sp
from scipy.integrate import quad
import math
from sympy.physics.matrices import mgamma


def colour_trace():
    """Sum tr(T^a T^a) for the fundamental generators of SU(3)."""
    imaginary = sp.I
    gell_mann = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, -imaginary, 0], [imaginary, 0, 0], [0, 0, 0]]),
        sp.diag(1, -1, 0),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -imaginary], [0, 0, 0], [imaginary, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -imaginary], [0, imaginary, 0]]),
        sp.diag(1, 1, -2) / sp.sqrt(3),
    ]
    generators = [matrix / 2 for matrix in gell_mann]
    return generators, sp.simplify(sum(sp.trace(matrix * matrix) for matrix in generators))


def calculate():
    quark_energy, quark_mass, longitudinal_momentum, gluon_energy = sp.symbols(
        'E_q m_q p_z E_g', positive=True, real=True
    )
    transverse_momentum = sp.sqrt(quark_energy**2 - quark_mass**2 - longitudinal_momentum**2)
    quark_momentum = [quark_energy, transverse_momentum, 0, longitudinal_momentum]
    antiquark_momentum = [quark_energy, -transverse_momentum, 0, -longitudinal_momentum]
    gluon_momentum = [gluon_energy, 0, 0, gluon_energy]
    pair_momentum = [2 * quark_energy, 0, 0, 0]
    metric = [1, -1, -1, -1]
    identity = sp.eye(4)
    gamma_five = mgamma(5)

    def slash(momentum):
        return sum((momentum[index] * metric[index] * mgamma(index) for index in range(4)), sp.zeros(4))

    quark_numerator = slash(quark_momentum) + slash(gluon_momentum) + quark_mass * identity
    antiquark_numerator = -slash(antiquark_momentum) - slash(gluon_momentum) + quark_mass * identity
    quark_spin_sum = slash(quark_momentum) + quark_mass * identity
    antiquark_spin_sum = slash(antiquark_momentum) - quark_mass * identity
    quark_vertices = []
    gluon_vertices = []
    for lorentz_index in range(4):
        quark_vertices.append(
            mgamma(lorentz_index) * quark_numerator * gamma_five / (2 * gluon_energy * (quark_energy - longitudinal_momentum))
            + gamma_five * antiquark_numerator * mgamma(lorentz_index) / (2 * gluon_energy * (quark_energy + longitudinal_momentum))
        )
        gluon_vertices.append(sum(
            (sp.LeviCivita(lorentz_index, gluon_index, rho, sigma)
             * gluon_momentum[rho] * metric[rho] * pair_momentum[sigma] * metric[sigma]
             * metric[gluon_index] * mgamma(gluon_index)
             for gluon_index in range(4) for rho in range(4) for sigma in range(4)),
            sp.zeros(4),
        ) / (4 * quark_energy**2))
    quark_ward_vertex = sum((metric[mu] * gluon_momentum[mu] * quark_vertices[mu] for mu in range(4)), sp.zeros(4))
    gluon_ward_vertex = sum((metric[mu] * gluon_momentum[mu] * gluon_vertices[mu] for mu in range(4)), sp.zeros(4))
    quark_ward_trace = sp.simplify(sp.trace(quark_spin_sum * quark_ward_vertex * antiquark_spin_sum * mgamma(0) * quark_ward_vertex.conjugate().T * mgamma(0)))
    gluon_ward_matrix = sp.simplify(gluon_ward_vertex)
    interference_trace = sp.simplify(sp.expand(sum(
        -metric[mu] * sp.trace(quark_spin_sum * quark_vertices[mu] * antiquark_spin_sum * mgamma(0) * gluon_vertices[mu].conjugate().T * mgamma(0))
        for mu in range(4)
    )))
    return (quark_energy, quark_mass, longitudinal_momentum, gluon_energy,
            quark_ward_trace, gluon_ward_matrix, interference_trace)


def integrated_stripped_interference(alp_mass, quark_mass):
    """Return the imaginary coefficient of the trace integrated over dPhi_3.

    Masses are in GeV. All couplings, colour factors, relative phase and the
    initial-state flux are omitted, so the return value is not a width. The
    exact on-shell massive phase space and massless-gluon kinematics are used.
    """
    if quark_mass <= 0 or alp_mass <= 2 * quark_mass:
        raise ValueError('Require 0 < quark_mass < alp_mass / 2')
    alp_mass_squared = alp_mass**2
    lower_invariant_mass_squared = 4 * quark_mass**2

    def integrand(invariant_mass_squared):
        velocity = math.sqrt(1 - lower_invariant_mass_squared / invariant_mass_squared)
        return ((alp_mass_squared - invariant_mass_squared)**2
                / invariant_mass_squared * math.atanh(velocity))

    integral, _ = quad(integrand, lower_invariant_mass_squared, alp_mass_squared,
                       epsabs=1e-11 * alp_mass_squared, epsrel=1e-10)
    return quark_mass * integral / (16 * math.pi**3 * alp_mass_squared)


def angular_integral():
    """Integrate the stripped trace over the quark-pair polar angle."""
    invariant_mass_squared, alp_mass, quark_mass = sp.symbols(
        's_qq m_a m_q', positive=True, real=True
    )
    angle_cosine = sp.symbols('z', real=True)
    velocity = sp.symbols('v', positive=True, real=True)
    angular_integrand = 8 * sp.I * quark_mass * (alp_mass**2 - invariant_mass_squared) / (
        invariant_mass_squared * (1 - velocity**2 * angle_cosine**2)
    )
    # For massive quarks 0 < velocity < 1, so this antiderivative is real
    # apart from the explicit i in the coupling-stripped trace.
    antiderivative = (8 * sp.I * quark_mass * (alp_mass**2 - invariant_mass_squared)
                      * sp.atanh(velocity * angle_cosine)
                      / (invariant_mass_squared * velocity))
    integral = sp.simplify(antiderivative.subs(angle_cosine, 1)
                           - antiderivative.subs(angle_cosine, -1))
    return angle_cosine, angular_integrand, antiderivative, integral


def sourced_heavy_light_subtraction():
    """Leading-power coefficient in Chetyrkin:1995pd, Eqs. (9), (12), (14).

    Returns coefficients stripped of their common prefactor and couplings.
    The source uses m_t >> M_A >> m_b and the heavy-theory mass convention.
    This is a literature benchmark, not a matched ALP Wilson coefficient.
    """
    pseudoscalar_mass, heavy_mass, light_mass = sp.symbols('M_A m_t m_b', positive=True)
    all_cuts = 4 - sp.log(pseudoscalar_mass**2 / heavy_mass**2)
    two_gluon_cut = sp.Rational(1, 6) - sp.log(light_mass**2 / pseudoscalar_mass**2)**2 / 6
    quark_cuts = sp.expand(all_cuts - two_gluon_cut)
    return pseudoscalar_mass, heavy_mass, light_mass, all_cuts, two_gluon_cut, quark_cuts


def source_running_expansion():
    """Expand Bauer:2020jbp Eq. (76) using one-loop QCD running of alpha_s."""
    alpha_s, c_ga, nf, logarithm = sp.symbols('alpha_s c_GA N_f L', real=True)
    beta_zero = 11 - sp.Rational(2, 3) * nf
    alpha_at_low_scale = alpha_s - beta_zero * alpha_s**2 * logarithm / (2 * sp.pi)
    # Bauer's c_qq is twice (c_q^AP)_qq.  Electromagnetic running is omitted.
    c_qq_shift = -4 * c_ga * (alpha_at_low_scale - alpha_s) / (beta_zero * sp.pi)
    c_ap_shift = sp.simplify(c_qq_shift / 2)
    return alpha_s, c_ga, nf, logarithm, alpha_at_low_scale, c_ap_shift


def source_dual_and_threshold_check():
    """Infer dual sign by demanding agreement with Bauer's running equation.

    This conditional calculation assumes both sources use the same axial
    current, the same renormalized ALP field, and directly comparable schemes.
    """
    alpha_s, c_ga, logarithm, dual_factor = sp.symbols('alpha_s c_GA L dual_factor', nonzero=True, real=True)
    # Source C2 and C1 conventions: tilde_G_source = dual_factor * tilde_G_Alda.
    current_coefficient = (alpha_s / sp.pi)**2 * (sp.Rational(1, 8) - logarithm / 2)
    c_ap_shift = 4 * c_ga * current_coefficient / dual_factor
    running = sp.diff(c_ap_shift, logarithm)
    expected_running = c_ga * (alpha_s / sp.pi)**2
    compatible_dual = sp.solve(running - expected_running, dual_factor)[0]
    finite_threshold = sp.simplify(c_ap_shift.subs({dual_factor: compatible_dual, logarithm: 0}))
    return dual_factor, compatible_dual, alpha_s, c_ga, finite_threshold


def leading_log_matching():
    """Match the leading heavy-light quark cut with one-loop RG expansion.

    The heavy mass is a matching scale; c_GA = -c_heavy in the infinite-mass
    limit, with source Yukawas mapped to Alda:2026nrd conventions. The Bauer
    evolution is expanded to order alpha_s**2. Source power corrections and
    finite matching at higher orders are not computed.
    """
    mass, heavy_mass, light_mass, _, _, quark_cuts = sourced_heavy_light_subtraction()
    alpha_s, c_ga, c_ap = sp.symbols('alpha_s c_GA c_qAP', real=True)
    source_alpha_s, source_c_ga, _, source_logarithm, _, source_shift = source_running_expansion()
    shift = source_shift.subs({source_alpha_s: alpha_s, source_c_ga: c_ga,
                              source_logarithm: sp.log(mass / heavy_mass)})
    high_scale_c_ap = c_ap - shift
    # Eq. (14) / its common positive Born prefactor, with c_heavy = -c_GA.
    width = high_scale_c_ap**2 - high_scale_c_ap * c_ga * (alpha_s / sp.pi)**2 * quark_cuts
    coefficient = sp.expand(width).coeff(alpha_s, 2)
    coefficient = sp.simplify(sp.expand_log(coefficient, force=True))
    return mass, heavy_mass, light_mass, alpha_s, c_ga, c_ap, coefficient


def main():
    energy, mass, longitudinal, gluon_energy, quark_ward, gluon_ward, trace = calculate()
    print('Pair rest frame; stripped couplings and overall phase; no physical width.')
    print(f'Colour sum: {colour_trace()[1]}')
    for label, result in [('Quark-source Ward trace', quark_ward), ('Gluon-source Ward matrix', gluon_ward), ('Interference spin trace', trace)]:
        print(f'{label}:\n{sp.latex(result)}\n')
    _, _, _, integrated_angle = angular_integral()
    print(f'Angle-integrated stripped trace:\n{sp.latex(integrated_angle)}\n')
    _, _, _, all_cuts, gluon_cut, quark_cuts = sourced_heavy_light_subtraction()
    for label, result in [('Source all cuts', all_cuts), ('Source gluon cut', gluon_cut), ('Source quark cuts', quark_cuts)]:
        print(f'{label}:\n{sp.latex(result)}\n')
    *_, source_shift = source_running_expansion()
    print(f'Running shift of diagonal quark invariant:\n{sp.latex(source_shift)}\n')
    _, dual_factor, _, _, finite_threshold = source_dual_and_threshold_check()
    print(f'Conditional dual conversion:\n{sp.latex(dual_factor)}\n')
    print(f'Conditional finite threshold shift:\n{sp.latex(finite_threshold)}\n')
    *_, matched_coefficient = leading_log_matching()
    print(f'Leading heavy-light quark-cut matching coefficient:\n{sp.latex(matched_coefficient)}\n')


if __name__ == '__main__':
    main()
