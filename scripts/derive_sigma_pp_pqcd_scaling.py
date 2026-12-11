#!/usr/bin/env python3
"""Power counting and crossing scale of the pQCD-like sigma -> P_i P_j width.

Only-up Murayama model; units GeV (masses, f_pi, f_a, B_0, widths).

Inputs
------
* L > -(m_u/f_a) sigma u-bar u, hence g_{pi+pi-} = g_{K+K-} = (m_u/f_a) F(m_sigma^2),
  F(q^2) = <P P|u-bar u|0>, leading-order chiral value F = B_0
  (memory/alp/radial-mode/couplings-and-decays/large-mass-scaling/
  sigma-pp-large-mass-inputs.md).
* Chiral asymptotic width Gamma_chi = B_0^2 m_u^2/(16 pi f_a^2 m_sigma)
  (sigma-pp-chiral-width-large-mass.md, scripts/derive_sigma_pp_large_mass_chiral.py).
* Pion vector form factor F_pi(Q^2) -> 16 pi alpha_s f_pi^2/Q^2 (Lepage:1980fj, Eq. (4.5)),
  used only as the reference value C = 16 pi.
* alpha_s fixed, alpha_s(m_Z) = 0.1180 (ParticleDataGroup:2024cfk); no running.

Task 3.1: power counting
------------------------
Write F(q^2) ~ C alpha_s X / q^n with C, alpha_s dimensionless and F of mass
dimension 1.  Then n = [X] - 1, g ~ m_sigma^-n and Gamma ~ g^2/m_sigma ~
m_sigma^-(1+2n).  Alternatives:
  (i)   twist-2 x twist-3, X = B_0 f_pi^2         -> n = 2, Gamma ~ m_sigma^-5
        (main choice, labelled inference);
  (i')  twist-2 x twist-2 with one m_u insertion, X = m_u f_pi^2 -> n = 2,
        suppressed relative to (i) by m_u/B_0 (fallback if (i) were absent);
  (iii) twist-3 x twist-3 with an extra chirality flip, X = m_u B_0^2 f_pi^2
        -> n = 4, Gamma ~ m_sigma^-9 (subleading).
Cross-check of (i): B_0 times the dimensionless F_pi ~ 16 pi alpha_s f_pi^2/q^2.
A logarithmically enhanced variant of (i) (endpoint region of the twist-3
distribution amplitude) is NOT implemented; it would change only logarithms.

Task 4.1: crossing scale
------------------------
Charged pairs: Gamma_pQCD^asympt = Gamma_chi^asympt at m_x = (C alpha_s)^(1/2) f_pi,
independent of kappa_u; Gamma_pQCD/Gamma_chi = (m_x/m_sigma)^4; C -> k C gives
m_x -> k^(1/2) m_x.  Alternative (iii): m_x^4 = C_4 alpha_s m_u B_0 f_pi^2;
alternative (i'): m_x = (C alpha_s m_u/B_0)^(1/2) f_pi.
Neutral pairs (assumption: only the S_10 part of the vertex is a QCD scalar
form factor): the leading m_sigma^3 term of the width is unchanged, so no
crossing exists.  The S_10 term is checked to be the same in the polar and
Cartesian on-shell forms.
This is an indicative scale, not a validity boundary and not a switching point.

Invocation:
    .venv/bin/python scripts/derive_sigma_pp_pqcd_scaling.py
"""
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.derive_sigma_pp_large_mass_chiral import (  # noqa: E402
    B_0, f_a, f_pi, first_mass, first_normalization, kappa_u, large_mass_expansion,
    phase_space_factor, second_mass, second_normalization, sigma_mass, up_mass)

normalization = sp.Symbol('C', positive=True)  # free dimensionless constant
strong_coupling = sp.Symbol('alpha_s', positive=True)
momentum = sp.Symbol('q', positive=True)  # q = sqrt(q^2) of the scalar current
power_of_momentum = sp.Symbol('n')
energy_unit = sp.Symbol('GeV', positive=True)
scale_factor = sp.Symbol('k', positive=True)

MASS_DIMENSIONS = {B_0: 1, f_pi: 1, f_a: 1, up_mass: 1, sigma_mass: 1, momentum: 1,
                   first_mass: 1, second_mass: 1, normalization: 0, strong_coupling: 0,
                   first_normalization: 0, second_normalization: 0, kappa_u: 0}

# Numerical inputs (only_up_inputs.py); alpha_s(m_Z) from ParticleDataGroup:2024cfk.
PION_DECAY_CONSTANT = 0.0923
UP_MASS_VALUE = 2.20e-3
CHARGED_PION_MASS = 0.13957061
B_ZERO_VALUE = CHARGED_PION_MASS**2/(UP_MASS_VALUE + 4.69e-3)
REFERENCE_NORMALIZATION = 16*sp.pi
STRONG_COUPLING_VALUES = (0.1180, 0.3)
KAPPA_U_VALUES = (1e-3, 1e-2, 1e-1, 1.0)


# --------------------------------------------------------------------------
# Task 3.1: power counting
# --------------------------------------------------------------------------
def mass_dimension(expression):
    """Return the mass dimension of a monomial in the symbols of MASS_DIMENSIONS."""
    in_units = expression.subs({symbol: symbol*energy_unit**MASS_DIMENSIONS[symbol]
                                for symbol in expression.free_symbols if symbol in MASS_DIMENSIONS})
    ratio = sp.powsimp(sp.simplify(in_units/expression), force=True)
    _, exponent = ratio.as_coeff_exponent(energy_unit)
    return sp.simplify(exponent)


ALTERNATIVES = {
    'i': {'numerator': B_0*f_pi**2,
          'description': 'twist-2 x twist-3, main choice (labelled inference)'},
    "i'": {'numerator': up_mass*f_pi**2,
           'description': 'twist-2 x twist-2 with one m_u insertion (fallback)'},
    'iii': {'numerator': up_mass*B_0**2*f_pi**2,
            'description': 'twist-3 x twist-3 with an extra chirality flip (subleading)'},
}


def momentum_power(numerator):
    """Solve [C alpha_s X / q^n] = 1 for n."""
    trial = normalization*strong_coupling*numerator/momentum**power_of_momentum
    dimension = mass_dimension(numerator) - power_of_momentum
    assert mass_dimension(trial.subs(power_of_momentum, 0)) == mass_dimension(numerator)
    return sp.solve(sp.Eq(dimension, 1), power_of_momentum)[0]


def pqcd_form_factor(alternative):
    """Return F_pQCD(m_sigma^2) = C alpha_s X / m_sigma^n for the alternative."""
    numerator = ALTERNATIVES[alternative]['numerator']
    return normalization*strong_coupling*numerator/sigma_mass**momentum_power(numerator)


def asymptotic_width(form_factor):
    """Return |(m_u/f_a) F|^2/(16 pi m_sigma), the massless-meson charged width."""
    return (up_mass/f_a*form_factor)**2/(16*sp.pi*sigma_mass)


def exact_charged_width(form_factor):
    """Return the charged width with the exact two-body phase space."""
    vertex = up_mass/f_a*form_factor
    return vertex**2*phase_space_factor()/(16*sp.pi*sigma_mass**3)


def power_of_sigma_mass(expression):
    """Return d log(expression)/d log(m_sigma) (constant for a power law)."""
    return sp.simplify(sigma_mass*sp.diff(sp.log(expression), sigma_mass))


def chiral_asymptotic_width():
    """Return Gamma_chi = B_0^2 m_u^2/(16 pi f_a^2 m_sigma)."""
    return asymptotic_width(B_0)


def vector_form_factor_cross_check():
    """Return (B_0 F_pi^pQCD, its dimension, F_pi dimension) with F_pi = 16 pi alpha_s f_pi^2/q^2."""
    vector_form_factor = 16*sp.pi*strong_coupling*f_pi**2/momentum**2
    return (B_0*vector_form_factor, mass_dimension(B_0*vector_form_factor),
            mass_dimension(vector_form_factor/(16*sp.pi*strong_coupling)))


# --------------------------------------------------------------------------
# Task 4.1: crossing scale, charged pairs
# --------------------------------------------------------------------------
def crossing_mass(alternative='i'):
    """Solve Gamma_pQCD^asympt = Gamma_chi^asympt for m_sigma (positive root)."""
    equation = sp.Eq(asymptotic_width(pqcd_form_factor(alternative)), chiral_asymptotic_width())
    solutions = sp.solve(equation, sigma_mass)
    return sp.simplify(solutions[0])


def width_ratio(alternative='i'):
    """Return Gamma_pQCD^asympt/Gamma_chi^asympt."""
    return sp.simplify(asymptotic_width(pqcd_form_factor(alternative)) / chiral_asymptotic_width())


def crossing_sensitivity(alternative='i'):
    """Return m_x(k C)/m_x(C)."""
    crossing = crossing_mass(alternative)
    return sp.simplify(crossing.subs(normalization, scale_factor*normalization)/crossing)


def crossing_numbers(alternative='i'):
    """Return {alpha_s: m_x in GeV} for C = 16 pi and the alpha_s values of the module."""
    crossing = crossing_mass(alternative)
    return {value: float(crossing.subs({normalization: REFERENCE_NORMALIZATION,
                                        strong_coupling: value, f_pi: PION_DECAY_CONSTANT,
                                        up_mass: UP_MASS_VALUE, B_0: B_ZERO_VALUE}))
            for value in STRONG_COUPLING_VALUES}


def maximum_radial_mass_squared():
    """Return m_sigma,max^2 = 4 pi f_a^2 + B_0 m_u f_pi^2/f_a^2 in terms of kappa_u (lambda = 2 pi)."""
    quartic_coupling = 2*sp.pi
    expression = B_0*up_mass*f_pi**2/f_a**2 + 2*quartic_coupling*f_a**2
    return sp.expand(expression.subs(f_a, sp.sqrt(2)*up_mass/kappa_u))


def maximum_radial_mass_numbers():
    """Return {kappa_u: m_sigma,max in GeV} and the bound 16 pi f_pi/B_0 on kappa_u."""
    expression = maximum_radial_mass_squared()
    values = {value: math.sqrt(float(expression.subs({kappa_u: value, B_0: B_ZERO_VALUE,
                                                      up_mass: UP_MASS_VALUE,
                                                      f_pi: PION_DECAY_CONSTANT})))
              for value in KAPPA_U_VALUES}
    return values, 16*math.pi*PION_DECAY_CONSTANT/B_ZERO_VALUE


# --------------------------------------------------------------------------
# Task 4.1: neutral pairs
# --------------------------------------------------------------------------
def scalar_source_term_from_pole_equation():
    """Return the S_10 term of f_a g_ij sqrt(N_i N_j) in closed form (only-up model).

    The polar and Cartesian S_10 term is 2 B_0^3 f_pi^2/f_a^2 <S_10 {M_i^-1(P_01),
    M_j^-1(P_01)}> = 4 B_0^3 m_u^3 f_pi^2 x_i x_j / f_a^2 with x_r = <e_1 M_r^-1(e_1)>
    (S_10 = m_u e_1, P_01 = -m_u e_1, diagonal matrices).  The pole equation
    m_r^2 - B_0 m_u f_pi^2/f_a^2 = -2 B_0^2 m_u^2 f_pi^2 x_r / f_a^2 fixes x_r.
    Returned without the factor 1/(f_a sqrt(N_i N_j)), i.e. as a contribution to
    f_a sqrt(N_i N_j) g_ij.
    """
    first_trace, second_trace = sp.symbols('x_i x_j')
    solutions = {}
    for trace, mass in ((first_trace, first_mass), (second_trace, second_mass)):
        pole_equation = sp.Eq(mass**2 - B_0*up_mass*f_pi**2/f_a**2,
                              -2*B_0**2*up_mass**2*f_pi**2*trace/f_a**2)
        solutions[trace] = sp.solve(pole_equation, trace)[0]
    term = 4*B_0**3*up_mass**3*f_pi**2*first_trace*second_trace/f_a**2
    return sp.factor(term.subs(solutions))


def neutral_vertex(form_factor_ratio=1):
    """Return g_ij with the S_10 term multiplied by form_factor_ratio.

    Cartesian split: g_ij sqrt(N_i N_j) = S_10 term / f_a + 2 lambda f_a, with
    2 lambda f_a^2 = m_sigma^2 - B_0 m_u f_pi^2/f_a^2.
    """
    potential_term = sigma_mass**2 - B_0*up_mass*f_pi**2/f_a**2
    return ((form_factor_ratio*scalar_source_term_from_pole_equation() + potential_term)
            / (f_a*sp.sqrt(first_normalization*second_normalization)))


def pqcd_ratio():
    """Return C alpha_s f_pi^2/m_sigma^2, the pQCD-like factor of the S_10 term."""
    return normalization*strong_coupling*f_pi**2/sigma_mass**2


def neutral_width(form_factor_ratio=1, identical=False):
    """Return the neutral width with the S_10 term multiplied by form_factor_ratio."""
    symmetry = 2 if identical else 1
    return (neutral_vertex(form_factor_ratio)**2*phase_space_factor()
            / (16*sp.pi*sigma_mass**3*symmetry))


def neutral_expansions(identical=False):
    """Return (chiral, pQCD-like) large-mass expansions (leading, power, [r_1, r_2])."""
    return (large_mass_expansion(neutral_width(1, identical)),
            large_mass_expansion(neutral_width(pqcd_ratio(), identical)))


def neutral_width_ratio_limit():
    """Return lim_{m_sigma -> oo} Gamma_pQCD/Gamma_chi for neutral pairs."""
    return sp.limit(neutral_width(pqcd_ratio())/neutral_width(1), sigma_mass, sp.oo)


def scalar_source_term_frames(kappa_value=0.1, pairs=(('a', 'a'), ('a', 'pi0'), ('pi0', 'eta'),
                                                      ('eta', 'eta_prime'))):
    """Compare the S_10 term of g_ij in the polar invariant and Cartesian forms.

    Polar (record murayama-sigma-two-pseudoscalar-decays.md, "Polar vertex", first term):
        2 B_0^3 f_pi^2 <S_10 {M_i^-1(P_01), M_j^-1(P_01)}> / (f_a^3 sqrt(N_i N_j)).
    Cartesian (only_up_decays): B_0/(2 f_a) tr(S_10 {Phi_i, Phi_j}) times sign(c_i c_j),
    the sign fixing the polar convention of positive angular components.
    Also returns the closed form from scalar_source_term_from_pole_equation.
    Output: list of (pair, polar, cartesian, closed_form), GeV.
    """
    from scripts.implementation.only_up_decays import inverse_mass_operator
    from scripts.implementation.only_up_inputs import only_up_inputs
    from scripts.implementation.sigma_pqcd_scaling import vertex_terms

    inputs = only_up_inputs(kappa_value)
    f_a_value, B_0_value, f_pi_value = inputs['f_a'], inputs['B_0'], inputs['f_pi']
    quark_masses = np.diag(inputs['hat_S'][0])
    scalar_source = inputs['hat_S'][4]  # S_10 = m_u e_1 (derivative in sigma/f_a)
    pseudoscalar_source = inputs['hat_P'][1]  # P_01 = -m_u e_1
    closed_form = scalar_source_term_from_pole_equation()
    results = []
    for pair in pairs:
        terms = vertex_terms(kappa_value, 1.0, pair)
        inverses, normalizations = [], []
        for mass in terms['masses']:
            inverse = inverse_mass_operator(pseudoscalar_source, mass**2, B_0_value,
                                            quark_masses, inputs['m_0_squared']).real
            inverses.append(inverse)
            normalizations.append(1 + 2*B_0_value**2*f_pi_value**2/f_a_value**2
                                  * np.trace(inverse @ inverse))
        polar = (2*B_0_value**3*f_pi_value**2/f_a_value**3
                 * np.trace(scalar_source @ (inverses[0] @ inverses[1] + inverses[1] @ inverses[0]))
                 / math.sqrt(normalizations[0]*normalizations[1]))
        first_angular, second_angular = terms['angular_components']
        cartesian = float(np.real(terms['scalar_source_term']))*np.sign(first_angular*second_angular)
        closed = float(closed_form.subs({B_0: B_0_value, up_mass: quark_masses[0], f_pi: f_pi_value,
                                         f_a: f_a_value, first_mass: terms['masses'][0],
                                         second_mass: terms['masses'][1]}))
        closed /= f_a_value*math.sqrt(normalizations[0]*normalizations[1])
        angular_check = (abs(first_angular) - 1/math.sqrt(normalizations[0]),
                         abs(second_angular) - 1/math.sqrt(normalizations[1]))
        results.append((pair, float(polar), cartesian, closed, angular_check))
    return results


def main():
    print('Task 3.1: power counting, F ~ C alpha_s X / q^n, [F] = 1')
    for name, alternative in ALTERNATIVES.items():
        n_value = momentum_power(alternative['numerator'])
        width = asymptotic_width(pqcd_form_factor(name))
        print(f'  ({name}) {alternative["description"]}: X = {alternative["numerator"]}, '
              f'[X] = {mass_dimension(alternative["numerator"])}, n = {n_value}, '
              f'Gamma ~ m_sigma^{power_of_sigma_mass(width)}')
    product, dimension, vector_dimension = vector_form_factor_cross_check()
    print(f'  cross-check: B_0 F_pi^pQCD = {product}, dimension {dimension} '
          f'(F_pi dimension {vector_dimension})')
    print('  charged pQCD-like width (i):', sp.factor(asymptotic_width(pqcd_form_factor('i'))))
    print('  in kappa_u:', sp.factor(asymptotic_width(pqcd_form_factor('i'))
                                       .subs(f_a, sp.sqrt(2)*up_mass/kappa_u)))
    print('Task 4.1: crossing, charged pairs')
    for name in ALTERNATIVES:
        print(f'  ({name}) m_x = {crossing_mass(name)}, Gamma_pQCD/Gamma_chi = {width_ratio(name)}, '
              f'm_x(kC)/m_x(C) = {crossing_sensitivity(name)}')
        for value, mass in crossing_numbers(name).items():
            print(f'      C = 16 pi, alpha_s = {value}: m_x = {mass:.4g} GeV')
    print(f'  2 m_pi+ = {2*CHARGED_PION_MASS:.4g} GeV')
    print('  unitarity: m_sigma,max^2 =', maximum_radial_mass_squared())
    values, kappa_bound = maximum_radial_mass_numbers()
    for value, mass in values.items():
        print(f'      kappa_u = {value:g}: m_sigma,max = {mass:.4g} GeV')
    print(f'      kappa_u <= 16 pi f_pi/B_0 = {kappa_bound:.4g}')
    print('Task 4.1: neutral pairs')
    print('  S_10 term (times f_a sqrt(N_i N_j)):', scalar_source_term_from_pole_equation())
    chiral, pqcd = neutral_expansions()
    print('  chiral: leading', chiral[0], 'power', chiral[1], 'r_1', sp.expand(chiral[2][0]))
    print('  pQCD  : leading', pqcd[0], 'power', pqcd[1], 'r_1', sp.expand(pqcd[2][0]))
    print('  lim Gamma_pQCD/Gamma_chi =', neutral_width_ratio_limit())
    for pair, polar, cartesian, closed, angular in scalar_source_term_frames():
        print(f'  kappa_u = 0.1, {pair}: polar {polar:.10e}, Cartesian {cartesian:.10e}, '
              f'closed form {closed:.10e}, |c|-1/sqrt(N): {angular[0]:.1e}, {angular[1]:.1e}')


if __name__ == '__main__':
    main()
