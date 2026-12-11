#!/usr/bin/env python3
"""Partial 1PI kaon mixing: vector cubic vertices, not yet loop amplitudes.

Run with --test. The leading U(3) meson fields have the normalization
of Alda:2026nrd. Masses and decay constants have units of GeV.
"""
import sys
import unittest
import sympy as sp
import derive_alp_kaon_mixing_lo as leading_kaon
import derive_nlo_loop_self_energies as previous


def meson_matrices():
    """Construct the nonet and its derivative in the charged-field basis."""
    pion_neutral, eta_octet, eta_singlet = sp.symbols('pi0 eta8 eta0')
    pion_plus, pion_minus, kaon_plus, kaon_minus, kaon, antikaon = sp.symbols(
        'pi_plus pi_minus K_plus K_minus K0 Kbar0')
    fields = (pion_neutral, eta_octet, eta_singlet, pion_plus, pion_minus,
              kaon_plus, kaon_minus, kaon, antikaon)
    derivatives = sp.symbols('dpi0 deta8 deta0 dpi_plus dpi_minus dK_plus dK_minus dK0 dKbar0')
    neutral = sp.diag(pion_neutral+eta_octet/sp.sqrt(3),
                      -pion_neutral+eta_octet/sp.sqrt(3), -2*eta_octet/sp.sqrt(3))
    neutral += sp.sqrt(sp.Rational(2, 3))*eta_singlet*sp.eye(3)
    mesons = neutral + sp.sqrt(2)*sp.Matrix([[0, pion_plus, kaon_plus],
                                             [pion_minus, 0, kaon],
                                             [kaon_minus, antikaon, 0]])
    meson_derivative = mesons.xreplace(dict(zip(fields, derivatives)))
    return fields, derivatives, mesons, meson_derivative


def martincamalich_projected_running():
    """Infer scale running required by the two quoted amplitude formulas."""
    scale, kaon_mass = sp.symbols('mu m_K', positive=True)
    beta_zero, beta_one = sp.symbols('beta_0 beta_1', real=True)
    axial = -2*(beta_zero+2*beta_one)+(sp.Rational(8, 3)/(16*sp.pi**2))*(1-sp.log(kaon_mass**2/scale**2)).diff(scale)*scale
    vector = 2*(beta_zero-2*beta_one)+(sp.Rational(4, 3)/(32*sp.pi**2))*(-sp.log(kaon_mass**2/scale**2)).diff(scale)*scale
    return sp.solve((axial, vector), (beta_zero, beta_one)), beta_zero, beta_one


def conditional_matching_poles():
    """Solve cancellation using the two restricted loop poles in this script."""
    gamma_zero, gamma_one = sp.symbols('gamma_0 gamma_1')
    antikaon, f, fa, B0, mass_down, mass_strange = sp.symbols('Kbar f f_a B_0 m_d m_s', nonzero=True)
    axial_coupling, vector_coupling = sp.symbols('axial_coupling vector_coupling')
    generator = sp.Matrix([[0, 1], [0, 0]])
    background = sp.sqrt(2)*sp.Matrix([[0, 0], [antikaon, 0]])
    scalar = sp.I*(mass_down-mass_strange)*vector_coupling*generator/fa
    pseudoscalar = -(mass_down+mass_strange)*axial_coupling*generator/fa
    unitary = sp.eye(2)+sp.I*background/f
    left = (scalar+sp.I*pseudoscalar)*(sp.eye(2)-sp.I*background/f)
    right = (scalar-sp.I*pseudoscalar)*unitary
    lagrangian = B0**2*f**2*(gamma_zero*sp.trace(left)*sp.trace(right)
                             +gamma_one*sp.trace(left**2+right**2))
    counterterm = sp.diff(lagrangian, antikaon, 2).subs(antikaon, 0).expand()
    axial_loop = 4*B0**2*(mass_down+mass_strange)**2/fa**2
    vector_loop = 4*B0**2*(mass_down-mass_strange)**2/fa**2
    axial = sp.factor(counterterm.coeff(axial_coupling, 2)+axial_loop)
    vector = sp.factor(counterterm.coeff(vector_coupling, 2)+vector_loop)
    return sp.solve((axial, vector), (gamma_zero, gamma_one)), gamma_zero, gamma_one


def vector_cubic_vertices():
    """Project the full-nonet leading vector-source cubic interaction."""
    fields, derivatives, mesons, meson_derivative = meson_matrices()
    vector_source = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 0, 0]])
    alp_decay, derivative_alp = sp.symbols('f_a partial_a', real=True, nonzero=True)
    vertex = sp.expand(sp.I*derivative_alp/(2*alp_decay)
                       *sp.trace(mesons*vector_source*meson_derivative
                                 -mesons*meson_derivative*vector_source))
    return fields, derivatives, alp_decay, derivative_alp, vertex


def axial_alp_three_meson_vertex():
    """Derive the axial aΦ³ vertex relevant to one-mixing-insertion loops."""
    fields, derivatives, mesons, meson_derivative = meson_matrices()
    axial = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 0, 0]])
    f, fa, derivative_alp = sp.symbols('f f_a partial_a', real=True, nonzero=True)
    expression = (mesons**2*meson_derivative*axial+mesons**2*axial*meson_derivative
                  -2*mesons*axial*mesons*meson_derivative)
    vertex = sp.expand(derivative_alp*sp.trace(expression)/(6*f*fa))
    return fields, derivatives, vertex


def strong_four_meson_vertex():
    """Project the full-nonet leading strong four-meson Lagrangian."""
    fields, derivatives, mesons, meson_derivative = meson_matrices()
    f, B0, mass_up, mass_down, mass_strange = sp.symbols(
        'f B_0 m_u m_d m_s', real=True, nonzero=True)
    mass_matrix = sp.diag(mass_up, mass_down, mass_strange)
    kinetic = (-sp.trace(mesons**2*meson_derivative**2)
               +sp.trace(mesons*meson_derivative*mesons*meson_derivative))/(24*f**2)
    mass = B0*sp.trace(mesons**4*mass_matrix)/(24*f**2)
    return fields, derivatives, sp.expand(kinetic+mass)


def combined_linear_source_background_hessian():
    """Hessian blocks for retained strong and linear-source nonet vertices.

    Field and derivative blocks are kept separate so momentum routing is not
    fixed by identifying the derivatives of the two loop fluctuations.
    The selected quadratic derivative-source seagull is included. The free
    inverse propagator and other quadratic-source vertices are not included.
    """
    fields, derivatives, mesons, _ = meson_matrices()
    _, _, strong = strong_four_meson_vertex()
    _, _, axial = axial_alp_three_meson_vertex()
    _, _, _, _, vector = vector_cubic_vertices()
    alp = sp.Symbol('a')
    derivative_alp = next(symbol for symbol in axial.free_symbols if symbol.name == 'partial_a')
    axial_coupling, vector_coupling = sp.symbols('c_A c_V')
    mass_spurion = sp.Matrix(3, 3, sp.symbols('linear_spurion_0:9'))
    mass_cubic = alp*sp.trace(mass_spurion*mesons**3)
    seagull, seagull_background, seagull_axial, seagull_vector = (
        quadratic_alp_kaon_derivative_vertices())
    seagull = seagull.subs({seagull_background: fields[8],
                            seagull_axial: axial_coupling,
                            seagull_vector: vector_coupling})
    combined = strong+axial_coupling*axial+vector_coupling*vector+mass_cubic+seagull
    fluctuations = (*fields, alp)
    fluctuation_derivatives = (*derivatives, derivative_alp)
    background = fields[8]
    background_derivative = derivatives[8]
    vacuum = {value: 0 for value in (*fluctuations, *fluctuation_derivatives)
              if value not in (background, background_derivative)}

    def block(first_variables, second_variables):
        return sp.Matrix(len(first_variables), len(second_variables),
                         lambda row, column: sp.diff(combined, first_variables[row],
                                                     second_variables[column]).subs(vacuum).expand())
    return (block(fluctuations, fluctuations),
            block(fluctuations, fluctuation_derivatives),
            block(fluctuation_derivatives, fluctuation_derivatives),
            fluctuations, fluctuation_derivatives, background, background_derivative)


def source_free_nonet_alp_inverse_propagator():
    """LO inverse propagator with full neutral mixing and complex charged fields."""
    fields, derivatives, mesons, meson_derivative = meson_matrices()
    alp, derivative_alp = sp.symbols('a partial_a')
    momentum_squared, alp_mass_squared = sp.symbols('q_squared m_a_squared')
    strong_parameters = {symbol.name: symbol for symbol in strong_four_meson_vertex()[2].free_symbols}
    quark_mass = sp.diag(strong_parameters['m_u'], strong_parameters['m_d'],
                         strong_parameters['m_s'])
    kinetic = sp.trace(meson_derivative**2)/4+derivative_alp**2/2
    mass = (-strong_parameters['B_0']*sp.trace(quark_mass*mesons**2)/2
            -previous.SINGLET_MASS**2*fields[2]**2/2-alp_mass_squared*alp**2/2)
    fluctuations = (*fields, alp)
    fluctuation_derivatives = (*derivatives, derivative_alp)
    return (momentum_squared*sp.hessian(kinetic, fluctuation_derivatives)
            +sp.hessian(mass, fluctuations)).applyfunc(sp.simplify)


def constant_background_two_momentum_hessian():
    """Fourier Hessian insertion for zero external background momentum.

    Both fluctuation momenta are incoming; their scalar product is kept
    symbolic. Nonzero background gradients require additional tensor terms.
    """
    field_block, mixed_block, derivative_block, _, _, background, gradient = (
        combined_linear_source_background_hessian())
    momentum_product = sp.Symbol('k1_dot_k2')
    mixed_at_constant_background = mixed_block.subs(gradient, 0)
    if mixed_at_constant_background != sp.zeros(10):
        raise ValueError('Field–derivative block requires additional momentum terms')
    return (field_block.subs(gradient, 0)
            -momentum_product*derivative_block.subs(gradient, 0)), background, momentum_product


def linear_source_nonet_alp_inverse_propagator():
    """Add selected axial and general linear mass-source mixing at LO."""
    fields, derivatives, mesons, meson_derivative = meson_matrices()
    _, _, axial_vertex = axial_alp_three_meson_vertex()
    derivative_alp = next(symbol for symbol in axial_vertex.free_symbols if symbol.name == 'partial_a')
    f = next(symbol for symbol in axial_vertex.free_symbols if symbol.name == 'f')
    fa = next(symbol for symbol in axial_vertex.free_symbols if symbol.name == 'f_a')
    alp = sp.Symbol('a')
    momentum_squared = sp.Symbol('q_squared')
    axial_coupling = sp.Symbol('c_A')
    axial_source = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 0, 0]])
    mass_spurion = sp.Matrix(3, 3, sp.symbols('linear_spurion_0:9'))
    kinetic = -f*axial_coupling*derivative_alp*sp.trace(
        meson_derivative*axial_source)/fa
    mass = -6*f**2*alp*sp.trace(mass_spurion*mesons)
    return (source_free_nonet_alp_inverse_propagator()
            +momentum_squared*sp.hessian(kinetic, (*derivatives, derivative_alp))
            +sp.hessian(mass, (*fields, alp))).applyfunc(sp.simplify)


def constant_background_selected_source_logdet():
    """Combined zero-external-momentum determinant through two source insertions.

    Returns the coefficient before the overall Gaussian and loop factors.
    The linear mass source is restricted to the same strangeness-changing
    entry as the selected derivative sources. The regularized integral and
    nonzero-external-momentum terms are not evaluated here.
    """
    insertion, background, momentum_product = constant_background_two_momentum_hessian()
    momentum_squared = sp.Symbol('q_squared')
    source_order = sp.Symbol('source_order')
    axial, vector = sp.symbols('c_A c_V')
    spurions = sp.symbols('linear_spurion_0:9')
    source_values = {spurion: 0 for spurion in spurions if spurion != spurions[5]}
    source_values.update({spurions[5]: source_order*spurions[5],
                          axial: source_order*axial, vector: source_order*vector})
    insertion = insertion.subs(momentum_product, -momentum_squared).subs(source_values)
    free = source_free_nonet_alp_inverse_propagator()
    mixing = (linear_source_nonet_alp_inverse_propagator()-free).subs(source_values)
    mixing = mixing.diff(source_order).subs(source_order, 0)
    one_background = insertion.diff(background).subs(background, 0)
    two_backgrounds = insertion.diff(background, 2).subs(background, 0)/2
    vector_insertion = one_background.diff(source_order).subs(source_order, 0)
    strong_insertion = two_backgrounds.subs(source_order, 0)
    linear_insertion = two_backgrounds.diff(source_order).subs(source_order, 0)
    quadratic_insertion = two_backgrounds.diff(source_order, 2).subs(source_order, 0)/2
    propagator = free.inv()
    seagull = sp.trace(propagator*quadratic_insertion)
    mixing_cubic = -sp.trace(propagator*mixing*propagator*linear_insertion)
    bubble = -sp.trace(propagator*vector_insertion*propagator*vector_insertion)/2
    strong_mixing = sp.trace(propagator*mixing*propagator*mixing*propagator*strong_insertion)
    return seagull, mixing_cubic, bubble, strong_mixing


def constant_background_selected_source_uv_coefficient():
    """Return the q^(-4) coefficient before common loop and Gaussian factors."""
    momentum_squared = sp.Symbol('q_squared')
    inverse_momentum_squared = sp.Symbol('inverse_q_squared')
    integrand = sp.factor(sum(constant_background_selected_source_logdet()))
    ultraviolet_series = sp.series(integrand.subs(momentum_squared, 1/inverse_momentum_squared),
                                  inverse_momentum_squared, 0, 3).removeO()
    return sp.factor(sp.expand(ultraviolet_series).coeff(inverse_momentum_squared, 2))


def two_body_vector_matrix_element():
    """Apply on-shell momentum conservation to a derivative vector vertex."""
    kaon_mass_squared, meson_mass_squared, alp_mass_squared = sp.symbols(
        'm_K_squared m_P_squared m_a_squared', nonnegative=True)
    kaon_meson_product = (kaon_mass_squared+meson_mass_squared-alp_mass_squared)/2
    kaon_alp_product = kaon_mass_squared-kaon_meson_product
    meson_alp_product = kaon_meson_product-meson_mass_squared
    return sp.simplify(kaon_alp_product+meson_alp_product)


def two_body_phase_space():
    """Two-body width prefactor in the open region m_K >= m_P + m_a."""
    parent_mass, meson_mass, alp_mass = sp.symbols('m_K m_P m_a', positive=True)
    triangle = ((parent_mass**2-(meson_mass+alp_mass)**2)
                *(parent_mass**2-(meson_mass-alp_mass)**2))
    return sp.sqrt(triangle)/(16*sp.pi*parent_mass**3), triangle


def neutral_vector_decay_amplitude():
    """Project a neutral mass eigenstate onto the exact vector cubic vertex."""
    fields, derivatives, fa, derivative_alp, vertex = vector_cubic_vertices()
    pion_weight, octet_weight, singlet_weight = sp.symbols('O_3P O_8P O_0P', real=True)
    coupling = sp.Symbol('c_V', complex=True)
    pion = vertex.coeff(derivatives[8]).coeff(fields[0])/(sp.I*derivative_alp/fa)
    octet = vertex.coeff(derivatives[8]).coeff(fields[1])/(sp.I*derivative_alp/fa)
    singlet = vertex.coeff(derivatives[8]).coeff(fields[2])/(sp.I*derivative_alp/fa)
    return sp.simplify(coupling*(pion*pion_weight+octet*octet_weight
                                  +singlet*singlet_weight)*two_body_vector_matrix_element()/fa)



def cp_width_interference():
    """Expand CP-even and CP-odd amplitudes with generic complex couplings."""
    a_real, a_imag, b_real, b_imag = sp.symbols('A_real A_imag Abar_real Abar_imag', real=True)
    amplitude = a_real+sp.I*a_imag
    conjugate_state_amplitude = b_real+sp.I*b_imag
    short = (amplitude+conjugate_state_amplitude)/sp.sqrt(2)
    long = (amplitude-conjugate_state_amplitude)/sp.sqrt(2)
    width_difference = sp.expand(short*sp.conjugate(short)-long*sp.conjugate(long))
    return width_difference, amplitude, conjugate_state_amplitude


def quadratic_alp_kaon_derivative_vertices():
    """Expand both ALP derivative sources through quadratic kaon order."""
    kaon, antikaon, f, fa, derivative_alp = sp.symbols(
        'K0 Kbar0 f f_a partial_a', real=True, nonzero=True)
    axial, vector = sp.symbols('c_A c_V')
    phi = sp.sqrt(2)*sp.Matrix([[0, 0, 0], [0, 0, kaon], [0, antikaon, 0]])
    meson_order = sp.Symbol('meson_order')
    U = sp.eye(3)+sp.I*meson_order*phi/f-meson_order**2*phi**2/(2*f**2)
    Udagger = sp.eye(3)-sp.I*meson_order*phi/f-meson_order**2*phi**2/(2*f**2)
    source = sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 0, 0]])
    right, left = (vector+axial)*source, (vector-axial)*source
    covariant = -sp.I*derivative_alp*(right*U-U*left)/fa
    adjoint = sp.I*derivative_alp*(Udagger*right-left*Udagger)/fa
    kinetic = sp.expand(f**2*sp.trace(covariant*adjoint)/4)
    return sp.factor(kinetic.coeff(meson_order, 2)), antikaon, axial, vector


def quadratic_alp_kaon_mass_vertex():
    """Expand the full exponential mass spurion to second order in the ALP."""
    alp, kaon, antikaon = sp.symbols('a K0 Kbar0', real=True)
    f, fa, B0, mass_up, mass_down, mass_strange = sp.symbols(
        'f f_a B_0 m_u m_d m_s', real=True, nonzero=True)
    scalar_down, scalar_strange, scalar_ds, scalar_sd = sp.symbols('s_d s_s s_ds s_sd')
    pseudo_down, pseudo_strange, pseudo_ds, pseudo_sd = sp.symbols('p_d p_s p_ds p_sd')
    scalar = sp.Matrix([[0, 0, 0], [0, scalar_down, scalar_ds], [0, scalar_sd, scalar_strange]])
    pseudoscalar = sp.Matrix([[0, 0, 0], [0, pseudo_down, pseudo_ds], [0, pseudo_sd, pseudo_strange]])
    phi = sp.sqrt(2)*sp.Matrix([[0, 0, 0], [0, 0, kaon], [0, antikaon, 0]])
    identity = sp.eye(3)
    Udagger = identity-sp.I*phi/f-phi**2/(2*f**2)
    U = identity+sp.I*phi/f-phi**2/(2*f**2)
    left = scalar+pseudoscalar
    right = scalar-pseudoscalar
    mass = sp.diag(mass_up, mass_down, mass_strange)
    rotate_left = identity+sp.I*alp*left/fa-alp**2*left**2/(2*fa**2)
    rotate_right = identity-sp.I*alp*right/fa-alp**2*right**2/(2*fa**2)
    rotate_left_dagger = identity+sp.I*alp*right/fa-alp**2*right**2/(2*fa**2)
    rotate_right_dagger = identity-sp.I*alp*left/fa-alp**2*left**2/(2*fa**2)
    spurion = 2*B0*rotate_left*mass*rotate_right
    adjoint = 2*B0*rotate_left_dagger*mass*rotate_right_dagger
    lagrangian = sp.expand(f**2*sp.trace(spurion*Udagger+U*adjoint)/4)
    return sp.factor(lagrangian.coeff(alp, 2).coeff(antikaon, 2))


def rotated_axial_mass_mixed_graph_vertices():
    """Project a selected axial-rotation mass source and its cubic vertex."""
    alp, kaon, antikaon = sp.symbols('a K0 Kbar0')
    f, fa, B0, mass_down, mass_strange, rotation = sp.symbols(
        'f f_a B_0 m_d m_s kappa', nonzero=True)
    mesons = sp.sqrt(2)*sp.Matrix([[0, kaon], [antikaon, 0]])
    generator = sp.Matrix([[0, rotation], [0, 0]])
    mass = sp.diag(mass_down, mass_strange)
    spurion = 2*B0*(mass+sp.I*alp*(generator*mass+mass*generator)/fa)
    adjoint = 2*B0*(mass-sp.I*alp*(generator*mass+mass*generator)/fa)
    unitary = sum(((sp.I*mesons/f)**power/sp.factorial(power) for power in range(4)), sp.zeros(2))
    adjoint_unitary = sum(((-sp.I*mesons/f)**power/sp.factorial(power) for power in range(4)), sp.zeros(2))
    lagrangian = sp.expand(f**2*sp.trace(spurion*adjoint_unitary+unitary*adjoint)/4)
    return (sp.factor(lagrangian.coeff(alp).coeff(antikaon).coeff(kaon, 0)),
            sp.factor(lagrangian.coeff(alp).coeff(antikaon, 2).coeff(kaon)),
            f, fa, B0, mass_down, mass_strange, rotation)


def axial_constant_background_quadratic_matrix():
    """Quadratic fluctuation matrix around a constant neutral-kaon background.

    The nonzero background is only the antikaon field; the ALP source is a
    single off-diagonal axial matrix. This provides a zero-external-momentum
    diagnostic and does not include the rest of the Goldstone nonet.
    """
    kaon, antikaon, alp = sp.symbols('K0 Kbar0 a')
    derivative_kaon, derivative_antikaon, derivative_alp = sp.symbols('dK0 dKbar0 da')
    f, fa, B0, mass_down, mass_strange, alp_mass, source = sp.symbols(
        'f f_a B_0 m_d m_s m_a c_A', nonzero=True)
    background, momentum_squared = sp.symbols('background q_squared')
    phi = sp.sqrt(2)*sp.Matrix([[0, kaon], [antikaon, 0]])
    identity = sp.eye(2)
    U = sum(((sp.I*phi/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    Udagger = sum(((-sp.I*phi/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    dU = U.diff(kaon)*derivative_kaon+U.diff(antikaon)*derivative_antikaon
    dUdagger = Udagger.diff(kaon)*derivative_kaon+Udagger.diff(antikaon)*derivative_antikaon
    axial = source*sp.Matrix([[0, 1], [0, 0]])
    covariant = dU-sp.I*derivative_alp*(axial*U+U*axial)/fa
    adjoint = dUdagger+sp.I*derivative_alp*(Udagger*axial+axial*Udagger)/fa
    kinetic = sp.expand(f**2*sp.trace(covariant*adjoint)/4+derivative_alp**2/2)
    mass = sp.diag(mass_down, mass_strange)
    potential = sp.expand(f**2*B0*sp.trace(mass*(U+Udagger))/2-alp_mass**2*alp**2/2)
    derivatives = (derivative_alp, derivative_kaon, derivative_antikaon)
    fluctuations = (alp, kaon, antikaon)
    background_substitution = {alp: 0, kaon: 0, antikaon: background,
                               derivative_alp: 0, derivative_kaon: 0,
                               derivative_antikaon: 0}
    kinetic_matrix = sp.hessian(kinetic, derivatives).subs(background_substitution)
    potential_matrix = sp.hessian(potential, fluctuations).subs(background_substitution)
    quadratic = (momentum_squared*kinetic_matrix+potential_matrix).applyfunc(sp.factor)
    return quadratic, background, source, momentum_squared


def rotated_axial_constant_background_quadratic_matrix():
    """Hessian with selected axial rotation and its induced mass spurion."""
    kaon, antikaon, alp = sp.symbols('K0 Kbar0 a')
    derivative_kaon, derivative_antikaon, derivative_alp = sp.symbols('dK0 dKbar0 da')
    f, fa, B0, mass_down, mass_strange, alp_mass, source = sp.symbols(
        'f f_a B_0 m_d m_s m_a c_A', nonzero=True)
    background, momentum_squared = sp.symbols('background q_squared')
    mesons = sp.sqrt(2)*sp.Matrix([[0, kaon], [antikaon, 0]])
    unitary = sum(((sp.I*mesons/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    adjoint_unitary = sum(((-sp.I*mesons/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    derivative_unitary = unitary.diff(kaon)*derivative_kaon+unitary.diff(antikaon)*derivative_antikaon
    derivative_adjoint = adjoint_unitary.diff(kaon)*derivative_kaon+adjoint_unitary.diff(antikaon)*derivative_antikaon
    axial = source*sp.Matrix([[0, 1], [0, 0]])
    covariant = derivative_unitary-sp.I*derivative_alp*(axial*unitary+unitary*axial)/fa
    covariant_adjoint = derivative_adjoint+sp.I*derivative_alp*(adjoint_unitary*axial+axial*adjoint_unitary)/fa
    kinetic = sp.expand(f**2*sp.trace(covariant*covariant_adjoint)/4+derivative_alp**2/2)
    mass = sp.diag(mass_down, mass_strange)
    spurion = mass+sp.I*alp*(axial*mass+mass*axial)/fa
    spurion_adjoint = mass-sp.I*alp*(axial*mass+mass*axial)/fa
    potential = sp.expand(f**2*B0*sp.trace(spurion*adjoint_unitary+unitary*spurion_adjoint)/2-alp_mass**2*alp**2/2)
    substitution = {alp: 0, kaon: 0, antikaon: background,
                    derivative_alp: 0, derivative_kaon: 0, derivative_antikaon: 0}
    kinetic_matrix = sp.hessian(kinetic, (derivative_alp, derivative_kaon, derivative_antikaon)).subs(substitution)
    potential_matrix = sp.hessian(potential, (alp, kaon, antikaon)).subs(substitution)
    return (momentum_squared*kinetic_matrix+potential_matrix).applyfunc(sp.factor), background, source, momentum_squared


def axial_constant_background_log_determinant():
    """Sum the one-loop fluctuation determinant through background² source²."""
    quadratic, background, source, momentum_squared = axial_constant_background_quadratic_matrix()
    determinant = sp.expand(quadratic.det())
    free = determinant.subs({background: 0, source: 0})
    # This restricted source has no determinant term linear in the background
    # and no background-independent source term.
    coefficient = determinant.coeff(background, 2).coeff(source, 2)
    return sp.factor(coefficient/free), momentum_squared


def axial_determinant_topology_sum():
    """Resolve seagull, axial-vertex and strong-vertex determinant signs."""
    quadratic, background, source, momentum_squared = axial_constant_background_quadratic_matrix()
    free_alp = quadratic[0, 0].subs({background: 0, source: 0})
    free_kaon = quadratic[1, 2].subs({background: 0, source: 0})
    mixing = sp.expand(quadratic[0, 2]).coeff(source, 1).coeff(background, 0)
    cubic = sp.expand(quadratic[0, 1]).coeff(source, 1).coeff(background, 2)
    strong = sp.expand(quadratic[1, 1]).coeff(source, 0).coeff(background, 2)
    seagull = sp.expand(quadratic[0, 0]).coeff(source, 2).coeff(background, 2)
    return sp.factor(seagull/free_alp-2*mixing*cubic/(free_alp*free_kaon)
                     +strong*mixing**2/(free_alp*free_kaon**2))


def axial_background_gradient_matrix():
    """Restricted diagnostic including field and kinetic Hessians only.

    Mixed field-derivative Hessians are returned separately and must be
    incorporated before interpreting this as a momentum-dependent operator.
    """
    kaon, antikaon, alp = sp.symbols('K0 Kbar0 a')
    derivative_kaon, derivative_antikaon, derivative_alp = sp.symbols('dK0 dKbar0 da')
    f, fa, B0, mass_down, mass_strange, alp_mass, source = sp.symbols(
        'f f_a B_0 m_d m_s m_a c_A', nonzero=True)
    background, gradient, momentum_squared = sp.symbols('background background_gradient q_squared')
    phi = sp.sqrt(2)*sp.Matrix([[0, kaon], [antikaon, 0]])
    U = sum(((sp.I*phi/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    Udagger = sum(((-sp.I*phi/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    dU = U.diff(kaon)*derivative_kaon+U.diff(antikaon)*derivative_antikaon
    dUdagger = Udagger.diff(kaon)*derivative_kaon+Udagger.diff(antikaon)*derivative_antikaon
    axial = source*sp.Matrix([[0, 1], [0, 0]])
    covariant = dU-sp.I*derivative_alp*(axial*U+U*axial)/fa
    adjoint = dUdagger+sp.I*derivative_alp*(Udagger*axial+axial*Udagger)/fa
    kinetic = sp.expand(f**2*sp.trace(covariant*adjoint)/4+derivative_alp**2/2)
    mass = sp.diag(mass_down, mass_strange)
    potential = sp.expand(f**2*B0*sp.trace(mass*(U+Udagger))/2-alp_mass**2*alp**2/2)
    derivatives = (derivative_alp, derivative_kaon, derivative_antikaon)
    fluctuations = (alp, kaon, antikaon)
    substitutions = {alp: 0, kaon: 0, antikaon: background,
                     derivative_alp: 0, derivative_kaon: 0,
                     derivative_antikaon: gradient}
    kinetic_matrix = sp.hessian(kinetic, derivatives).subs(substitutions)
    field_matrix = sp.hessian(kinetic+potential, fluctuations).subs(substitutions)
    mixed = sp.Matrix([[sp.diff(kinetic, field, derivative) for derivative in derivatives]
                       for field in fluctuations]).subs(substitutions).applyfunc(sp.factor)
    return (momentum_squared*kinetic_matrix+field_matrix).applyfunc(sp.factor), mixed, background, gradient, source, momentum_squared


def axial_background_uv_diagnostic():
    """Compute field/gradient Hessian UV coefficients, omitting mixed terms."""
    quadratic, mixed, background, gradient, source, momentum_squared = axial_background_gradient_matrix()
    determinant = sp.expand(quadratic.det())
    free = determinant.subs({background: 0, gradient: 0, source: 0})
    inverse = sp.Symbol('inverse_momentum_squared')
    coefficients = []
    for variable in (background, gradient):
        value = sp.factor(determinant.coeff(variable, 2).coeff(source, 2)/free)
        expansion = sp.series(value.subs(momentum_squared, 1/inverse), inverse, 0, 3).removeO()
        coefficients.append(sp.factor(expansion.coeff(inverse, 2)))
    return coefficients, mixed, background, gradient


def rotated_axial_background_uv_diagnostic():
    """Restricted field/gradient UV terms with the induced mass spurion."""
    quadratic, mixed, background, gradient, source, momentum_squared = axial_background_gradient_matrix()
    rotated, rotated_background, rotated_source, rotated_momentum = rotated_axial_constant_background_quadratic_matrix()
    original, _, _, _ = axial_constant_background_quadratic_matrix()
    rotated = rotated.subs({rotated_background: background, rotated_source: source,
                            rotated_momentum: momentum_squared})
    quadratic = (quadratic+rotated-original).applyfunc(sp.factor)
    determinant = sp.expand(quadratic.det())
    free = determinant.subs({background: 0, gradient: 0, source: 0})
    inverse = sp.Symbol('inverse_momentum_squared')
    coefficients = []
    for variable in (background, gradient):
        value = sp.factor(determinant.coeff(variable, 2).coeff(source, 2)/free)
        expansion = sp.series(value.subs(momentum_squared, 1/inverse), inverse, 0, 3).removeO()
        coefficients.append(sp.factor(expansion.coeff(inverse, 2)))
    return coefficients, mixed, background, gradient


def axial_constant_background_partial_fractions():
    """Reduce the zero-momentum diagnostic to single and double poles."""
    integrand, momentum_squared = axial_constant_background_log_determinant()
    return sp.apart(integrand, momentum_squared), integrand, momentum_squared


def axial_restricted_gradient_integrand():
    """Return the background coefficient before the overall loop factor.

    This combines the field and gradient Hessians after substituting the leading
    kaon mass. It is a restricted derivative-expansion diagnostic, not the
    full nonet self-energy or a verified Minkowski normalization.
    """
    quadratic, _, background, gradient, source, momentum_squared = axial_background_gradient_matrix()
    determinant = sp.expand(quadratic.det())
    free = determinant.subs({background: 0, gradient: 0, source: 0})
    symbols = {symbol.name: symbol for symbol in determinant.free_symbols}
    kaon_mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
    field_term = determinant.coeff(background, 2).coeff(source, 2)/free
    gradient_term = determinant.coeff(gradient, 2).coeff(source, 2)/free
    return sp.factor(field_term+kaon_mass_squared*gradient_term), momentum_squared


def strong_kaon_background_log_determinant():
    """Return the source-free charged-conjugate background coefficient.

    Only the neutral-kaon pair fluctuates. This calibration expression omits
    all other Goldstone fluctuations and does not include loop normalization.
    """
    kaon, antikaon, derivative_kaon, derivative_antikaon = sp.symbols('K0 Kbar0 dK0 dKbar0')
    f, B0, mass_down, mass_strange = sp.symbols('f B_0 m_d m_s', real=True, nonzero=True)
    background_kaon, background_antikaon, momentum_squared = sp.symbols('background_K background_Kbar q_squared')
    mesons = sp.sqrt(2)*sp.Matrix([[0, kaon], [antikaon, 0]])
    chiral = sum(((sp.I*mesons/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    adjoint = sum(((-sp.I*mesons/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    derivative = chiral.diff(kaon)*derivative_kaon+chiral.diff(antikaon)*derivative_antikaon
    derivative_adjoint = adjoint.diff(kaon)*derivative_kaon+adjoint.diff(antikaon)*derivative_antikaon
    kinetic = f**2*sp.trace(derivative*derivative_adjoint)/4
    potential = f**2*B0*sp.trace(sp.diag(mass_down, mass_strange)*(chiral+adjoint))/2
    substitution = {kaon: background_kaon, antikaon: background_antikaon,
                    derivative_kaon: 0, derivative_antikaon: 0}
    quadratic = (momentum_squared*sp.hessian(kinetic, (derivative_kaon, derivative_antikaon))
                 +sp.hessian(potential, (kaon, antikaon))).subs(substitution)
    determinant = sp.expand(quadratic.det())
    free = determinant.subs({background_kaon: 0, background_antikaon: 0})
    return sp.factor(determinant.coeff(background_kaon).coeff(background_antikaon)/free), momentum_squared


def strong_kaon_gradient_log_determinant():
    """Return the gradient coefficient in the source-free restricted Hessian."""
    kaon, antikaon, derivative_kaon, derivative_antikaon = sp.symbols('K0 Kbar0 dK0 dKbar0')
    f, B0, mass_down, mass_strange = sp.symbols('f B_0 m_d m_s', real=True, nonzero=True)
    gradient_kaon, gradient_antikaon, momentum_squared = sp.symbols('gradient_K gradient_Kbar q_squared')
    mesons = sp.sqrt(2)*sp.Matrix([[0, kaon], [antikaon, 0]])
    chiral = sum(((sp.I*mesons/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    adjoint = sum(((-sp.I*mesons/f)**power/sp.factorial(power) for power in range(5)), sp.zeros(2))
    derivative = chiral.diff(kaon)*derivative_kaon+chiral.diff(antikaon)*derivative_antikaon
    derivative_adjoint = adjoint.diff(kaon)*derivative_kaon+adjoint.diff(antikaon)*derivative_antikaon
    kinetic = f**2*sp.trace(derivative*derivative_adjoint)/4
    potential = f**2*B0*sp.trace(sp.diag(mass_down, mass_strange)*(chiral+adjoint))/2
    substitution = {kaon: 0, antikaon: 0, derivative_kaon: gradient_kaon,
                    derivative_antikaon: gradient_antikaon}
    quadratic = (momentum_squared*sp.hessian(kinetic, (derivative_kaon, derivative_antikaon))
                 +sp.hessian(kinetic+potential, (kaon, antikaon))).subs(substitution)
    determinant = sp.expand(quadratic.det())
    free = determinant.subs({gradient_kaon: 0, gradient_antikaon: 0})
    return sp.factor(determinant.coeff(gradient_kaon).coeff(gradient_antikaon)/free), momentum_squared


def axial_restricted_integrated_gradient():
    """Integrate the restricted gradient diagnostic using the recorded tadpole.

    The Gaussian and external-field factors are deliberately not included.
    The tadpole convention is that i/(q²-m²+i0) integrates to the recorded
    divergent plus finite tadpole. The returned expression is conditional on
    extending the source-free normalization check to the mixed sector.
    """
    integrand, momentum_squared = axial_restricted_gradient_integrand()
    symbols = {symbol.name: symbol for symbol in integrand.free_symbols}
    kaon_mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
    alp_mass_squared = symbols['m_a']**2
    scale, divergence, variable = sp.symbols('mu lambda_mu mass_squared', positive=True)
    tadpole = variable*(2*divergence+sp.log(variable/scale**2)/(16*sp.pi**2))
    kaon_tadpole = tadpole.subs(variable, kaon_mass_squared)
    alp_tadpole = tadpole.subs(variable, alp_mass_squared)
    kaon_tadpole_derivative = sp.diff(tadpole, variable).subs(variable, kaon_mass_squared)
    kaon_double = sp.limit((momentum_squared-kaon_mass_squared)**2*integrand,
                            momentum_squared, kaon_mass_squared)
    kaon_simple = sp.residue(integrand, momentum_squared, kaon_mass_squared)
    alp_simple = sp.residue(integrand, momentum_squared, alp_mass_squared)
    return sp.factor(kaon_double*kaon_tadpole_derivative
                     +kaon_simple*kaon_tadpole+alp_simple*alp_tadpole), divergence


def derivative_alp_tadpole_reduction():
    """Reduce the numerator before discarding the scaleless integral in DR."""
    loop_momentum_squared, alp_mass_squared = sp.symbols('k_squared m_a_squared')
    return sp.apart(loop_momentum_squared/(loop_momentum_squared-alp_mass_squared),
                    loop_momentum_squared)


def vector_bubble_integrand_reduction():
    """Reduce the squared vector vertex before loop integration."""
    s, meson_mass_squared, meson_denominator, alp_denominator = sp.symbols(
        's m_P_squared D_P D_a')
    numerator = (s-meson_mass_squared-meson_denominator)**2
    original = numerator/(meson_denominator*alp_denominator)
    reduced = ((s-meson_mass_squared)**2/(meson_denominator*alp_denominator)
               -2*(s-meson_mass_squared)/alp_denominator
               +meson_denominator/alp_denominator)
    return sp.factor(original-reduced)


def vector_bubble_tadpole_coefficient():
    """Reduce the remaining one-denominator terms after shifting loop momentum."""
    s, meson_mass_squared, alp_mass_squared = sp.symbols('s m_P_squared m_a_squared')
    # Integral of D_P/D_a: the shifted odd term vanishes and k² reduces to m_a².
    return sp.expand(-2*(s-meson_mass_squared)
                     +alp_mass_squared+s-meson_mass_squared)


def vector_neutral_tadpole_sum():
    """Sum reduced neutral bubbles and seagull in the Hessian convention.

    The vector determinant test derives the bubble/seagull relative sign.
    The common loop and physical state normalization are still unchecked.
    """
    fields, derivatives, fa, derivative_alp, cubic = vector_cubic_vertices()
    weights = sp.Matrix([cubic.coeff(derivatives[8]).coeff(fields[0])/(sp.I*derivative_alp/fa),
                         cubic.coeff(derivatives[8]).coeff(fields[1])/(sp.I*derivative_alp/fa), 0])
    mass = previous.self_energy('nonet')['mass_matrix']
    neutral = mass.extract((3, 8, 0), (3, 8, 0))
    s, alp_mass_squared = sp.symbols('s m_a_squared')
    bubble = ((alp_mass_squared-s)*(weights.T*weights)[0]
              +(weights.T*neutral*weights)[0])
    vertex, antikaon, axial, vector = quadratic_alp_kaon_derivative_vertices()
    derivative = next(symbol for symbol in vertex.free_symbols if symbol.name == 'partial_a')
    seagull_coefficient = sp.expand(sp.diff(vertex, antikaon, 2)).coeff(vector, 2).subs(axial, 0)
    seagull = sp.simplify(seagull_coefficient*fa**2/derivative**2*alp_mass_squared)
    return sp.simplify(bubble+seagull), s, mass[6, 6]


def scalar_bubble_feynman_discriminant():
    """Derive two-body branch points from the scalar bubble denominator."""
    parameter, s, meson_mass_squared, alp_mass_squared = sp.symbols(
        'x s m_P_squared m_a_squared', real=True)
    denominator = (parameter*meson_mass_squared+(1-parameter)*alp_mass_squared
                   -parameter*(1-parameter)*s)
    return sp.factor(sp.discriminant(denominator, parameter))


def scalar_bubble_feynman_roots():
    """Solve the Feynman-parameter denominator without fixing a branch."""
    parameter, s, meson_mass_squared, alp_mass_squared = sp.symbols(
        'x s m_P_squared m_a_squared', real=True)
    denominator = (parameter*meson_mass_squared+(1-parameter)*alp_mass_squared
                   -parameter*(1-parameter)*s)
    return sp.solve(denominator, parameter), s


def scalar_bubble_cut():
    """Imaginary part of -∫log(Δ-i0)/(16π²), above threshold."""
    roots, s = scalar_bubble_feynman_roots()
    return sp.simplify((roots[1]-roots[0])/(16*sp.pi))


def finite_scalar_bubble():
    """Finite scalar bubble as an exact Feynman-parameter integral."""
    parameter, s, meson_mass_squared, alp_mass_squared = sp.symbols(
        'x s m_P_squared m_a_squared', real=True)
    scale, epsilon = sp.symbols('mu epsilon', positive=True)
    denominator = (parameter*meson_mass_squared+(1-parameter)*alp_mass_squared
                   -parameter*(1-parameter)*s-sp.I*epsilon)
    return -sp.Integral(sp.log(denominator/scale**2), (parameter, 0, 1))/(16*sp.pi**2), scale


def finite_neutral_vector_bubbles():
    """Finite on-shell bubble sum in the recorded conditional loop convention."""
    fields, derivatives, decay, derivative_alp, vertex = vector_cubic_vertices()
    pion_weight, octet_weight, singlet_weight = sp.symbols('O_3P O_8P O_0P', real=True)
    weights = (pion_weight, octet_weight, singlet_weight)
    projected = sum(weight*vertex.coeff(derivatives[8]).coeff(field)
                    for weight, field in zip(weights, fields[:3]))
    projected = sp.simplify(projected/(sp.I*derivative_alp/decay))
    bubble, _ = finite_scalar_bubble()
    kaon_mass_squared = sp.Symbol('m_K_squared', positive=True)
    neutral_mass_squared = next(symbol for symbol in bubble.free_symbols if symbol.name == 'm_P_squared')
    external_momentum_squared = next(symbol for symbol in bubble.free_symbols if symbol.name == 's')
    coupling = sp.Symbol('c_V', complex=True)
    return projected**2*coupling**2/decay**2*(kaon_mass_squared-neutral_mass_squared)**2*bubble.subs(
        external_momentum_squared, kaon_mass_squared), projected


def neutral_vector_fourier_vertices():
    """Differentiate the cubic Lagrangian and transform both Wick vertices.

    A common Lorentz component is used for the Fourier derivatives; the
    contraction of components is restored after momentum conservation.
    All momenta enter each vertex and the second vertex has reversed momenta.
    """
    fields, derivatives, decay, derivative_alp, lagrangian = vector_cubic_vertices()
    antikaon_momentum, pion_momentum, alp_momentum = sp.symbols('p_K p_pi p_a', real=True)
    # Apply Fourier differentiation to each monomial before stripping fields.
    first = sp.diff(lagrangian, derivative_alp, fields[8], derivatives[0])
    second = sp.diff(lagrangian, derivative_alp, derivatives[8], fields[0])
    vertex = sp.I*((-sp.I*alp_momentum)*(-sp.I*pion_momentum)*first
                   +(-sp.I*alp_momentum)*(-sp.I*antikaon_momentum)*second)
    vertex = sp.simplify(vertex.subs(alp_momentum, -antikaon_momentum-pion_momentum))
    reversed_vertex = sp.simplify(vertex.subs({antikaon_momentum: -antikaon_momentum,
                                               pion_momentum: -pion_momentum}, simultaneous=True))
    return vertex, reversed_vertex, antikaon_momentum, pion_momentum, decay


def topological_singlet_rotation():
    """Derive the ALP–singlet mixing and its finite axial-shift invariance."""
    _, _, mesons, _ = meson_matrices()
    alp, f, fa, m0, gluon = sp.symbols('a f f_a m_0 c_G', real=True, nonzero=True)
    kappa = sp.Matrix(3, 3, lambda row, col: sp.Symbol(f'kappa_{row}{col}', real=True))
    invariant = -sp.trace(mesons)/f-2*gluon*alp/fa
    shifted_gluon = gluon-sp.trace(kappa)
    # The trace follows from the determinant of the finite chiral rotation;
    # the full meson matrix also has noncommuting terms.
    shifted_trace = sp.trace(mesons)+2*f*alp*sp.trace(kappa)/fa
    shifted_invariant = -shifted_trace/f-2*shifted_gluon*alp/fa
    lagrangian = -f**2*m0**2*invariant**2/12
    return sp.expand(lagrangian), sp.simplify(shifted_invariant-invariant), alp, f, fa, m0, gluon


def singlet_rotated_mass_vertices():
    """Expand rotated mass spurion for a singlet axial rotation through a²."""
    fields, _, mesons, _ = meson_matrices()
    alp, singlet_shift, f, fa, B0 = sp.symbols('a kappa_singlet f f_a B_0', real=True, nonzero=True)
    mass_up, mass_down, mass_strange = sp.symbols('m_u m_d m_s', real=True)
    mass = sp.diag(mass_up, mass_down, mass_strange)
    order = sp.Symbol('order', real=True)
    # U = exp(i sqrt(2/3) eta_0/f) exp(i Phi_octet/f).
    singlet = fields[2]
    octet = mesons.subs(singlet, 0)
    unitary = sp.eye(3)+sp.I*order*octet/f-order**2*octet**2/(2*f**2)
    conjugate = sp.eye(3)-sp.I*order*octet/f-order**2*octet**2/(2*f**2)
    relative_phase = 2*singlet_shift*alp/fa-sp.sqrt(sp.Rational(2, 3))*singlet/f
    # Truncate the relative phase at degree two in a and eta_0.
    phase = 1+sp.I*order*relative_phase-order**2*relative_phase**2/2
    phase_conjugate = 1-sp.I*order*relative_phase-order**2*relative_phase**2/2
    # Octet terms through two fields multiplied by the singlet phase through
    # two fields generate all a^j eta_0^k K Kbar vertices with j+k <= 2.
    lagrangian = f**2*B0*sp.trace(mass*(phase*conjugate+phase_conjugate*unitary))/2
    return sp.expand(lagrangian), fields, alp, singlet_shift, f, fa, B0, mass_down, mass_strange, order


def rotated_singlet_tadpole_contraction():
    """Contract the induced mass vertices using the transformed propagator."""
    alp_inverse, singlet_inverse, mixing = sp.symbols('D_a D_0 D_a0', real=True)
    f, fa, singlet_shift = sp.symbols('f f_a kappa_singlet', real=True, nonzero=True)
    inverse = sp.Matrix([[alp_inverse, mixing], [mixing, singlet_inverse]])
    shift = sp.sqrt(6)*f*singlet_shift/fa
    field_transform = sp.Matrix([[1, 0], [shift, 1]])
    transformed_propagator = field_transform*inverse.inv()*field_transform.T
    vertex = sp.Matrix([[2*singlet_shift/fa, -sp.sqrt(sp.Rational(2, 3))/f]])
    result = sp.factor((vertex*transformed_propagator*vertex.T)[0])
    unrotated = sp.factor(2*inverse.inv()[1, 1]/(3*f**2))
    return result, unrotated, transformed_propagator, shift


def singlet_rotated_full_covariant_derivative():
    """Compute the full nonet covariant derivative under a singlet rotation."""
    meson = sp.MatrixSymbol('U', 3, 3)
    derivative = sp.MatrixSymbol('partial_U', 3, 3)
    source_right = sp.MatrixSymbol('right_source', 3, 3)
    source_left = sp.MatrixSymbol('left_source', 3, 3)
    rotation, shift, derivative_alp, decay = sp.symbols('rotation kappa_singlet partial_a f_a', nonzero=True)
    identity = sp.Identity(3)
    original = derivative-sp.I*derivative_alp*(source_right*meson-meson*source_left)/decay
    transformed_derivative = rotation*(derivative+2*sp.I*shift*derivative_alp*meson/decay)
    transformed = transformed_derivative-sp.I*derivative_alp*rotation*(
        (source_right+shift*identity)*meson-meson*(source_left-shift*identity))/decay
    return sp.simplify(sp.expand(transformed-rotation*original))


def singlet_rotated_hessian_contractions():
    """Compare both one-loop background insertions after a singlet shift."""
    alp_inverse, singlet_inverse, mixing, kaon_inverse, shift = sp.symbols(
        'D_a D_0 D_a0 D_K singlet_shift', real=True, nonzero=True)
    quadratic = sp.Matrix([[alp_inverse, mixing, 0, 0], [mixing, singlet_inverse, 0, 0],
                           [0, 0, 0, kaon_inverse], [0, 0, kaon_inverse, 0]])
    first_symbols = sp.symbols('first_0:10')
    second_symbols = sp.symbols('second_0:10')
    def symmetric_matrix(symbols):
        entries = iter(symbols)
        result = sp.zeros(4)
        for row in range(4):
            for col in range(row, 4):
                result[row, col] = result[col, row] = next(entries)
        return result
    first, second = symmetric_matrix(first_symbols), symmetric_matrix(second_symbols)
    transform_inverse = sp.eye(4)
    transform_inverse[1, 0] = -shift
    transformed_quadratic = transform_inverse.T*quadratic*transform_inverse
    transformed_first = transform_inverse.T*first*transform_inverse
    transformed_second = transform_inverse.T*second*transform_inverse
    propagator = quadratic.inv()
    transformed_propagator = transformed_quadratic.inv()
    original_single = sp.trace(propagator*second)
    rotated_single = sp.trace(transformed_propagator*transformed_second)
    original_double = sp.trace(propagator*first*propagator*first)
    rotated_double = sp.trace(transformed_propagator*transformed_first*transformed_propagator*transformed_first)
    return sp.factor(rotated_single-original_single), sp.factor(rotated_double-original_double)


def vector_rotated_mass_vertices():
    """Expand vector-rotated mass spurion to a² and nonet fields to Φ²."""
    fields, _, mesons, _ = meson_matrices()
    alp, f, fa, B0 = sp.symbols('a f f_a B_0', real=True, nonzero=True)
    masses = sp.diag(*sp.symbols('m_u m_d m_s', real=True))
    source = sp.Matrix(3, 3, lambda row, col: sp.Symbol(f'delta_{row}{col}'))
    phase = alp/fa
    rotation = sp.eye(3)+sp.I*phase*source-phase**2*source**2/2
    inverse_rotation = sp.eye(3)-sp.I*phase*source-phase**2*source**2/2
    rotated_mass = sp.expand(rotation*masses*inverse_rotation)
    unitary = sp.eye(3)+sp.I*mesons/f-mesons**2/(2*f**2)
    unitary_inverse = sp.eye(3)-sp.I*mesons/f-mesons**2/(2*f**2)
    lagrangian = f**2*B0*sp.trace(rotated_mass*(unitary+unitary_inverse))/2
    return sp.expand(lagrangian), fields, alp, source, f, fa, B0, masses


def vector_rotation_meson_jacobian():
    """Expand the full nine-component conjugation Jacobian to second order."""
    rotation = sp.Matrix(3, 3, lambda row, col: sp.Symbol(f'delta_{row}{col}'))
    generators = []
    for row in range(3):
        for col in range(3):
            generator = sp.zeros(3)
            generator[row, col] = 1
            generators.append(generator)
    adjoint = sp.zeros(9)
    for col, generator in enumerate(generators):
        commutator = rotation*generator-generator*rotation
        for row in range(9):
            adjoint[row, col] = commutator[row//3, row % 3]
    linear = sp.I*adjoint
    quadratic = linear**2/2
    determinant_linear = sp.trace(linear)
    determinant_quadratic = (sp.trace(quadratic)
                             +(sp.trace(linear)**2-sp.trace(linear**2))/2)
    return sp.simplify(determinant_linear), sp.simplify(determinant_quadratic)


def vector_rotation_mass_hessian_chain_rule():
    """Resolve Jacobian and equation-of-motion pieces for two antikaons."""
    antikaon, decay, B0, source = sp.symbols('Kbar0 f_a B_0 delta_ds', nonzero=True)
    mass_up, mass_down, mass_strange = sp.symbols('m_u m_d m_s', real=True)
    mass = sp.diag(mass_up, mass_down, mass_strange)
    generator = sp.zeros(3)
    generator[1, 2] = source
    background = sp.zeros(3)
    background[2, 1] = sp.sqrt(2)*antikaon
    def commutator(matrix):
        return generator*matrix-matrix*generator
    first_derivative = -sp.I*commutator(background)/decay
    second_derivative = -commutator(commutator(background))/decay**2
    # Differentiate −B0 Tr(m_q Phi²)/2 twice. The latter term is the
    # background equation of motion times the second field derivative.
    jacobian_piece = -B0*sp.trace(mass*first_derivative*first_derivative)
    equation_piece = -B0*sp.trace(mass*(background*second_derivative
                                        +second_derivative*background)/2)
    return sp.factor(jacobian_piece), sp.factor(equation_piece), antikaon, decay, B0, source, mass


def vector_rotation_kinetic_chain_rule():
    """Expand the kinetic term for a pure antikaon background through δ²."""
    antikaon, derivative_antikaon, alp, derivative_alp, decay, source = sp.symbols(
        'Kbar0 partial_Kbar0 a partial_a f_a delta_ds', nonzero=True)
    generator = sp.zeros(3)
    generator[1, 2] = source
    background = sp.zeros(3)
    background[2, 1] = sp.sqrt(2)*antikaon
    background_derivative = sp.zeros(3)
    background_derivative[2, 1] = sp.sqrt(2)*derivative_antikaon
    def commutator(matrix):
        return generator*matrix-matrix*generator
    first = -sp.I*(alp*commutator(background_derivative)
                    +derivative_alp*commutator(background))/decay
    second = -(alp**2*commutator(commutator(background_derivative))
               +2*alp*derivative_alp*commutator(commutator(background)))/(2*decay**2)
    jacobian_piece = sp.trace(first*first)/4
    equation_piece = sp.trace(background_derivative*second)/2
    return (sp.factor(jacobian_piece), sp.factor(equation_piece),
            antikaon, derivative_antikaon, alp, derivative_alp, decay, source)


def vector_rotation_background_fluctuation_jacobian():
    """Full nonet fluctuation Jacobian at a pure antikaon background."""
    fields, _, mesons, _ = meson_matrices()
    decay, source = sp.symbols('f_a delta_ds', nonzero=True)
    antikaon = fields[8]
    generator = sp.zeros(3)
    generator[1, 2] = source
    background = mesons.subs({field: 0 for field in fields if field != antikaon})
    background_alp_derivative = -sp.I*(generator*background-background*generator)/decay
    transformation = sp.eye(10)
    for row, field in enumerate(fields):
        basis = mesons.diff(field)
        transformation[row+1, 0] = sp.simplify(sp.trace(basis.conjugate().T*background_alp_derivative)/2)
    return transformation, antikaon, decay, source


def vector_rotation_eom_decay_vertex():
    """Project the full neutral mass and derivative changes under rotation."""
    fields, derivatives, mesons, meson_derivative = meson_matrices()
    generator = sp.zeros(3)
    generator[1, 2] = 1
    decay, alp, derivative_alp = sp.symbols('f_a a partial_a', real=True, nonzero=True)
    mass = sp.diag(previous.MASS_UP, previous.MASS_DOWN, previous.MASS_STRANGE)
    commutator = lambda matrix: generator*matrix-matrix*generator
    field_shift = -sp.I*alp*commutator(mesons)/decay
    derivative_shift = -sp.I*(derivative_alp*commutator(mesons)
                              +alp*commutator(meson_derivative))/decay
    variation = sp.expand(sp.trace(meson_derivative*derivative_shift)/2
                          -previous.B_ZERO*sp.trace(mass*(mesons*field_shift+field_shift*mesons))/2)
    derivative_weights = sp.Matrix([
        sp.simplify(variation.coeff(derivative_alp).coeff(derivatives[8]).coeff(fields[index])
                    *decay/sp.I) for index in range(3)])
    mass_weights = sp.Matrix([
        sp.simplify(variation.coeff(alp).coeff(fields[8]).coeff(fields[index])*decay/sp.I)
        for index in range(3)])
    mass_matrix = previous.self_energy('nonet')['mass_matrix']
    neutral = mass_matrix.extract((3, 8, 0), (3, 8, 0))
    return derivative_weights, mass_weights, neutral, mass_matrix[6, 6]


def axial_rotation_kaon_field_map():
    """Expand the inverse axial rotation in the two-kaon subspace to degree 3."""
    alp, kaon, antikaon, f, fa, source, order = sp.symbols(
        'a K0 Kbar0 f f_a kappa_ds order', nonzero=True)
    generator = sp.Matrix([[0, source], [0, 0]])
    mesons = sp.sqrt(2)*sp.Matrix([[0, kaon], [antikaon, 0]])
    identity = sp.eye(2)
    rotation = identity-sp.I*order*alp*generator/fa
    unitary = (identity+sp.I*order*mesons/f-order**2*mesons**2/(2*f**2)
               -sp.I*order**3*mesons**3/(6*f**3))
    transformed = sp.expand(rotation*unitary*rotation)
    first, second, third = [transformed.applyfunc(lambda entry: sp.expand(entry).coeff(order, degree))
                            for degree in (1, 2, 3)]
    logarithm = (order*first+order**2*(second-first**2/2)
                 +order**3*(third-(first*second+second*first)/2+first**3/3))
    old_mesons = (f/sp.I*logarithm).applyfunc(sp.expand)
    return old_mesons, alp, kaon, antikaon, f, fa, source, order


def axial_rotation_mass_hessian_chain_rule():
    """Differentiate the nonlinear axial kaon map at an antikaon background."""
    old_mesons, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
    old_kaon = sp.expand(old_mesons[0, 1]/sp.sqrt(2)).subs(order, 1)
    old_antikaon = sp.expand(old_mesons[1, 0]/sp.sqrt(2)).subs(order, 1)
    mass_squared = sp.Symbol('m_K_squared', nonzero=True)
    original = -mass_squared*kaon*antikaon
    variables = sp.Matrix([alp, kaon, antikaon])
    mapping = sp.Matrix([alp, old_kaon, old_antikaon])
    background = {alp: 0, kaon: 0}
    mapped_action = -mass_squared*old_kaon*old_antikaon
    mapped_hessian = sp.hessian(mapped_action, variables).subs(background)
    jacobian = mapping.jacobian(variables).subs(background)
    original_hessian = sp.hessian(original, variables).subs(background)
    ordinary = (jacobian.T*original_hessian*jacobian)[0, 0]
    exact = mapped_hessian[0, 0]
    return sp.factor(exact), sp.factor(ordinary), antikaon, fa, source, mass_squared


def axial_rotation_kinetic_background():
    """Apply the nonlinear axial kaon map to the leading kinetic term."""
    old_mesons, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
    old_kaon = sp.expand(old_mesons[0, 1]/sp.sqrt(2)).subs(order, 1)
    old_antikaon = sp.expand(old_mesons[1, 0]/sp.sqrt(2)).subs(order, 1)
    derivative_alp, derivative_kaon, derivative_antikaon = sp.symbols(
        'partial_a partial_K0 partial_Kbar0', real=True)
    def derivative(expression):
        return (sp.diff(expression, alp)*derivative_alp
                +sp.diff(expression, kaon)*derivative_kaon
                +sp.diff(expression, antikaon)*derivative_antikaon)
    kinetic = sp.expand(derivative(old_kaon)*derivative(old_antikaon))
    selected = sp.factor(kinetic.subs({kaon: 0, derivative_kaon: 0}).coeff(source, 2))
    return selected, alp, antikaon, derivative_alp, derivative_antikaon, fa


def axial_rotation_interacting_mass_background():
    """Project quadratic and quartic mass terms after the axial field map."""
    old_mesons, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
    old_kaon = sp.expand(old_mesons[0, 1]/sp.sqrt(2)).subs(order, 1)
    old_antikaon = sp.expand(old_mesons[1, 0]/sp.sqrt(2)).subs(order, 1)
    kaon_mass_squared = sp.Symbol('m_K_squared', nonzero=True)
    quadratic = -kaon_mass_squared*old_kaon*old_antikaon
    quartic = kaon_mass_squared*old_kaon**2*old_antikaon**2/(6*f**2)
    def projection(expression):
        return sp.factor(sp.expand(expression).subs(kaon, 0)
                         .coeff(alp, 2).coeff(antikaon, 2).coeff(source, 2))
    return projection(quadratic), projection(quartic), kaon_mass_squared, fa


def axial_rotation_interacting_kinetic_background():
    """Project the transformed four-kaon derivative term on two antikaons."""
    old_mesons, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
    old_kaon = sp.expand(old_mesons[0, 1]/sp.sqrt(2)).subs(order, 1)
    old_antikaon = sp.expand(old_mesons[1, 0]/sp.sqrt(2)).subs(order, 1)
    derivative_alp, derivative_kaon, derivative_antikaon = sp.symbols(
        'partial_a partial_K0 partial_Kbar0', real=True)
    def derivative(expression):
        return (sp.diff(expression, alp)*derivative_alp
                +sp.diff(expression, kaon)*derivative_kaon
                +sp.diff(expression, antikaon)*derivative_antikaon)
    mesons = sp.sqrt(2)*sp.Matrix([[0, old_kaon], [old_antikaon, 0]])
    derivatives = sp.sqrt(2)*sp.Matrix([[0, derivative(old_kaon)],
                                        [derivative(old_antikaon), 0]])
    quartic = (-sp.trace(mesons**2*derivatives**2)
               +sp.trace(mesons*derivatives*mesons*derivatives))/(24*f**2)
    selected = sp.factor(sp.expand(quartic).subs({kaon: 0, derivative_kaon: 0}).coeff(source, 2))
    return selected, alp, antikaon, derivative_alp, derivative_antikaon, fa, source


def axial_rotation_interacting_constant_hessian():
    """Quadratic fluctuation matrix for the rotated two-kaon Lagrangian."""
    old_mesons, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
    old_kaon = sp.expand(old_mesons[0, 1]/sp.sqrt(2)).subs(order, 1)
    old_antikaon = sp.expand(old_mesons[1, 0]/sp.sqrt(2)).subs(order, 1)
    derivative_alp, derivative_kaon, derivative_antikaon = sp.symbols(
        'partial_a partial_K0 partial_Kbar0', real=True)
    momentum_squared, kaon_mass_squared, alp_mass_squared = sp.symbols('q2 m_K_squared m_a_squared')
    def derivative(expression):
        return (sp.diff(expression, alp)*derivative_alp
                +sp.diff(expression, kaon)*derivative_kaon
                +sp.diff(expression, antikaon)*derivative_antikaon)
    mesons = sp.sqrt(2)*sp.Matrix([[0, old_kaon], [old_antikaon, 0]])
    derivatives = sp.sqrt(2)*sp.Matrix([[0, derivative(old_kaon)],
                                        [derivative(old_antikaon), 0]])
    kinetic = (derivative(old_kaon)*derivative(old_antikaon)+derivative_alp**2/2
               +(-sp.trace(mesons**2*derivatives**2)
                 +sp.trace(mesons*derivatives*mesons*derivatives))/(24*f**2))
    mass = (-kaon_mass_squared*old_kaon*old_antikaon
            +kaon_mass_squared*old_kaon**2*old_antikaon**2/(6*f**2)
            -alp_mass_squared*alp**2/2)
    fields = (alp, kaon, antikaon)
    field_derivatives = (derivative_alp, derivative_kaon, derivative_antikaon)
    background = {alp: 0, kaon: 0, derivative_alp: 0,
                  derivative_kaon: 0, derivative_antikaon: 0}
    hessian = (momentum_squared*sp.hessian(kinetic, field_derivatives)
               +sp.hessian(mass, fields)).subs(background).applyfunc(sp.expand)
    return hessian, antikaon, source, momentum_squared, kaon_mass_squared, alp_mass_squared, fa


def source_free_kaon_background_eom():
    """Evaluate the two-kaon LO equations on a pure antikaon background."""
    kaon, antikaon, dkaon, dantikaon, ddkaon, ddantikaon = sp.symbols(
        'K0 Kbar0 partial_K0 partial_Kbar0 box_K0 box_Kbar0')
    f, kaon_mass_squared = sp.symbols('f m_K_squared', nonzero=True)
    lagrangian = (dkaon*dantikaon-kaon_mass_squared*kaon*antikaon
                  +(antikaon*dkaon-kaon*dantikaon)**2/(6*f**2)
                  +kaon_mass_squared*kaon**2*antikaon**2/(6*f**2))
    def total_derivative(expression):
        return (sp.diff(expression, kaon)*dkaon+sp.diff(expression, antikaon)*dantikaon
                +sp.diff(expression, dkaon)*ddkaon+sp.diff(expression, dantikaon)*ddantikaon)
    kaon_equation = sp.diff(lagrangian, kaon)-total_derivative(sp.diff(lagrangian, dkaon))
    antikaon_equation = sp.diff(lagrangian, antikaon)-total_derivative(sp.diff(lagrangian, dantikaon))
    background = {kaon: 0, dkaon: 0, ddkaon: 0,
                  ddantikaon: -kaon_mass_squared*antikaon}
    return sp.simplify(kaon_equation.subs(background)), sp.simplify(antikaon_equation.subs(background))


def axial_rotation_background_gradient():
    """Check linearized derivatives of the axial map with a varying background."""
    old, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
    mapping = sp.Matrix([alp, old[0, 1]/sp.sqrt(2), old[1, 0]/sp.sqrt(2)]).subs(order, 1)
    fields = sp.Matrix([alp, kaon, antikaon])
    fluctuation = sp.Matrix(sp.symbols('fluctuation_a fluctuation_K fluctuation_Kbar'))
    derivative_fluctuation = sp.Matrix(sp.symbols('d_fluctuation_a d_fluctuation_K d_fluctuation_Kbar'))
    background_derivative, small = sp.symbols('d_background small')
    jacobian = mapping.jacobian(fields).subs({alp: 0, kaon: 0})
    derivative_jacobian = jacobian.diff(antikaon)*background_derivative
    field_substitution = {alp: small*fluctuation[0], kaon: small*fluctuation[1],
                          antikaon: antikaon+small*fluctuation[2]}
    field_derivative = sp.Matrix([small*derivative_fluctuation[0], small*derivative_fluctuation[1],
                                  background_derivative+small*derivative_fluctuation[2]])
    direct = mapping.jacobian(fields).subs(field_substitution)*field_derivative
    linear = direct.applyfunc(lambda entry: sp.expand(entry).coeff(small, 1))
    return (linear-jacobian*derivative_fluctuation-derivative_jacobian*fluctuation).applyfunc(sp.simplify), derivative_jacobian


def axial_rotation_background_second_variation():
    """Check the nonlinear Hessian chain rule with background derivatives."""
    old, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
    mapping = sp.Matrix([alp, old[0, 1]/sp.sqrt(2), old[1, 0]/sp.sqrt(2)]).subs(order, 1)
    fields = sp.Matrix([alp, kaon, antikaon])
    fluctuation = sp.Matrix(sp.symbols('fluctuation_a fluctuation_K fluctuation_Kbar'))
    derivative_fluctuation = sp.Matrix(sp.symbols('d_fluctuation_a d_fluctuation_K d_fluctuation_Kbar'))
    background_derivative, small = sp.symbols('d_background small')
    kaon_mass_squared, alp_mass_squared = sp.symbols('m_K_squared m_a_squared')
    def lagrangian(coordinates, derivatives):
        a, k, b = coordinates
        da, dk, db = derivatives
        return (da**2/2-alp_mass_squared*a**2/2+dk*db-kaon_mass_squared*k*b
                +(b*dk-k*db)**2/(6*f**2)+kaon_mass_squared*k**2*b**2/(6*f**2))
    field_substitution = {alp: small*fluctuation[0], kaon: small*fluctuation[1],
                          antikaon: antikaon+small*fluctuation[2]}
    derivatives = sp.Matrix([small*derivative_fluctuation[0], small*derivative_fluctuation[1],
                             background_derivative+small*derivative_fluctuation[2]])
    mapped = mapping.subs(field_substitution)
    mapped_derivatives = mapping.jacobian(fields).subs(field_substitution)*derivatives
    direct = lagrangian(mapped, mapped_derivatives)
    linear_map = mapped.applyfunc(lambda entry: sp.diff(entry, small).subs(small, 0))
    second_map = mapped.applyfunc(lambda entry: sp.diff(entry, small, 2).subs(small, 0)/2)
    def total_derivative(expression):
        return (sp.diff(expression, antikaon)*background_derivative
                +sum(sp.diff(expression, fluctuation[index])*derivative_fluctuation[index]
                     for index in range(3)))
    linear_fields = sp.Matrix([0, 0, antikaon])+small*linear_map
    linear_derivatives = sp.Matrix([0, 0, background_derivative])+small*linear_map.applyfunc(total_derivative)
    linearized = lagrangian(linear_fields, linear_derivatives)
    difference = sp.diff(direct-linearized, small, 2).subs(small, 0)/2
    predicted = (background_derivative*total_derivative(second_map[1])
                 -kaon_mass_squared*antikaon*second_map[1])
    return sp.simplify(sp.expand(difference-predicted)), sp.factor(second_map[1])


class VectorVertices(unittest.TestCase):
    def test_source_free_nonet_alp_inverse_propagator(self):
        inverse = source_free_nonet_alp_inverse_propagator()
        momentum_squared, alp_mass_squared = sp.symbols('q_squared m_a_squared')
        strong_parameters = {symbol.name: symbol for symbol in strong_four_meson_vertex()[2].free_symbols}
        mass_dictionary = {previous.B_ZERO: strong_parameters['B_0'],
                           previous.MASS_UP: strong_parameters['m_u'],
                           previous.MASS_DOWN: strong_parameters['m_d'],
                           previous.MASS_STRANGE: strong_parameters['m_s']}
        neutral = momentum_squared*sp.eye(3)-previous.leading_mass_matrix((3, 8, 0)).subs(mass_dictionary)
        self.assertEqual((inverse[:3, :3]-neutral).applyfunc(sp.simplify), sp.zeros(3))
        self.assertEqual(sp.simplify(inverse[7, 8]-momentum_squared+strong_parameters['B_0']*(
            strong_parameters['m_d']+strong_parameters['m_s'])), 0)
        self.assertEqual(inverse[9, 9], momentum_squared-alp_mass_squared)

    def test_linear_source_nonet_alp_inverse_propagator(self):
        inverse = linear_source_nonet_alp_inverse_propagator()
        self.assertEqual(inverse, inverse.T)
        source_symbols = [symbol for symbol in inverse.free_symbols
                          if symbol.name.startswith('linear_spurion_') or symbol.name == 'c_A']
        self.assertEqual(inverse.subs({symbol: 0 for symbol in source_symbols}),
                         source_free_nonet_alp_inverse_propagator())
        axial_coupling = sp.Symbol('c_A')
        axial_symbols = {symbol.name: symbol for symbol in axial_alp_three_meson_vertex()[2].free_symbols}
        momentum_squared = sp.Symbol('q_squared')
        self.assertEqual(sp.simplify(sp.diff(inverse[8, 9], axial_coupling)
                         +sp.sqrt(2)*axial_symbols['f']*momentum_squared/axial_symbols['f_a']), 0)
        self.assertNotEqual(sp.diff(inverse[8, 9], sp.Symbol('linear_spurion_5')), 0)

    def test_combined_linear_source_background_hessian(self):
        field_block, mixed_block, derivative_block, fields, derivatives, background, gradient = (
            combined_linear_source_background_hessian())
        self.assertEqual(field_block, field_block.T)
        self.assertEqual(derivative_block, derivative_block.T)
        self.assertNotEqual(field_block.diff(background), sp.zeros(10))
        self.assertNotEqual(mixed_block.diff(gradient), sp.zeros(10))
        self.assertNotEqual(sp.diff(derivative_block[-1, -1], background, 2), 0)
        self.assertEqual(len(fields), 10)
        self.assertEqual(len(derivatives), 10)

    def test_constant_background_two_momentum_hessian(self):
        insertion, background, momentum_product = constant_background_two_momentum_hessian()
        self.assertEqual(insertion, insertion.T)
        self.assertNotEqual(insertion.diff(background), sp.zeros(10))
        self.assertNotEqual(insertion.diff(momentum_product), sp.zeros(10))

    def test_constant_background_selected_source_logdet(self):
        seagull, mixing_cubic, bubble, strong_mixing = constant_background_selected_source_logdet()
        axial, vector = sp.symbols('c_A c_V')
        self.assertNotEqual(seagull, 0)
        self.assertNotEqual(mixing_cubic, 0)
        self.assertNotEqual(bubble, 0)
        self.assertNotEqual(strong_mixing, 0)
        self.assertEqual(sp.simplify(sp.diff(seagull+mixing_cubic+bubble+strong_mixing,
                                             axial, vector)), 0)

    def test_constant_background_logdet_multiplicities(self):
        background, source = sp.symbols('background source')
        q = sp.Matrix([[1, 2], [3, 5]])
        vector = sp.Matrix([[2, 1], [1, 0]])
        strong = sp.Matrix([[1, 2], [0, 3]])
        cubic = sp.Matrix([[0, 1], [2, 1]])
        seagull = sp.Matrix([[1, 0], [1, 2]])
        quadratic_operator = (sp.eye(2)+source*q+background*source*vector
                              +background**2*strong+background**2*source*cubic
                              +background**2*source**2*seagull)
        logarithm = sp.series(sp.log(quadratic_operator.det()), source, 0, 3).removeO()
        source_coefficient = sp.expand(logarithm).coeff(source, 2)
        exact = sp.series(source_coefficient, background, 0, 3).removeO().coeff(background, 2)
        determinant_expansion = (sp.trace(seagull)-sp.trace(q*cubic)
                                 -sp.trace(vector*vector)/2+sp.trace(q*q*strong))
        self.assertEqual(sp.simplify(exact-determinant_expansion), 0)

    def test_constant_background_selected_source_uv_coefficient(self):
        coefficient = constant_background_selected_source_uv_coefficient()
        parameters = {symbol.name: symbol for symbol in coefficient.free_symbols}
        B0, down, strange = parameters['B_0'], parameters['m_d'], parameters['m_s']
        axial, vector = parameters['c_A'], parameters['c_V']
        f, fa = parameters['f'], parameters['f_a']
        mass_squared, spurion = parameters['m_a_squared'], parameters['linear_spurion_5']
        expected = 2/(3*fa**2)*(B0**2*axial**2*(down+strange)**2
                    -B0*axial**2*mass_squared*(down+strange)
                    +24*B0*axial*f*fa*spurion*(down+strange)
                    +108*f**2*fa**2*spurion**2
                    +6*B0**2*vector**2*(down**2+strange**2)
                    +3*B0*vector**2*mass_squared*(down+strange))
        self.assertEqual(sp.simplify(coefficient-expected), 0)

    def test_derivative_matching_candidates_offshell_projection(self):
        """Two fixed-basis left-current structures have independent projections."""
        fields, derivatives, mesons, meson_derivative = meson_matrices()
        f, B0 = sp.symbols('f B_0', nonzero=True)
        source = sp.Matrix(3, 3, sp.symbols('left_source_0:9'))
        background = mesons.subs({field: 0 for field in fields if field != fields[8]})
        gradient = meson_derivative.subs({field: 0 for field in derivatives if field != derivatives[8]})
        mass = sp.diag(*sp.symbols('mass_u mass_d mass_s'))
        adjoint_unitary = sp.eye(3)-sp.I*background/f
        derivative_unitary = sp.I*gradient/f
        current = sp.trace(source*adjoint_unitary*derivative_unitary)
        leading = sp.simplify(sp.diff(current, derivatives[8]).subs(fields[8], 0))
        self.assertEqual(sp.simplify(leading-sp.I*sp.trace(source*mesons.diff(fields[8]))/f), 0)
        candidate = sp.expand(current**2*4*B0*sp.trace(mass))
        projected = candidate.coeff(derivatives[8], 2).subs(fields[8], 0)
        self.assertEqual(sp.simplify(projected+4*B0*sp.trace(mass)*sp.trace(source*mesons.diff(fields[8]))**2/f**2), 0)
        momentum_squared, mass_trace = sp.symbols('p_squared mass_trace')
        first = 4*B0*mass_trace*momentum_squared
        second = momentum_squared**2
        self.assertEqual(sp.Poly(first, mass_trace, momentum_squared).total_degree(), 2)
        self.assertEqual(sp.Poly(second, mass_trace, momentum_squared).total_degree(), 2)
        self.assertEqual(sp.Matrix([[4*B0, 0], [0, 1]]).rank(), 2)
        mass_up, mass_down, mass_strange = sp.symbols('mass_u mass_d mass_s')
        on_shell = {momentum_squared: B0*(mass_down+mass_strange),
                    mass_trace: mass_up+mass_down+mass_strange}
        first_on_shell = first.subs(on_shell)
        second_on_shell = second.subs(on_shell)
        self.assertNotEqual(sp.diff(first_on_shell, mass_up), 0)
        self.assertEqual(sp.diff(second_on_shell, mass_up), 0)
    def test_literature_projected_running(self):
        solution, beta_zero, beta_one = martincamalich_projected_running()
        self.assertEqual(solution[beta_zero], 1/(16*sp.pi**2))
        self.assertEqual(solution[beta_one], sp.Rational(5, 6)/(16*sp.pi**2))

    def test_conditional_matching_poles(self):
        solution, gamma_zero, gamma_one = conditional_matching_poles()
        self.assertEqual(solution[gamma_zero], 0)
        self.assertEqual(solution[gamma_one], -sp.Rational(1, 2))

    def test_singlet_vielbein_pure_antikaon_background(self):
        """The singlet vielbein vanishes for a pure antikaon background."""
        fields, derivatives, mesons, meson_derivative = meson_matrices()
        f = sp.Symbol('f', nonzero=True)
        background = mesons.subs({field: 0 for field in fields if field != fields[8]})
        background_derivative = meson_derivative.subs({field: 0 for field in derivatives if field != derivatives[8]})
        self.assertEqual(background**2, sp.zeros(3))
        unitary = sp.eye(3)+sp.I*background/(2*f)
        adjoint_unitary = sp.eye(3)-sp.I*background/(2*f)
        derivative_unitary = sp.I*background_derivative/(2*f)
        derivative_adjoint = -sp.I*background_derivative/(2*f)
        vielbein = sp.I*(adjoint_unitary*derivative_unitary-unitary*derivative_adjoint)
        self.assertEqual(sp.simplify(sp.trace(vielbein)), 0)
    def test_quadratic_spurion_trace_structures_independent(self):
        """Three nonderivative quadratic trace structures are independent."""
        samples = (sp.diag(1, 1, 1), sp.diag(1, sp.I, 0), sp.diag(1, 0, 0))
        values = []
        for matrix in samples:
            adjoint = matrix.conjugate().T
            values.append([sp.trace(matrix)*sp.trace(adjoint),
                           sp.trace(matrix)**2+sp.trace(adjoint)**2,
                           sp.trace(matrix**2+adjoint**2)])
        self.assertEqual(sp.Matrix(values).rank(), 3)

    def test_quadratic_spurion_trace_structures_kaon_projection(self):
        """The two same-chirality structures coincide in this projection."""
        fields, _, mesons, _ = meson_matrices()
        antikaon = fields[8]
        f = sp.Symbol('f', nonzero=True)
        spurion = sp.Matrix(3, 3, sp.symbols('spurion_entry_0:9', complex=True))
        adjoint = spurion.conjugate().T
        background = mesons.subs({field: 0 for field in fields if field != antikaon})
        unitary = sp.eye(3)+sp.I*background/f
        adjoint_unitary = sp.eye(3)-sp.I*background/f
        left, right = spurion*adjoint_unitary, adjoint*unitary
        trace_squared = sp.trace(left)**2+sp.trace(right)**2
        squared_trace = sp.trace(left**2+right**2)
        difference = sp.expand(trace_squared-squared_trace).coeff(antikaon, 2)
        self.assertEqual(sp.simplify(difference), 0)
        self.assertNotEqual(sp.expand(trace_squared).coeff(antikaon, 2), 0)
        mixed = sp.trace(left)*sp.trace(right)
        first = sp.zeros(3)
        first[1, 2] = 1
        second = first+first.T
        sample_rows = []
        for value in (first, second):
            substitution = {spurion[row, column]: value[row, column] for row in range(3) for column in range(3)}
            sample_rows.append([sp.expand(expression.subs(substitution)).coeff(antikaon, 2)
                                for expression in (mixed, trace_squared)])
        self.assertEqual(sp.Matrix(sample_rows).rank(), 2)

    def test_matching_scalar_pseudoscalar_trace_projection(self):
        """Project quadratic scalar/pseudoscalar matching structures."""
        antikaon, f = sp.symbols('antikaon f', nonzero=True)
        scalar, scalar_conjugate, pseudoscalar, pseudoscalar_conjugate = sp.symbols(
            'scalar scalar_conjugate pseudoscalar pseudoscalar_conjugate')
        scalar_source = sp.Matrix([[0, scalar], [scalar_conjugate, 0]])
        pseudoscalar_source = sp.Matrix([[0, pseudoscalar], [pseudoscalar_conjugate, 0]])
        source = scalar_source+sp.I*pseudoscalar_source
        source_adjoint = scalar_source-sp.I*pseudoscalar_source
        background = sp.sqrt(2)*sp.Matrix([[0, 0], [antikaon, 0]])
        unitary = sp.eye(2)+sp.I*background/f
        left, right = source*(sp.eye(2)-sp.I*background/f), source_adjoint*unitary
        mixed = sp.expand(sp.trace(left)*sp.trace(right)).coeff(antikaon, 2)
        same = sp.expand(sp.trace(left**2+right**2)).coeff(antikaon, 2)
        self.assertEqual(sp.simplify(mixed-2*(scalar**2+pseudoscalar**2)/f**2), 0)
        self.assertEqual(sp.simplify(same+4*(scalar**2-pseudoscalar**2)/f**2), 0)

    def test_selected_axial_rotation_spurion_and_anomaly_background(self):
        fields, _, mesons, _ = meson_matrices()
        mass = sp.diag(*sp.symbols('mass_u mass_d mass_s'))
        generator = sp.zeros(3)
        generator[1, 2] = 1
        self.assertEqual(generator**2, sp.zeros(3))
        self.assertEqual(generator*mass*generator, sp.zeros(3))
        self.assertEqual(sp.diff(sp.trace(mesons), fields[8]), 0)
        self.assertEqual(sp.diff(sp.trace(mesons)**2, fields[8]), 0)

    def test_pure_axial_full_nonet_hessian_no_single_background(self):
        """Check every fluctuation pair in the retained quartic vertices."""
        fields, derivatives, strong = strong_four_meson_vertex()
        _, _, axial = axial_alp_three_meson_vertex()
        _, _, mesons, _ = meson_matrices()
        alp = sp.Symbol('alp_fluctuation')
        mass_spurion = sp.Matrix(3, 3, sp.symbols('linear_spurion_0:9'))
        mass_cubic = alp*sp.trace(mass_spurion*mesons**3)
        derivative_alp = next(symbol for symbol in axial.free_symbols if symbol.name == 'partial_a')
        fluctuations = (*fields, *derivatives, alp, derivative_alp)
        background, background_derivative = fields[8], derivatives[8]
        vacuum = {value: 0 for value in fluctuations if value not in (background, background_derivative)}
        retained = {fields[7], derivatives[7], alp, derivative_alp}
        for expression in (strong, axial, mass_cubic):
            for position, first in enumerate(fluctuations):
                for second in fluctuations[position:]:
                    projected = sp.diff(expression, first, second).subs(vacuum).expand()
                    self.assertEqual(projected.coeff(background, 1).coeff(background_derivative, 0), 0)
                    self.assertEqual(projected.coeff(background, 0).coeff(background_derivative, 1), 0)
                    if first not in retained or second not in retained:
                        for background_power, gradient_power in ((2, 0), (1, 1), (0, 2)):
                            self.assertEqual(projected.coeff(background, background_power).coeff(background_derivative, gradient_power), 0)

    def test_rotated_axial_background_uv_on_shell(self):
        coefficients, mixed, background, gradient = rotated_axial_background_uv_diagnostic()
        symbols = {symbol.name: symbol for expression in coefficients for symbol in expression.free_symbols}
        kaon_mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
        self.assertNotEqual(coefficients[0], 0)
        self.assertNotEqual(coefficients[1], 0)
        self.assertEqual(sp.simplify(coefficients[0]+kaon_mass_squared*coefficients[1]), 0)
        self.assertTrue(all(entry.subs(background, 0) == 0 and entry.subs(gradient, 0) == 0 for entry in mixed))
        rotated, _, _, _ = rotated_axial_constant_background_quadratic_matrix()
        loop_component = sp.Symbol('loop_component', real=True)
        mixed_integrand = sp.factor(loop_component*sp.trace(rotated.subs(background, 0).inv()*mixed))
        self.assertNotEqual(mixed_integrand, 0)
        self.assertEqual(sp.simplify(mixed_integrand.subs(loop_component, -loop_component)+mixed_integrand), 0)

    def test_rotated_axial_constant_background_full_hessian(self):
        matrix, background, source, momentum_squared = rotated_axial_constant_background_quadratic_matrix()
        determinant = sp.expand(matrix.det())
        coefficient = determinant.coeff(background, 2).coeff(source, 2)
        free = determinant.subs({background: 0, source: 0})
        values = {symbol.name: symbol for symbol in coefficient.free_symbols | free.free_symbols}
        kaon_mass_squared = values['B_0']*(values['m_d']+values['m_s'])
        expected = 2*kaon_mass_squared/(3*values['f_a']**2*(values['m_a']**2-momentum_squared))
        self.assertEqual(sp.simplify(coefficient/free-expected), 0)

    def test_rotated_axial_mass_mixed_graph_vertices(self):
        mixing, cubic, f, fa, B0, mass_down, mass_strange, rotation = rotated_axial_mass_mixed_graph_vertices()
        self.assertEqual(sp.simplify(mixing-sp.sqrt(2)*f*B0*(mass_down+mass_strange)*rotation/fa), 0)
        self.assertEqual(sp.simplify(cubic+mixing/(3*f**2)), 0)

    def test_rotated_axial_mass_graph_propagator_reduction(self):
        mixing, cubic, f, fa, B0, mass_down, mass_strange, rotation = rotated_axial_mass_mixed_graph_vertices()
        momentum_squared, alp_mass_squared = sp.symbols('q_squared m_a_squared')
        derivative_alp, derivative_kaon, derivative_antikaon = sp.symbols('da dK dKbar')
        meson_derivative = sp.sqrt(2)*sp.Matrix([[0, derivative_kaon], [derivative_antikaon, 0]])
        generator = sp.Matrix([[0, rotation], [0, 0]])
        covariant = sp.I*meson_derivative/f-2*sp.I*derivative_alp*generator/fa
        adjoint = -sp.I*meson_derivative/f+2*sp.I*derivative_alp*generator/fa
        kinetic = sp.expand(f**2*sp.trace(covariant*adjoint)/4)
        self.assertEqual(sp.simplify(kinetic.coeff(derivative_alp).coeff(derivative_antikaon)
                                     +sp.sqrt(2)*rotation*f/fa), 0)
        kaon_mass_squared = B0*(mass_down+mass_strange)
        mixed_insertion = mixing*(kaon_mass_squared-momentum_squared)/kaon_mass_squared
        integrand = cubic*mixed_insertion/((momentum_squared-kaon_mass_squared)*(momentum_squared-alp_mass_squared))
        expected = 2*rotation**2*kaon_mass_squared/(3*fa**2*(momentum_squared-alp_mass_squared))
        self.assertEqual(sp.simplify(integrand-expected), 0)

    def test_rotated_axial_mass_and_derivative_mixed_graph_constant_background(self):
        mixing, cubic_mass, f, fa, B0, mass_down, mass_strange, rotation = rotated_axial_mass_mixed_graph_vertices()
        fields, derivatives, derivative_vertex = axial_alp_three_meson_vertex()
        derivative_alp = next(symbol for symbol in derivative_vertex.free_symbols if symbol.name == 'partial_a')
        dictionary = {symbol: f if symbol.name == 'f' else fa
                      for symbol in derivative_vertex.free_symbols if symbol.name in ('f', 'f_a')}
        cubic_derivative = sp.expand(derivative_vertex).coeff(fields[8], 2).coeff(derivatives[7]).coeff(derivative_alp).subs(dictionary)*rotation
        momentum_squared, alp_mass_squared = sp.symbols('q_squared m_a_squared')
        kaon_mass_squared = B0*(mass_down+mass_strange)
        mixed_insertion = mixing*(kaon_mass_squared-momentum_squared)/kaon_mass_squared
        integrand = (cubic_mass+cubic_derivative*momentum_squared)*mixed_insertion/((momentum_squared-kaon_mass_squared)*(momentum_squared-alp_mass_squared))
        expected = 2*rotation**2*(kaon_mass_squared+2*momentum_squared)/(3*fa**2*(momentum_squared-alp_mass_squared))
        self.assertEqual(sp.simplify(integrand-expected), 0)
        decomposition = 4*rotation**2/(3*fa**2)+2*rotation**2*(kaon_mass_squared+2*alp_mass_squared)/(3*fa**2*(momentum_squared-alp_mass_squared))
        self.assertEqual(sp.simplify(integrand-decomposition), 0)

    def test_axial_cubic_external_background_derivative_cancels(self):
        fields, derivatives, vertex = axial_alp_three_meson_vertex()
        differentiated_background = sp.expand(vertex).coeff(fields[8]).coeff(derivatives[8]).coeff(fields[7])
        first_momentum, second_momentum = sp.symbols('p_first p_second')
        symmetrized = differentiated_background*(first_momentum+second_momentum)
        self.assertNotEqual(differentiated_background, 0)
        self.assertEqual(sp.simplify(symmetrized.subs(second_momentum, -first_momentum)), 0)

    def test_mass_spurion_cubic_double_antikaon_general_nonet(self):
        """Project the full-nonet mass spurion cubic with two kaon backgrounds."""
        fields, _, mesons, _ = meson_matrices()
        background = fields[8]
        mass_spurion = sp.Matrix(3, 3, sp.symbols('spurion_entry_0:9'))
        background_generator = mesons.diff(background)
        fluctuation = mesons.subs(background, 0)
        coefficient = sp.expand(sp.trace(mass_spurion*mesons**3)).coeff(background, 2)
        expected = sp.trace(mass_spurion*background_generator*fluctuation*background_generator)
        self.assertEqual(sp.simplify(coefficient-expected), 0)
        self.assertNotEqual(coefficient, 0)
        for field in fields:
            if field not in (background, fields[7]):
                self.assertEqual(sp.diff(coefficient, field), 0)

    def test_mass_spurion_quartic_kaon_fluctuation(self):
        """Keep a²-dependent mass-spurion vertices with kaon fluctuations."""
        fields, _, mesons, _ = meson_matrices()
        antikaon_background, kaon_fluctuation = fields[8], fields[7]
        mass_spurion = sp.Matrix(3, 3, sp.symbols('spurion_entry_0:9'))
        retained = mesons.subs({field: 0 for field in fields if field not in (antikaon_background, kaon_fluctuation)})
        coefficient = sp.expand(sp.trace(mass_spurion*retained**4)).coeff(antikaon_background, 2).coeff(kaon_fluctuation, 2)
        kaon_generator = sp.diff(retained, kaon_fluctuation)
        antikaon_generator = sp.diff(retained, antikaon_background)
        expected = sp.trace(mass_spurion*(kaon_generator*antikaon_generator*kaon_generator*antikaon_generator
                                          +antikaon_generator*kaon_generator*antikaon_generator*kaon_generator))
        self.assertEqual(sp.simplify(coefficient-expected), 0)
        self.assertNotEqual(coefficient, 0)

    def test_mass_spurion_quartic_mixed_nonet_fluctuations(self):
        """Retain mixed kaon and neutral fluctuations in the full spurion vertex."""
        fields, _, mesons, _ = meson_matrices()
        antikaon, kaon, pion = fields[8], fields[7], fields[0]
        mass_spurion = sp.Matrix(3, 3, sp.symbols('spurion_entry_0:9'))
        retained = mesons.subs({field: 0 for field in fields
                                if field not in (antikaon, kaon, pion)})
        coefficient = sp.expand(sp.trace(mass_spurion*retained**4)).coeff(
            antikaon, 2).coeff(kaon).coeff(pion)
        kaon_generator = sp.diff(retained, kaon)
        pion_generator = sp.diff(retained, pion)
        antikaon_generator = sp.diff(retained, antikaon)
        expected = 0
        for pion_position in range(4):
            for kaon_position in range(4):
                if pion_position == kaon_position:
                    continue
                generators = [antikaon_generator]*4
                generators[pion_position] = pion_generator
                generators[kaon_position] = kaon_generator
                expected += sp.trace(mass_spurion*sp.MatMul(*generators))
        self.assertEqual(sp.simplify(coefficient-expected), 0)
        self.assertNotEqual(coefficient, 0)
        self.assertEqual(sp.simplify(coefficient+4*sp.trace(
            mass_spurion*antikaon_generator)), 0)
        diagonal_spurion = sp.diag(*mass_spurion.diagonal())
        diagonal_values = {mass_spurion[row, column]: diagonal_spurion[row, column]
                           for row in range(3) for column in range(3)}
        self.assertEqual(sp.simplify(coefficient.subs(diagonal_values)), 0)

    def test_maurer_cartan_finite_rotation_volume(self):
        """Finite right rotation acts by a unit-determinant adjoint map."""
        diagonal_one, diagonal_two, diagonal_three, upper_one, upper_two, upper_three = sp.symbols(
            'diagonal_one diagonal_two diagonal_three upper_one upper_two upper_three', nonzero=True)
        right_rotation = sp.Matrix([[diagonal_one, upper_one, upper_two],
                                    [0, diagonal_two, upper_three],
                                    [0, 0, diagonal_three]])
        adjoint_map = sp.kronecker_product(right_rotation.T, right_rotation.inv())
        self.assertEqual(sp.simplify(adjoint_map.det()), 1)

    def test_maurer_cartan_exponential_differential(self):
        """Opposite flavour directions give the real Haar factor."""
        difference = sp.Symbol('eigenvalue_difference', real=True, nonzero=True)
        parameter = sp.Symbol('parameter', real=True)
        forward = sp.integrate(sp.exp(-sp.I*parameter*difference), (parameter, 0, 1))
        backward = sp.integrate(sp.exp(sp.I*parameter*difference), (parameter, 0, 1))
        product = sp.simplify(sp.expand_complex(forward*backward))
        self.assertEqual(sp.trigsimp(product-4*sp.sin(difference/2)**2/difference**2), 0)

    def test_nonet_axial_haar_density_to_quadratic_order(self):
        """Exponential-coordinate Haar density cancels axial-map divergence."""
        entries = sp.symbols('meson_coordinate_0:9')
        rotation_entries = sp.symbols('axial_generator_0:9')
        meson = sp.Matrix(3, 3, entries)
        generator = sp.Matrix(3, 3, rotation_entries)
        f, rotation = sp.symbols('f axial_rotation', nonzero=True)
        commutator = meson*generator-generator*meson
        double_commutator = meson*commutator-commutator*meson
        field_shift = 2*f*rotation*generator-rotation*double_commutator/(6*f)
        divergence = sum(sp.diff(field_shift[row, col], entries[3*row+col])
                         for row in range(3) for col in range(3))
        log_density = -(6*sp.trace(meson**2)-2*sp.trace(meson)**2)/(24*f**2)
        density_shift = sum(sp.diff(log_density, entries[3*row+col])*field_shift[row, col]
                            for row in range(3) for col in range(3))
        scale = sp.Symbol('meson_order')
        substitution = {entry: scale*entry for entry in entries}
        residual = sp.series((divergence+density_shift).subs(substitution), scale, 0, 2).removeO()
        self.assertEqual(sp.expand(residual), 0)

    def test_axial_exponential_coordinate_shift(self):
        """Verify the axial field shift by expanding the exponential map."""
        entries = sp.symbols('field_entry_0:4')
        rotation_entries = sp.symbols('rotation_entry_0:4')
        meson = sp.Matrix(2, 2, entries)
        generator = sp.Matrix(2, 2, rotation_entries)
        scale, rotation = sp.symbols('field_order axial_rotation')
        commutator = meson*generator-generator*meson
        shift = 2*generator-scale**2*(meson*commutator-commutator*meson)/6
        coordinate = scale*meson+rotation*shift
        exponential = sp.eye(2)+sp.I*coordinate-coordinate**2/2-sp.I*coordinate**3/6
        direct = (sp.eye(2)+sp.I*rotation*generator)*(sp.eye(2)+sp.I*scale*meson-scale**2*meson**2/2)*(sp.eye(2)+sp.I*rotation*generator)
        difference = (exponential-direct).applyfunc(lambda value: sp.expand(value).coeff(rotation, 1).series(scale, 0, 3).removeO().expand())
        self.assertEqual(difference, sp.zeros(2))

    def test_nonet_haar_measure_quadratic_commutator(self):
        """Trace of the adjoint squared controlling the local Haar density."""
        entries = sp.symbols('meson_matrix_0:9')
        meson_matrix = sp.Matrix(3, 3, entries)
        generators = []
        for row in range(3):
            for column in range(3):
                generator = sp.zeros(3)
                generator[row, column] = 1
                generators.append(generator)
        commutator = sp.zeros(9)
        for column, generator in enumerate(generators):
            difference = meson_matrix*generator-generator*meson_matrix
            for row in range(9):
                commutator[row, column] = difference[row//3, row%3]
        self.assertEqual(sp.trace(commutator), 0)
        self.assertEqual(sp.expand(sp.trace(commutator**2)
                         -6*sp.trace(meson_matrix**2)+2*sp.trace(meson_matrix)**2), 0)
        eigenvalue = sp.Symbol('commutator_eigenvalue')
        measure_logarithm = sp.log(sp.sin(eigenvalue/2)/(eigenvalue/2))
        self.assertEqual(sp.series(measure_logarithm, eigenvalue, 0, 4).removeO(),
                         -eigenvalue**2/24)

    def test_exact_singlet_axial_coordinate_measure(self):
        """The singlet translation has unit Jacobian for all nonet coordinates."""
        alp, rotation = sp.symbols('alp singlet_rotation')
        meson_coordinates = sp.symbols('meson0:9')
        coordinates = sp.Matrix([alp, *meson_coordinates])
        transformed = sp.Matrix([alp, meson_coordinates[0]+rotation*alp, *meson_coordinates[1:]])
        self.assertEqual(transformed.jacobian(coordinates).det(), 1)

    def test_axial_rotation_truncated_map_general_measure(self):
        """The selected truncated coordinate map is not generally volume preserving."""
        old, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
        mapping = sp.Matrix([alp, old[0, 1]/sp.sqrt(2), old[1, 0]/sp.sqrt(2)]).subs(order, 1)
        determinant = sp.factor(mapping.jacobian([alp, kaon, antikaon]).det())
        self.assertNotEqual(sp.simplify(determinant-1), 0)
        self.assertEqual(sp.simplify(determinant.subs({alp: 0, kaon: 0})), 1)

    def test_axial_rotation_discrete_varying_jacobian(self):
        """Finite-site differential operator retains the varying field map."""
        old, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
        mapping = sp.Matrix([alp, old[0, 1]/sp.sqrt(2), old[1, 0]/sp.sqrt(2)]).subs(order, 1)
        jacobian = mapping.jacobian([alp, kaon, antikaon]).subs({alp: 0, kaon: 0})
        background_first, background_second = sp.symbols('background_first background_second')
        transformation = sp.diag(jacobian.subs(antikaon, background_first), jacobian.subs(antikaon, background_second))
        derivative = sp.kronecker_product(sp.Matrix([[-1, 1], [-1, 1]]), sp.eye(3))
        self.assertNotEqual(derivative*transformation-transformation*derivative, sp.zeros(6))
        self.assertEqual(sp.simplify(transformation.det()), 1)
        hessian = derivative.T*derivative+sp.eye(6)
        transformed = transformation.T*hessian*transformation
        self.assertEqual(sp.simplify(transformed.det()-hessian.det()), 0)

    def test_axial_rotation_background_second_variation(self):
        residual, second_map = axial_rotation_background_second_variation()
        self.assertEqual(residual, 0)
        self.assertNotEqual(second_map, 0)

    def test_axial_rotation_background_gradient_product_rule(self):
        residual, gradient_jacobian = axial_rotation_background_gradient()
        self.assertEqual(residual, sp.zeros(3, 1))
        self.assertNotEqual(gradient_jacobian, sp.zeros(3))

    def test_on_shell_pure_antikaon_background_eom(self):
        self.assertEqual(source_free_kaon_background_eom(), (0, 0))

    def test_axial_rotation_stationary_background_hessian_determinant(self):
        old, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
        mapping = sp.Matrix([alp, old[0, 1]/sp.sqrt(2), old[1, 0]/sp.sqrt(2)]).subs(order, 1)
        jacobian = mapping.jacobian([alp, kaon, antikaon]).subs({alp: 0, kaon: 0})
        entries = sp.symbols('h_00 h_01 h_02 h_11 h_12 h_22')
        hessian = sp.Matrix([[entries[0], entries[1], entries[2]],
                             [entries[1], entries[3], entries[4]],
                             [entries[2], entries[4], entries[5]]])
        self.assertEqual(sp.simplify(jacobian.det()), 1)
        self.assertEqual(sp.simplify((jacobian.T*hessian*jacobian).det()-hessian.det()), 0)

    def test_axial_rotation_interacting_constant_hessian(self):
        hessian, antikaon, source, momentum_squared, kaon_mass_squared, alp_mass_squared, fa = axial_rotation_interacting_constant_hessian()
        determinant = sp.expand(hessian.det()).coeff(source, 2).coeff(antikaon, 2)
        expected = 2*kaon_mass_squared*(momentum_squared-kaon_mass_squared)**2/(3*fa**2)
        self.assertEqual(sp.simplify(determinant-expected), 0)
        # This is an off-shell constant background; it does not prove the
        # cancellation for an on-shell external kaon with nonzero momentum.
        self.assertNotEqual(sp.simplify(determinant), 0)

    def test_axial_rotation_interacting_kinetic_background(self):
        quartic, alp, antikaon, derivative_alp, derivative_antikaon, fa, source = axial_rotation_interacting_kinetic_background()
        quadratic, *_ = axial_rotation_kinetic_background()
        expected = (antikaon*derivative_alp-alp*derivative_antikaon)**2/(3*fa**2)
        self.assertEqual(sp.simplify(quartic-expected), 0)
        self.assertEqual(sp.simplify(quadratic+quartic-antikaon**2*derivative_alp**2/fa**2), 0)
        seagull, background, axial, vector = quadratic_alp_kaon_derivative_vertices()
        seagull_derivative = next(symbol for symbol in seagull.free_symbols if symbol.name == 'partial_a')
        seagull_decay = next(symbol for symbol in seagull.free_symbols if symbol.name == 'f_a')
        matched = seagull.subs({background: antikaon, axial: 1, vector: 0,
                                seagull_derivative: derivative_alp, seagull_decay: fa})
        self.assertEqual(sp.simplify(quadratic+quartic-matched), 0)

    def test_axial_rotation_interacting_mass_background(self):
        quadratic, quartic, kaon_mass_squared, fa = axial_rotation_interacting_mass_background()
        self.assertEqual(sp.simplify(quadratic+kaon_mass_squared/(3*fa**2)), 0)
        self.assertEqual(sp.simplify(quartic-kaon_mass_squared/(3*fa**2)), 0)
        self.assertEqual(sp.simplify(quadratic+quartic), 0)

    def test_axial_rotation_kinetic_background(self):
        kinetic, alp, antikaon, derivative_alp, derivative_antikaon, fa = axial_rotation_kinetic_background()
        expected = (2*antikaon**2*derivative_alp**2
                    +2*antikaon*alp*derivative_alp*derivative_antikaon
                    -alp**2*derivative_antikaon**2)/(3*fa**2)
        self.assertEqual(sp.simplify(kinetic-expected), 0)

    def test_axial_rotation_mass_hessian_chain_rule(self):
        exact, ordinary, antikaon, fa, source, mass_squared = axial_rotation_mass_hessian_chain_rule()
        expected = -2*mass_squared*antikaon**2*source**2/(3*fa**2)
        self.assertEqual(sp.simplify(exact-expected), 0)
        self.assertEqual(sp.simplify(ordinary-2*expected), 0)
        self.assertEqual(sp.simplify(exact-ordinary+expected), 0)

    def test_axial_rotation_nonlin_antikaon_map(self):
        old, alp, kaon, antikaon, f, fa, source, order = axial_rotation_kaon_field_map()
        old_antikaon = sp.expand(old[1, 0]/sp.sqrt(2))
        self.assertEqual(sp.simplify(old_antikaon.coeff(order, 1)-antikaon), 0)
        self.assertEqual(sp.simplify(old_antikaon.coeff(order, 3)
                                     +sp.sqrt(2)*alp*antikaon**2*source/(3*f*fa)), 0)
        old_kaon = sp.expand(old[0, 1]/sp.sqrt(2))
        self.assertEqual(sp.simplify(old_kaon.coeff(order, 1)
                                     -(kaon-sp.sqrt(2)*f*alp*source/fa)), 0)
        mixed_derivative = sp.diff(old_antikaon.coeff(order, 3), alp, antikaon)
        self.assertEqual(sp.simplify(mixed_derivative
                                     +2*sp.sqrt(2)*antikaon*source/(3*f*fa)), 0)

    def test_vector_rotation_decay_vertex_is_eom(self):
        weights, mass_weights, neutral, kaon_mass_squared = vector_rotation_eom_decay_vertex()
        difference = (neutral-kaon_mass_squared*sp.eye(3))*weights
        self.assertEqual((mass_weights-difference).applyfunc(sp.simplify), sp.zeros(3, 1))
        self.assertNotEqual(mass_weights[2], 0)
        self.assertEqual(weights[2], 0)

    def test_vector_rotation_offshell_neutral_propagator_cancellation(self):
        weights, mass_weights, neutral, kaon_mass_squared = vector_rotation_eom_decay_vertex()
        momentum_squared = sp.Symbol('q_squared', real=True)
        inverse_propagator = momentum_squared*sp.eye(3)-neutral
        # With the external kaon on shell, the induced cubic vertex is the
        # neutral inverse propagator applied to the derivative weights.
        induced = (momentum_squared-kaon_mass_squared)*weights-mass_weights
        self.assertEqual((induced-inverse_propagator*weights).applyfunc(sp.simplify), sp.zeros(3, 1))
        contracted = inverse_propagator.inv()*induced
        self.assertEqual((contracted-weights).applyfunc(sp.simplify), sp.zeros(3, 1))

    def test_pure_vector_rotation_bubble_and_seagull_on_shell(self):
        weights, _, neutral, kaon_mass_squared = vector_rotation_eom_decay_vertex()
        loop_momentum_squared, external_momentum_squared = sp.symbols('l_squared s', real=True)
        # Odd loop momenta vanish after the ALP-line momentum shift.
        bubble = (weights.T*((loop_momentum_squared+external_momentum_squared)*sp.eye(3)
                             -neutral)*weights)[0]
        seagull_vertex, antikaon, axial, vector = quadratic_alp_kaon_derivative_vertices()
        derivative_alp = next(symbol for symbol in seagull_vertex.free_symbols if symbol.name == 'partial_a')
        decay = next(symbol for symbol in seagull_vertex.free_symbols if symbol.name == 'f_a')
        seagull = sp.diff(seagull_vertex, antikaon, 2).subs({axial: 0, vector: 1})
        seagull = seagull*decay**2*loop_momentum_squared/derivative_alp**2
        self.assertEqual(sp.simplify((bubble+seagull).subs(external_momentum_squared,
                                                          kaon_mass_squared)), 0)

    def test_vector_rotation_background_fluctuation_jacobian(self):
        transformation, antikaon, decay, source = vector_rotation_background_fluctuation_jacobian()
        difference = transformation-sp.eye(10)
        self.assertNotEqual(difference, sp.zeros(10))
        self.assertEqual(difference**2, sp.zeros(10))
        self.assertEqual(sp.simplify(transformation.det()), 1)
        self.assertEqual(transformation.inv(), sp.eye(10)-difference)
        self.assertEqual(sp.simplify(transformation[1, 0]-sp.I*antikaon*source/(sp.sqrt(2)*decay)), 0)
        self.assertEqual(sp.simplify(transformation[2, 0]+sp.I*sp.sqrt(6)*antikaon*source/(2*decay)), 0)

    def test_vector_rotation_kinetic_chain_rule(self):
        jacobian, equation, antikaon, derivative_antikaon, alp, derivative_alp, decay, source = vector_rotation_kinetic_chain_rule()
        expected = -antikaon**2*source**2*derivative_alp**2/decay**2
        self.assertNotEqual(sp.simplify(equation), 0)
        self.assertEqual(sp.simplify(jacobian+equation-expected), 0)
        vertex, background, axial, vector = quadratic_alp_kaon_derivative_vertices()
        original_alp_derivative = next(symbol for symbol in vertex.free_symbols if symbol.name == 'partial_a')
        original_decay = next(symbol for symbol in vertex.free_symbols if symbol.name == 'f_a')
        seagull = vertex.subs({background: antikaon, axial: 0, vector: source,
                               original_alp_derivative: derivative_alp, original_decay: decay})
        self.assertEqual(sp.simplify(seagull-expected), 0)

    def test_vector_rotation_mass_hessian_equation_piece(self):
        jacobian, equation, antikaon, decay, B0, source, mass = vector_rotation_mass_hessian_chain_rule()
        expected = 2*B0*antikaon**2*source**2*(mass[1, 1]+mass[2, 2])/decay**2
        self.assertEqual(sp.simplify(jacobian-expected), 0)
        self.assertEqual(sp.simplify(equation+expected), 0)
        self.assertEqual(sp.simplify(jacobian+equation), 0)

    def test_general_vector_rotation_meson_jacobian(self):
        self.assertEqual(vector_rotation_meson_jacobian(), (0, 0))

    def test_general_vector_rotated_mass_vertices(self):
        lagrangian, fields, alp, source, f, fa, B0, masses = vector_rotated_mass_vertices()
        antikaon = fields[8]
        second_alp = sp.expand(lagrangian).coeff(alp, 2).coeff(antikaon, 2)
        self.assertEqual(second_alp, 0)
        first_alp = sp.expand(lagrangian).coeff(alp).coeff(antikaon)
        self.assertNotEqual(first_alp, 0)
        expected_singlet = 2*sp.sqrt(3)*sp.I*B0*source[1, 2]*(masses[1, 1]-masses[2, 2])/(3*fa)
        self.assertEqual(sp.simplify(sp.diff(first_alp, fields[2])-expected_singlet), 0)
        mesons = meson_matrices()[2]
        expected = -sp.I*B0*sp.trace((source*masses-masses*source)*mesons**2)/(2*fa)
        self.assertEqual(sp.simplify(sp.expand(lagrangian).coeff(alp)-expected), 0)

    def test_singlet_rotation_general_hessian_contractions(self):
        self.assertEqual(singlet_rotated_hessian_contractions(), (0, 0))

    def test_singlet_rotation_full_nonet_derivative(self):
        self.assertEqual(singlet_rotated_full_covariant_derivative(), sp.ZeroMatrix(3, 3))

    def test_singlet_rotation_mass_vertex_tadpole_contraction(self):
        result, unrotated, transformed_propagator, shift = rotated_singlet_tadpole_contraction()
        self.assertEqual(sp.simplify(result-unrotated), 0)
        self.assertTrue(any(entry.has(shift) for entry in transformed_propagator))

    def test_singlet_rotated_mass_vertices(self):
        lagrangian, fields, alp, shift, f, fa, B0, mass_down, mass_strange, order = singlet_rotated_mass_vertices()
        kaon, antikaon, singlet = fields[7], fields[8], fields[2]
        four_field = sp.expand(lagrangian).coeff(order, 4).coeff(kaon).coeff(antikaon)
        self.assertEqual(sp.simplify(four_field.coeff(alp, 2)
                                     -2*B0*(mass_down+mass_strange)*shift**2/fa**2), 0)
        self.assertEqual(sp.simplify(four_field.coeff(alp).coeff(singlet)
                                     +2*sp.sqrt(sp.Rational(2, 3))*B0*(mass_down+mass_strange)*shift/(f*fa)), 0)
        self.assertEqual(sp.simplify(four_field.coeff(singlet, 2)
                                     -B0*(mass_down+mass_strange)/(3*f**2)), 0)

    def test_strangeness_counting_for_topological_mixing(self):
        phase = sp.Symbol('phase', nonzero=True)
        rotation = sp.diag(1, phase, 1)
        antikaon = sp.zeros(3)
        antikaon[2, 1] = 1
        changing_source = sp.zeros(3)
        changing_source[1, 2] = 1
        singlet_source = sp.eye(3)
        rotated_antikaon = rotation*antikaon*rotation.inv()
        rotated_source = rotation*changing_source*rotation.inv()
        rotated_singlet = rotation*singlet_source*rotation.inv()
        self.assertEqual(rotated_antikaon, antikaon/phase)
        self.assertEqual(rotated_source, phase*changing_source)
        self.assertEqual(rotated_singlet, singlet_source)
        # Two external antikaons require two flavour-changing insertions;
        # the singlet ALP source carries no compensating charge.
        self.assertNotEqual(sp.simplify(phase**(-2)-1), 0)
        self.assertNotEqual(sp.simplify(phase**(-2)*phase-1), 0)
        self.assertEqual(sp.simplify(phase**(-2)*phase**2-1), 0)

    def test_topological_singlet_mixing_and_axial_shift(self):
        lagrangian, shift, alp, f, fa, m0, gluon = topological_singlet_rotation()
        eta_singlet = meson_matrices()[0][2]
        self.assertEqual(shift, 0)
        self.assertEqual(sp.simplify(sp.diff(lagrangian, alp, eta_singlet)
                                     +sp.sqrt(6)*f*m0**2*gluon/(3*fa)), 0)
        fields = meson_matrices()[0]
        self.assertEqual(sp.diff(lagrangian, alp, fields[8], fields[8]), 0)
        self.assertEqual(sp.diff(lagrangian, alp, eta_singlet, fields[8], fields[8]), 0)

    def test_fourier_vector_vertices_from_lagrangian(self):
        vertex, reversed_vertex, antikaon_momentum, pion_momentum, decay = neutral_vector_fourier_vertices()
        expected = sp.sqrt(2)*(antikaon_momentum**2-pion_momentum**2)/(2*decay)
        self.assertEqual(sp.simplify(vertex-expected), 0)
        self.assertEqual(sp.simplify(reversed_vertex-vertex), 0)
        # Two i propagators and the Wick-rotated scalar integral i B,
        # divided by i for the self-energy insertion, give -V² B.
        self.assertEqual(sp.simplify(vertex*reversed_vertex*sp.I**3/sp.I+vertex**2), 0)

    def test_finite_vector_bubble_prefactor_matches_projected_decay(self):
        contribution, projected = finite_neutral_vector_bubbles()
        scalar_integral = next(iter(contribution.atoms(sp.Integral)))
        numerator = sp.simplify(contribution/scalar_integral)
        amplitude = neutral_vector_decay_amplitude()
        kaon_mass_squared = sp.Symbol('m_K_squared', positive=True)
        amplitude_kaon_mass = next(symbol for symbol in amplitude.free_symbols
                                   if symbol.name == 'm_K_squared')
        neutral_mass_squared = next(symbol for symbol in contribution.free_symbols
                                    if symbol.name == 'm_P_squared')
        amplitude_neutral_mass = next(symbol for symbol in amplitude.free_symbols
                                      if symbol.name == 'm_P_squared')
        amplitude = amplitude.subs({amplitude_kaon_mass: kaon_mass_squared,
                                    amplitude_neutral_mass: neutral_mass_squared})
        self.assertEqual(sp.simplify(numerator+amplitude**2/(16*sp.pi**2)), 0)
        singlet_weight = sp.Symbol('O_0P', real=True)
        self.assertFalse(projected.has(singlet_weight))

    def test_complex_vector_channel_optical_theorem_and_cp_projection(self):
        fields, derivatives, mesons, meson_derivative = meson_matrices()
        coupling_real, coupling_imag = sp.symbols('coupling_real coupling_imag', real=True)
        coupling = coupling_real+sp.I*coupling_imag
        decay, momentum_factor = sp.symbols('f_a momentum_factor', real=True, nonzero=True)
        pion_weight, octet_weight, singlet_weight = sp.symbols('O_3P O_8P O_0P', real=True)
        source = sp.Matrix([[0, 0, 0], [0, 0, coupling], [0, sp.conjugate(coupling), 0]])
        vertex = sp.expand(sp.I*sp.trace(mesons*source*meson_derivative
                                        -mesons*meson_derivative*source)/(2*decay))
        weights = (pion_weight, octet_weight, singlet_weight)
        coefficient_kaon = sum(weight*vertex.coeff(derivatives[7]).coeff(field)
                               for weight, field in zip(weights, fields[:3]))
        coefficient_antikaon = sum(weight*vertex.coeff(derivatives[8]).coeff(field)
                                   for weight, field in zip(weights, fields[:3]))
        amplitude_kaon = sp.simplify(sp.I*momentum_factor*coefficient_kaon)
        amplitude_antikaon = sp.simplify(sp.I*momentum_factor*coefficient_antikaon)
        self.assertEqual(sp.simplify(amplitude_antikaon+sp.conjugate(amplitude_kaon)), 0)
        phase_space = sp.Symbol('phase_space', real=True, nonnegative=True)
        amplitude_short = (amplitude_kaon+amplitude_antikaon)/sp.sqrt(2)
        amplitude_long = (amplitude_kaon-amplitude_antikaon)/sp.sqrt(2)
        width_difference = sp.expand((amplitude_long*sp.conjugate(amplitude_long)
                                      -amplitude_short*sp.conjugate(amplitude_short))*phase_space)
        gamma_12 = sp.conjugate(amplitude_kaon)*amplitude_antikaon*phase_space
        self.assertEqual(sp.simplify(gamma_12+amplitude_antikaon**2*phase_space), 0)
        self.assertEqual(sp.simplify(width_difference+2*sp.re(gamma_12)), 0)
        self.assertEqual(sp.simplify(gamma_12.subs(coupling_imag, 0)
                                    +amplitude_kaon.subs(coupling_imag, 0)**2*phase_space), 0)
        mass = sp.Symbol('m_K', positive=True)
        cut = scalar_bubble_cut()
        parent_squared, meson_squared, alp_squared = sp.symbols('s m_P_squared m_a_squared', real=True)
        parent_mass, meson_mass, alp_mass = sp.symbols('m_K m_P m_a', positive=True)
        cut = cut.subs({parent_squared: parent_mass**2, meson_squared: meson_mass**2,
                        alp_squared: alp_mass**2})/parent_mass
        phase, _ = two_body_phase_space()
        self.assertEqual(sp.simplify(cut-phase), 0)
        self.assertEqual(sp.simplify(gamma_12.subs(phase_space, phase)
                                    +amplitude_antikaon**2*cut), 0)
        bubble_real, bubble_imag = sp.symbols('bubble_real bubble_imag', real=True)
        bubble = bubble_real+sp.I*bubble_imag
        # Two Feynman vertices, two propagator factors i, and the scalar
        # integral i times the declared bubble determine i Sigma.
        diagram_12 = amplitude_antikaon**2*sp.I**2*sp.I*bubble
        diagram_21 = sp.conjugate(amplitude_antikaon)**2*sp.I**2*sp.I*bubble
        self_energy_12 = sp.simplify(diagram_12/sp.I)
        self_energy_21 = sp.simplify(diagram_21/sp.I)
        gamma_loop = sp.simplify(sp.I*(sp.conjugate(self_energy_21)-self_energy_12)/(2*parent_mass))
        self.assertEqual(sp.simplify(gamma_loop.subs(bubble_imag, parent_mass*cut)
                                    -gamma_12.subs(phase_space, phase)), 0)

    def test_vector_bubble_feynman_i_factors_and_width_difference(self):
        coupling, neutral_weight, momentum_factor = sp.symbols('coupling neutral_weight momentum_factor', real=True)
        f_a, mass = sp.symbols('f_a m_K', positive=True)
        bubble_real, bubble_imag = sp.symbols('bubble_real bubble_imag', real=True)
        vertex = sp.I*(sp.I*coupling*neutral_weight*momentum_factor/f_a)
        # The scalar integral without numerator or propagator i factors is
        # i times the scalar bubble in the declared Feynman convention.
        diagram = vertex**2*sp.I**2*sp.I*(bubble_real+sp.I*bubble_imag)
        self_energy = sp.simplify(diagram/sp.I)
        expected = -(coupling*neutral_weight*momentum_factor/f_a)**2*(bubble_real+sp.I*bubble_imag)
        self.assertEqual(sp.simplify(self_energy-expected), 0)
        gamma_12 = sp.im(self_energy)/mass
        channel_width = (coupling*neutral_weight*momentum_factor/f_a)**2*bubble_imag/mass
        self.assertEqual(sp.simplify(-2*gamma_12-2*channel_width), 0)

    def test_self_energy_to_absorptive_mixing_normalization(self):
        mass = sp.Symbol('m_K', positive=True)
        coupling = sp.Symbol('coupling', complex=True)
        dispersive, absorptive, order = sp.symbols('dispersive absorptive order', real=True)
        self_energy_12 = coupling**2*(dispersive+sp.I*absorptive)
        self_energy_21 = sp.conjugate(coupling)**2*(dispersive+sp.I*absorptive)
        energy = sp.sqrt(mass**2-order*self_energy_12)
        self.assertEqual(sp.simplify(sp.diff(energy, order).subs(order, 0)
                                     +self_energy_12/(2*mass)), 0)
        hamiltonian_12 = -self_energy_12/(2*mass)
        hamiltonian_21 = -self_energy_21/(2*mass)
        gamma_12 = sp.I*(hamiltonian_12-sp.conjugate(hamiltonian_21))
        self.assertEqual(sp.simplify(gamma_12-coupling**2*absorptive/mass), 0)

    def test_vector_bubble_seagull_determinant_relative_sign(self):
        background, coupling, weight, f_a = sp.symbols('background coupling weight f_a')
        s, neutral_mass_squared, q_squared, alp_denominator, neutral_denominator = sp.symbols(
            's m_P_squared q_squared D_a D_P')
        fields, derivatives, decay, derivative_alp, vertex = vector_cubic_vertices()
        neutral_derivative = sp.expand(vertex).coeff(fields[8]).coeff(derivatives[0]).coeff(derivative_alp)
        external_derivative = sp.expand(vertex).coeff(derivatives[8]).coeff(fields[0]).coeff(derivative_alp)
        neutral_virtuality = neutral_mass_squared+neutral_denominator
        # All three momenta enter the vertex. Momentum conservation fixes the
        # products of the ALP momentum with the neutral and external momenta.
        alp_dot_neutral = (s-q_squared-neutral_virtuality)/2
        alp_dot_external = (neutral_virtuality-q_squared-s)/2
        derived = sp.expand(-neutral_derivative*alp_dot_neutral
                            -external_derivative*alp_dot_external)
        derived_weight = sp.simplify(external_derivative*decay/sp.I)
        self.assertEqual(sp.simplify(derived-sp.I*derived_weight*(s-neutral_virtuality)/decay), 0)
        alp_momentum, neutral_momentum, external_momentum = sp.symbols('q_component k_component p_component')
        oriented_vertex = (-neutral_derivative*alp_momentum*neutral_momentum
                           -external_derivative*alp_momentum*external_momentum)
        reverse = {alp_momentum: -alp_momentum, neutral_momentum: -neutral_momentum,
                   external_momentum: -external_momentum}
        self.assertEqual(sp.expand(oriented_vertex.xreplace(reverse)-oriented_vertex), 0)
        cubic = sp.simplify(derived.subs(decay, f_a)*coupling*weight/derived_weight)
        vertex, antikaon, axial, vector = quadratic_alp_kaon_derivative_vertices()
        coefficient = sp.expand(vertex).coeff(antikaon, 2).coeff(vector, 2).subs(axial, 0)
        derivative_alp = next(symbol for symbol in coefficient.free_symbols if symbol.name == 'partial_a')
        seagull_decay = next(symbol for symbol in coefficient.free_symbols if symbol.name == 'f_a')
        self.assertEqual(sp.simplify(coefficient+derivative_alp**2/seagull_decay**2), 0)
        seagull = 2*coupling**2*q_squared*coefficient.subs({derivative_alp: 1, seagull_decay: f_a})
        quadratic = sp.Matrix([[alp_denominator+background**2*seagull, background*cubic],
                               [background*cubic, neutral_denominator]])
        determinant = sp.expand(quadratic.det())
        relative = sp.factor(determinant.coeff(background, 2)
                             /(alp_denominator*neutral_denominator))
        expected = (seagull/alp_denominator
                    +coupling**2*weight**2*(s-neutral_mass_squared-neutral_denominator)**2
                    /(f_a**2*alp_denominator*neutral_denominator))
        self.assertEqual(sp.simplify(relative-expected), 0)
        gaussian_external = sp.diff(sp.log(determinant)/2, background, 2).subs(background, 0)
        self.assertEqual(sp.simplify(gaussian_external-relative), 0)

    def test_derivative_source_meson_parity(self):
        fields, derivatives, _, _, vector_vertex = vector_cubic_vertices()
        _, _, axial_vertex = axial_alp_three_meson_vertex()
        _, _, strong_vertex = strong_four_meson_vertex()
        reversal = {field: -field for field in fields+derivatives}
        self.assertEqual(sp.expand(vector_vertex.xreplace(reversal)-vector_vertex), 0)
        self.assertEqual(sp.expand(axial_vertex.xreplace(reversal)+axial_vertex), 0)
        self.assertEqual(sp.expand(strong_vertex.xreplace(reversal)-strong_vertex), 0)

    def test_general_vector_source_neutral_external_channel_selection(self):
        fields, derivatives, mesons, meson_derivative = meson_matrices()
        vector = sp.Matrix(3, 3, lambda row, column: sp.Symbol(f'vector_{row}_{column}'))
        trace = sp.expand(sp.trace(mesons*vector*meson_derivative
                                   -mesons*meson_derivative*vector))
        # Each projected current is linear in internal meson fields. Keep an
        # arbitrary symmetric neutral propagator and charge-conjugate pairs.
        neutral = sp.Matrix(3, 3, lambda row, column: sp.Symbol(
            f'neutral_{min(row, column)}_{max(row, column)}'))
        propagator = sp.zeros(9)
        propagator[:3, :3] = neutral
        for first, second in ((3, 4), (5, 6), (7, 8)):
            propagator[first, second] = propagator[second, first] = sp.Symbol(f'pair_{first}')
        for external in (fields[8], derivatives[8]):
            projection = sp.diff(trace, external)
            for variables in (fields, derivatives):
                coefficients = sp.Matrix([sp.diff(projection, variable) for variable in variables])
                contraction = sp.expand((coefficients.T*propagator*coefficients)[0])
                self.assertEqual(sp.simplify(contraction.subs(vector[1, 2], 0)), 0)
                if any(coefficients):
                    self.assertNotEqual(sp.simplify(contraction), 0)
        field_coefficients = sp.Matrix([sp.diff(trace, derivatives[8], field) for field in fields])
        derivative_coefficients = sp.Matrix([sp.diff(trace, fields[8], derivative)
                                             for derivative in derivatives])
        mixed = sp.expand((field_coefficients.T*propagator*derivative_coefficients)[0])
        self.assertEqual(sp.simplify(mixed.subs(vector[1, 2], 0)), 0)
        self.assertNotEqual(sp.simplify(mixed), 0)

    def test_restricted_integrated_ultraviolet_coefficient(self):
        integral, divergence = axial_restricted_integrated_gradient()
        symbols = {symbol.name: symbol for symbol in integral.free_symbols}
        kaon_mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
        self.assertEqual(sp.simplify(integral.diff(divergence)
                                    -4*kaon_mass_squared**2/symbols['f_a']**2), 0)
        alp_mass_squared = symbols['m_a']**2
        scale = symbols['mu']
        expected = (4*kaon_mass_squared**2*divergence/symbols['f_a']**2
                    +kaon_mass_squared**2/(8*sp.pi**2*symbols['f_a']**2)
                    *(kaon_mass_squared*(kaon_mass_squared-2*alp_mass_squared)
                      *sp.log(kaon_mass_squared/scale**2)
                      +alp_mass_squared**2*sp.log(alp_mass_squared/scale**2)
                      +kaon_mass_squared*(kaon_mass_squared-alp_mass_squared))
                    /(kaon_mass_squared-alp_mass_squared)**2)
        positive_kaon_mass_squared, positive_alp_mass = sp.symbols(
            'positive_kaon_mass_squared positive_alp_mass', positive=True)
        positive_masses = {symbols['m_d']: positive_kaon_mass_squared/symbols['B_0']-symbols['m_s'],
                           symbols['m_a']: positive_alp_mass}
        self.assertEqual(sp.simplify(sp.expand_log((integral-expected).subs(positive_masses),
                                                   force=True)), 0)

    def test_strong_tadpole_determinant_normalization(self):
        integrand, momentum_squared = strong_kaon_background_log_determinant()
        symbols = {symbol.name: symbol for symbol in integrand.free_symbols}
        kaon_mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
        # Gaussian integration supplies one half of the log determinant.
        pole_coefficient = sp.residue(integrand/2, momentum_squared, kaon_mass_squared)
        existing = previous.self_energy('nonet')
        tadpole = existing['tadpole'][6, 6]
        expected = sp.diff(existing['sigma_zero'][6, 6], tadpole)
        dictionary = {symbols['B_0']: previous.B_ZERO,
                      symbols['m_d']: previous.MASS_DOWN,
                      symbols['m_s']: previous.MASS_STRANGE,
                      symbols['f']: previous.F_PI}
        self.assertEqual(sp.simplify(pole_coefficient.subs(dictionary)-expected), 0)
        gradient_integrand, gradient_momentum = strong_kaon_gradient_log_determinant()
        gradient_pole = sp.residue(gradient_integrand/2, gradient_momentum, kaon_mass_squared)
        expected_gradient = sp.diff(existing['sigma_one'][6, 6], tadpole)
        self.assertEqual(sp.simplify(gradient_pole.subs(dictionary)-expected_gradient), 0)

    def test_restricted_gradient_integrand(self):
        integrand, momentum_squared = axial_restricted_gradient_integrand()
        symbols = {symbol.name: symbol for symbol in integrand.free_symbols}
        kaon_mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
        expected = (-2*kaon_mass_squared**2*momentum_squared
                    /(symbols['f_a']**2*(symbols['m_a']**2-momentum_squared)
                      *(kaon_mass_squared-momentum_squared)**2))
        self.assertEqual(sp.simplify(integrand-expected), 0)
        self.assertEqual(sp.simplify(sp.apart(integrand, momentum_squared)-integrand), 0)

    def test_axial_single_background_tadpole_odd_integrand(self):
        fields, derivatives, vertex = axial_alp_three_meson_vertex()
        projection = sp.diff(vertex, fields[8])
        zero_fields = {field: 0 for field in fields}
        zero_derivatives = {derivative: 0 for derivative in derivatives}
        diagonal_coefficients = [sp.diff(projection, field, derivative)
                                 .subs(zero_fields).subs(zero_derivatives)
                                 for field, derivative in zip(fields[:3], derivatives[:3])]
        mixed = (sp.diff(projection, fields[0], derivatives[1])
                 +sp.diff(projection, fields[1], derivatives[0]))
        mixed = mixed.subs(zero_fields).subs(zero_derivatives)
        self.assertTrue(any(value != 0 for value in diagonal_coefficients))
        self.assertNotEqual(mixed, 0)
        # Every projected neutral tadpole carries one loop momentum; its
        # integral vanishes by parity even with neutral-state mixing.
        loop_momentum = sp.Symbol('loop_momentum', real=True)
        meson_mass = sp.Symbol('meson_mass', positive=True)
        for coefficient in diagonal_coefficients+[mixed]:
            integrand = coefficient*loop_momentum/(loop_momentum**2+meson_mass**2)
            self.assertEqual(sp.simplify(integrand.subs(loop_momentum, -loop_momentum)+integrand), 0)

    def test_full_nonet_axial_and_strong_double_background_projection(self):
        fields, derivatives, axial_vertex = axial_alp_three_meson_vertex()
        _, _, strong_vertex = strong_four_meson_vertex()
        zero_fields = {field: 0 for field in fields}
        f, fa, derivative_alp = sp.symbols('f f_a partial_a', real=True, nonzero=True)
        self.assertEqual(sp.simplify(sp.diff(axial_vertex, fields[8], 2).subs(zero_fields)
                                   +4*sp.sqrt(2)*derivatives[7]*derivative_alp/(3*f*fa)), 0)
        projections = [sp.diff(strong_vertex, fields[8], 2),
                       sp.diff(strong_vertex, fields[8], derivatives[8]),
                       sp.diff(strong_vertex, derivatives[8], 2)]
        allowed = {fields[7], derivatives[7]}
        for expression in projections:
            for variable in set(fields+derivatives)-allowed-{fields[8], derivatives[8]}:
                self.assertEqual(sp.diff(expression, variable), 0)
        _, _, mesons, meson_derivative = meson_matrices()
        source = sp.Matrix(3, 3, lambda row, column: sp.Symbol(f'source_{row}_{column}'))
        general_vertex = sp.trace(mesons**2*meson_derivative*source
                                  +mesons**2*source*meson_derivative
                                  -2*mesons*source*mesons*meson_derivative)
        projected = sp.diff(general_vertex, fields[8], 2).subs(zero_fields).expand()
        self.assertEqual(sp.simplify(projected+8*sp.sqrt(2)*source[1, 2]*derivatives[7]), 0)
        momentum_squared = sp.Symbol('momentum_squared', real=True)
        linear_axial = -f*sp.trace(mesons*source)*momentum_squared/fa
        self.assertEqual(sp.simplify(sp.diff(linear_axial, fields[8])
                                    +sp.sqrt(2)*f*source[1, 2]*momentum_squared/fa), 0)
        background = sp.zeros(3)
        background[2, 1] = sp.sqrt(2)*fields[8]
        chiral_field = sp.eye(3)+sp.I*background/f
        chiral_adjoint = sp.eye(3)-sp.I*background/f
        seagull = f**2*sp.trace((source*chiral_field+chiral_field*source)
                                *(chiral_adjoint*source+source*chiral_adjoint))/4
        self.assertEqual(sp.simplify(sp.expand(seagull).coeff(fields[8], 2)
                                     -source[1, 2]**2), 0)
        vector_source = sp.Matrix(3, 3, lambda row, column: sp.Symbol(f'vector_{row}_{column}'))
        right_source = vector_source+source
        left_source = vector_source-source
        general_seagull = f**2*sp.trace((right_source*chiral_field-chiral_field*left_source)
                                        *(chiral_adjoint*right_source-left_source*chiral_adjoint))/4
        self.assertEqual(sp.factor(sp.expand(general_seagull).coeff(fields[8], 2)
                                   -source[1, 2]**2+vector_source[1, 2]**2), 0)

    def test_background_gradient_pair_projection(self):
        coefficients, mixed, background, gradient = axial_background_uv_diagnostic()
        first, second, momentum = sp.symbols('background_p background_minus_p p')
        product = (first+second)*sp.I*momentum*(first-second)
        self.assertEqual(sp.expand(product).coeff(first).coeff(second), 0)
        self.assertTrue(all(entry.subs(background, 0) == 0 and entry.subs(gradient, 0) == 0
                            for entry in mixed))
        for entry in mixed:
            self.assertEqual(sp.expand(entry).coeff(background, 2), 0)
            self.assertEqual(sp.expand(entry).coeff(gradient, 2), 0)
        symbols = {symbol.name: symbol for expression in coefficients for symbol in expression.free_symbols}
        mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
        on_shell = sp.simplify(coefficients[0]+mass_squared*coefficients[1])
        self.assertFalse(on_shell.has(symbols['m_a']))
        self.assertEqual(sp.simplify(on_shell-2*mass_squared**2/symbols['f_a']**2), 0)
        quadratic, _, background, gradient, source, _ = axial_background_gradient_matrix()
        free = quadratic.subs({background: 0, gradient: 0, source: 0})
        for background_variable in (background, gradient):
            self.assertEqual(quadratic.diff(background_variable).subs(
                {background: 0, gradient: 0}), sp.zeros(3))
        mixed_with_source = sp.factor(sp.trace(
            quadratic.subs({background: 0, gradient: 0}).inv()*mixed))
        self.assertNotEqual(sp.expand(mixed_with_source).coeff(source, 2), 0)
        loop_component = sp.Symbol('loop_component', real=True)
        mixed_integrand = loop_component*mixed_with_source
        self.assertEqual(sp.simplify(mixed_integrand.subs(loop_component, -loop_component)
                                     +mixed_integrand), 0)
        alp_propagator = free[0, 0]
        kaon_propagator = free[1, 2]
        mixing = sp.expand(quadratic[0, 2]).coeff(source, 1)
        strong_gradient = sp.expand(quadratic[1, 1]).coeff(gradient, 2).coeff(source, 0)
        determinant = sp.expand(quadratic.det())
        actual = determinant.coeff(gradient, 2).coeff(source, 2)/free.det()
        expected = strong_gradient*mixing**2/(alp_propagator*kaon_propagator**2)
        self.assertEqual(sp.simplify(actual-expected), 0)

    def test_mixed_propagator_dyson_expansion(self):
        quadratic, background, source, _ = axial_constant_background_quadratic_matrix()
        mixed = quadratic.subs(background, 0)
        free = mixed.subs(source, 0)
        insertion = mixed-free
        free_inverse = free.inv()
        perturbative_inverse = (free_inverse-free_inverse*insertion*free_inverse
                                +free_inverse*insertion*free_inverse*insertion*free_inverse)
        for actual, expected in zip(mixed.inv(), perturbative_inverse):
            self.assertEqual(sp.simplify(sp.series(actual-expected, source, 0, 3).removeO()), 0)

    def test_quadratic_fourier_derivative_orientation(self):
        # With exp(-i p x), paired fields carry p and -p. This is the
        # derivative product entering both internal and external terms.
        momentum_component = sp.Symbol('momentum_component', real=True)
        first_derivative = -sp.I*momentum_component
        opposite_derivative = -sp.I*(-momentum_component)
        self.assertEqual(first_derivative*opposite_derivative, momentum_component**2)

    def test_restricted_mixed_propagator_feynman_prescription(self):
        quadratic, background, source, momentum_squared = axial_constant_background_quadratic_matrix()
        epsilon = sp.Symbol('epsilon', positive=True)
        feynman_metric = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
        prescribed = quadratic+sp.I*epsilon*feynman_metric
        free = prescribed.subs({background: 0, source: 0})
        symbols = {symbol.name: symbol for symbol in quadratic.free_symbols}
        kaon_mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
        self.assertEqual(sp.simplify(free[0, 0]-momentum_squared+symbols['m_a']**2-sp.I*epsilon), 0)
        self.assertEqual(sp.simplify(free[1, 2]-momentum_squared+kaon_mass_squared-sp.I*epsilon), 0)
        self.assertEqual(free[2, 1], free[1, 2])
        inverse = prescribed.subs(background, 0).inv()
        mixing = sp.series(inverse[1, 1], source, 0, 3).removeO().coeff(source, 2)
        expected = (2*symbols['f']**2*momentum_squared**2/symbols['f_a']**2
                    /((momentum_squared-symbols['m_a']**2+sp.I*epsilon)
                      *(momentum_squared-kaon_mass_squared+sp.I*epsilon)**2))
        self.assertEqual(sp.simplify(mixing-expected), 0)
        determinant = sp.expand(prescribed.det())
        free_determinant = determinant.subs({background: 0, source: 0})
        coefficient = determinant.coeff(background, 2).coeff(source, 2)/free_determinant
        unrestricted_coefficient, _ = axial_constant_background_log_determinant()
        self.assertEqual(sp.simplify(sp.limit(coefficient, epsilon, 0, dir='+')
                                    -unrestricted_coefficient), 0)
    def test_constant_background_log_determinant_nonzero(self):
        coefficient, _ = axial_constant_background_log_determinant()
        self.assertNotEqual(coefficient, 0)
        quadratic, background, source, _ = axial_constant_background_quadratic_matrix()
        determinant = sp.expand(quadratic.det())
        self.assertEqual(determinant.coeff(background, 1), 0)
        self.assertEqual(determinant.subs(background, 0).coeff(source, 1), 0)
        self.assertEqual(determinant.subs(background, 0).coeff(source, 2), 0)
        reduced, original, _ = axial_constant_background_partial_fractions()
        self.assertEqual(sp.simplify(reduced-original), 0)
        self.assertEqual(sp.simplify(axial_determinant_topology_sum()-coefficient), 0)
        # Gaussian integration contributes one half; the two external
        # identical fields differentiate the background square twice.
        quadratic, background, source, _ = axial_constant_background_quadratic_matrix()
        determinant = sp.expand(quadratic.det())
        gaussian_log = sp.log(determinant)/2
        external = sp.diff(gaussian_log, background, 2).subs(background, 0)
        external_source_coefficient = sp.diff(external, source, 2).subs(source, 0)/2
        self.assertEqual(sp.simplify(external_source_coefficient-coefficient), 0)

    def test_constant_background_logarithmic_uv_coefficient(self):
        coefficient, momentum_squared = axial_constant_background_log_determinant()
        inverse_momentum = sp.Symbol('inverse_momentum_squared')
        expansion = sp.series(coefficient.subs(momentum_squared, 1/inverse_momentum),
                              inverse_momentum, 0, 3).removeO()
        symbols = {symbol.name: symbol for symbol in coefficient.free_symbols}
        mass_squared = symbols['B_0']*(symbols['m_d']+symbols['m_s'])
        expected = 2*mass_squared*(mass_squared-symbols['m_a']**2)/(3*symbols['f_a']**2)
        self.assertEqual(sp.simplify(expansion.coeff(inverse_momentum, 2)-expected), 0)
    def test_constant_background_includes_all_axial_topologies(self):
        quadratic, background, source, _ = axial_constant_background_quadratic_matrix()
        self.assertNotEqual(sp.expand(quadratic[0, 2]).coeff(source, 1).coeff(background, 0), 0)
        self.assertNotEqual(sp.expand(quadratic[0, 1]).coeff(source, 1).coeff(background, 2), 0)
        self.assertNotEqual(sp.expand(quadratic[0, 0]).coeff(source, 2).coeff(background, 2), 0)

    def test_independent_vertex_factors_in_restricted_hessian(self):
        quadratic, background, source, momentum_squared = axial_constant_background_quadratic_matrix()
        common = {symbol.name: symbol for symbol in quadratic.free_symbols}
        leading = leading_kaon.derive()
        leading_dictionary = {leading['cav']: source, leading['momentum_squared']: momentum_squared,
                              leading['f']: common['f'], leading['fa']: common['f_a']}
        self.assertEqual(sp.simplify(quadratic[0, 2].subs(background, 0)
                                    -leading['antikaon_derivative_vertex'].subs(leading_dictionary)), 0)
        seagull, antikaon, axial, vector = quadratic_alp_kaon_derivative_vertices()
        derivative_alp = next(symbol for symbol in seagull.free_symbols if symbol.name == 'partial_a')
        coefficient = sp.expand(seagull).coeff(antikaon, 2).coeff(axial, 2).coeff(derivative_alp, 2)
        seagull_dictionary = {symbol: common[symbol.name] for symbol in coefficient.free_symbols
                              if symbol.name in common}
        self.assertEqual(sp.simplify(sp.expand(quadratic[0, 0]).coeff(background, 2).coeff(source, 2)
                                    -2*momentum_squared*coefficient.subs(seagull_dictionary)), 0)
        fields, derivatives, axial_vertex = axial_alp_three_meson_vertex()
        cubic = sp.expand(axial_vertex).coeff(fields[8], 2).coeff(derivatives[7])
        cubic = cubic.coeff(next(symbol for symbol in cubic.free_symbols if symbol.name == 'partial_a'))
        cubic_dictionary = {symbol: common[symbol.name] for symbol in cubic.free_symbols
                            if symbol.name in common}
        self.assertEqual(sp.simplify(sp.expand(quadratic[0, 1]).coeff(background, 2).coeff(source)
                                    -momentum_squared*cubic.subs(cubic_dictionary)), 0)
        fields, derivatives, strong_vertex = strong_four_meson_vertex()
        strong_kinetic = sp.expand(strong_vertex).coeff(fields[8], 2).coeff(derivatives[7], 2)
        strong_mass = sp.expand(strong_vertex).coeff(fields[8], 2).coeff(fields[7], 2)
        strong_dictionary = {symbol: common[symbol.name] for symbol in (strong_kinetic+strong_mass).free_symbols
                             if symbol.name in common}
        self.assertEqual(sp.simplify(sp.expand(quadratic[1, 1]).coeff(background, 2)
                                    -2*(momentum_squared*strong_kinetic+strong_mass)
                                    .subs(strong_dictionary)), 0)
    def test_vector_bubble_cut_matches_channel_interference(self):
        fields, derivatives, fa, derivative_alp, cubic = vector_cubic_vertices()
        pion_weight, octet_weight = sp.symbols('O_3P O_8P', real=True)
        coupling = sp.Symbol('c_V', complex=True)
        pion = cubic.coeff(derivatives[8]).coeff(fields[0])/(sp.I*derivative_alp/fa)
        octet = cubic.coeff(derivatives[8]).coeff(fields[1])/(sp.I*derivative_alp/fa)
        channel_weight = pion*pion_weight+octet*octet_weight
        parent_mass, meson_mass, alp_mass = sp.symbols('m_K m_P m_a', positive=True)
        s, meson_squared, alp_squared = sp.symbols('s m_P_squared m_a_squared', real=True)
        cut = scalar_bubble_cut().subs({s: parent_mass**2, meson_squared: meson_mass**2,
                                       alp_squared: alp_mass**2})/parent_mass
        bubble_interference = (channel_weight**2*coupling**2/fa**2
                               *(parent_mass**2-meson_mass**2)**2*cut)
        amplitude = neutral_vector_decay_amplitude().subs({
            sp.Symbol('m_K_squared', nonnegative=True): parent_mass**2,
            sp.Symbol('m_P_squared', nonnegative=True): meson_mass**2})
        phase_space, _ = two_body_phase_space()
        self.assertEqual(sp.simplify(bubble_interference-amplitude**2*phase_space), 0)

    def test_complex_coupling_transition_orientation(self):
        real_part, imaginary_part = sp.symbols('coupling_real coupling_imaginary', real=True)
        source_for_kaon = real_part+sp.I*imaginary_part
        source_for_antikaon = sp.conjugate(source_for_kaon)
        interference = sp.conjugate(source_for_kaon)*source_for_antikaon
        self.assertEqual(sp.expand(interference-source_for_antikaon**2), 0)
        self.assertNotEqual(sp.expand(interference-sp.conjugate(source_for_kaon)*source_for_kaon), 0)

    def test_vector_tadpole_sum_on_shell(self):
        total, s, kaon_squared = vector_neutral_tadpole_sum()
        self.assertEqual(sp.simplify(total.subs(s, kaon_squared)), 0)
    def test_scalar_bubble_branch_points(self):
        s, meson_mass_squared, alp_mass_squared = sp.symbols('s m_P_squared m_a_squared', real=True)
        expected = (s**2+meson_mass_squared**2+alp_mass_squared**2
                    -2*(s*meson_mass_squared+s*alp_mass_squared+meson_mass_squared*alp_mass_squared))
        self.assertEqual(sp.expand(scalar_bubble_feynman_discriminant()-expected), 0)
        roots, _ = scalar_bubble_feynman_roots()
        self.assertEqual(sp.simplify((roots[1]-roots[0])**2-expected/s**2), 0)

    def test_scalar_cut_matches_two_body_phase_space(self):
        parent_mass, meson_mass, alp_mass = sp.symbols('m_K m_P m_a', positive=True)
        s, meson_squared, alp_squared = sp.symbols('s m_P_squared m_a_squared', real=True)
        cut = scalar_bubble_cut().subs({s: parent_mass**2, meson_squared: meson_mass**2,
                                       alp_squared: alp_mass**2})/parent_mass
        phase_space, _ = two_body_phase_space()
        self.assertEqual(sp.simplify(cut-phase_space), 0)

    def test_scalar_bubble_scale_derivative(self):
        bubble, scale = finite_scalar_bubble()
        self.assertEqual(sp.simplify(scale*sp.diff(bubble, scale).doit()), 1/(8*sp.pi**2))

    def test_zero_momentum_bubble_and_tadpole_conventions(self):
        parameter = sp.Symbol('x', real=True)
        first_mass_squared, second_mass_squared, scale = sp.symbols('m1_squared m2_squared mu', positive=True)
        interpolated = parameter*first_mass_squared+(1-parameter)*second_mass_squared
        primitive = interpolated*(sp.log(interpolated/scale**2)-1)/(first_mass_squared-second_mass_squared)
        self.assertEqual(sp.simplify(sp.diff(primitive, parameter)-sp.log(interpolated/scale**2)), 0)
        bubble = -(primitive.subs(parameter, 1)-primitive.subs(parameter, 0))/(16*sp.pi**2)
        difference = (first_mass_squared*sp.log(first_mass_squared/scale**2)
                      -second_mass_squared*sp.log(second_mass_squared/scale**2))
        difference /= 16*sp.pi**2*(first_mass_squared-second_mass_squared)
        self.assertEqual(sp.simplify(bubble+difference-1/(16*sp.pi**2)), 0)
        divergence = sp.Symbol('lambda_mu', real=True)
        divergent_tadpole_difference = (2*first_mass_squared*divergence
                                        -2*second_mass_squared*divergence)
        divergent_tadpole_difference /= first_mass_squared-second_mass_squared
        # With integral i/(D1 D2) equal to minus the bubble, its ultraviolet
        # part is minus the tadpole-difference pole.
        self.assertEqual(sp.simplify(-divergent_tadpole_difference+2*divergence), 0)

    def test_vector_bubble_ultraviolet_mass_matrix_projection(self):
        fields, derivatives, decay, derivative_alp, cubic = vector_cubic_vertices()
        weights = sp.Matrix([cubic.coeff(derivatives[8]).coeff(fields[0])/(sp.I*derivative_alp/decay),
                             cubic.coeff(derivatives[8]).coeff(fields[1])/(sp.I*derivative_alp/decay), 0])
        data = previous.self_energy('nonet')
        neutral = data['mass_matrix'].extract((3, 8, 0), (3, 8, 0))
        kaon_mass_squared = data['mass_matrix'][6, 6]
        divergence, coupling = sp.symbols('lambda_mu coupling')
        projected = (2*divergence*coupling**2/decay**2
                     *(weights.T*(kaon_mass_squared*sp.eye(3)-neutral)**2*weights)[0])
        expected = (4*divergence*coupling**2*previous.B_ZERO**2
                    *(previous.MASS_DOWN-previous.MASS_STRANGE)**2/decay**2)
        self.assertEqual(sp.simplify(projected-expected), 0)

    def test_neutral_vector_decay_weight(self):
        pion_weight, octet_weight, singlet_weight = sp.symbols('O_3P O_8P O_0P', real=True)
        coupling = sp.Symbol('c_V', complex=True)
        kaon_mass_squared, meson_mass_squared = sp.symbols('m_K_squared m_P_squared', nonnegative=True)
        fa = sp.Symbol('f_a', real=True, nonzero=True)
        expected = -coupling*(pion_weight-sp.sqrt(3)*octet_weight)*(kaon_mass_squared-meson_mass_squared)/(sp.sqrt(2)*fa)
        self.assertEqual(sp.simplify(neutral_vector_decay_amplitude()-expected), 0)
        self.assertFalse(neutral_vector_decay_amplitude().has(singlet_weight))
    def test_general_spurion_double_antikaon_mass_vertex(self):
        antikaon, f = sp.symbols('antikaon f', real=True, nonzero=True)
        meson = sp.zeros(3)
        meson[2, 1] = sp.sqrt(2)*antikaon
        spurion = sp.Matrix(3, 3, lambda row, column: sp.Symbol(f'chi_{row}_{column}'))
        adjoint = sp.Matrix(3, 3, lambda row, column: sp.Symbol(f'chi_dagger_{row}_{column}'))
        chiral_field = sp.eye(3)+sp.I*meson/f-meson**2/(2*f**2)
        chiral_adjoint = sp.eye(3)-sp.I*meson/f-meson**2/(2*f**2)
        mass_lagrangian = f**2*sp.trace(spurion*chiral_adjoint+chiral_field*adjoint)/4
        self.assertEqual(sp.expand(mass_lagrangian).coeff(antikaon, 2), 0)

    def test_quadratic_spurion_with_diagonal_sources(self):
        self.assertEqual(quadratic_alp_kaon_mass_vertex(), 0)
    def test_cp_width_difference_is_real_interference_only(self):
        difference, amplitude, conjugate_amplitude = cp_width_interference()
        self.assertEqual(sp.simplify(difference-2*sp.re(amplitude*sp.conjugate(conjugate_amplitude))), 0)
        self.assertNotEqual(sp.simplify(difference-2*amplitude*sp.conjugate(conjugate_amplitude)), 0)
        imaginary_parts = {sp.Symbol('A_imag', real=True): 0,
                           sp.Symbol('Abar_imag', real=True): 0}
        self.assertEqual(sp.simplify((difference-2*amplitude*sp.conjugate(conjugate_amplitude))
                                     .subs(imaginary_parts)), 0)
    def test_vector_neutral_mass_weight_on_shell(self):
        fields, derivatives, fa, derivative_alp, cubic = vector_cubic_vertices()
        weights = sp.Matrix([cubic.coeff(derivatives[8]).coeff(fields[0])/(sp.I*derivative_alp/fa),
                             cubic.coeff(derivatives[8]).coeff(fields[1])/(sp.I*derivative_alp/fa), 0])
        data = previous.self_energy('nonet')
        neutral_mass = data['mass_matrix'].extract((3, 8, 0), (3, 8, 0))
        kaon_mass_squared = data['mass_matrix'][6, 6]
        self.assertEqual(sp.simplify((weights.T*neutral_mass*weights)[0]
                                     -kaon_mass_squared*(weights.T*weights)[0]), 0)
        mass_difference = neutral_mass-kaon_mass_squared*sp.eye(3)
        self.assertEqual(sp.simplify((weights.T*mass_difference**2*weights)[0]
                         -2*previous.B_ZERO**2*(previous.MASS_DOWN-previous.MASS_STRANGE)**2), 0)

    def test_two_body_threshold(self):
        _, triangle = two_body_phase_space()
        parent_mass, meson_mass, alp_mass = sp.symbols('m_K m_P m_a', positive=True)
        self.assertEqual(sp.simplify(triangle.subs(alp_mass, parent_mass-meson_mass)), 0)
        self.assertEqual(sp.factor(triangle.expand()-(parent_mass**4+meson_mass**4+alp_mass**4
                         -2*(parent_mass**2*meson_mass**2+parent_mass**2*alp_mass**2
                             +meson_mass**2*alp_mass**2))), 0)
    def test_strong_vertex_with_kaon_mixing_insertions(self):
        fields, derivatives, vertex = strong_four_meson_vertex()
        self.assertNotEqual(vertex.coeff(fields[8], 2).coeff(fields[7], 2), 0)
        self.assertNotEqual(vertex.coeff(fields[8], 2).coeff(derivatives[7], 2), 0)
    def test_axial_vertex_with_two_external_antikaons(self):
        fields, derivatives, vertex = axial_alp_three_meson_vertex()
        self.assertNotEqual(sp.expand(vertex).coeff(fields[8], 2).coeff(derivatives[7]), 0)
        self.assertNotEqual(sp.expand(vertex).coeff(fields[8]).coeff(derivatives[8]).coeff(fields[7]), 0)

    def test_vector_tadpole_mass_coefficient_cancellation(self):
        fields, derivatives, fa, derivative_alp, cubic = vector_cubic_vertices()
        pion_coefficient = cubic.coeff(derivatives[8]).coeff(fields[0])/(sp.I*derivative_alp/fa)
        octet_coefficient = cubic.coeff(derivatives[8]).coeff(fields[1])/(sp.I*derivative_alp/fa)
        seagull, antikaon, axial, vector = quadratic_alp_kaon_derivative_vertices()
        projected = sp.diff(seagull, antikaon, 2).subs(axial, 0).coeff(vector, 2)
        self.assertEqual(sp.simplify(pion_coefficient**2+octet_coefficient**2
                                     +projected*fa**2/derivative_alp**2), 0)

    def test_vector_bubble_integrand_reduction(self):
        self.assertEqual(vector_bubble_integrand_reduction(), 0)
        s, meson_mass_squared, alp_mass_squared = sp.symbols('s m_P_squared m_a_squared')
        self.assertEqual(vector_bubble_tadpole_coefficient(),
                         alp_mass_squared-s+meson_mass_squared)

    def test_derivative_tadpole_reduction(self):
        loop_momentum_squared, alp_mass_squared = sp.symbols('k_squared m_a_squared')
        expected = 1+alp_mass_squared/(loop_momentum_squared-alp_mass_squared)
        self.assertEqual(sp.simplify(derivative_alp_tadpole_reduction()-expected), 0)

    def test_quadratic_spurion_exchange_flavour(self):
        calculation = leading_kaon.derive()
        second_order = sp.expand(calculation['lagrangian_mass']).coeff(calculation['a'], 2)
        self.assertEqual(second_order.coeff(calculation['K0bar'], 2), 0)

    def test_quadratic_alp_source_seagull(self):
        vertex, antikaon, axial, vector = quadratic_alp_kaon_derivative_vertices()
        projected = sp.expand(vertex).coeff(antikaon, 2)
        self.assertNotEqual(projected.coeff(axial, 2), 0)
        self.assertNotEqual(projected.coeff(vector, 2), 0)
        self.assertEqual(projected.coeff(axial).coeff(vector), 0)

    def test_quadratic_alp_seagull_functional_derivatives(self):
        vertex, antikaon, axial, vector = quadratic_alp_kaon_derivative_vertices()
        derivative_alp = next(symbol for symbol in vertex.free_symbols if symbol.name == 'partial_a')
        coupling = sp.diff(vertex, antikaon, 2, derivative_alp, 2)
        self.assertEqual(sp.simplify(coupling-4*vertex/(antikaon**2*derivative_alp**2)), 0)

    def test_on_shell_derivative_contraction(self):
        kaon_mass_squared, meson_mass_squared = sp.symbols(
            'm_K_squared m_P_squared', nonnegative=True)
        self.assertEqual(two_body_vector_matrix_element(), kaon_mass_squared-meson_mass_squared)

    def test_singlet_absent(self):
        fields, derivatives, _, _, vertex = vector_cubic_vertices()
        self.assertEqual(vertex.coeff(fields[2]), 0)
        self.assertEqual(vertex.coeff(derivatives[2]), 0)

    def test_neutral_pion_and_octet_vertices(self):
        fields, derivatives, _, _, vertex = vector_cubic_vertices()
        self.assertNotEqual(vertex.coeff(fields[0]).coeff(derivatives[8]), 0)
        self.assertNotEqual(vertex.coeff(fields[1]).coeff(derivatives[8]), 0)

    def test_charged_channel_present(self):
        fields, derivatives, _, _, vertex = vector_cubic_vertices()
        self.assertNotEqual(vertex.coeff(fields[3]).coeff(derivatives[6]), 0)


if __name__ == '__main__':
    if '--test' in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        print('Vector-source cubic vertex:')
        print(sp.latex(vector_cubic_vertices()[-1]))
        print('Two-ALP derivative, two-kaon vertex:')
        print(sp.latex(quadratic_alp_kaon_derivative_vertices()[0]))
        print('Partial calculation: 1PI loop amplitudes are not yet evaluated.')
