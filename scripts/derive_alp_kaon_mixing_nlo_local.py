#!/usr/bin/env python3
"""Partial neutral-kaon NLO quadratic projection; run with --test. Units: GeV.

Uses the retained U(3) NLO operators and diagonal quark masses. The mixed
ALP vertex and one-loop 1PR contribution are not yet assembled.
"""
import sys
import unittest
import sympy as sp
import derive_nlo_loop_self_energies as previous
import derive_nlo_meson_decay_constants as decay_constants
import derive_nlo_quadratic_chipt as quadratic
import derive_alp_kaon_mixing_lo as leading_kaon


def neutral_kaon_mixed_local_operators(generator_label=6):
    """Project linear ALP and neutral-kaon terms with general source matrices."""
    derivation = quadratic.derive()
    sources = {name: sp.Matrix(3, 3, lambda row, column: sp.Symbol(
        f'{label}_{row}{column}')) for name, label in
        [('c_q^A', 'axial'), ('c_q^P', 'pseudoscalar'),
         ('c_q^S', 'scalar'), ('c_q^V', 'vector')]}
    matrices = {'Phi': previous.GENERATORS[generator_label],
                'partial_mu_Phi': previous.GENERATORS[generator_label],
                'chi_0': previous.chi_zero(), **sources}
    projections = {}
    for name, result in derivation['results'].items():
        expression = result['aPhi']
        substitutions = {matrix: matrices[str(matrix)]
                         for matrix in expression.atoms(sp.MatrixSymbol)}
        projections[name] = sp.expand(expression.xreplace(substitutions).doit())
    return derivation['symbols'], projections


def neutral_kaon_local_pseudoscalar_pcac():
    """Compare the pseudoscalar source plus residue with f_K m_K squared."""
    symbols, projections = neutral_kaon_mixed_local_operators()
    local = neutral_kaon_local_operators()
    mass_squared = previous.B_ZERO * (previous.MASS_DOWN + previous.MASS_STRANGE)
    pseudoscalar_trace = sp.Symbol('pseudoscalar_12') + sp.Symbol('pseudoscalar_21')
    leading = (previous.F_PI * mass_squared * pseudoscalar_trace / previous.F_A)
    substitutions = {symbols['f_pi']: previous.F_PI, symbols['f_a']: previous.F_A}
    couplings = {name: sp.Symbol(name) for name in projections}
    mixed = sum(couplings[name] * expression.subs(substitutions).coeff(symbols['a'])
                for name, expression in projections.items())
    kinetic = sum(couplings[name] * value[0] for name, value in local.items())
    mass = sum(couplings[name] * value[1] for name, value in local.items())
    axial = neutral_kaon_axial_local()
    variables, _ = decay_constants.local_projection()
    axial = axial.subs({variables[0]: previous.F_PI, variables[1]: couplings['L_4'],
                        variables[2]: couplings['L_5'], variables[3]: couplings['L_18'],
                        variables[4]: couplings['Lambda_1'],
                        variables[5]: 2*previous.B_ZERO*previous.MASS_UP,
                        variables[6]: 2*previous.B_ZERO*previous.MASS_DOWN,
                        variables[7]: 2*previous.B_ZERO*previous.MASS_STRANGE})
    return sp.simplify(mixed/leading - kinetic/2 - (axial-1)
                       - (mass/mass_squared-kinetic))


def neutral_kaon_local_operators():
    """Project each kinetic and mass operator onto the neutral kaon field."""
    return {name: (sp.simplify(kinetic[6, 6]), sp.simplify(mass[6, 6]))
            for name, (kinetic, mass) in previous.local_matrices('nonet').items()}


def neutral_kaon_axial_tadpole():
    """Project the full-nonet mixed tadpole and retain its kinetic residue."""
    data = previous.self_energy('nonet')
    axial, _ = previous.mixed_tadpole_coefficients(data['tadpole'])
    mixed = sp.trace(previous.GENERATORS[6]*axial[6])
    leading_mixed = -2*previous.F_PI/previous.F_A
    return sp.simplify(mixed/leading_mixed-data['sigma_one'][6, 6]/2)


def neutral_kaon_pseudoscalar_tadpole_pcac():
    """Check the loop Ward relation using the full neutral tadpole matrix."""
    data = previous.self_energy('nonet')
    _, pseudoscalar = previous.mixed_tadpole_coefficients(data['tadpole'])
    generator = previous.GENERATORS[6]
    mixed = sp.trace(generator*pseudoscalar[6])
    leading = (previous.F_PI/(2*previous.F_A)
               *sp.trace(generator*(generator*previous.chi_zero()
                                     +previous.chi_zero()*generator)))
    mass_squared = previous.B_ZERO*(previous.MASS_DOWN+previous.MASS_STRANGE)
    mass_shift = -data['sigma_zero'][6, 6]/mass_squared-data['sigma_one'][6, 6]
    return sp.simplify(mixed/leading-data['sigma_one'][6, 6]/2
                       -neutral_kaon_axial_tadpole()-mass_shift)


def integrated_pole_source_residual():
    """Combine local and tadpole sources and project onto the corrected pole."""
    data = previous.self_energy('nonet')
    generator = previous.GENERATORS[6]
    _, loop_pseudoscalar = previous.mixed_tadpole_coefficients(data['tadpole'])
    leading_mass_squared = previous.B_ZERO*(previous.MASS_DOWN+previous.MASS_STRANGE)
    leading_pseudoscalar = (previous.F_PI/(2*previous.F_A)
                           *sp.trace(generator*(generator*previous.chi_zero()
                                                +previous.chi_zero()*generator)))
    loop_pseudoscalar_correction = (sp.trace(generator*loop_pseudoscalar[6])/leading_pseudoscalar
                                    -data['sigma_one'][6, 6]/2)
    loop_mass_correction = (-data['sigma_zero'][6, 6]/leading_mass_squared
                            -data['sigma_one'][6, 6])
    loop_difference = sp.simplify(loop_pseudoscalar_correction
                                  -neutral_kaon_axial_tadpole()-loop_mass_correction)
    return sp.simplify(neutral_kaon_local_pseudoscalar_pcac()+loop_difference)


def derived_pole_source_corrections():
    """Obtain both source corrections and mass shift from projected operators."""
    symbols, projections = neutral_kaon_mixed_local_operators()
    data = previous.self_energy('nonet')
    generator = previous.GENERATORS[6]
    local = neutral_kaon_local_operators()
    couplings = {name: sp.Symbol(name) for name in projections}
    mass_squared = previous.B_ZERO*(previous.MASS_DOWN+previous.MASS_STRANGE)
    substitutions = {symbols['f_pi']: previous.F_PI, symbols['f_a']: previous.F_A}
    for source in ('axial', 'pseudoscalar'):
        substitutions.update({sp.Symbol(f'{source}_12'): 1,
                              sp.Symbol(f'{source}_21'): 1})
    mixed = sp.expand(sum(couplings[name]*expression.subs(substitutions)
                          for name, expression in projections.items()))
    local_kinetic = sum(couplings[name]*value[0] for name, value in local.items())
    local_mass = sum(couplings[name]*value[1] for name, value in local.items())
    leading_axial = -2*previous.F_PI/previous.F_A
    leading_pseudoscalar = 2*previous.F_PI*mass_squared/previous.F_A
    _, loop_pseudoscalar = previous.mixed_tadpole_coefficients(data['tadpole'])
    axial = (mixed.coeff(symbols['derivative_a'])/leading_axial-local_kinetic/2
             +neutral_kaon_axial_tadpole())
    pseudoscalar = (mixed.coeff(symbols['a'])/leading_pseudoscalar-local_kinetic/2
                    +sp.trace(generator*loop_pseudoscalar[6])/leading_pseudoscalar
                    -data['sigma_one'][6, 6]/2)
    mass = (local_mass/mass_squared-local_kinetic
            -data['sigma_zero'][6, 6]/mass_squared-data['sigma_one'][6, 6])
    return sp.simplify(axial), sp.simplify(pseudoscalar), sp.simplify(mass)


def integrated_complex_exchange_residual():
    """Expand both complex-state pole vertices and the ALP propagator."""
    order = sp.Symbol('order')
    axial, pseudoscalar = sp.symbols('axial_21 pseudoscalar_21')
    f, kaon_squared, alp_squared = sp.symbols('f m_K_squared m_a_squared', positive=True)
    decay_correction, pseudoscalar_correction, relative_mass_correction = derived_pole_source_corrections()
    mass_correction = kaon_squared*relative_mass_correction
    pole_mass = kaon_squared+order*mass_correction
    axial_vertex = axial*pole_mass*(1+order*decay_correction)
    pseudoscalar_vertex = pseudoscalar*kaon_squared*(1+order*pseudoscalar_correction)
    projected = (axial_vertex-pseudoscalar_vertex)**2/(sp.sqrt(pole_mass)*(pole_mass-alp_squared))
    expected = ((axial-pseudoscalar)**2*(1+order*decay_correction)**2
                *pole_mass**sp.Rational(3, 2)/(pole_mass-alp_squared))
    return sp.simplify(sp.series(projected-expected, order, 0, 2).removeO())


def neutral_kaon_axial_local():
    """Differentiate the full local axial source and include the kaon residue."""
    (f, L4, L5, L18, Lambda1, mass_up, mass_down,
     mass_strange), _ = decay_constants.local_projection()
    source, field_derivative = sp.symbols('source field_derivative', real=True)
    generator = previous.GENERATORS[6]
    vielbein = (2*source-field_derivative/f)*generator
    vacuum_spurion_plus = 2*sp.diag(mass_up, mass_down, mass_strange)
    lagrangian = (f**2*sp.trace(vielbein**2)/4
                  + L4*sp.trace(vielbein**2)*sp.trace(vacuum_spurion_plus)
                  + L5*sp.trace(vielbein**2*vacuum_spurion_plus)
                  + f**2*Lambda1*sp.trace(vielbein)**2/12
                  + L18*sp.trace(vielbein)*sp.trace(vielbein*vacuum_spurion_plus))
    current = sp.diff(lagrangian, source, field_derivative)
    kinetic = sp.diff(lagrangian, field_derivative, 2)
    zero = {L4: 0, L5: 0, L18: 0, Lambda1: 0}
    order = sp.Symbol('order')
    shifted = {coupling: order*coupling for coupling in zero}
    return sp.simplify(sp.series(
        ((current/current.subs(zero))/sp.sqrt(kinetic/kinetic.subs(zero))).subs(shifted),
        order, 0, 2).removeO().subs(order, 1))


def strict_nlo_physical_parameterization():
    """Expand the tree exchange using the derived local decay constants."""
    variables, local = decay_constants.local_projection()
    f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
    kaon_ratio = local['neutral_kaon'][0]
    pion_ratio = local['pion'][0]
    bookkeeping = sp.Symbol('order')
    shifts = {constant: bookkeeping*constant for constant in (L4, L5, L18, Lambda1)}
    ratio_squared = sp.series(((kaon_ratio/pion_ratio)**2).subs(shifts), bookkeeping, 0, 2)
    return variables, sp.simplify(ratio_squared.removeO().subs(bookkeeping, 1))


def axial_pole_exchange_check():
    """Expand two on-shell axial vertices, residue normalization and propagator."""
    mass, alp_mass, decay, mass_shift, decay_shift = sp.symbols(
        'm_K m_a f delta_m_sq delta_f', positive=True)
    order = sp.Symbol('order')
    physical_mass = mass + order*mass_shift/(2*mass)
    physical_mass_squared = mass**2 + order*mass_shift
    vertex = decay*(1+order*decay_shift)*physical_mass_squared
    direct = vertex**2/(physical_mass*(physical_mass_squared-alp_mass**2))
    direct = sp.series(direct, order, 0, 2).removeO().expand()
    expected = decay**2*mass**3/(mass**2-alp_mass**2) * (
        1+2*order*decay_shift+order*mass_shift*(sp.Rational(3, 2)/mass**2
                                                   -1/(mass**2-alp_mass**2)))
    return sp.simplify(direct-expected)


def strict_nlo_exchange_physical_parameters():
    """Re-express the local axial pole exchange in measured parameters.

    The PCAC checks separately establish the on-shell source; the result here
    concerns only its 1PR pole contribution away from degeneracy.
    """
    variables, local = decay_constants.local_projection()
    f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
    neutral_mass_squared = sp.Symbol('m_K0_squared', positive=True)
    pion_decay = sp.Symbol('f_pi', positive=True)
    alp_mass_squared = sp.Symbol('m_a_squared', nonnegative=True)
    order = sp.Symbol('order')
    pion_correction = local['pion'][0]-1
    kaon_correction = local['neutral_kaon'][0]-1
    # f = f_pi [1 - (f_pi/f - 1)] at strict NLO.
    expansion = (pion_decay**2 * (1-2*order*pion_correction)
                 * (1+2*order*kaon_correction)
                 * neutral_mass_squared**sp.Rational(3, 2)
                 / (neutral_mass_squared-alp_mass_squared))
    expansion = sp.series(expansion, order, 0, 2).removeO().subs(order, 1)
    return variables, sp.factor(expansion), neutral_mass_squared, pion_decay, alp_mass_squared


def strict_nlo_kaon_mass_substitution():
    """Expand in LO parameters and invert the independently projected mass shift."""
    local = neutral_kaon_local_operators()
    order = sp.Symbol('order')
    lo_mass_squared, physical_mass_squared, alp_mass_squared = sp.symbols(
        'm_K0_LO_squared m_K0_squared m_a_squared', positive=True)
    couplings = {name: sp.Symbol(name) for name in local}
    kinetic = sum(couplings[name]*value[0] for name, value in local.items())
    mass = sum(couplings[name]*value[1] for name, value in local.items())
    loop = previous.self_energy('nonet')
    mass_shift = (mass-lo_mass_squared*kinetic-loop['sigma_zero'][6, 6]
                  -lo_mass_squared*loop['sigma_one'][6, 6])
    pole = lo_mass_squared**sp.Rational(3, 2)/(lo_mass_squared-alp_mass_squared)
    expanded = pole+order*mass_shift*sp.diff(pole, lo_mass_squared)
    # Invert m_K0² = m_K0,LO² + mass_shift at strict NLO.
    replacement = physical_mass_squared-order*mass_shift.subs(
        lo_mass_squared, physical_mass_squared)
    physical = sp.series(expanded.subs(lo_mass_squared, replacement), order, 0, 2).removeO()
    return sp.simplify(physical.subs(order, 1)), physical_mass_squared, alp_mass_squared


def finite_decay_constant_ratio():
    """Strict NLO kaon-to-pion ratio including neutral-mixing logarithms."""
    variables, local = strict_nlo_physical_parameterization()
    previous_module, _, finite, scale, rotation, masses = decay_constants.finite_loop_projection()
    return variables, sp.expand(local+2*(finite['neutral_kaon']-finite['pion'])), scale, rotation, masses


def finite_physical_exchange():
    """Full strict-NLO 1PR pole after the decay-constant substitution."""
    variables, ratio, scale, rotation, masses = finite_decay_constant_ratio()
    physical_mass_squared, alp_mass_squared = sp.symbols('m_K0_squared m_a_squared', positive=True)
    pion_decay = sp.Symbol('f_pi', positive=True)
    invariant_axial = sp.Symbol('c_q_AP_ds', complex=True)
    alp_decay = sp.Symbol('f_a', positive=True)
    amplitude = (pion_decay**2*physical_mass_squared**sp.Rational(3, 2)
                 *invariant_axial**2*ratio/(alp_decay**2*(physical_mass_squared-alp_mass_squared)))
    return amplitude, (physical_mass_squared, alp_mass_squared, pion_decay, invariant_axial, alp_decay), variables


def direct_complex_pole_source(conjugate=False):
    """Project complex-state sources, including local terms and full tadpoles."""
    symbols, real = neutral_kaon_mixed_local_operators(6)
    _, imaginary = neutral_kaon_mixed_local_operators(7)
    local = neutral_kaon_local_operators()
    data = previous.self_energy('nonet')
    generator = previous.GENERATORS[6]
    _, loop_pseudoscalar = previous.mixed_tadpole_coefficients(data['tadpole'])
    source_entry = '12' if conjugate else '21'
    axial = sp.Symbol('axial_'+source_entry)
    pseudoscalar = sp.Symbol('pseudoscalar_'+source_entry)
    order = sp.Symbol('order')
    kaon_squared = previous.B_ZERO*(previous.MASS_DOWN+previous.MASS_STRANGE)
    couplings = {name: sp.Symbol(name) for name in real}
    substitutions = {symbols['f_pi']: previous.F_PI, symbols['f_a']: previous.F_A}
    for source in ('axial', 'pseudoscalar', 'scalar', 'vector'):
        substitutions[sp.Symbol(source+'_12')] = 0
        substitutions[sp.Symbol(source+'_21')] = 0
        substitutions[sp.Symbol(source+'_'+source_entry)] = {'axial': axial, 'pseudoscalar': pseudoscalar}.get(source, 0)
    phase = -sp.I if conjugate else sp.I
    mixed = sp.expand(sum(couplings[name]*(real[name]+phase*imaginary[name])
                          .subs(substitutions)/sp.sqrt(2) for name in real))
    kinetic = sum(couplings[name]*value[0] for name, value in local.items())
    mass = sum(couplings[name]*value[1] for name, value in local.items())
    mass_shift = mass-kaon_squared*kinetic-data['sigma_zero'][6, 6]-kaon_squared*data['sigma_one'][6, 6]
    loop_axial = neutral_kaon_axial_tadpole()+data['sigma_one'][6, 6]/2
    leading_pseudoscalar = 2*previous.F_PI*kaon_squared/previous.F_A
    loop_pseudoscalar_ratio = sp.trace(generator*loop_pseudoscalar[6])/leading_pseudoscalar
    physical_pole = kaon_squared+order*mass_shift
    source = (-sp.sqrt(2)*previous.F_PI/previous.F_A*axial*physical_pole
              +sp.sqrt(2)*previous.F_PI/previous.F_A*pseudoscalar*kaon_squared
              +order*(mixed.coeff(symbols['derivative_a'])*kaon_squared
                      +mixed.coeff(symbols['a'])
                      -sp.sqrt(2)*previous.F_PI/previous.F_A*axial*kaon_squared*loop_axial
                      +sp.sqrt(2)*previous.F_PI/previous.F_A*pseudoscalar*kaon_squared*loop_pseudoscalar_ratio))
    source *= 1-order*(kinetic+data['sigma_one'][6, 6])/2
    return sp.expand(sp.series(source, order, 0, 2).removeO()), mass_shift, axial, pseudoscalar, order


def direct_complex_physical_ratio_residual():
    """Derive the physical 1PR correction from the projected pole source."""
    source, mass_shift, axial, pseudoscalar, order = direct_complex_pole_source()
    kaon_squared = previous.B_ZERO*(previous.MASS_DOWN+previous.MASS_STRANGE)
    leading_source = source.coeff(order, 0)
    correction = sp.cancel(source.coeff(order)/leading_source)
    variables, local = decay_constants.local_projection()
    f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
    replacements = {f: previous.F_PI, mass_up: 2*previous.B_ZERO*previous.MASS_UP,
                    mass_down: 2*previous.B_ZERO*previous.MASS_DOWN,
                    mass_strange: 2*previous.B_ZERO*previous.MASS_STRANGE,
                    L4: sp.Symbol('L_4'), L5: sp.Symbol('L_5'),
                    L18: sp.Symbol('L_18'), Lambda1: sp.Symbol('Lambda_1')}
    _, _, loop = decay_constants.loop_projection()
    pion_correction = (local['pion'][0]-1).subs(replacements)+loop['pion']
    kaon_correction = (local['neutral_kaon'][0]-1).subs(replacements)+loop['neutral_kaon']
    # Removing the mass shift from the complex source and inverting f_pi gives
    # half the strict relative correction to the squared pole source.
    return sp.simplify(correction-mass_shift/kaon_squared-pion_correction
                       -(kaon_correction-pion_correction))


def direct_complex_finite_ratio_residual():
    """Substitute the full neutral spectral matrix into the projected source."""
    source, mass_shift, _, _, order = direct_complex_pole_source()
    kaon_squared = previous.B_ZERO*(previous.MASS_DOWN+previous.MASS_STRANGE)
    correction = sp.cancel(source.coeff(order)/source.coeff(order, 0))
    variables, local = decay_constants.local_projection()
    f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
    replacements = {f: previous.F_PI, mass_up: 2*previous.B_ZERO*previous.MASS_UP,
                    mass_down: 2*previous.B_ZERO*previous.MASS_DOWN,
                    mass_strange: 2*previous.B_ZERO*previous.MASS_STRANGE,
                    L4: sp.Symbol('L_4'), L5: sp.Symbol('L_5'),
                    L18: sp.Symbol('L_18'), Lambda1: sp.Symbol('Lambda_1')}
    _, data, finite, scale, rotation, masses = decay_constants.finite_loop_projection()
    neutral = rotation*sp.diag(*[mass/(16*sp.pi**2)*sp.log(mass/scale**2)
                                 for mass in masses])*rotation.T
    tadpole_values = sp.zeros(9)
    for row, label in enumerate((3, 8, 0)):
        for column, other in enumerate((3, 8, 0)):
            tadpole_values[label, other] = neutral[row, column]
    for label in (1, 2, 4, 5, 6, 7):
        mass = data['mass_matrix'][label, label]
        tadpole_values[label, label] = mass/(16*sp.pi**2)*sp.log(mass/scale**2)
    tadpoles = previous.tadpole_substitution(data['tadpole'], tadpole_values)
    pion_correction = (local['pion'][0]-1).subs(replacements)+finite['pion']
    direct_ratio = sp.expand(2*(correction-mass_shift/kaon_squared).subs(tadpoles)-2*pion_correction)
    _, finite_ratio, _, _, _ = finite_decay_constant_ratio()
    return sp.simplify(direct_ratio-(finite_ratio-1).subs(replacements))


def direct_transition_exchange_residual():
    """Form M12 from the two directly projected antikaon vertices."""
    source, mass_shift, axial, pseudoscalar, order = direct_complex_pole_source(conjugate=True)
    mass_squared = previous.B_ZERO*(previous.MASS_DOWN+previous.MASS_STRANGE)
    alp_squared = sp.Symbol('m_a_squared', nonnegative=True)
    leading_source = source.coeff(order, 0)
    vertex_correction = source.coeff(order)
    denominator = 2*sp.sqrt(mass_squared)*(mass_squared-alp_squared)
    leading_exchange = leading_source**2/denominator
    correction = (2*vertex_correction/leading_source
                  -mass_shift/(2*mass_squared)-mass_shift/(mass_squared-alp_squared))
    axial_correction, _, _ = derived_pole_source_corrections()
    physical_correction = (2*axial_correction+mass_shift*(sp.Rational(3, 2)/mass_squared
                                                          -1/(mass_squared-alp_squared)))
    return sp.simplify(leading_exchange*(correction-physical_correction))


class NeutralKaonLocalProjectionTests(unittest.TestCase):
    def test_direct_transition_exchange(self):
        self.assertEqual(direct_transition_exchange_residual(), 0)
    def test_conjugate_source_matches_leading_transition(self):
        source, _, axial, pseudoscalar, order = direct_complex_pole_source(conjugate=True)
        lo = leading_kaon.derive()
        expected = lo['antikaon_on_shell'].subs({lo['f']: previous.F_PI,
                    lo['fa']: previous.F_A, lo['B0']: previous.B_ZERO,
                    lo['md']: previous.MASS_DOWN, lo['ms']: previous.MASS_STRANGE,
                    lo['cav']: axial, lo['cpv']: pseudoscalar})
        self.assertEqual(sp.simplify(source.subs(order, 0)-expected), 0)
        kaon_source, _, _, _, _ = direct_complex_pole_source()
        self.assertEqual(sp.simplify(source-kaon_source.subs({sp.Symbol('axial_21'): axial,
                         sp.Symbol('pseudoscalar_21'): pseudoscalar})), 0)
    def test_direct_complex_finite_ratio(self):
        self.assertEqual(direct_complex_finite_ratio_residual(), 0)
    def test_direct_complex_source_physical_ratio(self):
        self.assertEqual(direct_complex_physical_ratio_residual(), 0)
    def test_direct_complex_source(self):
        source, mass_shift, axial, pseudoscalar, order = direct_complex_pole_source()
        axial_correction, _, _ = derived_pole_source_corrections()
        kaon_squared = previous.B_ZERO*(previous.MASS_DOWN+previous.MASS_STRANGE)
        expected = (-sp.sqrt(2)*previous.F_PI/previous.F_A*(axial-pseudoscalar)
                    *((kaon_squared+order*mass_shift)*(1+order*axial_correction)))
        expected = sp.series(expected, order, 0, 2).removeO().expand()
        self.assertEqual(sp.simplify(source-expected), 0)
    def test_finite_logs_in_physical_exchange(self):
        amplitude, symbols, variables = finite_physical_exchange()
        mass_squared, alp_mass_squared, pion_decay, axial, alp_decay = symbols
        _, _, finite, _, _, _ = decay_constants.finite_loop_projection()
        _, local = strict_nlo_physical_parameterization()
        factor = pion_decay**2*mass_squared**sp.Rational(3, 2)*axial**2/(alp_decay**2*(mass_squared-alp_mass_squared))
        difference = sp.expand(amplitude/factor-local)
        self.assertEqual(sp.expand(difference-2*(finite['neutral_kaon']-finite['pion'])), 0)

    def test_complex_source_projection_before_exchange(self):
        _, real = neutral_kaon_mixed_local_operators(6)
        _, imaginary = neutral_kaon_mixed_local_operators(7)
        for name in real:
            physical = sp.expand((real[name]+sp.I*imaginary[name])/sp.sqrt(2))
            for source in ('axial', 'pseudoscalar', 'scalar', 'vector'):
                self.assertEqual(physical.coeff(sp.Symbol(source+'_12')), 0)
                self.assertEqual(sp.simplify(physical.coeff(sp.Symbol(source+'_21'))
                                             -sp.sqrt(2)*real[name].coeff(sp.Symbol(source+'_21'))), 0)

    def test_strict_finite_decay_constant_ratio(self):
        variables, ratio, scale, rotation, masses = finite_decay_constant_ratio()
        f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
        data = previous.self_energy('nonet')
        identity = {rotation[i, j]: int(i == j) for i in range(3) for j in range(3)}
        isospin = {previous.MASS_DOWN: previous.MASS_UP}
        mass_map = {mass_up: 2*previous.B_ZERO*previous.MASS_UP,
                    mass_down: 2*previous.B_ZERO*previous.MASS_DOWN,
                    mass_strange: 2*previous.B_ZERO*previous.MASS_STRANGE,
                    f: previous.F_PI, L5: -3*sp.log(scale)/(128*sp.pi**2),
                    masses[0]: data['mass_matrix'][1, 1],
                    masses[1]: data['mass_matrix'][8, 8]}
        result = ratio.subs(identity).subs(mass_map).subs(isospin)
        self.assertEqual(sp.simplify(scale*sp.diff(result, scale)), 0)

    def test_integrated_complex_exchange(self):
        self.assertEqual(integrated_complex_exchange_residual(), 0)

    def test_integrated_local_and_loop_pole_source(self):
        self.assertEqual(integrated_pole_source_residual(), 0)

    def test_complex_neutral_kaon_mixed_sources(self):
        _, real_projection = neutral_kaon_mixed_local_operators(6)
        _, imaginary_projection = neutral_kaon_mixed_local_operators(7)
        for name in real_projection:
            for source_name in ('axial', 'pseudoscalar', 'scalar', 'vector'):
                down_strange = sp.Symbol(source_name+'_12')
                strange_down = sp.Symbol(source_name+'_21')
                real = real_projection[name]
                imaginary = imaginary_projection[name]
                self.assertEqual(sp.simplify(imaginary.coeff(down_strange)
                                             -sp.I*real.coeff(down_strange)), 0)
                self.assertEqual(sp.simplify(imaginary.coeff(strange_down)
                                             +sp.I*real.coeff(strange_down)), 0)

    def test_complex_neutral_kaon_state_normalization(self):
        """The real λ6 and λ7 components have identical quadratic blocks."""
        complex_kaon_rotation = sp.Matrix([[1, 1], [-sp.I, sp.I]])/sp.sqrt(2)
        for kinetic, mass in previous.local_matrices('nonet').values():
            for matrix in (kinetic, mass):
                block = matrix.extract([6, 7], [6, 7])
                rotated = sp.simplify(complex_kaon_rotation.conjugate().T*block*complex_kaon_rotation)
                self.assertEqual(sp.simplify(rotated-block[0, 0]*sp.eye(2)), sp.zeros(2))

    def test_strict_exchange_mass_substitution(self):
        result, mass_squared, alp_mass_squared = strict_nlo_kaon_mass_substitution()
        self.assertEqual(sp.simplify(result-mass_squared**sp.Rational(3, 2)
                                    /(mass_squared-alp_mass_squared)), 0)
        self.assertFalse(result.has(sp.Symbol('L_4'), sp.Symbol('L_5'),
                                    sp.Symbol('L_6'), sp.Symbol('L_8')))

    def test_strict_exchange_decay_constant_substitution(self):
        variables, result, mass_squared, pion_decay, alp_mass_squared = strict_nlo_exchange_physical_parameters()
        f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
        expected = pion_decay**2*mass_squared**sp.Rational(3, 2)/(mass_squared-alp_mass_squared)
        expected *= 1 + 4*L5*(mass_strange-mass_up)/f**2
        self.assertEqual(sp.simplify(result-expected), 0)
        self.assertFalse(result.has(L4, L18, Lambda1))

    def test_pseudoscalar_tadpole_pcac(self):
        self.assertEqual(neutral_kaon_pseudoscalar_tadpole_pcac(), 0)

    def test_local_pseudoscalar_pcac(self):
        self.assertEqual(neutral_kaon_local_pseudoscalar_pcac(), 0)

    def test_mixed_singlet_and_double_trace_terms(self):
        _, projections = neutral_kaon_mixed_local_operators()
        for name in ('L_7', 'L_18', 'L_25', 'Lambda_1', 'Lambda_2'):
            self.assertEqual(projections[name], 0)

    def test_mixed_axial_and_pseudoscalar_operators(self):
        symbols, projections = neutral_kaon_mixed_local_operators()
        for name in ('L_4', 'L_5'):
            self.assertNotEqual(projections[name].coeff(symbols['derivative_a']), 0)
        for name in ('L_6', 'L_8'):
            self.assertNotEqual(projections[name].coeff(symbols['a']), 0)

    def test_singlet_and_double_trace_terms(self):
        projected = neutral_kaon_local_operators()
        for name in ('L_7', 'L_18', 'L_25', 'Lambda_1', 'Lambda_2'):
            self.assertEqual(projected[name], (0, 0))

    def test_kinetic_and_mass_operators(self):
        projected = neutral_kaon_local_operators()
        for name in ('L_4', 'L_5'):
            self.assertNotEqual(projected[name][0], 0)
        for name in ('L_6', 'L_8'):
            self.assertNotEqual(projected[name][1], 0)

    def test_axial_tadpole_matches_current_and_residue(self):
        _, _, loops = decay_constants.loop_projection()
        self.assertEqual(sp.simplify(neutral_kaon_axial_tadpole()-loops['neutral_kaon']), 0)

    def test_axial_local_matches_decay_constant(self):
        _, local = decay_constants.local_projection()
        self.assertEqual(sp.simplify(neutral_kaon_axial_local()-local['neutral_kaon'][0]), 0)

    def test_strict_decay_constant_ratio(self):
        variables, ratio = strict_nlo_physical_parameterization()
        f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
        self.assertEqual(sp.simplify(ratio-(1+4*L5*(mass_strange-mass_up)/f**2)), 0)
        self.assertFalse(ratio.has(L4, L18, Lambda1))

    def test_decay_ratio_in_leading_meson_masses(self):
        variables, ratio = strict_nlo_physical_parameterization()
        f, L4, L5, L18, Lambda1, mass_up, mass_down, mass_strange = variables
        pion_mass_squared = (mass_up + mass_down)/2
        kaon_mass_squared = (mass_down + mass_strange)/2
        expected = 1 + 8*L5*(kaon_mass_squared-pion_mass_squared)/f**2
        self.assertEqual(sp.simplify(ratio-expected), 0)

    def test_on_shell_exchange_expansion(self):
        self.assertEqual(axial_pole_exchange_check(), 0)


if __name__ == '__main__':
    if '--test' in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        for name, (kinetic, mass) in neutral_kaon_local_operators().items():
            print(name + ' kinetic = ' + sp.latex(kinetic))
            print(name + ' mass squared = ' + sp.latex(mass))
        _, projections = neutral_kaon_mixed_local_operators()
        for name, projection in projections.items():
            print(name + ' mixed ALP and neutral-kaon term = ' + sp.latex(projection))
        _, _, finite, _, _, _ = decay_constants.finite_loop_projection()
        print('finite axial mixed tadpole with residue = ' + sp.latex(finite['neutral_kaon']))
