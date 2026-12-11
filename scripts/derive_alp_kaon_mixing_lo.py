#!/usr/bin/env python3
"""LO neutral-kaon ALP exchange; natural units. Run with --test for checks."""
import argparse
import unittest
import sympy as sp


def derive():
    a, K0, K0bar, f, fa, B0, md, ms = sp.symbols('a K^0 Kbar^0 f f_a B_0 m_d m_s', real=True)
    cap, cpa, cav, cpv = sp.symbols('c_A_sd c_P_sd c_A_ds c_P_ds')
    momentum_squared, mass_a_squared = sp.symbols('s m_a^2', real=True)
    mu = sp.Symbol('m_u', real=True)
    Phi = sp.Matrix([[0, 0, 0], [0, 0, sp.sqrt(2)*K0], [0, sp.sqrt(2)*K0bar, 0]])
    masses = sp.diag(mu, md, ms)
    pseudoscalar = sp.Matrix([[0, 0, 0], [0, 0, cpv], [0, cpa, 0]])
    scalar_ds, scalar_sd = sp.symbols('c_S_ds c_S_sd')
    scalar = sp.Matrix([[0, 0, 0], [0, 0, scalar_ds], [0, scalar_sd, 0]])
    identity = sp.eye(3)
    U = identity + sp.I*Phi/f - Phi**2/(2*f**2)
    Ud = identity - sp.I*Phi/f - Phi**2/(2*f**2)
    left = identity + sp.I*a*(scalar+pseudoscalar)/fa - a**2*(scalar+pseudoscalar)**2/(2*fa**2)
    right = identity - sp.I*a*(scalar-pseudoscalar)/fa - a**2*(scalar-pseudoscalar)**2/(2*fa**2)
    chi = 2*B0*left*masses*right
    left_dagger = identity + sp.I*a*(scalar-pseudoscalar)/fa - a**2*(scalar-pseudoscalar)**2/(2*fa**2)
    right_dagger = identity - sp.I*a*(scalar+pseudoscalar)/fa - a**2*(scalar+pseudoscalar)**2/(2*fa**2)
    chi_dagger = 2*B0*left_dagger*masses*right_dagger
    lagrangian_mass = sp.expand(f**2*sp.trace(chi*Ud+U*chi_dagger)/4)
    mass_squared = -lagrangian_mass.coeff(K0).coeff(K0bar).subs(a, 0)
    pseudoscalar_vertex = lagrangian_mass.coeff(a).coeff(K0).subs(K0bar, 0)
    # The derivative term follows from f² tr(u_mu u^mu)/4 with the
    # source normalization and linear vielbein in kinetic-block-alignment.md.
    axial = sp.Matrix([[0, 0, 0], [0, 0, cav], [0, cap, 0]])
    axial_vertex = -f*sp.diff(sp.trace(Phi*axial), K0)*momentum_squared/fa
    vertex = sp.factor(axial_vertex+pseudoscalar_vertex)
    on_shell = sp.factor(vertex.subs(momentum_squared, mass_squared))
    source = sp.factor(-sp.sqrt(2)*f*mass_squared*(cap-cpa)/fa)
    # The time-ordered definition in MartinCamalich:2020dfe has 1/(4 m_K).
    # Two indistinguishable insertions contract with the two external legs.
    exchange = sp.factor(2*on_shell**2/(4*sp.sqrt(mass_squared)*(mass_squared-mass_a_squared)))
    antikaon_mass_vertex = lagrangian_mass.coeff(a).coeff(K0bar).subs(K0, 0)
    antikaon_derivative_vertex = -f*sp.diff(sp.trace(Phi*axial), K0bar)*momentum_squared/fa
    antikaon_on_shell = sp.factor((antikaon_mass_vertex+antikaon_derivative_vertex).subs(momentum_squared, mass_squared))
    mixing_12 = sp.factor(antikaon_on_shell**2/(2*sp.sqrt(mass_squared)*(mass_squared-mass_a_squared)))
    gamma_12 = sp.S.Zero  # Stable ALP and m_a != m_K; Hermitian conjugate transitions.
    return locals()


def show(label, expression):
    print(label + ':\n' + sp.latex(expression) + '\n')


def second_order_transformed_spurion():
    left_generator, right_generator, chi_zero, chi_one, chi_two = [
        sp.MatrixSymbol(name, 3, 3) for name in ('delta_minus_kappa', 'delta_plus_kappa', 'chi0', 'chi1', 'chi2')]
    identity = sp.Identity(3)
    left = [identity, sp.I*left_generator, -left_generator**2/2]
    spurion = [chi_zero, chi_one, chi_two]
    right = [identity, -sp.I*right_generator, -right_generator**2/2]
    coefficient = sp.ZeroMatrix(3, 3)
    for i in range(3):
        for j in range(3-i):
            coefficient += left[i]*spurion[j]*right[2-i-j]
    return coefficient, left_generator, right_generator, chi_zero, chi_one, chi_two


def rotated_derivative_source():
    generator = sp.MatrixSymbol('delta_plus_or_minus_kappa', 3, 3)
    coupling = sp.MatrixSymbol('c_V_plus_or_minus_c_A', 3, 3)
    identity = sp.Identity(3)
    left = [identity, sp.I*generator, -generator**2/2]
    right = [identity, -sp.I*generator, -generator**2/2]
    coefficients = []
    for order in range(3):
        coefficient = sp.ZeroMatrix(3, 3)
        for i in range(order+1):
            coefficient += left[i]*coupling*right[order-i]
        coefficients.append(coefficient)
    coefficients[0] += generator
    return coefficients, generator, coupling


class Tests(unittest.TestCase):
    def test_decay_constant_dictionary_in_isospin_limit(self):
        charged, neutral, paper = sp.symbols('f_K_charged f_K_neutral f_K_MC')
        dictionary = sp.Eq(paper, sp.sqrt(2)*charged)
        self.assertEqual(dictionary.rhs.subs(charged, neutral), sp.sqrt(2)*neutral)
        self.assertNotEqual(dictionary.rhs, sp.sqrt(2)*neutral)

    def test_quark_current_coupling_dictionary(self):
        fa = sp.Symbol('f_a', nonzero=True)
        invariant_vector, invariant_axial = sp.symbols('c_q_VS_ds c_q_AP_ds')
        paper_vector, paper_axial = 2*invariant_vector, 2*invariant_axial
        self.assertEqual(paper_vector/(2*fa), invariant_vector/fa)
        self.assertEqual(paper_axial/(2*fa), invariant_axial/fa)

    def test_source(self):
        r = derive()
        self.assertEqual(sp.simplify(r['on_shell']-r['source']), 0)

    def test_pole_source_from_quark_mass_matrix(self):
        r = derive()
        axial_invariant = sp.Matrix([[0, 0, 0], [0, 0, 0],
                                     [0, r['cap']-r['cpa'], 0]])
        pole_source = -r['B0']*(r['masses']*axial_invariant+axial_invariant*r['masses'])
        projected = sp.diff(sp.trace(pole_source*r['Phi']), r['K0'])*r['f']/r['fa']
        self.assertEqual(sp.simplify(projected-r['on_shell']), 0)
        singlet = sp.Symbol('c_GA')*sp.eye(3)
        self.assertEqual(sp.diff(sp.trace(singlet*r['Phi']), r['K0']), 0)

    def test_linear_kaon_source_with_general_three_flavour_sources(self):
        r = derive()
        pseudoscalar_entries = sp.symbols('P0:9')
        scalar_entries = sp.symbols('S0:9')
        pseudoscalar = sp.Matrix(3, 3, pseudoscalar_entries)
        scalar = sp.Matrix(3, 3, scalar_entries)
        mass = r['masses']
        scalar_source = 2*r['B0']*(mass+sp.I*r['a']*(scalar*mass-mass*scalar)/r['fa'])
        pseudoscalar_source = 2*r['B0']*r['a']*(pseudoscalar*mass+mass*pseudoscalar)/r['fa']
        chi = scalar_source+sp.I*pseudoscalar_source
        chi_dagger = scalar_source-sp.I*pseudoscalar_source
        u = sp.eye(3)+sp.I*r['Phi']/r['f']
        u_dagger = sp.eye(3)-sp.I*r['Phi']/r['f']
        lagrangian = sp.expand(r['f']**2*sp.trace(chi*u_dagger+u*chi_dagger)/4)
        vertex = lagrangian.coeff(r['a']).coeff(r['K0'])
        expected = sp.sqrt(2)*r['B0']*r['f']*(r['md']+r['ms'])*pseudoscalar[2, 1]/r['fa']
        self.assertEqual(sp.simplify(vertex-expected), 0)

    def test_paper_axial_vertex_dictionary(self):
        r = derive()
        axial_scale = sp.Symbol('F_ds_A', nonzero=True)
        paper_decay_constant = sp.Symbol('f_K_MC')
        pseudoscalar = r['lagrangian_mass'].coeff(r['a']).coeff(r['K0bar']).subs(r['K0'], 0)
        axial = -r['f']*sp.diff(sp.trace(r['Phi']*r['axial']), r['K0bar'])*r['momentum_squared']/r['fa']
        vertex = sp.factor((pseudoscalar+axial).subs(r['momentum_squared'], r['mass_squared']))
        vertex = vertex.subs(r['cav'], r['cpv']+r['fa']/axial_scale)
        expected = -paper_decay_constant*r['mass_squared']/axial_scale
        self.assertEqual(sp.simplify(vertex-expected.subs(paper_decay_constant, sp.sqrt(2)*r['f'])), 0)

    def test_axial_shift(self):
        r = derive()
        shift_sd, shift_ds = sp.symbols('kappa_sd kappa_ds')
        self.assertEqual(sp.simplify(r['on_shell'].subs({r['cap']:r['cap']+shift_sd, r['cpa']:r['cpa']+shift_sd})-r['on_shell']), 0)
        self.assertEqual(sp.simplify(r['antikaon_on_shell'].subs({r['cav']:r['cav']+shift_ds, r['cpv']:r['cpv']+shift_ds})-r['antikaon_on_shell']), 0)

    def test_linear_field_redefinition_and_contact(self):
        s, kaon_mass_squared, alp_mass_squared = sp.symbols('s m_K_squared m_a_squared')
        mixing, shift = sp.symbols('mixing shift')
        inverse = sp.Matrix([[s-kaon_mass_squared, mixing], [mixing, s-alp_mass_squared]])
        transformation = sp.Matrix([[1, shift], [0, 1]])
        transformed = transformation.T * inverse * transformation
        self.assertEqual(sp.expand(transformed.det()-inverse.det()), 0)
        recovered = transformation*transformed.inv()*transformation.T
        self.assertEqual((recovered-inverse.inv()).applyfunc(sp.simplify), sp.zeros(2))
        self.assertEqual(transformed[0, 1].subs(s, kaon_mass_squared), mixing)
        self.assertEqual(sp.expand(transformed[1, 1]-(s-alp_mass_squared)
                                   - 2*mixing*shift - shift**2*(s-kaon_mass_squared)), 0)
        # A meson shift changes the mixed source only by its inverse free propagator.
        self.assertEqual(sp.simplify(transformed[0, 1]-mixing-shift*(s-kaon_mass_squared)), 0)

    def test_two_alp_two_meson_vertex_loop_counting(self):
        bilinear_vertices, cubic_vertices, quartic_vertices = sp.symbols('V_2 V_3 V_4', integer=True, nonnegative=True)
        internal_lines = (2*bilinear_vertices+3*cubic_vertices+4*quartic_vertices-2)/2
        loops = sp.expand(internal_lines-bilinear_vertices-cubic_vertices-quartic_vertices+1)
        self.assertEqual(loops, cubic_vertices/2+quartic_vertices)
        self.assertTrue((loops.subs(quartic_vertices, 1)>=1) == sp.true)

    def test_noncommuting_rotation_of_derivative_sources(self):
        # R† C R at first order in a/f_a determines the induced a∂a term.
        rotation_parameter = sp.Symbol('a_over_f_a', real=True)
        vector_coupling, axial_coupling, vector_shift, axial_shift = sp.symbols(
            'c_V c_A delta kappa', real=True)
        vector_generator = sp.Matrix([[0, 1], [1, 0]])
        axial_generator = sp.Matrix([[1, 0], [0, -1]])
        for chirality in (-1, 1):
            coupling = vector_coupling*vector_generator + chirality*axial_coupling*axial_generator
            generator = vector_shift*vector_generator + chirality*axial_shift*axial_generator
            rotation = sp.eye(2)+sp.I*rotation_parameter*generator-rotation_parameter**2*generator**2/2
            rotated = rotation.conjugate().T*coupling*rotation
            first_order = rotated.applyfunc(lambda entry: sp.expand(entry).coeff(rotation_parameter))
            expected = sp.I*(coupling*generator-generator*coupling)
            self.assertEqual((first_order-expected).applyfunc(sp.simplify), sp.zeros(2))
            self.assertNotEqual(first_order, sp.zeros(2))

    def test_general_rotated_derivative_source(self):
        coefficients, generator, coupling = rotated_derivative_source()
        expected_first = sp.I*(generator*coupling-coupling*generator)
        expected_second = generator*coupling*generator-(generator**2*coupling+coupling*generator**2)/2
        self.assertEqual((coefficients[1]-expected_first).expand().doit(), sp.ZeroMatrix(3, 3))
        self.assertEqual((coefficients[2]-expected_second).expand().doit(), sp.ZeroMatrix(3, 3))

    def test_exponential_spurion_shift_requires_commutator(self):
        x, scalar_coupling, vector_shift = sp.symbols('a_over_f_a c_S delta', real=True)
        scalar = scalar_coupling*sp.Matrix([[0, 1], [1, 0]])
        shift = vector_shift*sp.diag(1, -1)
        exponential_scalar = sp.eye(2)+sp.I*x*scalar-x**2*scalar**2/2
        exponential_shift = sp.eye(2)+sp.I*x*shift-x**2*shift**2/2
        naive = sp.eye(2)+sp.I*x*(scalar+shift)-x**2*(scalar+shift)**2/2
        difference = (exponential_shift*exponential_scalar-naive).applyfunc(
            lambda entry: sp.expand(entry).coeff(x, 2))
        self.assertEqual((difference+(shift*scalar-scalar*shift)/2).applyfunc(sp.simplify), sp.zeros(2))
        self.assertNotEqual(difference, sp.zeros(2))

    def test_covariant_derivative_under_finite_chiral_rotation(self):
        # Exact noncommuting left and right rotations in three flavours.
        x = sp.Symbol('a_over_f_a', real=True)
        entries = sp.symbols('U0:9 dU0:9')
        meson = sp.Matrix(3, 3, entries[:9])
        derivative_meson = sp.Matrix(3, 3, entries[9:])
        left_source = sp.Matrix([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
        right_source = sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 1], [0, 1, 0]])
        left_rotation = sp.Matrix([[sp.cos(x), sp.I*sp.sin(x), 0],
                                   [sp.I*sp.sin(x), sp.cos(x), 0], [0, 0, 1]])
        right_rotation = sp.diag(sp.exp(2*sp.I*x), sp.exp(-2*sp.I*x), 1)
        left_inverse = left_rotation.conjugate().T
        right_inverse = right_rotation.conjugate().T
        transformed_meson = right_rotation*meson*left_inverse
        transformed_derivative = (right_rotation.diff(x)*meson*left_inverse
                                  + right_rotation*derivative_meson*left_inverse
                                  + right_rotation*meson*left_inverse.diff(x))
        transformed_left = left_rotation*left_source*left_inverse - sp.I*left_rotation.diff(x)*left_inverse
        transformed_right = right_rotation*right_source*right_inverse - sp.I*right_rotation.diff(x)*right_inverse
        transformed_covariant = transformed_derivative-sp.I*transformed_right*transformed_meson+sp.I*transformed_meson*transformed_left
        original_covariant = derivative_meson-sp.I*right_source*meson+sp.I*meson*left_source
        self.assertEqual((transformed_covariant-right_rotation*original_covariant*left_inverse).applyfunc(sp.simplify), sp.zeros(3))

    def test_covariant_derivative_for_arbitrary_chiral_rotations(self):
        right, left, meson, derivative_right, derivative_left, derivative_meson, left_source, right_source = [
            sp.MatrixSymbol(name, 3, 3) for name in ('R', 'L', 'U', 'dR', 'dL', 'dU', 'l', 'r')]
        right_inverse, left_inverse = right**-1, left**-1
        transformed_meson = right*meson*left_inverse
        transformed_derivative = (derivative_right*meson*left_inverse
                                  + right*derivative_meson*left_inverse
                                  - right*meson*left_inverse*derivative_left*left_inverse)
        transformed_right_source = right*right_source*right_inverse-sp.I*derivative_right*right_inverse
        transformed_left_source = left*left_source*left_inverse-sp.I*derivative_left*left_inverse
        difference = (transformed_derivative-sp.I*transformed_right_source*transformed_meson
                      + sp.I*transformed_meson*transformed_left_source
                      - right*(derivative_meson-sp.I*right_source*meson+sp.I*meson*left_source)*left_inverse)
        self.assertEqual(difference.expand().doit(), sp.ZeroMatrix(3, 3))

    def test_mass_spurion_covariance_for_arbitrary_chiral_rotations(self):
        right, left, spurion, inverse_meson = [sp.MatrixSymbol(name, 3, 3)
                                               for name in ('R', 'L', 'chi', 'Udagger')]
        transformed_product = (right*spurion*left**-1)*(left*inverse_meson*right**-1)
        self.assertEqual(transformed_product.doit(), right*spurion*inverse_meson*right**-1)
        first = sp.MatrixSymbol('first', 3, 3)
        second = sp.MatrixSymbol('second', 3, 3)
        trace_commutator = sum(first[i, j]*second[j, i]-second[i, j]*first[j, i]
                               for i in range(3) for j in range(3))
        self.assertEqual(sp.expand(trace_commutator), 0)

    def test_second_order_transformed_mass_spurion(self):
        coefficient, left_generator, right_generator, chi_zero, chi_one, chi_two = second_order_transformed_spurion()
        expected = (chi_two+sp.I*left_generator*chi_one-sp.I*chi_one*right_generator
                    +left_generator*chi_zero*right_generator
                    -left_generator**2*chi_zero/2-chi_zero*right_generator**2/2)
        self.assertEqual((coefficient-expected).expand().doit(), sp.ZeroMatrix(3, 3))

    def test_exchange(self):
        r = derive()
        expected = r['f']**2*r['mass_squared']**sp.Rational(3, 2)*(r['cap']-r['cpa'])**2/(r['fa']**2*(r['mass_squared']-r['mass_a_squared']))
        self.assertEqual(sp.simplify(r['exchange']-expected), 0)
        expected_12 = r['f']**2*r['mass_squared']**sp.Rational(3, 2)*(r['cav']-r['cpv'])**2/(r['fa']**2*(r['mass_squared']-r['mass_a_squared']))
        self.assertEqual(sp.simplify(r['mixing_12']-expected_12), 0)
        self.assertEqual(r['gamma_12'], 0)

    def test_axial_coupling_dictionary_in_exchange(self):
        r = derive()
        axial_scale = sp.Symbol('F_sd_A', nonzero=True)
        coupling = sp.Symbol('c_q_AP_sd')
        expression = r['exchange'].subs(r['cap'], coupling+r['cpa'])
        expression = expression.subs(coupling, r['fa']/axial_scale)
        expected = r['f']**2*r['mass_squared']**sp.Rational(3, 2)/(axial_scale**2*(r['mass_squared']-r['mass_a_squared']))
        self.assertEqual(sp.simplify(expression-expected), 0)

    def test_absorptive_part_of_stable_tree_exchange(self):
        coupling = sp.Symbol('c_q_AP_ds')
        real_exchange_factor = sp.Symbol('real_exchange_factor', real=True)
        hamiltonian_12 = coupling**2*real_exchange_factor
        hamiltonian_21 = sp.conjugate(coupling)**2*real_exchange_factor
        gamma_12 = sp.I*(hamiltonian_12-sp.conjugate(hamiltonian_21))
        self.assertEqual(sp.simplify(gamma_12), 0)

    def test_scalar_source_no_bilinear(self):
        r = derive()
        self.assertEqual(sp.diff(r['pseudoscalar_vertex'], r['scalar_ds']), 0)
        self.assertEqual(sp.diff(r['pseudoscalar_vertex'], r['scalar_sd']), 0)

    def test_quadratic_spurion_vertex_in_restricted_sector(self):
        r = derive()
        coefficient = r['lagrangian_mass'].coeff(r['a'], 2).coeff(r['K0']).coeff(r['K0bar'])
        expected = 2*r['B0']*(r['md']+r['ms'])*r['cpv']*r['cpa']/r['fa']**2
        self.assertEqual(sp.simplify(coefficient-expected), 0)
        self.assertEqual(r['lagrangian_mass'].coeff(r['a'], 2).coeff(r['K0'], 2), 0)

    def test_antikaon_rephasing(self):
        mass, mixing, mixing_conjugate = sp.symbols('H_11 H_12 H_21')
        amplitude, amplitude_bar = sp.symbols('A_0 Abar_0')
        p, q = sp.symbols('p q')
        hamiltonian = sp.Matrix([[mass, mixing], [mixing_conjugate, mass]])
        phase = sp.diag(1, -1)
        transformed = phase*hamiltonian*phase
        self.assertEqual(transformed[0, 1], -mixing)
        self.assertEqual(hamiltonian.charpoly().as_expr(), transformed.charpoly().as_expr())
        decay = sp.Matrix([[amplitude, amplitude_bar]])
        short = sp.Matrix([p, q])
        long = sp.Matrix([p, -q])
        self.assertEqual((decay*short)[0], (decay*phase*phase*short)[0])
        self.assertEqual((decay*long)[0], (decay*phase*phase*long)[0])
        cp_phase = sp.Symbol('CP_phase', nonzero=True)
        cp = sp.Matrix([[0, 1/cp_phase], [cp_phase, 0]])
        transformed_cp = phase*cp*phase
        self.assertEqual(transformed_cp[1, 0], -cp_phase)
        self.assertEqual(transformed_cp**2, sp.eye(2))

    def test_arbitrary_rephasing_of_decay_ratio(self):
        phase_kaon, phase_antikaon = sp.symbols('phase_kaon phase_antikaon', nonzero=True)
        amplitude, amplitude_bar, p, q = sp.symbols('A_0 Abar_0 p q')
        basis = sp.diag(phase_kaon, phase_antikaon)
        decay = sp.Matrix([[amplitude, amplitude_bar]])
        short = sp.Matrix([p, q])
        long = sp.Matrix([p, -q])
        ratio = (decay*long)[0]/(decay*short)[0]
        transformed_ratio = ((decay*basis)*(basis.inv()*long))[0]/((decay*basis)*(basis.inv()*short))[0]
        self.assertEqual(sp.simplify(ratio-transformed_ratio), 0)
        self.assertNotEqual(sp.simplify((p-q)/(p+q) - (p/phase_kaon-q/phase_antikaon)/(p/phase_kaon+q/phase_antikaon)), 0)

    def test_mixing_eigenvalues_and_phase_covariance(self):
        diagonal = sp.Symbol('H_11')
        mass_12, width_12 = sp.symbols('M_12 Gamma_12')
        hamiltonian = sp.Matrix([[diagonal, mass_12-sp.I*width_12/2],
                                 [sp.conjugate(mass_12)-sp.I*sp.conjugate(width_12)/2, diagonal]])
        phase = sp.diag(1, -1)
        transformed = phase*hamiltonian*phase
        transformed_mass = (transformed[0, 1]+sp.conjugate(transformed[1, 0]))/2
        transformed_width = sp.I*(transformed[0, 1]-sp.conjugate(transformed[1, 0]))
        self.assertEqual(sp.simplify(transformed_mass+mass_12), 0)
        self.assertEqual(sp.simplify(transformed_width+width_12), 0)
        eigenvalue_offset = sp.sqrt(hamiltonian[0, 1]*hamiltonian[1, 0])
        transformed_offset = sp.sqrt(transformed[0, 1]*transformed[1, 0])
        self.assertEqual(sp.simplify(2*sp.re(eigenvalue_offset)-2*sp.re(transformed_offset)), 0)
        self.assertEqual(sp.simplify((hamiltonian-(diagonal+eigenvalue_offset)*sp.eye(2)).det()), 0)
        self.assertEqual(sp.simplify((transformed-(diagonal+eigenvalue_offset)*sp.eye(2)).det()), 0)
        self.assertEqual(sp.simplify((hamiltonian-(diagonal-eigenvalue_offset)*sp.eye(2)).det()), 0)

    def test_derived_hamiltonian_mass_difference_under_rephasing(self):
        r = derive()
        diagonal = sp.Symbol('H_11')
        standard_model_mass, standard_model_width = sp.symbols('M_12_SM Gamma_12_SM')
        mass_12 = standard_model_mass+r['mixing_12']
        width_12 = standard_model_width+r['gamma_12']
        hamiltonian = sp.Matrix([[diagonal, mass_12-sp.I*width_12/2],
                                 [sp.conjugate(mass_12)-sp.I*sp.conjugate(width_12)/2, diagonal]])
        phase = sp.diag(1, -1)
        transformed = phase*hamiltonian*phase
        mass_difference = 2*sp.re(sp.sqrt(hamiltonian[0, 1]*hamiltonian[1, 0]))
        transformed_difference = 2*sp.re(sp.sqrt(transformed[0, 1]*transformed[1, 0]))
        self.assertEqual(sp.simplify(transformed_difference-mass_difference), 0)
        self.assertEqual(sp.simplify((transformed[0, 1]+sp.conjugate(transformed[1, 0]))/2+mass_12), 0)
        self.assertEqual(sp.simplify(sp.I*(transformed[0, 1]-sp.conjugate(transformed[1, 0]))+width_12), 0)

    def test_cp_and_decay_phase_in_two_pion_ratio(self):
        p, q, amplitude = sp.symbols('p q A_0', nonzero=True)
        # CP|K0> = -|Kbar0>; an isospin-zero CP-even final state with
        # negligible direct CP violation has Abar_0 = -A_0 in this convention.
        decay = sp.Matrix([[amplitude, -amplitude]])
        short = sp.Matrix([p, q])
        long = sp.Matrix([p, -q])
        cp = sp.Matrix([[0, -1], [-1, 0]])
        self.assertEqual(cp*sp.Matrix([1, -1]), sp.Matrix([1, -1]))
        ratio = sp.factor((decay*long)[0]/(decay*short)[0])
        phase = sp.diag(1, -1)
        transformed_ratio = sp.factor((decay*phase*phase*long)[0]/(decay*phase*phase*short)[0])
        self.assertEqual(sp.simplify(ratio-(p+q)/(p-q)), 0)
        self.assertEqual(sp.simplify(ratio-transformed_ratio), 0)
        self.assertEqual(phase*cp*phase, sp.Matrix([[0, 1], [1, 0]]))

    def test_decay_ratio_from_derived_hamiltonian(self):
        r = derive()
        standard_model_mass, standard_model_width = sp.symbols('M_12_SM Gamma_12_SM')
        amplitude = sp.Symbol('A_0', nonzero=True)
        mass_12 = standard_model_mass+r['mixing_12']
        width_12 = standard_model_width+r['gamma_12']
        hamiltonian_12 = mass_12-sp.I*width_12/2
        hamiltonian_21 = sp.conjugate(mass_12)-sp.I*sp.conjugate(width_12)/2
        root = sp.sqrt(hamiltonian_12*hamiltonian_21)
        short = sp.Matrix([1, -root/hamiltonian_12])
        long = sp.Matrix([1, root/hamiltonian_12])
        decay = sp.Matrix([[amplitude, -amplitude]])
        phase = sp.diag(1, -1)
        ratio = (decay*long)[0]/(decay*short)[0]
        transformed_ratio = (decay*phase*phase*long)[0]/(decay*phase*phase*short)[0]
        self.assertEqual(sp.simplify(ratio-transformed_ratio), 0)
        self.assertEqual(sp.simplify((sp.Matrix([[0, hamiltonian_12], [hamiltonian_21, 0]])*short+root*short)[1]), 0)

    def test_external_state_contractions(self):
        annihilation = sp.Matrix([[0, 1, 0], [0, 0, sp.sqrt(2)], [0, 0, 0]])
        identity = sp.eye(3)
        annihilate_kaon = sp.kronecker_product(annihilation, identity)
        annihilate_antikaon = sp.kronecker_product(identity, annihilation)
        kaon_field = annihilate_kaon + annihilate_antikaon.T
        antikaon_field = annihilate_antikaon + annihilate_kaon.T
        vacuum = sp.zeros(9, 1)
        vacuum[0] = 1
        kaon = annihilate_kaon.T*vacuum
        antikaon = annihilate_antikaon.T*vacuum
        self.assertEqual((kaon.T*antikaon_field**2*antikaon)[0], 2)
        self.assertEqual((kaon.T*kaon_field**2*antikaon)[0], 0)
        self.assertEqual((antikaon.T*kaon_field**2*kaon)[0], 2)

    def test_time_ordered_exchange_normalization(self):
        mass, momentum_squared, alp_mass_squared = sp.symbols('m_K s m_a_squared', real=True, nonzero=True)
        vertex = sp.Symbol('vertex')
        propagator = sp.I/(momentum_squared-alp_mass_squared)
        correlator = -sp.I*2*vertex**2*propagator/(4*mass)
        self.assertEqual(sp.simplify(correlator-vertex**2/(2*mass*(momentum_squared-alp_mass_squared))), 0)

    def test_derivative_interaction_hamiltonian_contact(self):
        alp_velocity, canonical_momentum, kaon_field, coupling = sp.symbols(
            'partial_0_a pi_a K0 mixing', real=True)
        lagrangian = alp_velocity**2/2 + coupling*kaon_field*alp_velocity
        momentum = sp.diff(lagrangian, alp_velocity)
        velocity = sp.solve(sp.Eq(canonical_momentum, momentum), alp_velocity)[0]
        hamiltonian = sp.expand((canonical_momentum*alp_velocity-lagrangian).subs(alp_velocity, velocity))
        expected = (canonical_momentum-coupling*kaon_field)**2/2
        self.assertEqual(sp.expand(hamiltonian-expected), 0)
        self.assertEqual(hamiltonian.coeff(coupling, 2), kaon_field**2/2)

    def test_equal_time_contact_cancellation(self):
        energy, momentum_squared, alp_mass_squared, coupling = sp.symbols(
            'p_0 p_squared m_a_squared mixing', real=True)
        propagator_denominator = momentum_squared-alp_mass_squared
        # T(pi_a pi_a) is the twice-differentiated Feynman propagator minus iδ⁴.
        momentum_correlator = sp.I*energy**2/propagator_denominator-sp.I
        double_insertion = (-sp.I)**2*coupling**2*momentum_correlator/2
        hamiltonian_contact = -sp.I*coupling**2/2
        covariant_result = -sp.I*coupling**2*energy**2/(2*propagator_denominator)
        self.assertEqual(sp.simplify(double_insertion+hamiltonian_contact-covariant_result), 0)

    def test_vector_vielbein_has_no_mixed_bilinear(self):
        r = derive()
        derivative_a, derivative_K0, derivative_K0bar = sp.symbols('partial_a partial_K0 partial_K0bar')
        cv, cvbar = sp.symbols('c_V_ds c_V_sd')
        derivative_Phi = sp.Matrix([[0, 0, 0], [0, 0, sp.sqrt(2)*derivative_K0], [0, sp.sqrt(2)*derivative_K0bar, 0]])
        vector = sp.Matrix([[0, 0, 0], [0, 0, cvbar], [0, cv, 0]])
        # Linear commutator term in the vielbein, as in Appendix A.
        vielbein = -derivative_Phi/r['f'] - sp.I*derivative_a*(r['Phi']*vector-vector*r['Phi'])/(r['f']*r['fa'])
        kinetic = sp.expand(r['f']**2*sp.trace(vielbein*vielbein)/4)
        mixed = kinetic.coeff(derivative_a).coeff(derivative_K0).subs({r['K0']: 0, r['K0bar']: 0})
        self.assertEqual(mixed, 0)

    def test_derivative_source_and_no_axial_vector_exchange(self):
        r = derive()
        derivative_a, derivative_kaon, derivative_antikaon = sp.symbols('partial_a partial_K0 partial_K0bar')
        vector_ds, vector_sd = sp.symbols('c_V_ds c_V_sd')
        derivative_meson = sp.Matrix([[0, 0, 0], [0, 0, sp.sqrt(2)*derivative_kaon],
                                      [0, sp.sqrt(2)*derivative_antikaon, 0]])
        vector = sp.Matrix([[0, 0, 0], [0, 0, vector_ds], [0, vector_sd, 0]])
        vielbein = (-derivative_meson/r['f'] + 2*derivative_a*r['axial']/r['fa']
                    -sp.I*derivative_a*(r['Phi']*vector-vector*r['Phi'])/(r['f']*r['fa']))
        kinetic = sp.expand(r['f']**2*sp.trace(vielbein*vielbein)/4)
        mixed = kinetic.coeff(derivative_a).coeff(derivative_kaon).subs({r['K0']: 0, r['K0bar']: 0})
        self.assertEqual(sp.simplify(mixed+sp.sqrt(2)*r['f']*r['cap']/r['fa']), 0)
        self.assertEqual(sp.diff(mixed, vector_ds), 0)
        self.assertEqual(sp.diff(mixed, vector_sd), 0)
        self.assertEqual(sp.diff(sp.expand(mixed**2), r['cap'], vector_ds), 0)
        delta_ds, delta_sd = sp.symbols('delta_ds delta_sd')
        combined_source = mixed+r['pseudoscalar_vertex']
        shifted_source = combined_source.subs({vector_ds: vector_ds+delta_ds,
                                               vector_sd: vector_sd+delta_sd,
                                               r['scalar_ds']: r['scalar_ds']+delta_ds,
                                               r['scalar_sd']: r['scalar_sd']+delta_sd}, simultaneous=True)
        self.assertEqual(sp.simplify(shifted_source-combined_source), 0)

    def test_derivative_source_with_general_three_flavour_sources(self):
        r = derive()
        axial = sp.Matrix(3, 3, sp.symbols('A0:9'))
        vector = sp.Matrix(3, 3, sp.symbols('V0:9'))
        derivative_a, derivative_kaon, derivative_antikaon = sp.symbols('partial_a partial_K0 partial_K0bar')
        derivative_meson = sp.Matrix([[0, 0, 0], [0, 0, sp.sqrt(2)*derivative_kaon],
                                      [0, sp.sqrt(2)*derivative_antikaon, 0]])
        vielbein = (-derivative_meson/r['f']+2*derivative_a*axial/r['fa']
                    -sp.I*derivative_a*(r['Phi']*vector-vector*r['Phi'])/(r['f']*r['fa']))
        kinetic = sp.expand(r['f']**2*sp.trace(vielbein*vielbein)/4)
        mixed = kinetic.coeff(derivative_a).coeff(derivative_kaon).subs({r['K0']: 0, r['K0bar']: 0})
        self.assertEqual(sp.simplify(mixed+sp.sqrt(2)*r['f']*axial[2, 1]/r['fa']), 0)

    def test_vector_source_two_alp_two_kaon_vertex(self):
        r = derive()
        vector_ds, vector_sd, derivative_a = sp.symbols('c_V_ds c_V_sd partial_a')
        vector = sp.Matrix([[0, 0, 0], [0, 0, vector_ds], [0, vector_sd, 0]])
        vielbein = -sp.I*derivative_a*(r['Phi']*vector-vector*r['Phi'])/(r['f']*r['fa'])
        lagrangian = sp.expand(r['f']**2*sp.trace(vielbein*vielbein)/4)
        coefficient = sp.factor(lagrangian.coeff(derivative_a, 2).coeff(r['K0'], 2))
        self.assertEqual(sp.simplify(coefficient+vector_sd**2/r['fa']**2), 0)



if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--test', action='store_true')
    arguments = parser.parse_args()
    if arguments.test:
        unittest.main(argv=[__file__])
    else:
        result = derive()
        print('Natural units; leading chiral order, tree-level exchange, m_a != m_K.')
        for name in ('lagrangian_mass', 'mass_squared', 'pseudoscalar_vertex', 'axial_vertex', 'on_shell', 'source', 'exchange', 'mixing_12', 'gamma_12'):
            show(name, result[name])
        show('quadratic_mass_spurion', result['chi'].applyfunc(lambda entry: sp.expand(entry).coeff(result['a'], 2)))
        show('quadratic_spurion_kaon_vertex', result['lagrangian_mass'].coeff(result['a'], 2).coeff(result['K0']).coeff(result['K0bar']))
        show('quadratic_transformed_mass_spurion', second_order_transformed_spurion()[0])
        show('linear_rotated_derivative_source', rotated_derivative_source()[0][1])
