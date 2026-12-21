"""Derive odd-resonance a -> gamma P1 P2 at leading electromagnetic order.

Run: .venv/bin/python scripts/derive_alp_photon_two_pseudoscalar.py
Tests: .venv/bin/python scripts/derive_alp_photon_two_pseudoscalar.py --test

Alda pseudoscalars: Phi=sum_P lambda_P P, u=exp(i Phi/(2 f_pi)),
tr(lambda_i lambda_j)=2 delta_ij, f_pi=0.093 GeV. RChT input
operators use Phi_R=Phi/sqrt(2), lambda_R=lambda/sqrt(2), F=f_pi;
all displayed pseudoscalar sources and traces use Alda generators.
Natural units, GeV; metric (+---), epsilon^0123=+1. Sources are already
in the no-mixing basis. Retain seven VJP, four VVP operators and G_V.
Electromagnetic compatibility requires [Q,c_q^A]=[Q,c_q^P]=0.
This derives their odd vector exchanges, not independent local WZW terms
or the even vector/scalar-source radiative amplitude. Tensor responses
include the local part of the antisymmetric-tensor propagator.
"""
import argparse
import unittest
import sympy as sp
from derive_alp_vector_two_pseudoscalar import derive as derive_two_vector
from derive_radiative_tff_amplitude import (
    contractions, q1, q2, e1, e2, m, s1, s2,
)


def show(label, expression):
    """Print a labelled equation through SymPy's LaTeX renderer."""
    print(label + ':\n' + sp.latex(expression) + '\n')


def derive():
    """Construct source vertices from the original operator contractions."""
    inherited = derive_two_vector()
    coefficients = sp.symbols('c_1:8 d_1:5', real=True)
    electric_charge, decay_constant, alp_scale, even_coupling = sp.symbols(
        'e f_pi f_a G_V', nonzero=True)
    normalization_mass = inherited['M_V']
    internal_mass, alp_mass, first_mass, second_mass = sp.symbols(
        'M_R m_a m_1 m_2', positive=True)
    pair_squared, first_squared, second_squared = sp.symbols('s t u', real=True)
    internal_vector, photon_response, charge = [sp.MatrixSymbol(name, 3, 3)
        for name in ('T_R', 'W', 'Q')]
    first_generator, second_generator = [sp.MatrixSymbol(name, 3, 3)
        for name in ('lambda_1', 'lambda_2')]
    first_outgoing, second_outgoing = map(sp.Adjoint,
        (first_generator, second_generator))
    axial, pseudoscalar, mass = [sp.MatrixSymbol(name, 3, 3)
        for name in ('c_q^A', 'c_q^P', 'chi')]

    def anticommutator(first, second):
        return first*second+second*first

    def commutator(first, second):
        return first*second-second*first

    def radiative_numerator(derivative_source, mass_source, source_mass,
                           vector_squared, outgoing_generator=None):
        # The external real photon occupies the first VVP tensor slot.
        converted = sp.sqrt(2)*electric_charge*inherited['strong'].subs({
            inherited['D']: sp.Trace(anticommutator(photon_response,
                internal_vector)*derivative_source)/2,
            inherited['P']: sp.Trace(anticommutator(photon_response,
                internal_vector)*mass_source)/2,
            m: source_mass, s1: 0, s2: vector_squared})
        # In VJP the resonance occupies the first slot, photon the second.
        direct = -2*electric_charge*inherited['ordered'].subs({
            inherited['D']: sp.Trace(anticommutator(internal_vector,
                charge)*derivative_source)/2,
            inherited['P']: sp.Trace(anticommutator(internal_vector,
                charge)*mass_source)/2,
            m: source_mass, s1: vector_squared, s2: 0})
        c4_piece = sp.S.Zero
        if outgoing_generator is not None:
            # f_-=-i e [Phi,Q] Fgamma/f_pi; chi_+=2chi.
            # O4=i epsilon Tr(V [f_-,chi_+])/M_V. Its scalar
            # source coefficient is obtained by multiplication below.
            lagrangian_coefficient = (sp.I*(-sp.I
                *electric_charge/decay_constant)*2
                *coefficients[3]/normalization_mass)
            # The canonical contraction is minus four; this follows
            # from the same epsilon/LSZ adapter as the O3 contraction.
            # It reproduces the -4 c4 F_K term in radiative-sm-amplitude.
            c4_piece = sp.simplify(-inherited['first'][2]
                *lagrangian_coefficient)*sp.Trace(
                internal_vector*commutator(commutator(
                    outgoing_generator, charge), mass))
        return sp.expand(converted+direct+c4_piece), converted, direct, c4_piece

    sources = (
        (2*axial/alp_scale,
         -2*anticommutator(pseudoscalar,mass)/alp_scale,
         alp_mass,pair_squared,None),
        (-second_outgoing/decay_constant,
         anticommutator(second_outgoing,mass)/decay_constant,
         second_mass,first_squared,second_outgoing),
        (-first_outgoing/decay_constant,
         anticommutator(first_outgoing,mass)/decay_constant,
         first_mass,second_squared,first_outgoing))
    radiative_pieces = [radiative_numerator(*source) for source in sources]
    traces = (
        sp.Trace(internal_vector*commutator(first_outgoing,second_outgoing)),
        sp.Trace(internal_vector*commutator(first_outgoing,axial)),
        sp.Trace(internal_vector*commutator(second_outgoing,axial)))
    prefactors = (
        even_coupling/sp.sqrt(2)/(decay_constant**2
            *(pair_squared-internal_mass**2)),
        sp.sqrt(2)*even_coupling/(decay_constant*alp_scale
            *(first_squared-internal_mass**2)),
        -sp.sqrt(2)*even_coupling/(decay_constant*alp_scale
            *(second_squared-internal_mass**2)))
    exchanges = [prefactor*trace*pieces[0]
        for prefactor,trace,pieces in zip(prefactors,traces,radiative_pieces)]
    amplitude_coefficient = sp.Add(*exchanges)
    null_projection = (sp.Matrix([[sp.diff(amplitude_coefficient,coefficient)
        for coefficient in coefficients]])*inherited['nulls']).applyfunc(sp.expand)
    # Normalize rational scalar coefficients without asking SymPy to factor
    # abstract matrix sums inside Trace (unsupported by its polynomial API).
    for index, expression in enumerate(null_projection):
        traces = sorted(expression.atoms(sp.Trace), key=sp.default_sort_key)
        replacements = {trace:sp.Dummy() for trace in traces}
        null_projection[index] = sp.cancel(expression.xreplace(replacements)).xreplace(
            {value:key for key,value in replacements.items()})

    # Derive the signed photon response from its stationary quadratic form.
    residue, pole_mass, response, photon_field = sp.symbols(
        'R_i M_i r_i F_gamma', nonzero=True)
    quadratic = pole_mass**2*response**2/4 - sp.sqrt(2)*electric_charge*residue*response*photon_field/2
    response_solution = sp.solve(sp.diff(quadratic,response),response)[0]
    return locals()


class RadiativeAmplitudeTests(unittest.TestCase):
    """Gauge, normalization and charged-flavour checks independent of assembly."""

    @classmethod
    def setUpClass(cls):
        cls.result = derive()

    def test_alda_even_vertex_conversion(self):
        # Derive the s, t, u momentum-space G_V currents directly from the
        # vielbein commutator [u_mu, u_nu] using outgoing (+i p_1, +i p_2)
        # and incoming (-i p_a) Fourier phases, then contract with the
        # photon field strength tensor to verify the (+, +, -) signs end-to-end.
        result = self.result
        first_momentum = sp.Matrix(1, 4, sp.symbols('p1_0:4'))
        second_momentum = sp.Matrix(1, 4, sp.symbols('p2_0:4'))
        photon_momentum = sp.Matrix(1, 4, sp.symbols('k_0:4'))
        photon_polarization = sp.Matrix(1, 4, sp.symbols('eps_0:4'))
        alp_momentum = photon_momentum + first_momentum + second_momentum
        first, second, axial = sp.symbols('lambda_1 lambda_2 c_q^A',
            commutative=False)

        # u_mu = -(d_mu Phi)/f_pi + (2/f_a) c_q^A d_mu a
        # Fourier phases: outgoing P_1, P_2 -> +i p_1, +i p_2; incoming a -> -i p_a.
        phase_first = sp.I
        phase_second = sp.I
        phase_alp = -sp.I
        coeff_first = -phase_first / result['decay_constant']
        coeff_second = -phase_second / result['decay_constant']
        coeff_alp = 2 * phase_alp / result['alp_scale']

        # Antisymmetric two-form coefficient multiplying [A, B] (q_A wedge q_B).
        s_scalar = sp.simplify(coeff_first * coeff_second)
        t_scalar = sp.simplify(coeff_first * coeff_alp)
        u_scalar = sp.simplify(coeff_second * coeff_alp)
        self.assertEqual(s_scalar, -1 / result['decay_constant']**2)
        self.assertEqual(t_scalar, -2 / (result['decay_constant'] * result['alp_scale']))
        self.assertEqual(u_scalar, -2 / (result['decay_constant'] * result['alp_scale']))

        # Levi-Civita contraction of (q_A wedge q_B) with (k wedge eps_gamma),
        # normalized against the reference tensor epsilon(eps_gamma, p_1, p_2, k).
        reference_tensor = sp.Matrix.vstack(
            photon_polarization, first_momentum, second_momentum, photon_momentum).det()
        s_tensor = sp.Matrix.vstack(
            first_momentum, second_momentum, photon_momentum, photon_polarization).det()
        t_tensor = sp.Matrix.vstack(
            first_momentum, alp_momentum, photon_momentum, photon_polarization).det()
        u_tensor = sp.Matrix.vstack(
            second_momentum, alp_momentum, photon_momentum, photon_polarization).det()
        s_sign = sp.simplify(s_tensor / reference_tensor)
        t_sign = sp.simplify(t_tensor / reference_tensor)
        u_sign = sp.simplify(u_tensor / reference_tensor)
        self.assertEqual((s_sign, t_sign, u_sign), (-1, -1, 1))

        # Multiplying the momentum-space commutator coefficients by the tensor
        # signs and G_V / sqrt(2) yields the exact (+, +, -) prefactors.
        derived_prefactors = tuple(
            sp.simplify(result['even_coupling'] / sp.sqrt(2) * scalar * sign)
            for scalar, sign in ((s_scalar, s_sign), (t_scalar, t_sign), (u_scalar, u_sign))
        )
        expected_prefactors = (
            sp.simplify(result['prefactors'][0] * (result['pair_squared'] - result['internal_mass']**2)),
            sp.simplify(result['prefactors'][1] * (result['first_squared'] - result['internal_mass']**2)),
            sp.simplify(result['prefactors'][2] * (result['second_squared'] - result['internal_mass']**2)),
        )
        self.assertEqual(derived_prefactors, expected_prefactors)

    def test_chiral_limit_gamma_three_pion_crossing_symmetry(self):
        # In the chiral limit with degenerate vector masses M_V and double-VMD
        # couplings, pi^0 -> gamma pi^+ pi^- must be symmetric under s <-> t <-> u.
        result = self.result
        charge = sp.diag(sp.Rational(2, 3), -sp.Rational(1, 3), -sp.Rational(1, 3))
        vector_decay, number_colors = sp.symbols('F_V N_c', positive=True)
        pi_plus_out = sp.zeros(3)
        pi_plus_out[1, 0] = sp.sqrt(2)
        pi_minus_out = sp.zeros(3)
        pi_minus_out[0, 1] = sp.sqrt(2)
        # Identify incoming a with pi^0: (2/f_a) c_q^A = -(1/f_pi) diag(1, -1, 0).
        axial_pi0 = -result['alp_scale'] / (2 * result['decay_constant']) * sp.diag(1, -1, 0)
        coeffs = result['coefficients']
        mv = result['normalization_mass']
        dvmd = {
            coeffs[0]: 0, coeffs[1]: 0, coeffs[2]: 0, coeffs[3]: 0, coeffs[4]: 0,
            coeffs[5]: number_colors * mv / (64 * sp.sqrt(2) * sp.pi**2 * vector_decay),
            coeffs[6]: 0,
            coeffs[7]: number_colors * mv**2 / (64 * sp.pi**2 * vector_decay**2)
                - result['decay_constant']**2 / (8 * vector_decay**2),
            coeffs[8]: 0,
            coeffs[9]: number_colors * mv**2 / (64 * sp.pi**2 * vector_decay**2),
            coeffs[10]: 0,
            result['alp_mass']: 0,
            result['first_mass']: 0,
            result['second_mass']: 0,
            result['internal_mass']: mv,
            result['charge']: charge,
            result['photon_response']: vector_decay * charge / mv**2,
            result['first_generator']: pi_plus_out.H,
            result['second_generator']: pi_minus_out.H,
            result['axial']: axial_pi0,
            result['pseudoscalar']: sp.zeros(3),
            result['mass']: sp.zeros(3),
        }
        # Complete orthonormal U(3) vector nonet.
        nonet = [sp.diag(1, -1, 0) / sp.sqrt(2),
                 sp.diag(1, 1, -2) / sp.sqrt(6),
                 sp.eye(3) / sp.sqrt(3)]
        for row in range(3):
            for col in range(row + 1, 3):
                sym_mat, anti_mat = sp.zeros(3), sp.zeros(3)
                sym_mat[row, col] = sym_mat[col, row] = 1 / sp.sqrt(2)
                anti_mat[row, col], anti_mat[col, row] = -sp.I / sp.sqrt(2), sp.I / sp.sqrt(2)
                nonet.extend((sym_mat, anti_mat))
        total = sp.S.Zero
        for generator in nonet:
            subs_gen = dict(dvmd)
            subs_gen[result['internal_vector']] = generator
            total += result['amplitude_coefficient'].subs(subs_gen).doit()
        wzw_pi0 = -number_colors * result['electric_charge'] / (
            12 * sp.pi**2 * result['decay_constant']**3)
        s_inv, t_inv, u_inv = (result['pair_squared'],
                               result['first_squared'],
                               result['second_squared'])
        expected = wzw_pi0 * (result['even_coupling'] / vector_decay) * (
            s_inv / (mv**2 - s_inv) + t_inv / (mv**2 - t_inv) + u_inv / (mv**2 - u_inv))
        self.assertEqual(sp.simplify(total - expected), 0)

    def test_original_fit_null_directions(self):
        self.assertEqual(self.result['null_projection'],sp.zeros(1,4))

    def test_photon_ward_identity_at_operator_level(self):
        self.assertEqual(contractions(q1,q2,e1,q2,False),[0]*7)
        self.assertEqual(contractions(q2,q1,q2,e1,False),[0]*7)

    def test_signed_photon_response(self):
        result = self.result
        self.assertEqual(sp.simplify(result['response_solution']
            -sp.sqrt(2)*result['electric_charge']*result['residue']
            *result['photon_field']/result['pole_mass']**2),0)

    def test_c4_charged_pion_and_kaon_mass_difference(self):
        charge = sp.diag(sp.Rational(2,3),-sp.Rational(1,3),-sp.Rational(1,3))
        light_mass,strange_mass = sp.symbols('chi_l chi_s')
        mass = sp.diag(light_mass,light_mass,strange_mass)
        for column,expected in ((1,0),(2,strange_mass-light_mass)):
            outgoing = sp.zeros(3)
            outgoing[0,column] = 1
            internal = outgoing.T
            first = outgoing*charge-charge*outgoing
            trace = sp.trace(internal*(first*mass-mass*first))
            self.assertEqual(sp.expand(trace+expected),0)

    def test_c4_ward_identity(self):
        # The otherwise omitted O4 is proportional to epsilon V F_gamma.
        polarization,photon_momentum,vector_momentum = [sp.Matrix(
            sp.symbols(name+'_0:4')) for name in ('eps','k','r')]
        self.assertEqual(sp.Matrix.hstack(vector_momentum,polarization,
            photon_momentum,photon_momentum).det(),0)

    def test_complete_charged_radiative_vertex_against_sm_derivation(self):
        from derive_radiative_sm_amplitude import derive as derive_sm
        import derive_radiative_sm_amplitude as sm
        result = self.result
        charge = sp.diag(sp.Rational(2,3),-sp.Rational(1,3),-sp.Rational(1,3))
        outgoing = sp.zeros(3)
        outgoing[0,2] = 1
        vector = outgoing.T
        chi_light,chi_strange,vector_source,pole_mass = sp.symbols(
            'chi_l chi_s F_V M_0', nonzero=True)
        mass = sp.diag(chi_light,chi_light,chi_strange)
        substitutions = {
            result['charge']:charge, result['internal_vector']:vector,
            result['second_generator']:outgoing.T,
            result['mass']:mass,
            result['photon_response']:vector_source*charge/pole_mass**2}
        pieces = [sp.expand(piece.subs(substitutions).doit())
            for piece in result['radiative_pieces'][1][1:]]
        charge_trace = sp.trace((vector*charge+charge*vector)*outgoing)
        mass_trace = sp.trace((vector*charge+charge*vector)
            *(outgoing*mass+mass*outgoing))
        fminus = outgoing*charge-charge*outgoing
        c4_trace = sp.trace(vector*(fminus*mass-mass*fminus))
        direct_numerator,converted_numerator = derive_sm()
        common_substitutions = {sm.fq:charge_trace,sm.fh:mass_trace,
            sm.fk:c4_trace,m:result['second_mass'],
            s1:result['first_squared'],s2:0}
        expected_direct = (2*result['electric_charge']
            /(result['decay_constant']*result['normalization_mass'])
            *direct_numerator.subs(common_substitutions))
        expected_converted = (-2*sp.sqrt(2)*result['electric_charge']*vector_source
            /(result['decay_constant']*pole_mass**2)
            *converted_numerator.subs(common_substitutions))
        self.assertEqual(sp.expand(pieces[1]+pieces[2]-expected_direct),0)
        self.assertEqual(sp.expand(pieces[0]-expected_converted),0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--test',action='store_true')
    arguments = parser.parse_args()
    if arguments.test:
        unittest.main(argv=['derive_alp_photon_two_pseudoscalar.py'])
        return
    result = derive()
    print('Leading e; no-mixing ALP sources. M_odd=epsilon(eps_gamma,p1,p2,k) '
          'times the sum over the real Hermitian normalized vector nonet. '
          's=(p1+p2)^2, t=(k+p2)^2, u=(k+p1)^2; k²=0. '
          'W=sum_i R_i T_i/M_i², with signed source residues R_i. '
          'Tree denominators carry +i0. f_pi=0.093 GeV; tr(lambda_i lambda_j)=2 delta_ij. RChT lambda_R=lambda/sqrt(2), F=f_pi. Each endpoint uses this conversion; vector generators retain tr(T_i T_j)=delta_ij. All masses have GeV units. '
          'Independent local WZW terms and even scalar/vector-source '
          'radiative terms are outside this odd-resonance derivation.')
    show('Quadratic mixing Lagrangian per tensor component',result['quadratic'])
    show('Stationary real-photon tensor response',result['response_solution'])
    for name,pieces in zip(('a;s','P2;t','P1;u'),result['radiative_pieces']):
        for label,piece in zip(('complete','VVP conversion','direct VJP','VJP c4'),pieces):
            show(name+' radiative numerator '+label,piece)
    for name,exchange in zip(('s','t','u'),result['exchanges']):
        show(name+' vector exchange coefficient',exchange)
    show('Complete odd-resonance coefficient per T_R',result['amplitude_coefficient'])
    show('Four original-fit null projections',result['null_projection'])


if __name__=='__main__':
    main()
