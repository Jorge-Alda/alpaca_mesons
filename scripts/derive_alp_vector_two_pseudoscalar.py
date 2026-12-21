"""Derive VVP polynomials and audit a -> V P P fit null directions.

Invocation: .venv/bin/python scripts/derive_alp_vector_two_pseudoscalar.py
Alda pseudoscalars: Phi=sum_P lambda_P P, tr(lambda_i lambda_j)=2 delta_ij,
u=exp(i Phi/(2 f_pi)), f_pi=0.093 GeV. Internal RChT formulas use
Phi_R=Phi/sqrt(2), lambda_R=lambda/sqrt(2), F=f_pi. Each meson
insertion therefore carries 1/sqrt(2) relative to a formula in lambda_R.
Vector generators retain tr(T_i T_j)=delta_ij.
Natural units, GeV; metric (+---), epsilon^{0123}=+1. The imported
contractions are the reference tensor calculation; the canonical amplitude
normalization is fixed by memory/rcht/odd-parity/alp-vv-amplitude.md.
This script derives the strong VVP coefficient, its three vector exchanges,
the generic vector-source scalar exchanges after a flavour rotation, and
the fit-null obstruction for electromagnetic conversion. Extra vector-mass
spurion operators and independent VPPP operators are outside its truncation.
"""
from pathlib import Path
import json
import sympy as sp
from derive_radiative_tff_amplitude import contractions, q1, q2, e1, e2, reduce, m, s1, s2

ODD_COEFFICIENTS = sp.symbols('c_1:8 d_1:5', real=True)


def derive():
    """Contract both vector assignments before extracting coefficient rows."""
    first = contractions(q1, q2, e1, e2)
    second = contractions(q2, q1, e2, e1)
    derivative_trace, mass_trace = sp.symbols('D P', real=True)
    vector_scale = sp.Symbol('M_V', positive=True)
    c = ODD_COEFFICIENTS[:7]
    d = ODD_COEFFICIENTS[7:]
    # Native contractions include their Fourier factors. Their sum yields
    # -2 m^2, 2(m^2-s1-s2), and 8 for O1, O3, and O2, respectively.
    # The factor -2 converts their reference normalization to the canonical
    # source-normalized numerator recorded in alp-vv-amplitude.md.
    strong = reduce(-2*(d[0]*derivative_trace*(first[0]+second[0])
                    +d[1]*mass_trace*(first[2]+second[2])
                    +d[2]*derivative_trace*(first[4]+second[4])
                    +d[3]*derivative_trace*(first[6]+second[6])))
    # VJP derivative and mass source normalizations are the same as the
    # canonical no-mixing aVV record. First is one ordered vector assignment.
    ordered = reduce(-2*(derivative_trace*sum(c[index]*first[index]
                    for index in (0,1,4,5,6))+c[2]*mass_trace*first[2])/vector_scale)
    exact_nulls = sp.zeros(11,4)
    exact_nulls[0,0] = exact_nulls[4,0] = 1
    for index in (1,4,5):
        exact_nulls[index,1] = 1
    exact_nulls[6,2] = exact_nulls[10,3] = 1
    strong_row = sp.Matrix([[sp.diff(strong, coefficient)
                            for coefficient in ODD_COEFFICIENTS]])
    ordered_row = sp.Matrix([[sp.diff(ordered, coefficient)
                             for coefficient in ODD_COEFFICIENTS]])
    return {'first':sp.Matrix(first), 'second':sp.Matrix(second),
            'strong':strong,'ordered':ordered,'nulls':exact_nulls,
            'strong_projection':(strong_row*exact_nulls).applyfunc(reduce),
            'conversion_projection':(ordered_row*exact_nulls).applyfunc(reduce),
            'D':derivative_trace,'P':mass_trace,'M_V':vector_scale}


def fitted_null_verification(exact_nulls):
    """Compare the exact four-dimensional space with the actual fit archive."""
    from summarize_odd_preliminary_fit import main as reconstruct_central_fit
    _, fitted_columns = reconstruct_central_fit(write_output=False)
    fitted_nulls = sp.Matrix(fitted_columns)
    annihilator = sp.Matrix.hstack(*exact_nulls.T.nullspace()).T
    discrepancy = annihilator*fitted_nulls
    return max(abs(float(entry)) for entry in discrepancy)


def show(label, expression):
    print(f'{label}:\n{sp.latex(expression)}\n')


def main():
    result = derive()
    print('The coefficient traces are D = Tr({T_i,T_j} U)/2 and '
          'P = Tr({T_i,T_j} Y)/2. For an ALP, U=2 c_q^A/f_a and '
          'Y=-2{c_q^P,chi}/f_a. For a meson, U=-lambda/f_pi '
          'and Y=+{lambda,chi}/f_pi. chi=2 B_0 m_q. '
          'Outgoing charged generators are Hermitian conjugated. Alda normalization: tr(lambda_i lambda_j)=2 delta_ij; f_pi=0.093 GeV. The retained vector basis has tr(T_i T_j)=delta_ij; RChT pseudoscalar generators equal lambda/sqrt(2).')
    show('Ordered tensor contractions O1,...,O7',result['first'])
    show('VVP numerator including both vector assignments',result['strong'])
    show('Ordered VJP numerator',result['ordered'])
    show('Exact four original-coefficient null columns',result['nulls'])
    show('VVP coefficient row times all fit nulls',result['strong_projection'])
    show('Ordered VJP row times all fit nulls',result['conversion_projection'])
    print('The last result has a nonzero first entry for s_2 != 0: '
          'conversion into a massive vector requires an unmeasured '
          'original-operator coefficient. At e=0 the VJP contribution is absent.')
    print('Numerical fit-space discrepancy:',fitted_null_verification(result['nulls']))
    print('Strong exchange topologies: a -> V V* -> V P1 P2; '
          'a -> P1 V* -> P1 V P2; a -> P2 V* -> P2 V P1. '
          'Every allowed flavor generator of the retained vector nonet is summed. '
          'The VPP and aVP tensor currents are proportional to p1 wedge p2 '
          'and p_a wedge p_i. Each contains the internal momentum as a wedge '
          'factor; therefore the above d4 zero applies also to these lines. '
          'Broadness does not decide which internal vectors occur.')
    print('A general c_q^VS additionally requires the even direct aVPP '
          'and pseudoscalar-exchange graphs, derived below by the allowed '
          'flavour rotation. '
          'Independent VPPP odd operators are excluded by the requested '
          'eleven-operator truncation, rather than fixed by the fit.')






def derive_tensor_exchange():
    """Invert the free tensor Hessian on the actual VPP momentum current.

    The source term is J V_{mu nu} C^{mu nu}, C=p1 wedge p2,
    q=p1+p2. Both antisymmetric components are included in this notation.
    The returned response is the stationary classical field; Fourier and
    vertex factors must be included in J before constructing i M.
    """
    from itertools import combinations
    q0, qz, vector_mass, source = sp.symbols('q_0 q_z M_R J', real=True)
    momentum = sp.Matrix([q0,0,0,qz])
    pseudoscalar_momentum = sp.Matrix(sp.symbols('p_1_0:4',real=True))
    metric = sp.diag(1,-1,-1,-1)
    pairs = list(combinations(range(4),2))
    components = sp.Matrix(sp.symbols('v_0:6'))
    tensor = sp.zeros(4)
    for component,(mu,nu) in zip(components,pairs):
        tensor[mu,nu] = component
        tensor[nu,mu] = -component
    divergence = tensor.T*metric*momentum
    quadratic = -(divergence.T*metric*divergence)[0]/2
    quadratic += vector_mass**2*sum(metric[mu,mu]*metric[nu,nu]*tensor[mu,nu]**2
                                    for mu,nu in pairs)/2
    hessian = sp.hessian(quadratic,components)
    second = momentum-pseudoscalar_momentum
    current = pseudoscalar_momentum*second.T-second*pseudoscalar_momentum.T
    linear = 2*source*sum(metric[mu,mu]*metric[nu,nu]*tensor[mu,nu]*current[mu,nu]
                         for mu,nu in pairs)
    response = (-hessian.inv()*sp.Matrix([sp.diff(linear,v) for v in components])).applyfunc(sp.factor)
    expected = sp.Matrix([2*source*current[mu,nu]/(q0**2-qz**2-vector_mass**2)
                          for mu,nu in pairs])
    assert (response-expected).applyfunc(sp.simplify)==sp.zeros(6,1)
    return hessian,response,expected




def derive_odd_exchange_amplitude():
    """Assemble all three strong vector exchanges with explicit flavour traces.

    A real Hermitian orthonormal nonet basis is summed. Charged physical
    states are complex linear combinations of this basis; consequently the
    outgoing pseudoscalar generators are conjugated, while each internal
    real-basis generator occurs unchanged at its two endpoints.
    """
    result = derive()
    external_vector, internal_vector = sp.MatrixSymbol('T_V',3,3),sp.MatrixSymbol('T_R',3,3)
    first_generator,second_generator = sp.MatrixSymbol('lambda_1',3,3),sp.MatrixSymbol('lambda_2',3,3)
    axial_coupling,mass_coupling,quark_mass = [sp.MatrixSymbol(name,3,3)
                                            for name in ('c_q^A','c_q^P','chi')]
    decay_constant,alp_scale,even_coupling = sp.symbols('f_pi f_a G_V',positive=True)
    external_mass,internal_mass,alp_mass,first_mass,second_mass = sp.symbols('M_ext M_R m_a m_1 m_2',positive=True)
    pair_squared,first_squared,second_squared = sp.symbols('s t u',real=True)
    symmetric_vectors=external_vector*internal_vector+internal_vector*external_vector

    def numerator(derivative_source,mass_source,source_mass,internal_squared):
        return result['strong'].subs({result['D']:sp.Trace(symmetric_vectors*derivative_source)/2,
                                     result['P']:sp.Trace(symmetric_vectors*mass_source)/2,
                                     m:source_mass,s1:external_mass**2,s2:internal_squared})

    alp_numerator=numerator(2*axial_coupling/alp_scale,
                           -2*(mass_coupling*quark_mass+quark_mass*mass_coupling)/alp_scale,
                           alp_mass,pair_squared)
    first_outgoing,second_outgoing=sp.Adjoint(first_generator),sp.Adjoint(second_generator)
    first_numerator=numerator(-first_outgoing/decay_constant,
                             (first_outgoing*quark_mass+quark_mass*first_outgoing)/decay_constant,
                             first_mass,second_squared)
    second_numerator=numerator(-second_outgoing/decay_constant,
                              (second_outgoing*quark_mass+quark_mass*second_outgoing)/decay_constant,
                              second_mass,first_squared)
    pair_trace=sp.Trace(internal_vector*(first_outgoing*second_outgoing-second_outgoing*first_outgoing))
    first_trace=sp.Trace(internal_vector*(first_outgoing*axial_coupling-axial_coupling*first_outgoing))
    second_trace=sp.Trace(internal_vector*(second_outgoing*axial_coupling-axial_coupling*second_outgoing))
    pair_exchange=even_coupling/sp.sqrt(2)*alp_numerator*pair_trace/(decay_constant**2*external_mass*(pair_squared-internal_mass**2))
    first_exchange=sp.sqrt(2)*even_coupling*second_numerator*first_trace/(decay_constant*alp_scale*external_mass*(first_squared-internal_mass**2))
    second_exchange=-sp.sqrt(2)*even_coupling*first_numerator*second_trace/(decay_constant*alp_scale*external_mass*(second_squared-internal_mass**2))
    coefficient=pair_exchange+first_exchange+second_exchange
    null_projection=sp.Matrix([[sp.diff(coefficient,value) for value in ODD_COEFFICIENTS]])*result['nulls']
    assert null_projection==sp.zeros(1,4)
    return coefficient,null_projection




def derive_diagonal_vector_source_identity():
    """Derive the identities for the conserved diagonal vector-source case.

    Diagonality is an explicit scope condition here. It is not imposed on
    the general flavour sources of the odd amplitude above.
    """
    vector_source=sp.diag(*sp.symbols('c_u^VS c_d^VS c_s^VS',real=True))
    quark_mass=sp.diag(*sp.symbols('chi_u chi_d chi_s',real=True))
    neutral_vector=sp.diag(*sp.symbols('T_u T_d T_s',real=True))
    neutral_commutator=vector_source*neutral_vector-neutral_vector*vector_source
    mass_commutator=vector_source*quark_mass-quark_mass*vector_source
    # For a charged complex meson with vector charge h, its aPP vertex
    # contains h*(p_out^2-p_internal^2)/f_a. Multiplication by its
    # propagator cancels the inverse propagator on the on-shell external
    # leg. This is the scalar-current Ward identity needed to cancel the
    # aVPP contact obtained by covariantizing the two VPP derivatives.
    internal_squared,external_mass,vector_charge,alp_scale=sp.symbols('r_squared m_P h f_a',real=True)
    source_vertex=vector_charge*(external_mass**2-internal_squared)/alp_scale
    exchange_factor=sp.cancel(source_vertex/(internal_squared-external_mass**2))
    assert neutral_commutator==sp.zeros(3)
    assert mass_commutator==sp.zeros(3)
    assert exchange_factor==-vector_charge/alp_scale
    return neutral_commutator,mass_commutator,exchange_factor




def derive_general_vector_source_vertices():
    """Rotate away cVS and differentiate the resulting scalar mass source.

    Alda:2026nrd permits cV -> cV+delta, cS -> cS+delta. Starting
    with cV=cVS,cS=0, choose delta=-cVS. Both displayed vertices follow
    from the retained mass terms; their exchange reproduces the contact
    and derivative-source graphs before that invertible field rotation.
    Extra vector-mass spurion operators are excluded by the specified
    even-sector truncation.
    """
    first_field,second_field,alp_field=sp.symbols('P_1 P_2 a')
    first_generator,second_generator=[sp.MatrixSymbol(name,3,3)
                                      for name in ('lambda_1','lambda_2')]
    vector_source,quark_mass=[sp.MatrixSymbol(name,3,3)
                              for name in ('c_q^VS','chi')]
    alp_scale=sp.Symbol('f_a',real=True)
    commutator=vector_source*quark_mass-quark_mass*vector_source
    shifted_mass=quark_mass-sp.I*alp_field*commutator/alp_scale
    pseudoscalar=first_field*sp.Adjoint(first_generator)+second_field*sp.Adjoint(second_generator)
    # Alda L_chi at Phi^2 is -Tr(Phi^2 chi)/4.
    pseudoscalar_lagrangian=-pseudoscalar*pseudoscalar*shifted_mass/4
    def field_coefficient(expression):
        # The expression is quadratic in the two meson fields and linear
        # in a. Its mixed finite difference extracts exactly their product.
        # This avoids unsupported MatrixExpr scalar derivative operations.
        from itertools import product
        return sp.MatAdd(*( (-1)**(3-sum(values))*expression.subs(dict(zip(
            (first_field,second_field,alp_field),values)))
            for values in product((0,1),repeat=3))).doit()
    pseudoscalar_vertex=field_coefficient(pseudoscalar_lagrangian)
    return sp.Trace(pseudoscalar_vertex)


def derive_general_vector_source_exchange():
    """Contract scalar-source and G_V vertices with each scalar propagator.

    i M=(i A) i/(r^2-m_R^2) (i B). The VPP coefficient B uses the
    outgoing external tensor wavefunction -i(k wedge epsilon)/M_ext.
    Scalar products epsilon.p1 and epsilon.p2 remain explicit.
    """
    first,second,internal=[sp.MatrixSymbol(name,3,3)
                           for name in ('lambda_1','lambda_2','lambda_R')]
    vector,source,mass=[sp.MatrixSymbol(name,3,3)
                        for name in ('T_V','c_q^VS','chi')]
    alp_scale,decay_constant,even_coupling,external_mass,internal_mass=sp.symbols('f_a f_pi G_V M_ext m_R',positive=True)
    first_squared,second_squared=sp.symbols('t u',real=True)
    first_polarization,second_polarization=sp.symbols('epsilon_dot_p1 epsilon_dot_p2',real=True)
    commutator=source*mass-mass*source
    contributions=[]
    for first_generator,second_generator,internal_squared,polarization_product in (
            (sp.Adjoint(first),sp.Adjoint(second),first_squared,second_polarization),
            (sp.Adjoint(second),sp.Adjoint(first),second_squared,first_polarization)):
        scalar_vertex=sp.I*sp.Trace((first_generator*internal+internal*first_generator)*commutator)/(4*alp_scale)
        vector_vertex=even_coupling/sp.sqrt(2)*external_mass*polarization_product*sp.Trace(vector*(internal*second_generator-second_generator*internal))/decay_constant**2
        diagram=(sp.I*scalar_vertex)*(sp.I/(internal_squared-internal_mass**2))*(sp.I*vector_vertex)/sp.I
        contributions.append(diagram)
    return sp.Add(*contributions)


def derive_exchange_lorentz_contractions():
    """Reduce the three actual wedge-response epsilon contractions.

    Uses the internal-vector momentum q_{R,out} flowing out of the odd VVP
    vertex: +(p1+p2) in the s-channel, -(k+p2) in the t-channel, and
    -(k+p1) in the u-channel.
    """
    polarization,vector_momentum,first,second=[sp.Matrix(sp.symbols(name+'_0:4'))
                                              for name in ('eps','k','p1','p2')]
    reference=sp.Matrix.hstack(polarization,first,second,vector_momentum).det()
    pair=sp.Matrix.hstack(polarization,second,vector_momentum,first+second).det()
    first_crossed=sp.Matrix.hstack(polarization,first,vector_momentum,-(vector_momentum+second)).det()
    second_crossed=sp.Matrix.hstack(polarization,second,vector_momentum,-(vector_momentum+first)).det()
    residuals=sp.Matrix([sp.expand(pair-reference),sp.expand(first_crossed-reference),
                         sp.expand(second_crossed+reference)])
    assert residuals==sp.zeros(3,1)
    return residuals


def _covariant_tensor_propagator(momentum, vector_mass):
    """Return all 256 lower-index components of K(q)^{-1}_{mu nu; rho sigma}.

    Derived from L_kin^V = -1/2 (d^lam V_{lam mu})(d_nu V^{nu mu})
    + M_R^2/4 V_{mu nu} V^{mu nu}, with Feynman propagator i K(q)^{-1}.
    """
    metric = sp.diag(1, -1, -1, -1)
    lowered_momentum = metric * momentum
    virtuality = (momentum.T * metric * momentum)[0]
    denominator = vector_mass**2 * (vector_mass**2 - virtuality)
    propagator = {}
    for mu in range(4):
        for nu in range(4):
            for rho in range(4):
                for sigma in range(4):
                    if mu == nu or rho == sigma:
                        propagator[(mu, nu, rho, sigma)] = sp.Integer(0)
                    else:
                        numerator = (
                            (metric[mu, rho] * metric[nu, sigma]
                             - metric[mu, sigma] * metric[nu, rho]) * (vector_mass**2 - virtuality)
                            + metric[mu, rho] * lowered_momentum[nu] * lowered_momentum[sigma]
                            - metric[mu, sigma] * lowered_momentum[nu] * lowered_momentum[rho]
                            - metric[nu, rho] * lowered_momentum[mu] * lowered_momentum[sigma]
                            + metric[nu, sigma] * lowered_momentum[mu] * lowered_momentum[rho]
                        )
                        propagator[(mu, nu, rho, sigma)] = numerator / denominator
    return propagator


def _contract_odd_vvp_vertex(first_tensor_low, first_momentum_out,
                             second_tensor_low, second_momentum_out,
                             pseudoscalar_momentum_out, couplings_d,
                             derivative_trace, mass_trace):
    """Evaluate L_odd(VVP) summed over both vector Wick assignments.

    Uses metric (+---), canonical epsilon^{0123}=+1 (epsilon_{0123}=-1),
    and explicit outgoing Fourier phases d_alpha -> +i p_{out,alpha}
    (pass -p_in for an incoming leg).
    """
    from itertools import permutations
    metric = sp.diag(1, -1, -1, -1)
    levi_civita_lower = [(indices, -sp.LeviCivita(*indices))
                         for indices in permutations(range(4))]
    d1, d2, d3, d4 = couplings_d

    def ordered(tensor_a_low, momentum_a_out, tensor_b_low):
        tensor_a_up = metric * tensor_a_low * metric
        tensor_b_up = metric * tensor_b_low * metric
        momentum_a_low = metric * momentum_a_out
        pseudoscalar_low = metric * pseudoscalar_momentum_out
        op1 = op2 = op3 = op4 = sp.Integer(0)
        for (mu, nu, rho, sigma), eps_lower in levi_civita_lower:
            component_a = tensor_a_up[mu, nu]
            if component_a == 0:
                continue
            op2 += eps_lower * component_a * tensor_b_up[rho, sigma]
            for alpha in range(4):
                component_b = tensor_b_up[rho, alpha]
                if component_b == 0:
                    continue
                op1 += eps_lower * component_a * component_b * (
                    -pseudoscalar_low[alpha] * pseudoscalar_momentum_out[sigma])
                op3 += eps_lower * (sp.I * momentum_a_low[alpha] * component_a) * component_b * (
                    sp.I * pseudoscalar_momentum_out[sigma])
                op4 += eps_lower * (sp.I * momentum_a_out[sigma] * component_a) * component_b * (
                    sp.I * pseudoscalar_low[alpha])
        return 2 * derivative_trace * (d1 * op1 + d3 * op3 + d4 * op4) + 2 * mass_trace * d2 * op2

    return (ordered(first_tensor_low, first_momentum_out, second_tensor_low)
            + ordered(second_tensor_low, second_momentum_out, first_tensor_low))


def derive_first_principles_channel_signs():
    """Derive exact s-, t-, u-channel signs from 6x6 propagator and Fourier phases.

    Verifies:
      1. Exact equivalence between the 6x6 Hessian inverse K(q)^{-1} and
         the covariant antisymmetric-tensor propagator on all 256 components.
      2. Full Wick contraction i M = (i V_odd)(i K^{-1})(i V_{G_V}) for all
         three topologies of a(p_a) -> V(k, eps_V) P1(p1) P2(p2) using
         <V(k,eps_V)|V_{mu nu}(0)|0> = (i/M_ext)(k_mu eps*_{V,nu} - k_nu eps*_{V,mu}),
         explicit incoming (-i p_a) vs outgoing (+i p1, +i p2, +i k) Fourier
         phases, and 24-permutation Levi-Civita contractions.
      3. Exact vanishing of d4 and exact relative signs (+1, +1, -1) for the
         s-, t-, and u-channel coefficients of epsilon(eps_V, p1, p2, k).
    """
    from itertools import combinations, permutations
    metric = sp.diag(1, -1, -1, -1)
    pairs = list(combinations(range(4), 2))
    levi_civita_lower = [(indices, -sp.LeviCivita(*indices))
                         for indices in permutations(range(4))]

    # Step 1: verify 6x6 kinetic Hessian inverse against the covariant propagator.
    q0, qz, internal_mass = sp.symbols('q_0 q_z M_R', real=True)
    test_momentum = sp.Matrix([q0, 0, 0, qz])
    components = sp.Matrix(sp.symbols('v_0:6'))
    tensor_low = sp.zeros(4)
    for component, (mu, nu) in zip(components, pairs):
        tensor_low[mu, nu] = component
        tensor_low[nu, mu] = -component
    tensor_up = metric * tensor_low * metric
    divergence_low = sp.Matrix([sum(test_momentum[lam] * tensor_low[lam, mu] for lam in range(4))
                                for mu in range(4)])
    quadratic = (-sp.Rational(1, 2) * (divergence_low.T * metric * divergence_low)[0]
                 + internal_mass**2 / 4 * sum(tensor_low[mu, nu] * tensor_up[mu, nu]
                                              for mu in range(4) for nu in range(4)))
    hessian_inv = sp.hessian(quadratic, components).inv()
    covariant = _covariant_tensor_propagator(test_momentum, internal_mass)
    for mu in range(4):
        for nu in range(4):
            for rho in range(4):
                for sigma in range(4):
                    if mu == nu or rho == sigma:
                        entry = sp.Integer(0)
                    else:
                        sign_a, pair_a = (1, (mu, nu)) if mu < nu else (-1, (nu, mu))
                        sign_b, pair_b = (1, (rho, sigma)) if rho < sigma else (-1, (sigma, rho))
                        entry = sign_a * sign_b * hessian_inv[pairs.index(pair_a), pairs.index(pair_b)]
                    assert sp.simplify(entry - covariant[(mu, nu, rho, sigma)]) == 0

    # Step 2: evaluate all three Wick-contracted channels on generic rational 4-momenta.
    even_coupling, decay_constant, alp_scale, external_mass = sp.symbols(
        'G_V f_pi f_a M_ext', positive=True)
    couplings_d = sp.symbols('d_1:5', real=True)
    d1, d2, d3, _ = couplings_d
    d_a, p_a_tr, d_1, p_1_tr, d_2, p_2_tr = sp.symbols('D_a P_a D_1 P_1 D_2 P_2', real=True)
    trace_12, trace_1a, trace_2a = sp.symbols('T_12 T_1a T_2a', real=True)

    vector_momentum = sp.Matrix([sp.Rational(5, 2), sp.Rational(1, 3), sp.Rational(-1, 2), sp.Rational(2, 5)])
    first_momentum = sp.Matrix([sp.Rational(7, 3), sp.Rational(-2, 5), sp.Rational(3, 4), sp.Rational(1, 2)])
    second_momentum = sp.Matrix([sp.Rational(11, 5), sp.Rational(4, 7), sp.Rational(1, 5), sp.Rational(-3, 4)])
    alp_momentum = vector_momentum + first_momentum + second_momentum
    e1, e2, e3 = sp.Rational(1, 2), sp.Rational(-2, 3), sp.Rational(3, 5)
    e0 = (vector_momentum[1] * e1 + vector_momentum[2] * e2 + vector_momentum[3] * e3) / vector_momentum[0]
    polarization = sp.Matrix([e0, e1, e2, e3])
    assert (vector_momentum.T * metric * polarization)[0] == 0

    def minkowski_sq(vec):
        return (vec.T * metric * vec)[0]

    q_s = first_momentum + second_momentum
    q_t = vector_momentum + second_momentum
    q_u = vector_momentum + first_momentum
    s_val, t_val, u_val = minkowski_sq(q_s), minkowski_sq(q_t), minkowski_sq(q_u)
    m_ext_sq, m_1_sq, m_2_sq, m_a_sq = map(
        minkowski_sq, (vector_momentum, first_momentum, second_momentum, alp_momentum))

    reference_epsilon = sum(
        eps_lower * polarization[mu] * first_momentum[nu] * second_momentum[rho] * vector_momentum[sigma]
        for (mu, nu, rho, sigma), eps_lower in levi_civita_lower)
    assert reference_epsilon != 0

    # <V(k, eps_V) | V_{mu nu}(0) | 0> = (i / M_ext) (k_mu eps*_{V,nu} - k_nu eps*_{V,mu}).
    k_low = metric * vector_momentum
    eps_low = metric * polarization
    external_tensor_low = sp.I * (k_low * eps_low.T - eps_low * k_low.T) / external_mass

    def contract_channel(prop_momentum, current_up, q_out_at_odd, p_source_out, d_tr, p_tr):
        propagator = _covariant_tensor_propagator(prop_momentum, internal_mass)
        effective_tensor_low = sp.zeros(4)
        for mu in range(4):
            for nu in range(4):
                if mu != nu:
                    effective_tensor_low[mu, nu] = sp.simplify(sum(
                        propagator[(mu, nu, rho, sigma)] * current_up[rho, sigma]
                        for rho in range(4) for sigma in range(4)
                        if rho != sigma and current_up[rho, sigma] != 0))
        # i M = (i V_odd) * (i K^{-1}) * (i V_{G_V}) => M = -V_odd(V_ext, K^{-1} J).
        amplitude = -_contract_odd_vvp_vertex(
            external_tensor_low, vector_momentum,
            effective_tensor_low, q_out_at_odd,
            p_source_out, couplings_d, d_tr, p_tr)
        return sp.factor(sp.cancel(amplitude / reference_epsilon))

    # G_V currents L_{G_V} = V^R_{rho sigma} J^{rho sigma} with explicit Fourier phases:
    # s: two outgoing mesons -> (-1/f_pi)^2 (+i p1)(+i p2) = -p1 p2 / f_pi^2.
    current_s = -sp.I * even_coupling / (2 * sp.sqrt(2) * decay_constant**2) * trace_12 * (
        first_momentum * second_momentum.T - second_momentum * first_momentum.T)
    # t, u: one outgoing meson, one incoming ALP -> (-1/f_pi)(+2/f_a)(+i p_i)(-i p_a) = -2 p_i p_a / (f_pi f_a).
    current_t = -sp.I * even_coupling / (sp.sqrt(2) * decay_constant * alp_scale) * trace_1a * (
        first_momentum * alp_momentum.T - alp_momentum * first_momentum.T)
    current_u = -sp.I * even_coupling / (sp.sqrt(2) * decay_constant * alp_scale) * trace_2a * (
        second_momentum * alp_momentum.T - alp_momentum * second_momentum.T)

    coeff_s = contract_channel(q_s, current_s, q_s, -alp_momentum, d_a, p_a_tr)
    coeff_t = contract_channel(q_t, current_t, -q_t, second_momentum, d_2, p_2_tr)
    coeff_u = contract_channel(q_u, current_u, -q_u, first_momentum, d_1, p_1_tr)

    num_s = 4 * ((d1 * m_a_sq - d3 * (m_a_sq - m_ext_sq - s_val)) * d_a - 4 * d2 * p_a_tr)
    num_t = 4 * ((d1 * m_2_sq - d3 * (m_2_sq - m_ext_sq - t_val)) * d_2 - 4 * d2 * p_2_tr)
    num_u = 4 * ((d1 * m_1_sq - d3 * (m_1_sq - m_ext_sq - u_val)) * d_1 - 4 * d2 * p_1_tr)

    ratio_s = sp.simplify(coeff_s / (even_coupling * num_s * trace_12
                                     / (sp.sqrt(2) * decay_constant**2 * external_mass * (s_val - internal_mass**2))))
    ratio_t = sp.simplify(coeff_t / (sp.sqrt(2) * even_coupling * num_t * trace_1a
                                     / (decay_constant * alp_scale * external_mass * (t_val - internal_mass**2))))
    ratio_u = sp.simplify(coeff_u / (sp.sqrt(2) * even_coupling * num_u * trace_2a
                                     / (decay_constant * alp_scale * external_mass * (u_val - internal_mass**2))))
    ratios = sp.Matrix([ratio_s, ratio_t, ratio_u])
    assert ratios == sp.Matrix([1, 1, -1])
    return ratios


def verify_omega_three_pion_crossing():
    """Verify exact s <-> t <-> u crossing symmetry via omega -> pi+ pi- pi0.

    1. Substitute an incoming pi^0 into the a -> omega pi+ pi- odd exchange
       amplitude (2 c_q^A / f_a = -lambda_{pi0}/f_pi, -2{c_q^P,chi}/f_a = +{lambda_{pi0},chi}/f_pi)
       in the isospin-symmetric, ideal-omega, degenerate-M_rho limit and prove
       exact s <-> t <-> u symmetry across all three channels.
    2. Compute omega(k_in, eps_omega) -> pi+(p1) pi-(p2) pi0(p3) directly from
       the same first-principles 6x6 propagator and 24-permutation contractions
       and verify exact agreement with the crossed amplitude in all three channels.
    """
    from itertools import permutations
    metric = sp.diag(1, -1, -1, -1)
    levi_civita_lower = [(indices, -sp.LeviCivita(*indices))
                         for indices in permutations(range(4))]

    lam_pi0 = sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
    lam_pip = sp.Matrix([[0, sp.sqrt(2), 0], [0, 0, 0], [0, 0, 0]])
    lam_pim = sp.Matrix([[0, 0, 0], [sp.sqrt(2), 0, 0], [0, 0, 0]])
    lam1_dag, lam2_dag, lam3_dag = lam_pip.H, lam_pim.H, lam_pi0.H

    t_omega = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 0]]) / sp.sqrt(2)
    rho_basis = [
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]) / sp.sqrt(2),
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / sp.sqrt(2),
        sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]]) / sp.sqrt(2),
    ]

    pion_mass, omega_mass, rho_mass, even_coupling, decay_constant, alp_scale = sp.symbols(
        'm_pi m_omega M_rho G_V f_pi f_a', positive=True)
    d1, d2, d3, d4 = sp.symbols('d_1:5', real=True)
    pair_sq, t_sq, u_sq = sp.symbols('s t u', real=True)
    chi = pion_mass**2 * sp.eye(3)
    c_a_pi0 = -alp_scale / (2 * decay_constant) * lam_pi0
    c_p_pi0 = -alp_scale / (2 * decay_constant) * lam_pi0

    def anticomm(mat_a, mat_b):
        return mat_a * mat_b + mat_b * mat_a

    def comm(mat_a, mat_b):
        return mat_a * mat_b - mat_b * mat_a

    def vvp_num(t_r, deriv_src, mass_src, source_mass, r2):
        d_tr = sp.trace(anticomm(t_omega, t_r) * deriv_src) / 2
        p_tr = sp.trace(anticomm(t_omega, t_r) * mass_src) / 2
        return 4 * ((d1 * source_mass**2 - d3 * (source_mass**2 - omega_mass**2 - r2)) * d_tr
                    - 4 * d2 * p_tr)

    u_a, y_a = 2 * c_a_pi0 / alp_scale, -2 * anticomm(c_p_pi0, chi) / alp_scale
    u_1, y_1 = -lam1_dag / decay_constant, anticomm(lam1_dag, chi) / decay_constant
    u_2, y_2 = -lam2_dag / decay_constant, anticomm(lam2_dag, chi) / decay_constant

    term_s = term_t = term_u = sp.Integer(0)
    for t_r in rho_basis:
        term_s += (even_coupling / (sp.sqrt(2) * decay_constant**2 * omega_mass * (pair_sq - rho_mass**2))
                   * vvp_num(t_r, u_a, y_a, pion_mass, pair_sq) * sp.trace(t_r * comm(lam1_dag, lam2_dag)))
        term_t += (sp.sqrt(2) * even_coupling / (decay_constant * alp_scale * omega_mass * (t_sq - rho_mass**2))
                   * vvp_num(t_r, u_2, y_2, pion_mass, t_sq) * sp.trace(t_r * comm(lam1_dag, c_a_pi0)))
        term_u += (-sp.sqrt(2) * even_coupling / (decay_constant * alp_scale * omega_mass * (u_sq - rho_mass**2))
                   * vvp_num(t_r, u_1, y_1, pion_mass, u_sq) * sp.trace(t_r * comm(lam2_dag, c_a_pi0)))

    term_s = sp.factor(sp.simplify(term_s))
    term_t = sp.factor(sp.simplify(term_t))
    term_u = sp.factor(sp.simplify(term_u))
    assert sp.simplify(term_s.subs(pair_sq, t_sq) - term_t) == 0
    assert sp.simplify(term_s.subs(pair_sq, u_sq) - term_u) == 0
    assert sp.simplify(term_t.subs(t_sq, u_sq) - term_u) == 0

    # Part 2: direct Wick contraction of omega(k_in) -> pi+(p1) pi-(p2) pi0(p3).
    # Exact Pythagorean 4-momenta with m_pi = 1, m_omega = 7, distinct s, t, u.
    p1_v = sp.Matrix([3, 2, 2, 0])
    p2_v = sp.Matrix([3, 0, 2, 2])
    p3_v = sp.Matrix([3, 2, 0, -2])
    k_in = p1_v + p2_v + p3_v
    eps_in = sp.Matrix([sp.Rational(4, 9), 1, 0, 1])
    assert (k_in.T * metric * eps_in)[0] == 0
    k_in_low = metric * k_in
    eps_in_low = metric * eps_in
    # <0 | V_{mu nu}(0) | omega(k_in, eps)> = (-i / m_omega)(k_{in,mu} eps_nu - k_{in,nu} eps_mu).
    v_in_low = -sp.I * (k_in_low * eps_in_low.T - eps_in_low * k_in_low.T) / 7
    ref_w3pi = sum(eps_lower * eps_in[mu] * p1_v[nu] * p2_v[rho] * p3_v[sigma]
                   for (mu, nu, rho, sigma), eps_lower in levi_civita_lower)
    assert ref_w3pi != 0

    direct_channels = []
    for pa, pb, pc, la, lb, lc, crossed_expr, inv_sym in (
        (p1_v, p2_v, p3_v, lam1_dag, lam2_dag, lam3_dag, term_s, pair_sq),
        (p2_v, p3_v, p1_v, lam2_dag, lam3_dag, lam1_dag, term_t, t_sq),
        (p3_v, p1_v, p2_v, lam3_dag, lam1_dag, lam2_dag, term_u, u_sq),
    ):
        q_pair = pa + pb
        r2_val = (q_pair.T * metric * q_pair)[0]
        propagator = _covariant_tensor_propagator(q_pair, rho_mass)
        total = sp.Integer(0)
        for t_r in rho_basis:
            tr_comm = sp.trace(t_r * comm(la, lb))
            if tr_comm == 0:
                continue
            current_up = -sp.I * even_coupling / (2 * sp.sqrt(2) * decay_constant**2) * tr_comm * (
                pa * pb.T - pb * pa.T)
            v_eff = sp.zeros(4)
            for mu in range(4):
                for nu in range(4):
                    if mu != nu:
                        v_eff[mu, nu] = sum(propagator[(mu, nu, rho, sigma)] * current_up[rho, sigma]
                                            for rho in range(4) for sigma in range(4)
                                            if rho != sigma and current_up[rho, sigma] != 0)
            d_c = sp.trace(anticomm(t_omega, t_r) * (-lc / decay_constant)) / 2
            p_c = sp.trace(anticomm(t_omega, t_r) * (anticomm(lc, sp.eye(3)) / decay_constant)) / 2
            total += -_contract_odd_vvp_vertex(
                v_in_low, -k_in, v_eff, q_pair, pc, (d1, d2, d3, d4), d_c, p_c)
        direct_coeff = sp.factor(sp.cancel(total / ref_w3pi))
        # Crossing: eps(eps, p1, p2, p3) = -eps(eps, p1, p2, k_out).
        crossed_eval = crossed_expr.subs({pion_mass: 1, omega_mass: 7, inv_sym: r2_val})
        assert sp.simplify(direct_coeff + crossed_eval) == 0
        direct_channels.append(direct_coeff)

    return sp.Matrix([term_s, term_t, term_u]), sp.Matrix(direct_channels)


def derive_direct_even_vertex():
    """Extract the original-frame G_V aPP contact from both vielbeins.

    Noncommuting symbols denote flavour matrices inside the final trace;
    Lorentz-index labels denote components, never summed in this function.
    The full Lagrangian contracts this expression with V_mu_nu and traces.
    """
    first_field,second_field,alp_field=sp.symbols('P_1 P_2 a')
    first,second,axial,vector=sp.symbols('lambda_1 lambda_2 c_q^A c_q^VS',commutative=False)
    first_mu,first_nu,second_mu,second_nu,alp_mu,alp_nu=sp.symbols('p1_mu p1_nu p2_mu p2_nu pa_mu pa_nu')
    decay_constant,alp_scale,even_coupling=sp.symbols('f_pi f_a G_V',positive=True)
    meson=first_field*first+second_field*second
    commutator=meson*vector-vector*meson
    vielbein_mu=-(first_field*first_mu*first+second_field*second_mu*second)/decay_constant
    vielbein_nu=-(first_field*first_nu*first+second_field*second_nu*second)/decay_constant
    vielbein_mu+=2*alp_field*alp_mu*axial/alp_scale-sp.I*alp_field*alp_mu*commutator/(decay_constant*alp_scale)
    vielbein_nu+=2*alp_field*alp_nu*axial/alp_scale-sp.I*alp_field*alp_nu*commutator/(decay_constant*alp_scale)
    lagrangian=sp.I*even_coupling*(vielbein_mu*vielbein_nu-vielbein_nu*vielbein_mu)/sp.sqrt(2)
    coefficient=sp.expand(lagrangian).coeff(first_field).coeff(second_field).coeff(alp_field)
    assert not coefficient.has(axial)
    return coefficient




if __name__=='__main__':
    main()
    hessian, response, _ = derive_tensor_exchange()
    show('Free antisymmetric tensor Hessian for q=(q0,0,0,qz)',hessian)
    show('VPP source response, six independent tensor components',response)
    print('For L_source=J V_{mu nu}(p1^mu p2^nu-p2^mu p1^nu), '
          'the stationary tensor is 2J(p1 wedge p2)/(q²-M_R²). '
          'For the Fourier-transformed G_V vertex, '
          'J=-i G_V Tr(T_R[lambda1^dagger,lambda2^dagger])/(2 sqrt(2) f_pi²). '
          'This response includes the local part of the tensor propagator.')
    coefficient,null_projection=derive_odd_exchange_amplitude()
    print('Sum the following coefficient over every real Hermitian normalized '
          'generator T_R of the vector nonet, using its own pole mass M_R. '
          'Multiply the sum by epsilon(epsilon_V,p1,p2,k). '
          's=(p1+p2)^2, t=(k+p2)^2, u=(k+p1)^2; k is the outgoing '
          'vector momentum. chi=2 B_0 m_q. Every source and trace is displayed.')
    show('Three strong vector exchanges: coefficient per internal nonet generator',coefficient)
    show('Complete strong odd exchange coefficient times all four fitted nulls',null_projection)
    neutral_commutator,mass_commutator,exchange_factor=derive_diagonal_vector_source_identity()
    show('For diagonal cVS and final omega/phi: [cVS,T_V]',neutral_commutator)
    show('For diagonal cVS: [cVS,chi]',mass_commutator)
    show('aPP vertex times pseudoscalar propagator on its external mass shell',exchange_factor)
    print('For diagonal cVS, the covariant-vector kinetic aVV flavour trace '
          'vanishes. The remaining even terms cancel by conservation of '
          'the diagonal vector current: covariantizing each derivative in '
          'VPP produces h/f_a times that derivative, while the corresponding '
          'pseudoscalar-exchange contribution gives -h/f_a. '
          'This statement assumes cS=0 in the no-mixing basis and [cVS,chi]=0. '
          'Off-diagonal cVS is treated by the general scalar-source '
          'exchange expression below, subject to its stated mass-operator scope.')
    pseudoscalar_vertex=derive_general_vector_source_vertices()
    show('General cVS scalar aPP Lagrangian coefficient after the allowed vector rotation',pseudoscalar_vertex)
    show('Two generic cVS pseudoscalar exchanges per real pseudoscalar generator lambda_R',derive_general_vector_source_exchange())
    show('Residuals of all three explicit epsilon-contraction reductions',derive_exchange_lorentz_contractions())
    show('First-principles Wick-contraction ratios for (s, t, u) channels',derive_first_principles_channel_signs())
    crossed_three_pion, direct_omega_three_pion = verify_omega_three_pion_crossing()
    show('Isospin-symmetric pi^0 -> omega pi^+ pi^- (s, t, u) channels',crossed_three_pion)
    show('Direct first-principles omega -> pi^+ pi^- pi^0 (s, t, u) channels at m_pi=1, m_omega=7',direct_omega_three_pion)
    show('Original-frame direct G_V aPP contact inside Tr(T_V ...), per antisymmetric Lorentz pair',derive_direct_even_vertex())
    print('Sum the last expression over the canonically normalized retained '
          'pseudoscalar mass eigenstates, using their individual masses m_R. '
          'epsilon_dot_p1 and epsilon_dot_p2 denote epsilon_V dot p1 and '
          'epsilon_V dot p2. The expression excludes the rotated vector-mass '
          'spurion vertex unless its parent operator is explicitly retained.')
