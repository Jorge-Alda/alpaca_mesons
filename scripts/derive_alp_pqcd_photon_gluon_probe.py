"""Exploratory tree-level gluonic photon emission at a rational phase-space point.

Run: .venv/bin/python scripts/derive_alp_pqcd_photon_gluon_probe.py
This does not yet constitute a full amplitude derivation.
"""
import sympy as sp
import sys
from functools import lru_cache
from itertools import permutations, product
from scipy.integrate import dblquad, quad
from sympy.physics.matrices import mgamma

GAMMA = [mgamma(i) for i in range(4)]
GAMMA_5 = mgamma(5)
METRIC = (1, -1, -1, -1)


def leading_diagram_inventory():
    """List photon-emission diagrams after identifying identical gluon legs."""
    assignments = set()
    for gluon_lines in permutations((0, 1)):
        for emitting_line, order in product(range(2), ('before', 'after')):
            # The two gluon legs of the local vertex are identical. Its
            # differentiated vertex already includes their permutations.
            assignments.add((tuple(sorted(gluon_lines)), emitting_line, order))
    return tuple(sorted(assignments))


def lowest_order_gluon_vertex_counts():
    """Count gluon vertices through two extra powers of the strong coupling.

    A connected hard diagram requires at least one gluon attachment to each
    outgoing quark line. A triple-gluon vertex carries one power of g_s and a
    four-gluon vertex carries two. The three- and four-gluon ALP contacts
    carry one and two extra powers respectively. The common g_s**2 in the
    ALP operator is not included in the count.
    """
    return tuple((alp_gluons, first_line, second_line, triple_gluon, four_gluon)
                 for alp_gluons in range(2, 5)
                 for first_line in range(1, 3)
                 for second_line in range(1, 3)
                 for triple_gluon in range(3)
                 for four_gluon in range(2)
                 if (alp_gluons-2 + first_line + second_line
                     + triple_gluon + 2*four_gluon == 2))


def gluon_skeleton_loop_number(vertex_counts):
    """Count loops after each connected open fermion line is collapsed."""
    alp_gluons, first_line, second_line, triple_gluon, four_gluon = vertex_counts
    gluon_ends = alp_gluons + first_line + second_line + 3*triple_gluon + 4*four_gluon
    gluon_edges = sp.Rational(gluon_ends, 2)
    skeleton_vertices = 3 + triple_gluon + four_gluon
    return gluon_edges-skeleton_vertices+1


def conversion_photon_vertex_counts():
    """Count photon vertices for a connected conversion graph at lowest order.

    One or zero photons from the ALP contact are external. The remaining
    contact photons attach to quark lines; if neither is external, the real
    photon also attaches to a quark line. The two electromagnetic powers in
    the ALP coefficient are common and are not included in this count.
    """
    return tuple((contact_photons_external,
                  2-contact_photons_external + 1-contact_photons_external)
                 for contact_photons_external in (0, 1))


def gluon_line_momenta(first, second, photon, first_fraction, second_fraction, emitter):
    """Return crossed-line gluon momenta for the specified photon emitter."""
    first_line = first_fraction*first + (1-second_fraction)*second
    second_line = second_fraction*second + (1-first_fraction)*first
    return tuple(line+(photon if emitter == index else sp.zeros(4, 1))
                 for index, line in enumerate((first_line, second_line)))


def fermion_wick_pairing_signs():
    """Obtain the two fermion-pairing signs from the Wick determinant.

    The rows and columns label the same ordered quark and antiquark fields
    in both photon and gluon diagrams. Insertions on a propagator do not
    change this external-field permutation.
    """
    direct_first, crossed_first, crossed_second, direct_second = sp.symbols(
        'S_11 S_12 S_21 S_22', commutative=True)
    contraction = sp.det(sp.Matrix([[direct_first, crossed_first],
                                    [crossed_second, direct_second]]))
    return (sp.expand(contraction).coeff(direct_first*direct_second),
            sp.expand(contraction).coeff(crossed_first*crossed_second))


def quark_source_diagram_inventory():
    """Enumerate source insertions into each one-gluon photon-emission graph."""
    diagrams = []
    for _, emitting_line, order in leading_diagram_inventory():
        for source_line in range(2):
            number_vertices = 2 if source_line == emitting_line else 1
            for insertion in range(number_vertices + 1):
                diagrams.append((emitting_line, order, source_line, insertion))
    return tuple(diagrams)


def two_gauge_vertex_coefficient():
    """Differentiate the quadratic F-tilde-F term with incoming momenta."""
    first_field, second_field = sp.symbols('A_1 A_2', real=True)
    first_momentum = sp.Matrix(sp.symbols('k_1_0:4', real=True))
    second_momentum = sp.Matrix(sp.symbols('k_2_0:4', real=True))
    first_polarization = sp.Matrix(sp.symbols('epsilon_1_0:4', real=True))
    second_polarization = sp.Matrix(sp.symbols('epsilon_2_0:4', real=True))
    # d_mu A_nu -> -i k_mu epsilon_nu for incoming modes.
    field_strength = -sp.I * (first_field*first_momentum*first_polarization.T
                              + second_field*second_momentum*second_polarization.T)
    density = 2*sum(sp.LeviCivita(mu, nu, rho, sigma)
                    * field_strength[mu, nu]*field_strength[rho, sigma]
                    for mu in range(4) for nu in range(4)
                    for rho in range(4) for sigma in range(4))
    vertex = sp.diff(density, first_field, second_field)
    contraction = sp.det(sp.Matrix.hstack(first_momentum, first_polarization,
                                           second_momentum, second_polarization))
    return sp.simplify(vertex + 4*contraction)


def common_anomalous_vertex_audit():
    """Derive both tensor orderings from the same ordered external fields."""
    first_field, second_field = sp.symbols('a_1 a_2', real=True)
    first_momentum = sp.Matrix(sp.symbols('p_1_0:4', real=True))
    second_momentum = sp.Matrix(sp.symbols('p_2_0:4', real=True))
    first_current = sp.Matrix(sp.symbols('j_1_0:4', real=True))
    second_current = sp.Matrix(sp.symbols('j_2_0:4', real=True))
    field_gradient = -sp.I*(first_field*first_momentum*first_current.T
                           + second_field*second_momentum*second_current.T)
    density = 2*sum(sp.LeviCivita(mu, nu, rho, sigma)
                    * field_gradient[mu, nu]*field_gradient[rho, sigma]
                    for mu in range(4) for nu in range(4)
                    for rho in range(4) for sigma in range(4))
    vertex = sp.diff(density, first_field, second_field)
    photon_order = sp.det(sp.Matrix.hstack(first_momentum, first_current,
                                          second_momentum, second_current))
    gluon_order = sp.det(sp.Matrix.hstack(first_current, second_current,
                                         first_momentum, second_momentum))
    return sp.simplify(vertex+4*photon_order), sp.simplify(vertex-4*gluon_order)


def feynman_prefactors():
    """Track i factors before resolving tensor and external-state orientations."""
    e, g_s, coefficient_gluon, coefficient_photon, f_1, f_2 = sp.symbols(
        'e g_s kappa_G kappa_gamma f_1 f_2', real=True)
    # Vertex +4 i kappa in the current-current-momentum-momentum ordering
    # used by probe; two -i gluon propagators; two i g_s vertices;
    # i e photon vertex; i fermion propagator; two i f/4 projectors;
    # crossed fermion permutation -1. Colour factors are kept separate.
    gluon_iM = (4*sp.I*coefficient_gluon) * (-sp.I)**2 * (sp.I*g_s)**2
    gluon_iM *= sp.I*e * sp.I * (sp.I*f_1/4)*(sp.I*f_2/4)*(-1)
    # Contact vertex, virtual-photon propagator and i e current vertex.
    photon_iM = (-4*sp.I*coefficient_photon)*(-sp.I)*(sp.I*e)
    current_iM = (sp.I*e)*(sp.I*g_s)**2*(-sp.I)*sp.I*(sp.I*f_1/4)*(sp.I*f_2/4)*(-1)
    return (sp.simplify(gluon_iM/sp.I), sp.simplify(photon_iM/sp.I),
            sp.simplify(current_iM/sp.I))


def gluon_vertex_orientation_check():
    """Compare density differentiation with the index order used in probe."""
    return all(-4*sp.LeviCivita(rho, mu, sigma, nu)
               == 4*sp.LeviCivita(mu, nu, rho, sigma)
               for mu in range(4) for nu in range(4)
               for rho in range(4) for sigma in range(4))


def colour_factors():
    """Colour-singlet projectors, with tr(T^a T^b)=delta^ab/2."""
    imaginary = sp.I
    generators = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])/2,
        sp.Matrix([[0, -imaginary, 0], [imaginary, 0, 0], [0, 0, 0]])/2,
        sp.diag(1, -1, 0)/2,
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]])/2,
        sp.Matrix([[0, 0, -imaginary], [0, 0, 0], [imaginary, 0, 0]])/2,
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]])/2,
        sp.Matrix([[0, 0, 0], [0, 0, -imaginary], [0, imaginary, 0]])/2,
        sp.diag(1, 1, -2)/(2*sp.sqrt(3)),
    ]
    return (sp.simplify(sum(sp.trace(t)**2 for t in generators)/9),
            sp.simplify(sum(sp.trace(t*t) for t in generators)/9))


def charged_pion_flavour_factors():
    """Charges on crossed lines using outgoing conjugate flavour matrices."""
    charges = sp.diag(sp.Rational(2, 3), sp.Rational(-1, 3), sp.Rational(-1, 3))
    pion_plus = sp.sqrt(2)*sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])
    pion_minus = pion_plus.T
    first_outgoing = pion_plus.H
    second_outgoing = pion_minus.H
    return (sp.trace(charges*second_outgoing*first_outgoing),
            sp.trace(charges*first_outgoing*second_outgoing))


def slash(momentum):
    return sum((METRIC[i] * momentum[i] * GAMMA[i] for i in range(4)), sp.zeros(4))


def projector_axial_current_checks():
    """Check axial projections and Dirac conjugation of the projectors."""
    momentum = sp.Matrix(sp.symbols('p_0:4', real=True))
    decay_constant = sp.symbols('f_P', real=True)
    incoming = sp.I*decay_constant*slash(momentum)*GAMMA_5/4
    outgoing = -sp.I*decay_constant*slash(momentum)*GAMMA_5/4
    return ([sp.simplify(sp.trace(GAMMA[mu]*GAMMA_5*incoming)
                         + sp.I*decay_constant*momentum[mu]) for mu in range(4)],
            [sp.simplify(sp.trace(GAMMA[mu]*GAMMA_5*outgoing)
                         - sp.I*decay_constant*momentum[mu]) for mu in range(4)],
            sp.simplify(GAMMA[0]*incoming.H*GAMMA[0]-outgoing))


def outgoing_bilocal_conjugation_checks():
    """Conjugate the ordered leading-twist axial bilocal of Ball:2006wn."""
    fraction, momentum_separation = sp.symbols('u p_dot_z', real=True)
    odd, even = sp.symbols('a_1 a_2', real=True)
    separation = sp.Matrix(sp.symbols('z_0:4', real=True))
    axial_matrix = slash(separation)*GAMMA_5
    distribution = 6*fraction*(1-fraction)*(1+3*odd*(2*fraction-1)
        + sp.Rational(3, 2)*even*(5*(2*fraction-1)**2-1))
    incoming = sp.I*sp.exp(sp.I*(2*fraction-1)*momentum_separation)*distribution
    outgoing = -sp.I*sp.exp(-sp.I*(2*fraction-1)*momentum_separation)*distribution
    reversed_outgoing = -sp.I*sp.exp(sp.I*(2*fraction-1)*momentum_separation)*distribution.subs(
        fraction, 1-fraction)
    return (sp.simplify(GAMMA[0]*axial_matrix.H*GAMMA[0]-axial_matrix),
            sp.simplify(sp.conjugate(incoming)-outgoing),
            sp.simplify(outgoing.subs(fraction, 1-fraction)-reversed_outgoing))


def square(momentum):
    return sum(METRIC[i]*momentum[i]**2 for i in range(4))


def emission(outgoing_quark, outgoing_antiquark, photon, polarization, index):
    gluon_vertex = METRIC[index] * GAMMA[index]
    return (slash(polarization) * slash(outgoing_quark+photon) * gluon_vertex
            / square(outgoing_quark+photon)
            - gluon_vertex * slash(outgoing_antiquark+photon) * slash(polarization)
            / square(outgoing_antiquark+photon))


def probe(polarization, first_fraction=sp.Rational(2, 5), second_fraction=sp.Rational(3, 7),
          first_energy=1, second_energy=1, photon_energy=1, angle_parameter=1,
          simplify_result=True):
    first = sp.Matrix([first_energy, 0, 0, first_energy])
    second = sp.Matrix([second_energy, 0, 0, -second_energy])
    angle_parameter = sp.sympify(angle_parameter)
    cosine = (1-angle_parameter**2)/(1+angle_parameter**2)
    sine = 2*angle_parameter/(1+angle_parameter**2)
    photon = sp.Matrix([photon_energy, photon_energy*sine, 0, photon_energy*cosine])
    quark_first = first*first_fraction
    antiquark_first = first*(1-first_fraction)
    quark_second = second*second_fraction
    antiquark_second = second*(1-second_fraction)
    projector_first = slash(first)*GAMMA_5
    projector_second = slash(second)*GAMMA_5
    result = []
    for emitter in (0, 1):
        first_gluon, second_gluon = gluon_line_momenta(
            first, second, photon, first_fraction, second_fraction, emitter)
        total = sp.S.Zero
        for mu in range(4):
            for nu in range(4):
                tensor = sum(sp.LeviCivita(mu, nu, rho, sigma)
                             * METRIC[rho]*first_gluon[rho]
                             * METRIC[sigma]*second_gluon[sigma]
                             for rho in range(4) for sigma in range(4))
                if not tensor:
                    continue
                first_vertex = (emission(quark_first, antiquark_second, photon, polarization, mu)
                                if emitter == 0 else METRIC[mu]*GAMMA[mu])
                second_vertex = (emission(quark_second, antiquark_first, photon, polarization, nu)
                                 if emitter == 1 else METRIC[nu]*GAMMA[nu])
                total += tensor * sp.trace(projector_first*first_vertex*projector_second*second_vertex)
        value = total/(square(first_gluon)*square(second_gluon))
        result.append(sp.simplify(value) if simplify_result else value)
    return result


def pion_current_probe(polarization, first_fraction=sp.Rational(2, 5),
                       second_fraction=sp.Rational(3, 7), first_energy=1,
                       second_energy=1):
    """Stripped one-gluon pion current with an incoming virtual photon."""
    first = sp.Matrix([first_energy, 0, 0, first_energy])
    second = sp.Matrix([second_energy, 0, 0, -second_energy])
    photon = -first-second
    first_quark, first_antiquark = first*first_fraction, first*(1-first_fraction)
    second_quark, second_antiquark = second*second_fraction, second*(1-second_fraction)
    first_line = first_quark+second_antiquark
    second_line = second_quark+first_antiquark
    first_projector = slash(first)*GAMMA_5
    second_projector = slash(second)*GAMMA_5
    results = []
    for emitter in (0, 1):
        total = sp.S.Zero
        for index in range(4):
            first_vertex = (emission(first_quark, second_antiquark, photon, polarization, index)
                            if emitter == 0 else METRIC[index]*GAMMA[index])
            # One lower and one upper gluon index for a single propagator.
            second_vertex = (emission(second_quark, first_antiquark, photon, polarization, index)
                             if emitter == 1 else METRIC[index]*GAMMA[index])
            total += METRIC[index]*sp.trace(first_projector*first_vertex*second_projector*second_vertex)
        gluon_momentum = second_line if emitter == 0 else first_line
        results.append(sp.simplify(total/square(gluon_momentum)))
    return results


def pion_current_calibration():
    """Compare with the analytically continued asymptotic pion form factor."""
    x, y = sp.symbols('x_1 x_2', positive=True)
    current = pion_current_probe(sp.Matrix([0, 0, 0, 2]), x, y)
    weights = charged_pion_flavour_factors()
    integrated = [sp.integrate(sp.integrate(sp.factor(6*x*(1-x)*6*y*(1-y)
                                                      * weights[i]*current[i]),
                                            (x, 0, 1)), (y, 0, 1)) for i in range(2)]
    e, g_s, coefficient_gluon, coefficient_photon, f_1, f_2 = sp.symbols(
        'e g_s kappa_G kappa_gamma f_1 f_2', real=True)
    alpha_s, f_pi = sp.symbols('alpha_s f_pi', positive=True)
    # Each physical pion flavor matrix is lambda/sqrt(2). d^2=-4 at this point.
    derived = sum(integrated)*colour_factors()[1]*feynman_prefactors()[2]/2/(-4)
    derived = derived.subs({f_1: sp.sqrt(2)*f_pi, f_2: sp.sqrt(2)*f_pi,
                            g_s**2: 4*sp.pi*alpha_s})
    expected = e*(-16*sp.pi*alpha_s*f_pi**2/4)
    return integrated, sp.simplify(derived), sp.simplify(derived-expected)


def conversion_tensor_at_probe():
    """Evaluate epsilon_lower(k, polarization, p1+p2, p1-p2)."""
    first = sp.Matrix([1, 0, 0, 1])
    second = sp.Matrix([1, 0, 0, -1])
    photon = sp.Matrix([1, 1, 0, 0])
    polarization = sp.Matrix([0, 0, 1, 0])
    return -sp.det(sp.Matrix.hstack(photon, polarization, first+second, first-second))


def conversion_tensor_orientation_check():
    """Direct lower-index epsilon contraction versus the determinant."""
    photon = sp.Matrix([1, 1, 0, 0])
    polarization = sp.Matrix([0, 0, 1, 0])
    pair = sp.Matrix([2, 0, 0, 0])
    difference = sp.Matrix([0, 0, 0, 2])
    contraction = -sum(sp.LeviCivita(mu, nu, rho, sigma)*photon[mu]*polarization[nu]
                       *pair[rho]*difference[sigma] for mu in range(4) for nu in range(4)
                       for rho in range(4) for sigma in range(4))
    return sp.simplify(contraction-conversion_tensor_at_probe())


def conversion_current_orientation_check():
    """Contract the anomalous photon tensor directly with the calibrated current."""
    k = sp.Matrix([1, 1, 0, 0])
    polarization = sp.Matrix([0, 0, 1, 0])
    q = sp.Matrix([2, 0, 0, 0])
    current = sp.Matrix(sp.symbols('J_0:4', real=True))
    contraction = -sp.det(sp.Matrix.hstack(k, polarization, q, current))
    current_polarization = sp.Matrix([METRIC[i]*sp.diff(contraction, current[i])
                                      for i in range(4)])
    # The pion-current calibration uses this same polarization and includes e.
    integrated, _, _ = pion_current_calibration()
    e, g_s, coefficient_gluon, coefficient_photon, f_1, f_2 = sp.symbols(
        'e g_s kappa_G kappa_gamma f_1 f_2', real=True)
    alpha_s, f_pi = sp.symbols('alpha_s f_pi', positive=True)
    current_amplitude = sum(integrated)*colour_factors()[1]*feynman_prefactors()[2]/2
    current_amplitude = current_amplitude.subs({f_1: sp.sqrt(2)*f_pi,
                                                 f_2: sp.sqrt(2)*f_pi,
                                                 g_s**2: 4*sp.pi*alpha_s})
    direct_conversion = -4*coefficient_photon*current_amplitude/square(q)
    expected = -16*sp.pi*e*coefficient_photon*alpha_s*f_pi**2
    return current_polarization, sp.simplify(direct_conversion-expected)


def gluon_ward_test():
    """Contract each ALP two-gluon index with its lower momentum."""
    first = sp.symbols('l_1_0:4', real=True)
    second = sp.symbols('l_2_0:4', real=True)
    tensor = [[sum(sp.LeviCivita(mu, nu, rho, sigma)
                   * METRIC[rho]*first[rho]*METRIC[sigma]*second[sigma]
                   for rho in range(4) for sigma in range(4))
               for nu in range(4)] for mu in range(4)]
    return ([sp.simplify(sum(METRIC[mu]*first[mu]*tensor[mu][nu] for mu in range(4)))
             for nu in range(4)],
            [sp.simplify(sum(METRIC[nu]*second[nu]*tensor[mu][nu] for nu in range(4)))
             for mu in range(4)])


def photon_line_ward_test():
    """Massless open-line Ward identity at independent symbolic energies."""
    quark_energy, antiquark_energy, photon_energy = sp.symbols(
        'E_q E_antiquark E_gamma', positive=True)
    angle = sp.symbols('t', positive=True)
    quark = sp.Matrix([quark_energy, 0, 0, quark_energy])
    antiquark = sp.Matrix([antiquark_energy, 0, 0, -antiquark_energy])
    photon = sp.Matrix([photon_energy, 2*photon_energy*angle/(1+angle**2), 0,
                        photon_energy*(1-angle**2)/(1+angle**2)])
    # For the Ward replacement, slash(k)**2=0. Factor each numerator
    # before combining denominators to avoid a large intermediate expression.
    quark_denominator = sp.factor(square(quark + photon))
    antiquark_denominator = sp.factor(square(antiquark + photon))
    results = []
    for index in range(4):
        vertex = METRIC[index]*GAMMA[index]
        first = (slash(quark)*slash(photon)*slash(quark)*vertex*slash(antiquark))
        second = (slash(quark)*vertex*slash(antiquark)*slash(photon)*slash(antiquark))
        results.append((first.applyfunc(sp.factor)/quark_denominator
                        - second.applyfunc(sp.factor)/antiquark_denominator)
                       .applyfunc(sp.cancel))
    return results


def invariant_transform_checks():
    """Check the two anomaly-invariant coefficients for diagonal rotations."""
    c_gluon, c_photon, number_colours = sp.symbols('c_G c_gamma N_c', real=True)
    axial = sp.diag(*sp.symbols('c_u c_d c_s', real=True))
    rotation = sp.diag(*sp.symbols('kappa_u kappa_d kappa_s', real=True))
    charges = sp.diag(sp.Rational(2, 3), sp.Rational(-1, 3), sp.Rational(-1, 3))
    gluon_before = c_gluon + sp.trace(axial)
    gluon_after = c_gluon-sp.trace(rotation)+sp.trace(axial+rotation)
    photon_before = c_photon + 2*number_colours*sp.trace(charges**2*axial)
    photon_after = (c_photon-2*number_colours*sp.trace(charges**2*rotation)
                    + 2*number_colours*sp.trace(charges**2*(axial+rotation)))
    return sp.simplify(gluon_after-gluon_before), sp.simplify(photon_after-photon_before)


def assembled_source_shift_check():
    """Check the coherent sum under the sourced diagonal axial rotation."""
    c_gluon, c_photon = sp.symbols('c_G c_gamma', real=True)
    gluon_coefficient, photon_coefficient = sp.symbols('coefficient_gluon coefficient_photon', real=True)
    axial = sp.diag(*sp.symbols('c_u c_d c_s', real=True))
    rotation = sp.diag(*sp.symbols('kappa_u kappa_d kappa_s', real=True))
    charges = sp.diag(sp.Rational(2, 3), sp.Rational(-1, 3), sp.Rational(-1, 3))
    before = (gluon_coefficient*(c_gluon+sp.trace(axial))
              + photon_coefficient*(c_photon+6*sp.trace(charges**2*axial)))
    after = (gluon_coefficient*(c_gluon-sp.trace(rotation)+sp.trace(axial+rotation))
             + photon_coefficient*(c_photon-6*sp.trace(charges**2*rotation)
                                   + 6*sp.trace(charges**2*(axial+rotation))))
    return sp.simplify(after-before)


def massless_current_telescope(number_of_gauge_vertices, axial):
    """Cancel interior terms from all insertions of a conserved current on a line.

    Gamma vertices and propagators are noncommuting placeholders. For an axial
    insertion gamma5 is moved to the right, using its anticommutation with each
    massless propagator and vector vertex. External inverse propagators vanish
    between on-shell spinors and are omitted from the returned interior sum.
    """
    vertices = sp.symbols(f'V_0:{number_of_gauge_vertices}', commutative=False)
    before = sp.symbols(f'A_0:{number_of_gauge_vertices}', commutative=False)
    after = sp.symbols(f'B_0:{number_of_gauge_vertices}', commutative=False)
    gamma5 = sp.Symbol('gamma5', commutative=False)
    total = sp.S.Zero
    for insertion in range(number_of_gauge_vertices+1):
        if insertion:
            prefix = []
            for i in range(insertion):
                prefix.append(vertices[i])
                if i < insertion-1:
                    prefix.append(before[i])
            suffix = [after[insertion-1]] if insertion < number_of_gauge_vertices else []
            for i in range(insertion, number_of_gauge_vertices):
                suffix.append(vertices[i])
                if i < number_of_gauge_vertices-1:
                    suffix.append(after[i])
            total += sp.Mul(*prefix, *suffix, gamma5 if axial else 1) * (
                (-1)**len(suffix) if axial else 1)
        if insertion < number_of_gauge_vertices:
            prefix = []
            for i in range(insertion):
                prefix.extend((vertices[i], before[i]))
            suffix = []
            for i in range(insertion, number_of_gauge_vertices):
                suffix.append(vertices[i])
                if i < number_of_gauge_vertices-1:
                    suffix.append(after[i])
            total += sp.Mul(*prefix, *suffix, gamma5 if axial else 1) * (
                (-1)**len(suffix) if axial else -1)
    return sp.expand(total)


def gluon_convolution(tolerance=1e-8):
    """Numerical asymptotic-DA diagnostic at the stated hard point."""
    x, y = sp.symbols('x_1 x_2', positive=True)
    contributions = probe(sp.Matrix([0, 0, 1, 0]), x, y)
    weights = charged_pion_flavour_factors()
    results = []
    for index, value in enumerate(contributions):
        integrand = sp.factor(6*x*(1-x)*6*y*(1-y)*weights[index]*value/2)
        numerical = sp.lambdify((x, y), integrand, 'numpy')
        integrated, error = dblquad(lambda second, first: numerical(first, second),
                                    0, 1, lambda _: 0, lambda _: 1,
                                    epsabs=tolerance, epsrel=tolerance)
        results.append((integrand, integrated, error))
    return results


def one_dimensional_gluon_convolution(tolerance=1e-9):
    """Independently integrate one momentum fraction analytically at the hard point."""
    x, y = sp.symbols('x_1 x_2', positive=True)
    first_integrand = sp.factor(18*x*(1-x)*y*(1-y)
                                * charged_pion_flavour_factors()[0]
                                * probe(sp.Matrix([0, 0, 1, 0]), x, y)[0])
    numerator, denominator = sp.fraction(first_integrand)
    quotient, remainder = sp.div(numerator, denominator, y)
    linear_coefficient = sp.diff(denominator, y)
    polynomial_part = sp.integrate(quotient, (y, 0, 1))
    # The denominator is negative throughout the interior at this point.
    logarithm_argument = sp.factor(denominator.subs(y, 1)/denominator.subs(y, 0))
    integrated = sp.factor(polynomial_part) + remainder/linear_coefficient*sp.log(logarithm_argument)
    numerical = sp.lambdify(x, integrated, 'numpy')
    return quad(numerical, 0, 1, epsabs=tolerance, epsrel=tolerance)


def general_endpoint_polynomials():
    """DA-weighted numerator and denominator at both potentially singular corners."""
    x, y, first_energy, second_energy, photon_energy, angle, u, v = sp.symbols(
        'x y E_1 E_2 E_gamma t u v', positive=True)
    traces = probe(sp.Matrix([0, 0, 1, 0]), x, y, first_energy, second_energy,
                   photon_energy, angle, simplify_result=False)
    results = []
    for trace, substitution in zip(traces, ({x: u, y: 1-v}, {x: 1-u, y: v})):
        numerator, denominator = sp.fraction(sp.factor(36*x*(1-x)*y*(1-y)*trace))
        results.append((sp.factor(numerator.subs(substitution)),
                        sp.factor(denominator.subs(substitution))))
    return (first_energy, second_energy, photon_energy, angle, u, v), results


@lru_cache(maxsize=1)
def general_da_integrands():
    """Return Gegenbauer-truncated DA-weighted traces at general hard kinematics."""
    x, y, first, second, photon, angle = sp.symbols(
        'x y E_1 E_2 E_gamma t', positive=True)
    first_odd, first_even, second_odd, second_even = sp.symbols('a1_1 a2_1 a1_2 a2_2', real=True)
    traces = probe(sp.Matrix([0, 0, 1, 0]), x, y, first, second, photon, angle,
                   simplify_result=False)
    weights = charged_pion_flavour_factors()
    first_shape = 1 + 3*first_odd*(2*x-1) + sp.Rational(3, 2)*first_even*(5*(2*x-1)**2-1)
    second_shape = 1 + 3*second_odd*(2*y-1) + sp.Rational(3, 2)*second_even*(5*(2*y-1)**2-1)
    return tuple(sp.lambdify((x, y, first, second, photon, angle,
                              first_odd, first_even, second_odd, second_even),
                             sp.factor(18*x*(1-x)*y*(1-y)*weights[i]*trace)
                             * first_shape*second_shape, 'numpy')
                 for i, trace in enumerate(traces))


@lru_cache(maxsize=1)
def pion_current_da_ratio():
    """Derive the pion-current convolution relative to asymptotic DAs."""
    x, y = sp.symbols('x_1 x_2', positive=True)
    first_odd, first_even, second_odd, second_even = sp.symbols('a1_1 a2_1 a1_2 a2_2', real=True)

    def distribution(z, odd, even):
        return 6*z*(1-z)*(1+3*odd*(2*z-1)
                           + sp.Rational(3, 2)*even*(5*(2*z-1)**2-1))

    current = pion_current_probe(sp.Matrix([0, 0, 0, 2]), x, y)
    weights = charged_pion_flavour_factors()
    weighted = distribution(x, first_odd, first_even)*distribution(y, second_odd, second_even)
    integrals = [sp.integrate(sp.integrate(sp.factor(weighted*weights[i]*current[i]),
                                          (x, 0, 1)), (y, 0, 1)) for i in range(2)]
    return sp.factor(sum(integrals)/(-144))


def general_hard_point_coefficients(first, second, photon, angle, tolerance=1e-8,
                                    first_odd=0, first_even=0, second_odd=0, second_even=0):
    """Convolved coefficients, with common e*f_pi**2/(f_a) factored out.

    Energies use a common unit. The two returned numbers multiply alpha_s**2*c_GA
    and alpha_em*alpha_s*c_gammaA, respectively. The photon polarization is
    normal to the decay plane. The DAs retain the first two Gegenbauer moments.
    """
    numerical_integrals = []
    for integrand in general_da_integrands():
        value, error = dblquad(lambda y, x: integrand(x, y, first, second, photon, angle,
                                                      first_odd, first_even, second_odd, second_even),
                               0, 1, lambda _: 0, lambda _: 1,
                               epsabs=tolerance, epsrel=tolerance)
        numerical_integrals.append((value, error))
    gluon = -(2/9)*sum(value for value, error in numerical_integrals)
    sine = 2*angle/(1+angle**2)
    pair_invariant = 4*first*second
    tensor = -4*first*second*photon*sine
    # Exact ratio of the two-DA pion-current convolution to its asymptotic value.
    moments = sp.symbols('a1_1 a2_1 a1_2 a2_2', real=True)
    current_ratio = float(pion_current_da_ratio().subs(dict(zip(
        moments, (first_odd, first_even, second_odd, second_even)))))
    conversion = 16*tensor/pair_invariant**2*current_ratio
    return gluon, conversion, numerical_integrals


def hard_point_assembly(tolerance=1e-8):
    """Illustrative leading-twist contributions at the stated hard point."""
    e, alpha_s, alpha_em, f_pi, f_a, c_GA, c_gammaA = sp.symbols(
        'e alpha_s alpha_em f_pi f_a c_GA c_gammaA', real=True)
    energy = sp.symbols('E', positive=True)
    coefficient_gluon = alpha_s*c_GA/(4*sp.pi*f_a)
    coefficient_photon = alpha_em*c_gammaA/(4*sp.pi*f_a)
    gluon_prefactor = -e*(sp.sqrt(2)*f_pi)**2*(4*sp.pi*alpha_s)*coefficient_gluon/4
    sum_convolution = sum(result[1] for result in gluon_convolution(tolerance))
    gluon = sp.simplify(gluon_prefactor*colour_factors()[1]*sum_convolution/energy)
    form_factor = -16*sp.pi*alpha_s*f_pi**2/4
    photon = sp.simplify((-4*e*coefficient_photon)*form_factor/4*conversion_tensor_at_probe()/energy)
    return gluon, photon


def main():
    print('Direct and crossed colour contractions:',
          [sp.latex(value) for value in colour_factors()])
    print('Charged pion crossed-line flavour factors:',
          [sp.latex(value) for value in charged_pion_flavour_factors()])
    print('Two-gauge-vertex coefficient check:', sp.latex(two_gauge_vertex_coefficient()))
    print('Stripped M prefactors (gluon, photon, pion current):',
          [sp.latex(value) for value in feynman_prefactors()])
    print('Pion current probe:', [sp.latex(value) for value in
          pion_current_probe(sp.Matrix([0, 0, 0, 2]))])
    print('Pion current Ward check:', [sp.latex(value) for value in
          pion_current_probe(sp.Matrix([-2, 0, 0, 0]))])
    print('Conversion tensor at probe:', sp.latex(conversion_tensor_at_probe()))
    print('Conversion tensor orientation check:', sp.latex(conversion_tensor_orientation_check()))
    print('Two-gluon longitudinal contractions:', gluon_ward_test())
    print('Symbolic photon open-line Ward check:',
          all(value == sp.zeros(4) for value in photon_line_ward_test()))
    print('Anomaly-invariant coupling checks:', invariant_transform_checks())
    if '--pion-symbolic' in sys.argv:
        x, y = sp.symbols('x_1 x_2', positive=True)
        current = pion_current_probe(sp.Matrix([0, 0, 0, 2]), x, y)
        weights = charged_pion_flavour_factors()
        integrated = [sp.integrate(sp.integrate(sp.factor(6*x*(1-x)*6*y*(1-y)*weights[i]*current[i]),
                                                (x, 0, 1)), (y, 0, 1)) for i in range(2)]
        print('Pion current symbolic:', [sp.latex(value) for value in current])
        print('Asymptotic DA integrals:', [sp.latex(value) for value in integrated])
        print('Calibrated pion current and difference:',
              [sp.latex(value) for value in pion_current_calibration()[1:]])
    if '--gluon-convolution' in sys.argv:
        for integrand, integrated, error in gluon_convolution(1e-9):
            print('Gluon convolution integrand:', sp.latex(integrand))
            print(f'Gluon convolution: {integrated:.12g} (estimated error {error:.3g})')
        print('Illustrative hard-point assembly:',
              [sp.latex(value) for value in hard_point_assembly(1e-9)])
    if '--general-hard' in sys.argv:
        print('General hard-point coefficients and integral errors:',
              general_hard_point_coefficients(2, 3, 4, 0.5, 1e-8,
                                              first_even=0.2, second_even=0.2))
    for name, polarization in [('transverse', sp.Matrix([0, 0, 1, 0])),
                               ('photon Ward', sp.Matrix([1, 1, 0, 0]))]:
        print(name, [sp.latex(value) for value in probe(polarization)])
    if '--symbolic' in sys.argv:
        first_fraction, second_fraction = sp.symbols('x_1 x_2', positive=True)
        first_energy, second_energy, photon_energy, angle_parameter = sp.symbols(
            'E_1 E_2 E_gamma t', positive=True)
        values = probe(sp.Matrix([0, 0, 1, 0]), first_fraction, second_fraction,
                       first_energy, second_energy, photon_energy, angle_parameter,
                       simplify_result=False)
        for value in values:
            print('Unsimplified transverse contribution:', sp.latex(value))


if __name__ == '__main__':
    main()
