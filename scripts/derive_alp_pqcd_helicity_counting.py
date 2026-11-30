"""Helicity and chirality counting for exclusive hadronic ALP decays at large m_a.

Run: .venv/bin/python scripts/derive_alp_pqcd_helicity_counting.py

Question
--------
For each of the field-redefinition invariant couplings c_GA, c_q^AP and c_q^VS
of Alda:2026nrd, which exclusive channels (pseudoscalar, vector, photon and
baryon final states) receive a leading-power amplitude in collinear
perturbative QCD, and by which power of m_a are the other channels suppressed?

Conventions and units
---------------------
Natural units, metric (+,-,-,-).  Dirac matrices in the Weyl (chiral)
representation, gamma_5 = i gamma^0 gamma^1 gamma^2 gamma^3 = diag(-1,-1,1,1),
P_R = (1 + gamma_5)/2, P_L = (1 - gamma_5)/2.  Antiquark spinors are the
charge conjugates v_h(p) = i gamma^2 u_h(p)^*.  epsilon^{0123} = +1 (only
zeros and ratios of Levi-Civita contractions are used, so the sign does not
matter).  Polarization vectors along +z: eps(+-1) = -+(0, 1, +-i, 0)/sqrt(2),
eps(0) = (|p|, 0, 0, E)/m; outgoing particles carry eps^*.  In a two-body
decay particle 2 moves along -z and its vectors are obtained by a rotation by
pi about the y axis, so J_z = lambda_1 - lambda_2 along the direction of 1.

ALP Lagrangian (Alda:2026nrd conventions, memory record
alp-general-chiral-redefinition-invariants.md)
    (d_mu a / f_a) qbar gamma^mu (c_q^V + c_q^A gamma_5) q
    - qbar_R M q_L - qbar_L M^dagger q_R,   M = S + i P,
    S = m_q + i (a/f_a) [c_q^S, m_q],  P = (a/f_a) {c_q^P, m_q},
    plus the gluon term proportional to c_G a G Gtilde.
Invariant combinations: c_q^AP = c_q^A - c_q^P, c_q^VS = c_q^V - c_q^S,
c_GA = c_G + tr c_q^A.

Assumptions (stated, not derived here)
--------------------------------------
* Leading power: quarks are massless and collinear inside each hadron in the
  hard-scattering amplitude T_H; hadron masses are dropped.  Every chirality
  flip that is not produced by the ALP vertex costs one power of a hadronic
  scale over m_a (a quark-mass insertion m_q, a higher-twist distribution
  amplitude of order a hadron mass or the chirally enhanced mu_P, or a quark
  transverse momentum).  This is the literature statement of Chernyak:1983ej,
  Sec. 2.1, and Lepage:1980fj, Sec. 6, recorded in
  memory/alp/pqcd/pqcd-hadron-helicity-conservation.md.
* Leading-twist distribution amplitudes have quark orbital angular momentum
  L_z = 0 along the hadron momentum (Brodsky:1981kj, Eq. (6)), so the hadron
  helicity is the sum of the quark helicities.  Baryons use three-quark
  configurations with helicities summing to the baryon helicity.
* Lowest order in alpha_s and first order in 1/f_a (one ALP vertex).  QCD and
  QED conserve parity.  The singlet axial anomaly (the tr c_q^A part of c_GA)
  is taken from the memory records, not re-derived.
* Gluonic Fock components of eta and eta' are not included in the quark-line
  counting (gluon helicity is not protected, Chernyak:1983ej, Sec. 2.2.3).
* Flavour, C, G-parity and isospin zeros are not decided here (task 2.3); a
  channel marked leading is only "not forbidden by helicity, parity or
  angular momentum".
"""

import itertools

import sympy as sp

HALF = sp.Rational(1, 2)
COUPLING_NAMES = ("c_GA", "c_q^AP", "c_q^VS")


def show(label: str, expression) -> None:
    """Print a labelled expression with the SymPy LaTeX printer."""
    print(f"{label}:\n{sp.latex(expression)}\n")


# ---------------------------------------------------------------------------
# Dirac algebra (Weyl representation)
# ---------------------------------------------------------------------------
PAULI_MATRICES = (
    sp.Matrix([[0, 1], [1, 0]]),
    sp.Matrix([[0, -sp.I], [sp.I, 0]]),
    sp.Matrix([[1, 0], [0, -1]]),
)
ZERO_2 = sp.zeros(2)
IDENTITY_2 = sp.eye(2)
IDENTITY_4 = sp.eye(4)
METRIC_DIAGONAL = (1, -1, -1, -1)


def _block_matrix(upper_left, upper_right, lower_left, lower_right):
    return sp.Matrix(sp.BlockMatrix([[upper_left, upper_right], [lower_left, lower_right]]))


GAMMA = [_block_matrix(ZERO_2, IDENTITY_2, IDENTITY_2, ZERO_2)] + [
    _block_matrix(ZERO_2, pauli, -pauli, ZERO_2) for pauli in PAULI_MATRICES
]
GAMMA_5 = sp.simplify(sp.I * GAMMA[0] * GAMMA[1] * GAMMA[2] * GAMMA[3])
RIGHT_PROJECTOR = (IDENTITY_4 + GAMMA_5) / 2
LEFT_PROJECTOR = (IDENTITY_4 - GAMMA_5) / 2
CHIRALITY_PROJECTORS = {"L": LEFT_PROJECTOR, "R": RIGHT_PROJECTOR}
SPIN_Z = sp.I * GAMMA[1] * GAMMA[2]  # Sigma^3 = (i/2)[gamma^1, gamma^2]


def is_zero_matrix(matrix) -> bool:
    return all(sp.expand(entry) == 0 or sp.simplify(entry) == 0 for entry in matrix)


def slash(vector):
    """gamma^mu v_mu for a contravariant four-vector v."""
    result = sp.zeros(4)
    for index in range(4):
        result += METRIC_DIAGONAL[index] * vector[index] * GAMMA[index]
    return result


def minkowski_product(first, second):
    return sum(METRIC_DIAGONAL[index] * first[index] * second[index] for index in range(4))


def levi_civita_contraction(first, second, third, fourth):
    """epsilon^{mu nu rho sigma} a_mu b_nu c_rho d_sigma with epsilon^{0123} = +1."""
    lowered = [[METRIC_DIAGONAL[i] * vector[i] for i in range(4)] for vector in (first, second, third, fourth)]
    total = 0
    for permutation in itertools.permutations(range(4)):
        total += sp.LeviCivita(*permutation) * sp.Mul(*[lowered[k][permutation[k]] for k in range(4)])
    return total


def dirac_adjoint(spinor):
    return spinor.H * GAMMA[0]


def conjugate_vector(vector):
    return [sp.conjugate(component) for component in vector]


# ---------------------------------------------------------------------------
# Step 1: chirality behaviour of the vertex structures
# ---------------------------------------------------------------------------
def chirality_behaviour(structures) -> str:
    """'preserving' if qbar Gamma q = qbar_L Gamma q_L + qbar_R Gamma q_R,
    'flipping' if it only connects opposite chiralities."""
    preserving = all(
        is_zero_matrix(LEFT_PROJECTOR * gamma * LEFT_PROJECTOR)
        and is_zero_matrix(RIGHT_PROJECTOR * gamma * RIGHT_PROJECTOR)
        for gamma in structures
    )
    flipping = all(
        is_zero_matrix(LEFT_PROJECTOR * gamma * RIGHT_PROJECTOR)
        and is_zero_matrix(RIGHT_PROJECTOR * gamma * LEFT_PROJECTOR)
        for gamma in structures
    )
    if preserving and not flipping:
        return "preserving"
    if flipping and not preserving:
        return "flipping"
    return "mixed"


VERTEX_STRUCTURES = {
    "vector gamma^mu (gluon, photon, c_q^V current)": [GAMMA[index] for index in range(4)],
    "axial gamma^mu gamma_5 (c_q^A current)": [GAMMA[index] * GAMMA_5 for index in range(4)],
    "scalar 1 (quark mass, c_q^S term)": [IDENTITY_4],
    "pseudoscalar i gamma_5 (c_q^P term)": [sp.I * GAMMA_5],
    "tensor sigma^{mu nu}": [
        sp.I / 2 * (GAMMA[first] * GAMMA[second] - GAMMA[second] * GAMMA[first])
        for first in range(4)
        for second in range(first + 1, 4)
    ],
}


def derive_vertex_chirality():
    return {name: chirality_behaviour(structures) for name, structures in VERTEX_STRUCTURES.items()}


# ---------------------------------------------------------------------------
# Step 2: massless spinors and the helicity content of the meson projectors
# ---------------------------------------------------------------------------
quark_energy = sp.Symbol("E", positive=True)
LIGHTLIKE_MOMENTUM_Z = [quark_energy, 0, 0, quark_energy]


def massless_quark_spinor(helicity):
    """u_h for momentum E(1,0,0,1): p-slash u = 0 and gamma_5 u = 2h u, u^dagger u = 2E."""
    target_projector = RIGHT_PROJECTOR if helicity > 0 else LEFT_PROJECTOR
    for null_vector in slash(LIGHTLIKE_MOMENTUM_Z).nullspace():
        projected = sp.simplify(target_projector * null_vector)
        if not is_zero_matrix(projected):
            norm_squared = sp.simplify((projected.H * projected)[0])
            return sp.simplify(projected * sp.sqrt(2 * quark_energy / norm_squared))
    raise ValueError("no spinor found")


def massless_antiquark_spinor(helicity):
    """v_h = i gamma^2 u_h^* (charge conjugate of the quark spinor of the same helicity)."""
    return sp.simplify(sp.I * GAMMA[2] * massless_quark_spinor(helicity).conjugate())


def spinor_properties():
    """gamma_5 and Sigma^3 eigenvalues of u_h and v_h along +z."""
    properties = {}
    for helicity in (HALF, -HALF):
        quark = massless_quark_spinor(helicity)
        antiquark = massless_antiquark_spinor(helicity)
        properties[helicity] = {
            "quark_chirality_eigenvalue": _eigenvalue(GAMMA_5, quark),
            "quark_spin_z_eigenvalue": _eigenvalue(SPIN_Z, quark),
            "antiquark_chirality_eigenvalue": _eigenvalue(GAMMA_5, antiquark),
            "antiquark_spin_z_eigenvalue": _eigenvalue(SPIN_Z, antiquark),
            "quark_on_shell": is_zero_matrix(slash(LIGHTLIKE_MOMENTUM_Z) * quark),
            "antiquark_on_shell": is_zero_matrix(slash(LIGHTLIKE_MOMENTUM_Z) * antiquark),
        }
    return properties


def _eigenvalue(operator, spinor):
    image = sp.simplify(operator * spinor)
    for index in range(4):
        if spinor[index] != 0:
            ratio = sp.simplify(image[index] / spinor[index])
            if is_zero_matrix(image - ratio * spinor):
                return ratio
            return None
    return None


def chirality_label_of_quark_bar(helicity):
    """Y with ubar_h P_Y = ubar_h."""
    quark_bar = dirac_adjoint(massless_quark_spinor(helicity))
    for label, projector in CHIRALITY_PROJECTORS.items():
        if is_zero_matrix(quark_bar * projector - quark_bar):
            return label
    raise ValueError


def chirality_label_of_antiquark(helicity):
    """X with P_X v_h = v_h."""
    antiquark = massless_antiquark_spinor(helicity)
    for label, projector in CHIRALITY_PROJECTORS.items():
        if is_zero_matrix(projector * antiquark - antiquark):
            return label
    raise ValueError


def transverse_polarization(helicity):
    """eps(+-1) = -+(0, 1, +-i, 0)/sqrt(2) for momentum along +z."""
    return [0, -helicity / sp.sqrt(2), -sp.I / sp.sqrt(2), 0]


def meson_projectors():
    """Leading-twist projectors replacing v(p_qbar) ubar(p_q) for an outgoing meson along +z.

    pseudoscalar (axial current, twist 2): p-slash gamma_5
    longitudinal vector (vector current, eps_L -> p/m): p-slash
    transverse vector (tensor current, twist 2): eps^*-slash p-slash
    pseudoscalar density (twist 3, coefficient mu_P): gamma_5
    """
    momentum_slash = slash(LIGHTLIKE_MOMENTUM_Z)
    return {
        "P (twist 2)": momentum_slash * GAMMA_5,
        "V_L (twist 2)": momentum_slash,
        "V_T(+1) (twist 2)": slash(conjugate_vector(transverse_polarization(1))) * momentum_slash,
        "V_T(-1) (twist 2)": slash(conjugate_vector(transverse_polarization(-1))) * momentum_slash,
        "P (twist 3, pseudoscalar density)": GAMMA_5,
    }


def decompose_projector(projector):
    """Coefficients c_{h,h'} with projector = sum c_{h,h'} v_{h'} ubar_h, or None if impossible."""
    helicity_pairs = list(itertools.product((HALF, -HALF), repeat=2))
    coefficients = sp.symbols("c_0:4")
    combination = sp.zeros(4)
    for coefficient, (quark_helicity, antiquark_helicity) in zip(coefficients, helicity_pairs):
        combination += coefficient * massless_antiquark_spinor(antiquark_helicity) * dirac_adjoint(
            massless_quark_spinor(quark_helicity)
        )
    equations = [sp.simplify(entry) for entry in (projector - combination)]
    solution = sp.solve(equations, coefficients, dict=True)
    if not solution:
        return None
    return {pair: sp.simplify(solution[0][c]) for c, pair in zip(coefficients, helicity_pairs)}


def chirality_block_helicities(projector):
    """Quark-antiquark helicity pairs (h, h') whose chirality block P_X projector P_Y is nonzero."""
    pairs = []
    for quark_helicity in (HALF, -HALF):
        for antiquark_helicity in (HALF, -HALF):
            block = (
                CHIRALITY_PROJECTORS[chirality_label_of_antiquark(antiquark_helicity)]
                * projector
                * CHIRALITY_PROJECTORS[chirality_label_of_quark_bar(quark_helicity)]
            )
            if not is_zero_matrix(block):
                pairs.append((quark_helicity, antiquark_helicity))
    return pairs


def derive_projector_helicity_content():
    content = {}
    for name, projector in meson_projectors().items():
        decomposition = decompose_projector(projector)
        nonzero_pairs = (
            [pair for pair, value in decomposition.items() if value != 0] if decomposition else None
        )
        content[name] = {
            "collinear_decomposition": decomposition,
            "collinear_pairs": nonzero_pairs,
            "meson_helicities": sorted({sum(pair) for pair in nonzero_pairs}) if nonzero_pairs else None,
            "chirality_block_pairs": chirality_block_helicities(projector),
        }
    return content


# ---------------------------------------------------------------------------
# Step 3: helicities at the two ends of a massless quark line
# ---------------------------------------------------------------------------
def derive_line_rule(maximum_vertices=3):
    """Allowed (h_quark, h_antiquark) at the ends of a massless line, by number of flipping vertices.

    The line is ubar_h(p_1) Gamma_1 k1-slash Gamma_2 ... Gamma_n v_h'(p_2) with generic
    vertex vectors and propagator momenta.  Chirality-preserving vertices are e-slash,
    flipping vertices are the unit matrix.  A nonzero chirality block P_Y [line] P_X is
    the condition for a nonzero amplitude.
    """
    allowed = {}
    for number_of_vertices in range(1, maximum_vertices + 1):
        for flip_pattern in itertools.product((False, True), repeat=number_of_vertices):
            line = sp.eye(4)
            for position, flips in enumerate(flip_pattern):
                if position > 0:
                    propagator_momentum = sp.symbols(f"k_{position}_0:4")
                    line = line * slash(propagator_momentum)
                vertex_vector = sp.symbols(f"e_{position}_0:4")
                line = line * (IDENTITY_4 if flips else slash(vertex_vector))
            pairs = set()
            for quark_helicity in (HALF, -HALF):
                for antiquark_helicity in (HALF, -HALF):
                    block = (
                        CHIRALITY_PROJECTORS[chirality_label_of_quark_bar(quark_helicity)]
                        * line
                        * CHIRALITY_PROJECTORS[chirality_label_of_antiquark(antiquark_helicity)]
                    )
                    if not is_zero_matrix(block):
                        pairs.add((quark_helicity, antiquark_helicity))
            parity = sum(flip_pattern) % 2
            allowed.setdefault(parity, pairs)
            if allowed[parity] != pairs:
                raise RuntimeError("line rule depends on more than the flip parity")
    return allowed


# ---------------------------------------------------------------------------
# Step 4: Ward identities, effective chirality-flipping ALP vertices
# ---------------------------------------------------------------------------
def inverse_propagator(momentum, mass):
    return slash(momentum) - mass * IDENTITY_4


def propagator(momentum, mass):
    """i (k-slash - m)^{-1} = i (k-slash + m)/(k^2 - m^2)."""
    return sp.I * (slash(momentum) + mass * IDENTITY_4) / (minkowski_product(momentum, momentum) - mass**2)


def derive_ward_identities():
    """Operator identities that split the derivative vertex into contact terms and a mass term."""
    loop_momentum = sp.symbols("k_0:4")
    alp_momentum = sp.symbols("q_0:4")
    mass_left, mass_right = sp.symbols("m_i m_j", positive=True)
    shifted = [loop_momentum[i] + alp_momentum[i] for i in range(4)]
    axial_residual = slash(alp_momentum) * GAMMA_5 - (
        inverse_propagator(shifted, mass_left) * GAMMA_5
        + GAMMA_5 * inverse_propagator(loop_momentum, mass_right)
        + (mass_left + mass_right) * GAMMA_5
    )
    vector_residual = slash(alp_momentum) - (
        inverse_propagator(shifted, mass_left)
        - inverse_propagator(loop_momentum, mass_right)
        + (mass_left - mass_right) * IDENTITY_4
    )
    return {
        "axial_residual": sp.simplify(axial_residual),
        "vector_residual": sp.simplify(vector_residual),
        "axial_mass_coefficient": mass_left + mass_right,
        "vector_mass_coefficient": mass_left - mass_right,
        "masses": (mass_left, mass_right),
    }


def derive_mass_term_dirac_structure():
    """-qbar_R M q_L - qbar_L M^dagger q_R = -qbar (S - i P gamma_5) q for one flavour entry."""
    scalar_entry, pseudoscalar_entry = sp.symbols("S_ij P_ij")
    mass_matrix_entry = scalar_entry + sp.I * pseudoscalar_entry
    mass_matrix_dagger_entry = scalar_entry - sp.I * pseudoscalar_entry  # S, P Hermitian
    lagrangian_dirac = -(mass_matrix_entry * LEFT_PROJECTOR + mass_matrix_dagger_entry * RIGHT_PROJECTOR)
    expected = -(scalar_entry * IDENTITY_4 - sp.I * pseudoscalar_entry * GAMMA_5)
    return sp.simplify(lagrangian_dirac - expected)


def derive_effective_flip_vertex():
    """Coefficients of gamma_5 and 1 in the effective chirality-flipping ALP vertex (entry i,j).

    Feynman rule = i x (coefficient of qbar_i Gamma q_j in L), incoming ALP, d_mu a -> -i p_mu.
    Derivative current: vertex p_a-slash (c^V + c^A gamma_5)/f_a; its mass part after the
    Ward identity is [(m_i+m_j) c^A gamma_5 + (m_i-m_j) c^V]/f_a.
    Mass terms: L contains -(a/f_a) qbar [i [c^S,m] - i {c^P,m} gamma_5] q, so the vertex is
    [(m_j - m_i) c^S - (m_i + m_j) c^P gamma_5]/f_a.
    """
    ward = derive_ward_identities()
    mass_left, mass_right = ward["masses"]
    axial, pseudoscalar, vector, scalar = sp.symbols("c^A_ij c^P_ij c^V_ij c^S_ij")
    axial_minus_pseudoscalar, vector_minus_scalar = sp.symbols("c^AP_ij c^VS_ij")
    gamma5_coefficient = ward["axial_mass_coefficient"] * axial - (mass_left + mass_right) * pseudoscalar
    unit_coefficient = ward["vector_mass_coefficient"] * vector + (mass_right - mass_left) * scalar
    substitution = {axial: axial_minus_pseudoscalar + pseudoscalar, vector: vector_minus_scalar + scalar}
    return {
        "gamma5_coefficient": sp.factor(gamma5_coefficient),
        "unit_coefficient": sp.factor(unit_coefficient),
        "gamma5_coefficient_invariant": sp.factor(sp.expand(gamma5_coefficient.subs(substitution))),
        "unit_coefficient_invariant": sp.factor(sp.expand(unit_coefficient.subs(substitution))),
        "symbols": {
            "c^A": axial,
            "c^P": pseudoscalar,
            "c^V": vector,
            "c^S": scalar,
            "c^AP": axial_minus_pseudoscalar,
            "c^VS": vector_minus_scalar,
            "m_i": mass_left,
            "m_j": mass_right,
        },
    }


def open_line_ward_residual(current, quark_momentum, antiquark_momentum, quark_mass, antiquark_mass, gluons):
    """(p1-slash + m_i) [sum over ALP insertions of (derivative vertex - effective vertex)] (p2-slash - m_j).

    current: 'axial' or 'vector'.  gluons: list of (outgoing momentum, polarization vector)
    attached in this order from the quark end.  Colour factors are common to all insertions
    because the ALP vertex is a colour singlet.  A zero matrix means that the derivative
    coupling equals the chirality-flipping vertex with coefficient (m_i + m_j) [axial] or
    (m_i - m_j) [vector] between all on-shell spinors.
    """
    alp_momentum = [
        quark_momentum[i] + antiquark_momentum[i] + sum(gluon[0][i] for gluon in gluons) for i in range(4)
    ]
    if current == "axial":
        derivative_vertex = slash(alp_momentum) * GAMMA_5
        effective_vertex = (quark_mass + antiquark_mass) * GAMMA_5
    else:
        derivative_vertex = slash(alp_momentum)
        effective_vertex = (quark_mass - antiquark_mass) * IDENTITY_4
    total = sp.zeros(4)
    for insertion in range(len(gluons) + 1):
        for alp_vertex in (derivative_vertex, -effective_vertex):
            outgoing = [gluon[0] for gluon in gluons]
            vertices = [slash(gluon[1]) for gluon in gluons]
            outgoing.insert(insertion, [-component for component in alp_momentum])
            vertices.insert(insertion, alp_vertex)
            product = vertices[0]
            running_momentum = list(quark_momentum)
            for position in range(1, len(vertices)):
                running_momentum = [running_momentum[i] + outgoing[position - 1][i] for i in range(4)]
                segment_mass = quark_mass if position <= insertion else antiquark_mass
                product = product * propagator(running_momentum, segment_mass) * vertices[position]
            total += product
    sandwiched = (
        (slash(quark_momentum) + quark_mass * IDENTITY_4) * total * (slash(antiquark_momentum) - antiquark_mass * IDENTITY_4)
    )
    return sandwiched.applyfunc(sp.expand)  # rational kinematics: expansion is exact


ON_SHELL_TEST_KINEMATICS = {
    "massless": dict(
        quark_momentum=[5, 3, 0, 4], antiquark_momentum=[13, 5, 12, 0], quark_mass=0, antiquark_mass=0
    ),
    "massive": dict(
        quark_momentum=[5, 0, 0, 4], antiquark_momentum=[5, 0, 3, 0], quark_mass=3, antiquark_mass=4
    ),
}
TEST_GLUONS = [([1, 2, 3, -1], [1, 0, 2, 1]), ([2, -1, 1, 3], [0, 1, -1, 2])]


# ---------------------------------------------------------------------------
# Step 5: exact two-body helicity amplitudes (angular momentum and parity)
# ---------------------------------------------------------------------------
cm_momentum = sp.Symbol("P", positive=True)
first_mass, second_mass = sp.symbols("m_1 m_2", positive=True)
FIRST_ENERGY = sp.sqrt(cm_momentum**2 + first_mass**2)
SECOND_ENERGY = sp.sqrt(cm_momentum**2 + second_mass**2)
FIRST_MOMENTUM = [FIRST_ENERGY, 0, 0, cm_momentum]
SECOND_MOMENTUM = [SECOND_ENERGY, 0, 0, -cm_momentum]


def _rotate_pi_about_y(vector):
    return [vector[0], -vector[1], vector[2], -vector[3]]


def polarization_along_z(helicity, energy, mass):
    if helicity == 0:
        return [cm_momentum / mass, 0, 0, energy / mass]
    return transverse_polarization(helicity)


def first_polarization(helicity):
    return polarization_along_z(helicity, FIRST_ENERGY, first_mass)


def second_polarization(helicity):
    return _rotate_pi_about_y(polarization_along_z(helicity, SECOND_ENERGY, second_mass))


def massive_spinor_along_z(helicity, energy, mass_momentum_sign):
    """u = (sqrt(p.sigma) xi, sqrt(p.sigmabar) xi) for momentum +-P along z and helicity h."""
    sign = mass_momentum_sign
    spin_up = helicity * sign > 0  # spin along +z
    small, large = sp.sqrt(energy - cm_momentum), sp.sqrt(energy + cm_momentum)
    if sign > 0:
        upper_factor, lower_factor = (small, large) if spin_up else (large, small)
    else:
        upper_factor, lower_factor = (large, small) if spin_up else (small, large)
    if spin_up:
        return sp.Matrix([upper_factor, 0, lower_factor, 0])
    return sp.Matrix([0, upper_factor, 0, lower_factor])


def baryon_spinor(helicity):
    return massive_spinor_along_z(helicity, FIRST_ENERGY, +1)


def antibaryon_spinor(helicity):
    """v_h = i gamma^2 u_h^*; the entries of u_h are real, so u_h^* = u_h (and ubar = u^T gamma^0)."""
    return sp.simplify(sp.I * GAMMA[2] * massive_spinor_along_z(helicity, SECOND_ENERGY, -1))


def two_body_structures(final_state):
    """Independent Lorentz structures for a spin-zero source.

    Bosonic final states: keys 'without_levi_civita' and 'with_levi_civita' (structures with no
    or one epsilon tensor).  Baryon pair: keys 'scalar' (ubar v, created by a 0^+ operator) and
    'pseudoscalar' (ubar gamma_5 v, created by a 0^- operator); other spinor structures reduce
    to these by the Dirac equation.
    Returns dict key -> function(helicity_1, helicity_2) -> list of amplitudes.
    """
    if final_state == "PP":
        return {"without_levi_civita": lambda h1, h2: [sp.Integer(1)], "with_levi_civita": lambda h1, h2: [
            levi_civita_contraction(FIRST_MOMENTUM, SECOND_MOMENTUM, FIRST_MOMENTUM, SECOND_MOMENTUM)
        ]}
    if final_state == "VP":
        return {
            "without_levi_civita": lambda h1, h2: [minkowski_product(conjugate_vector(first_polarization(h1)), SECOND_MOMENTUM)],
            "with_levi_civita": lambda h1, h2: [
                levi_civita_contraction(conjugate_vector(first_polarization(h1)), FIRST_MOMENTUM, SECOND_MOMENTUM, vector)
                for vector in (FIRST_MOMENTUM, SECOND_MOMENTUM)
            ],
        }
    if final_state == "VV":
        def scalar(h1, h2):
            first, second = conjugate_vector(first_polarization(h1)), conjugate_vector(second_polarization(h2))
            return [
                minkowski_product(first, second),
                minkowski_product(first, SECOND_MOMENTUM) * minkowski_product(second, FIRST_MOMENTUM),
            ]

        def pseudoscalar(h1, h2):
            first, second = conjugate_vector(first_polarization(h1)), conjugate_vector(second_polarization(h2))
            return [levi_civita_contraction(first, second, FIRST_MOMENTUM, SECOND_MOMENTUM)]

        return {"without_levi_civita": scalar, "with_levi_civita": pseudoscalar}
    if final_state == "BBbar":
        return {
            "scalar": lambda h1, h2: [(baryon_spinor(h1).T * GAMMA[0] * antibaryon_spinor(h2))[0]],
            "pseudoscalar": lambda h1, h2: [(baryon_spinor(h1).T * GAMMA[0] * GAMMA_5 * antibaryon_spinor(h2))[0]],
        }
    raise ValueError(final_state)


TWO_BODY_HELICITIES = {
    "PP": [(0, 0)],
    "VP": [(h, 0) for h in (1, 0, -1)],
    "VV": [(h1, h2) for h1 in (1, 0, -1) for h2 in (1, 0, -1)],
    "BBbar": [(h1, h2) for h1 in (HALF, -HALF) for h2 in (HALF, -HALF)],
}


def derive_two_body_amplitudes():
    """amplitudes[final_state][parity][(h1, h2)] = list of simplified structure values."""
    amplitudes = {}
    for final_state, helicity_pairs in TWO_BODY_HELICITIES.items():
        structures = two_body_structures(final_state)
        amplitudes[final_state] = {
            parity: {pair: [sp.simplify(value) for value in builder(*pair)] for pair in helicity_pairs}
            for parity, builder in structures.items()
        }
    return amplitudes


# ---------------------------------------------------------------------------
# Step 6: exact parity zeros in channels with three or more bodies
# ---------------------------------------------------------------------------
def _rest_frame_four_vector(spatial, mass):
    return [sp.sqrt(sum(component**2 for component in spatial) + mass**2)] + list(spatial)


def _helicity_polarization(spatial, mass, helicity, plane_normal):
    """Helicity polarization of a vector with 3-momentum spatial; e2 = plane normal, e1 = n x p-hat."""
    norm = sp.sqrt(sum(component**2 for component in spatial))
    direction = sp.Matrix(spatial) / norm
    normal = sp.Matrix(plane_normal) / sp.sqrt(sum(component**2 for component in plane_normal))
    in_plane = normal.cross(direction)
    if helicity == 0:
        energy = sp.sqrt(norm**2 + mass**2)
        return [norm / mass] + list(energy * direction / mass)
    spatial_polarization = -helicity * (in_plane + helicity * sp.I * normal) / sp.sqrt(2)
    return [0] + list(spatial_polarization)


MULTI_BODY_KINEMATICS = {
    3: dict(momenta=[(0, 0, 3), (4, 0, -1), (-4, 0, -2)], plane_normal=(0, 1, 0)),
    4: dict(momenta=[(1, 0, 0), (0, 2, 0), (0, 0, 3), (-1, -2, -3)], plane_normal=(0, 0, 1)),
}


def multi_body_structure_exists(hadron_kinds, with_levi_civita):
    """True if a nonzero Lorentz structure of the requested type exists at a generic phase-space point.

    hadron_kinds: list of 'P', 'V0', 'V+1', 'V-1', 'gamma+1' (the first entry carries the spin,
    if any).  with_levi_civita selects structures with one epsilon tensor.  For the photon only
    gauge-invariant structures (through k^mu eps^nu - k^nu eps^mu) are used.
    """
    kinematics = MULTI_BODY_KINEMATICS[len(hadron_kinds)]
    momenta, polarizations, photon = [], [], None
    for kind, spatial in zip(hadron_kinds, kinematics["momenta"]):
        mass = 0 if kind.startswith("gamma") else 1
        momentum = _rest_frame_four_vector(spatial, mass)
        momenta.append(momentum)
        if kind.startswith("V"):
            helicity = int(kind[1:])
            polarizations.append(conjugate_vector(_helicity_polarization(spatial, 1, helicity, kinematics["plane_normal"])))
        if kind.startswith("gamma"):
            helicity = int(kind[5:])
            photon = (momentum, conjugate_vector(_helicity_polarization(spatial, 1, helicity, kinematics["plane_normal"])))
    hadron_momenta = [momentum for kind, momentum in zip(hadron_kinds, momenta) if not kind.startswith("gamma")]
    candidates = []
    if photon is not None:
        photon_momentum, photon_polarization = photon
        if not with_levi_civita:
            for first, second in itertools.permutations(hadron_momenta, 2):
                candidates.append(
                    minkowski_product(first, photon_momentum) * minkowski_product(photon_polarization, second)
                    - minkowski_product(first, photon_polarization) * minkowski_product(photon_momentum, second)
                )
        else:
            for first, second in itertools.combinations(hadron_momenta, 2):
                candidates.append(levi_civita_contraction(photon_momentum, photon_polarization, first, second))
    elif not with_levi_civita:
        if not polarizations:
            candidates.append(sp.Integer(1))
        else:
            candidates.extend(minkowski_product(polarizations[0], momentum) for momentum in momenta)
    else:
        vectors = polarizations + momenta
        for chosen in itertools.combinations(range(len(vectors)), 4):
            if all(index in chosen for index in range(len(polarizations))):
                candidates.append(levi_civita_contraction(*[vectors[index] for index in chosen]))
    return any(sp.simplify(candidate) != 0 for candidate in candidates)


# ---------------------------------------------------------------------------
# Step 7: counting of chirality flips on quark lines
# ---------------------------------------------------------------------------
HADRONS = {
    # name: (kind for exact constraints, valence constituents, helicity, projector or baryon tag)
    "P": dict(kind="P", valence=2, helicity=0, projector="P (twist 2)"),
    "V_L": dict(kind="V0", valence=2, helicity=0, projector="V_L (twist 2)"),
    "V_T(+1)": dict(kind="V+1", valence=2, helicity=1, projector="V_T(+1) (twist 2)"),
    "V_T(-1)": dict(kind="V-1", valence=2, helicity=-1, projector="V_T(-1) (twist 2)"),
    "gamma(+1)": dict(kind="gamma+1", valence=1, helicity=None, projector=None),
    "B(+1/2)": dict(kind="B", valence=3, helicity=HALF, baryon="quarks"),
    "B(-1/2)": dict(kind="B", valence=3, helicity=-HALF, baryon="quarks"),
    "Bbar(+1/2)": dict(kind="Bbar", valence=3, helicity=HALF, baryon="antiquarks"),
    "Bbar(-1/2)": dict(kind="Bbar", valence=3, helicity=-HALF, baryon="antiquarks"),
}


def parton_configurations(hadron_name, projector_content):
    """List of (quark helicities, antiquark helicities) at leading twist with L_z = 0."""
    hadron = HADRONS[hadron_name]
    if hadron.get("projector"):
        pairs = projector_content[hadron["projector"]]["collinear_pairs"]
        return [((quark,), (antiquark,)) for quark, antiquark in pairs]
    if "baryon" in hadron:
        triples = sorted(
            {
                triple
                for triple in itertools.product((HALF, -HALF), repeat=3)
                if sum(triple) == hadron["helicity"]
            }
        )
        return [(triple, ()) if hadron["baryon"] == "quarks" else ((), triple) for triple in triples]
    return [((), ())]  # photon: elementary, no quark constituents


def minimal_additional_flips(hadron_names, alp_vertex_flips, projector_content, line_rule):
    """Smallest number of chirality flips needed besides those of the ALP vertex.

    Minimized over the leading-twist parton helicities of every hadron and over all ways of
    joining quarks and antiquarks into open quark lines.  A line whose ends are in the pair set
    line_rule[1] needs an odd number of flips; closed loops need an even number.
    Returns (minimum, list of (number of lines with odd flips, sum of parton helicities)).
    """
    best = None
    records = []
    for combination in itertools.product(*[parton_configurations(name, projector_content) for name in hadron_names]):
        quarks = [h for config in combination for h in config[0]]
        antiquarks = [h for config in combination for h in config[1]]
        if len(quarks) != len(antiquarks):
            raise ValueError("baryon number not conserved")
        for permutation in itertools.permutations(range(len(antiquarks))):
            odd_lines = sum(
                1 for index, partner in enumerate(permutation) if (quarks[index], antiquarks[partner]) in line_rule[1]
            )
            if alp_vertex_flips == 0:
                additional = odd_lines
            else:
                additional = odd_lines - 1 if odd_lines >= 1 else 1
            records.append((odd_lines, sum(quarks) + sum(antiquarks)))
            best = additional if best is None else min(best, additional)
    return best, records


def derive_coupling_properties(vertex_chirality, effective_vertex):
    """ALP-vertex flips, quark-mass factor and parity of the source operator for each coupling.

    c_GA: the ALP couples to gluons; quark lines only see vector gluon vertices.
    c_q^AP: effective vertex {c_q^AP, m_q} gamma_5 (pseudoscalar density, 0^-).
    c_q^VS: effective vertex [m_q, c_q^VS] (scalar density, 0^+).
    G Gtilde is a 0^- operator (input).
    """
    gluon_vertex = vertex_chirality["vector gamma^mu (gluon, photon, c_q^V current)"]
    pseudoscalar_vertex = vertex_chirality["pseudoscalar i gamma_5 (c_q^P term)"]
    scalar_vertex = vertex_chirality["scalar 1 (quark mass, c_q^S term)"]
    masses = (effective_vertex["symbols"]["m_i"], effective_vertex["symbols"]["m_j"])

    def mass_power(coefficient):
        return 1 if sp.Poly(coefficient, *masses).total_degree() == 1 else 0

    return {
        "c_GA": dict(alp_vertex_flips=0 if gluon_vertex == "preserving" else 1, quark_mass_power=0, source_parity="pseudoscalar"),
        "c_q^AP": dict(
            alp_vertex_flips=1 if pseudoscalar_vertex == "flipping" else 0,
            quark_mass_power=mass_power(effective_vertex["gamma5_coefficient_invariant"]),
            source_parity="pseudoscalar",
        ),
        "c_q^VS": dict(
            alp_vertex_flips=1 if scalar_vertex == "flipping" else 0,
            quark_mass_power=mass_power(effective_vertex["unit_coefficient_invariant"]),
            source_parity="scalar",
        ),
    }


CHANNELS = [
    ("a -> P P", ["P", "P"]),
    ("a -> P P P", ["P", "P", "P"]),
    ("a -> P P P P", ["P", "P", "P", "P"]),
    ("a -> V_L P", ["V_L", "P"]),
    ("a -> V_T(+1) P", ["V_T(+1)", "P"]),
    ("a -> V_L V_L", ["V_L", "V_L"]),
    ("a -> V_T(+1) V_T(+1)", ["V_T(+1)", "V_T(+1)"]),
    ("a -> V_T(-1) V_T(-1)", ["V_T(-1)", "V_T(-1)"]),
    ("a -> V_T(+1) V_T(-1)", ["V_T(+1)", "V_T(-1)"]),
    ("a -> V_L V_T(+1)", ["V_L", "V_T(+1)"]),
    ("a -> V_L P P", ["V_L", "P", "P"]),
    ("a -> V_T(+1) P P", ["V_T(+1)", "P", "P"]),
    ("a -> gamma(+1) P P", ["gamma(+1)", "P", "P"]),
    ("a -> B(+1/2) Bbar(+1/2)", ["B(+1/2)", "Bbar(+1/2)"]),
    ("a -> B(-1/2) Bbar(-1/2)", ["B(-1/2)", "Bbar(-1/2)"]),
    ("a -> B(+1/2) Bbar(-1/2)", ["B(+1/2)", "Bbar(-1/2)"]),
]


def _two_body_key(hadron_names):
    kinds = [HADRONS[name]["kind"] for name in hadron_names]
    if kinds[0] == "B":
        return "BBbar", (HADRONS[hadron_names[0]]["helicity"], HADRONS[hadron_names[1]]["helicity"])
    letters = "".join("P" if kind == "P" else "V" for kind in kinds)
    helicities = tuple(HADRONS[name]["helicity"] for name in hadron_names)
    return letters, helicities


NATURALITY = {"P": -1, "V0": 1, "V+1": 1, "V-1": 1, "gamma+1": 1}
SOURCE_NATURALITY = {"pseudoscalar": -1, "scalar": 1}


def needs_levi_civita(hadron_names, source_parity):
    """An amplitude for a spin-zero source needs one epsilon tensor if the product of the
    naturalities (-1)^J P of the source and of all final bosons is -1."""
    product = SOURCE_NATURALITY[source_parity]
    for name in hadron_names:
        product *= NATURALITY[HADRONS[name]["kind"]]
    return product == -1


def exact_constraint(hadron_names, source_parity, two_body_amplitudes):
    """None if allowed, otherwise 'angular momentum' or 'parity' (exact zeros)."""
    if len(hadron_names) == 2:
        final_state, helicities = _two_body_key(hadron_names)
        amplitudes = two_body_amplitudes[final_state]
        any_structure = any(value != 0 for key in amplitudes for value in amplitudes[key][helicities])
        if not any_structure:
            return "angular momentum"
        if final_state == "BBbar":
            required = source_parity
        else:
            required = "with_levi_civita" if needs_levi_civita(hadron_names, source_parity) else "without_levi_civita"
        if not any(value != 0 for value in amplitudes[required][helicities]):
            return "parity"
        return None
    kinds = [HADRONS[name]["kind"] for name in hadron_names]
    allowed = multi_body_structure_exists(kinds, needs_levi_civita(hadron_names, source_parity))
    return None if allowed else "parity"


def classify_channels(coupling_properties, projector_content, line_rule, two_body_amplitudes):
    table = []
    for channel_name, hadron_names in CHANNELS:
        valence_total = sum(HADRONS[name]["valence"] for name in hadron_names)
        number_of_bodies = len(hadron_names)
        counting_width_power = 3 - 2 * valence_total + 2 * number_of_bodies
        hadron_helicity_sum = sum(
            HADRONS[name]["helicity"] for name in hadron_names if HADRONS[name]["helicity"] is not None
        )
        row = dict(
            channel=channel_name,
            hadrons=hadron_names,
            hadron_helicity_sum=hadron_helicity_sum,
            counting_width_power=counting_width_power,
            couplings={},
        )
        for coupling in COUPLING_NAMES:
            properties = coupling_properties[coupling]
            constraint = exact_constraint(hadron_names, properties["source_parity"], two_body_amplitudes)
            if constraint:
                row["couplings"][coupling] = dict(status=f"forbidden ({constraint})")
                continue
            additional, _ = minimal_additional_flips(
                hadron_names, properties["alp_vertex_flips"], projector_content, line_rule
            )
            quark_mass_power = properties["quark_mass_power"]
            suppression = quark_mass_power + additional
            row["couplings"][coupling] = dict(
                status="leading" if suppression == 0 else "suppressed",
                quark_mass_power=quark_mass_power,
                hadronic_scale_power=additional,
                width_power=counting_width_power - 2 * suppression,
            )
        table.append(row)
    return table


def format_entry(entry):
    if entry["status"].startswith("forbidden"):
        return entry["status"]
    factors = []
    if entry["quark_mass_power"]:
        factors.append("(m_q/m_a)" + ("" if entry["quark_mass_power"] == 1 else f"^{entry['quark_mass_power']}"))
    if entry["hadronic_scale_power"]:
        factors.append(
            "(Lambda_QCD/m_a)" + ("" if entry["hadronic_scale_power"] == 1 else f"^{entry['hadronic_scale_power']}")
        )
    label = "leading" if not factors else " ".join(factors)
    return f"{label}; Gamma ~ m_a^{entry['width_power']}"


# ---------------------------------------------------------------------------
# Step 8: charge conjugation of the flavour-singlet V P structures (note for task 2.3)
# ---------------------------------------------------------------------------
def derive_vector_pseudoscalar_charge_conjugation():
    """C: P -> P^T, V -> -V^T (nonet matrices).  Returns C-images divided by the originals."""
    vector_nonet = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"V_{i}{j}"))
    pseudoscalar_nonet = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"P_{i}{j}"))
    connected = (vector_nonet * pseudoscalar_nonet).trace()
    disconnected = vector_nonet.trace() * pseudoscalar_nonet.trace()
    conjugation = {}
    for i in range(3):
        for j in range(3):
            conjugation[vector_nonet[i, j]] = -sp.Symbol(f"W_{j}{i}")
            conjugation[pseudoscalar_nonet[i, j]] = sp.Symbol(f"Q_{j}{i}")
    back = {sp.Symbol(f"W_{i}{j}"): vector_nonet[i, j] for i in range(3) for j in range(3)}
    back.update({sp.Symbol(f"Q_{i}{j}"): pseudoscalar_nonet[i, j] for i in range(3) for j in range(3)})
    return {
        "tr(V P)": sp.simplify(connected.subs(conjugation, simultaneous=True).subs(back, simultaneous=True) / connected),
        "tr(V) tr(P)": sp.simplify(
            disconnected.subs(conjugation, simultaneous=True).subs(back, simultaneous=True) / disconnected
        ),
    }


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------
def derive():
    results = {}

    print("Step 1: chirality behaviour of the vertex Dirac structures")
    results["vertex_chirality"] = derive_vertex_chirality()
    for name, behaviour in results["vertex_chirality"].items():
        print(f"  {name}: chirality {behaviour}")
    print()

    print("Step 2: massless spinors along +z and helicity content of the meson projectors")
    results["spinor_properties"] = spinor_properties()
    for helicity, properties in results["spinor_properties"].items():
        show(f"  u_h, v_h for h = {helicity}: (gamma_5 u, Sigma_z u, gamma_5 v, Sigma_z v) eigenvalues",
             sp.Tuple(properties["quark_chirality_eigenvalue"], properties["quark_spin_z_eigenvalue"],
                      properties["antiquark_chirality_eigenvalue"], properties["antiquark_spin_z_eigenvalue"]))
    results["projector_content"] = derive_projector_helicity_content()
    for name, content in results["projector_content"].items():
        print(f"  {name}:")
        if content["collinear_decomposition"]:
            show("    coefficients of v_{h'} ubar_h, keys (h, h')",
                 sp.Dict({sp.Tuple(*pair): value for pair, value in content["collinear_decomposition"].items()}))
            print(f"    meson helicity h + h' = {content['meson_helicities']}")
        else:
            print("    not a sum of collinear v_{h'} ubar_h (needs transverse momentum: higher twist)")
        print(f"    nonzero chirality blocks as (h, h'): {content['chirality_block_pairs']}\n")

    print("Step 3: helicities at the ends of a massless quark line")
    results["line_rule"] = derive_line_rule()
    for parity, pairs in results["line_rule"].items():
        print(f"  flips {'even' if parity == 0 else 'odd'}: allowed (h_quark, h_antiquark) = {sorted(pairs)}")
    print()

    print("Step 4: Ward identities and the invariant chirality-flipping vertices")
    ward = derive_ward_identities()
    results["ward"] = ward
    show("  residual of q-slash gamma_5 = (k+q-slash - m_i) gamma_5 + gamma_5 (k-slash - m_j) + (m_i+m_j) gamma_5",
         ward["axial_residual"])
    show("  residual of q-slash = (k+q-slash - m_i) - (k-slash - m_j) + (m_i - m_j)", ward["vector_residual"])
    results["mass_term_residual"] = derive_mass_term_dirac_structure()
    show("  residual of -qbar_R M q_L - h.c. = -qbar (S - i P gamma_5) q", results["mass_term_residual"])
    effective = derive_effective_flip_vertex()
    results["effective_vertex"] = effective
    show("  f_a x coefficient of gamma_5 (axial mass part + pseudoscalar term)", effective["gamma5_coefficient"])
    show("  same, with c^A = c^AP + c^P", effective["gamma5_coefficient_invariant"])
    show("  f_a x coefficient of 1 (vector mass part + scalar term)", effective["unit_coefficient"])
    show("  same, with c^V = c^VS + c^S", effective["unit_coefficient_invariant"])
    results["open_line_residuals"] = {}
    for label, kinematics in ON_SHELL_TEST_KINEMATICS.items():
        for current in ("axial", "vector"):
            for number_of_gluons in (1, 2):
                residual = open_line_ward_residual(current, gluons=TEST_GLUONS[:number_of_gluons], **kinematics)
                results["open_line_residuals"][(label, current, number_of_gluons)] = residual
                print(f"  on-shell line, {label} quarks, {current} current, {number_of_gluons} gluon(s): "
                      f"derivative vertex minus flip vertex is zero: {is_zero_matrix(residual)}")
    print()

    print("Step 5: exact two-body helicity amplitudes of a spin-zero source")
    results["two_body_amplitudes"] = derive_two_body_amplitudes()
    for final_state, by_parity in results["two_body_amplitudes"].items():
        for parity, by_helicity in by_parity.items():
            nonzero = [pair for pair, values in by_helicity.items() if any(value != 0 for value in values)]
            print(f"  {final_state}, {parity}: nonzero helicities (lambda_1, lambda_2) = {nonzero}")
    show("  VV structure with epsilon tensor, (+1,+1) and (-1,-1)",
         sp.Tuple(results["two_body_amplitudes"]["VV"]["with_levi_civita"][(1, 1)][0],
                  results["two_body_amplitudes"]["VV"]["with_levi_civita"][(-1, -1)][0]))
    show("  B Bbar pseudoscalar structure ubar gamma_5 v, (+1/2,+1/2) and (-1/2,-1/2)",
         sp.Tuple(results["two_body_amplitudes"]["BBbar"]["pseudoscalar"][(HALF, HALF)][0],
                  results["two_body_amplitudes"]["BBbar"]["pseudoscalar"][(-HALF, -HALF)][0]))

    print("Step 6-7: coupling properties and channel classification")
    results["coupling_properties"] = derive_coupling_properties(results["vertex_chirality"], effective)
    for coupling, properties in results["coupling_properties"].items():
        print(f"  {coupling}: {properties}")
    results["table"] = classify_channels(
        results["coupling_properties"], results["projector_content"], results["line_rule"], results["two_body_amplitudes"]
    )
    print()
    header = "| channel | sum of hadron helicities | counting rule Gamma ~ m_a^k | " + " | ".join(COUPLING_NAMES) + " |"
    print(header)
    print("|" + "---|" * (3 + len(COUPLING_NAMES)))
    for row in results["table"]:
        entries = " | ".join(format_entry(row["couplings"][coupling]) for coupling in COUPLING_NAMES)
        print(f"| {row['channel']} | {row['hadron_helicity_sum']} | {row['counting_width_power']} | {entries} |")
    print()

    print("Step 8: charge conjugation of flavour-singlet V P structures (input for task 2.3)")
    results["vector_pseudoscalar_charge_conjugation"] = derive_vector_pseudoscalar_charge_conjugation()
    for name, ratio in results["vector_pseudoscalar_charge_conjugation"].items():
        show(f"  C-image of {name} divided by {name}", ratio)
    return results


if __name__ == "__main__":
    derive()
