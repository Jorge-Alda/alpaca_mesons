"""Lowest-order hard-scattering amplitude T_H for a -> P1 P2 P3 in collinear perturbative QCD.

Run: .venv/bin/python scripts/derive_alp_pqcd_three_pseudoscalar_hard_scattering.py

Question
--------
At leading twist, leading power (massless collinear quarks) and the lowest
order in alpha_s that gives a nonzero result, what is the hard-scattering
amplitude T_H of a -> P1 P2 P3 for generic invariant couplings c_GA, c_q^AP,
c_q^VS of Alda:2026nrd?

Conventions and units
---------------------
Natural units, metric (+,-,-,-), epsilon^{0123} = +1, Gtilde^{mu nu} =
(1/2) epsilon^{mu nu rho sigma} G_{rho sigma}.  Weyl representation,
gamma_5 = i gamma^0 gamma^1 gamma^2 gamma^3 = diag(-1,-1,1,1).
D_mu = d_mu - i g_s T^A A^A_mu, G^A_{mu nu} = d_mu A^A_nu - d_nu A^A_mu
+ g_s f^{ABC} A^B_mu A^C_nu, tr(T^A T^B) = delta^{AB}/2, N_c = 3.
Feynman rule = i x (coefficient in the Lagrangian), fields with incoming
momentum k give d_mu -> -i k_mu.  Covariant gauge with parameter xi:
gluon propagator -i [g_{mu nu} - (1 - xi) K_mu K_nu / K^2] / K^2.

ALP Lagrangian (Alda:2026nrd; memory records
alp-general-chiral-redefinition-invariants.md and
extracts/Alda:2026nrd/photon-anomaly-normalization.md):
    (alpha_s/4pi) c_G (a/f_a) G Gtilde
    + (d_mu a/f_a) qbar gamma^mu (c_q^V + c_q^A gamma_5) q
    - qbar (S - i P gamma_5) q,
    S = m_q + i (a/f_a)[c_q^S, m_q],  P = (a/f_a){c_q^P, m_q}.
Under the redefinition q -> exp(i (a/f_a)(delta + kappa gamma_5)) q:
c_q^A -> c_q^A + kappa, c_q^P -> c_q^P + kappa, c_q^V -> c_q^V + delta,
c_q^S -> c_q^S + delta, c_G -> c_G - tr kappa.

Meson projector (memory record pqcd-meson-da-definition-and-normalization.md,
decay-constant convention of Ball:2006wn, f_pi ~ 131 MeV):
    <P(p)| qbar^a_alpha q'^b_beta |0>  ->  (i f_P/4) (pslash gamma_5)_{beta alpha}
                                           (delta^{ab}/N_c) phi_P(x),
x the momentum fraction of the quark (created by qbar), 1 - x that of the
antiquark.  In the f_pi = 93 MeV convention of Alda:2026nrd, f_P -> sqrt(2) f_P.

Definition of T_H (this script):
    M(a -> P1 P2 P3) = f_1 f_2 f_3 sum_sigma W_sigma int [dx] phi_1 phi_2 phi_3 T_sigma,
sigma a quark-flavour flow (quark of meson i on the same quark line as the
antiquark of meson sigma(i)), W_sigma the product of traces of the meson
flavour matrices of pqcd-alp-flavour-projection.md.

Kinematics: p_1 = s_1 (1,0,0,1), p_2 = s_2 (1,0,0,-1), p_3 = s_3 (1,1,0,0),
massless, so s_12 = 2 p_1.p_2 = 4 s_1 s_2, s_13 = 2 s_1 s_3, s_23 = 2 s_2 s_3
and m_a^2 = s_12 + s_13 + s_23.  Exact rational arithmetic (Gaussian
rationals) is used throughout.

Assumptions (stated, not derived)
---------------------------------
* Leading power and leading twist: massless, collinear, on-shell quarks, only
  the twist-2 projector above; hadron masses dropped.
* One ALP vertex (first order in 1/f_a), tree level in QCD.
* The singlet axial anomaly: closed quark loops with one c_q^A vertex give
  (alpha_s/4pi) tr(c_q^A) (a/f_a) G Gtilde for massless quarks.  This is the
  statement that c_GA = c_G + tr c_q^A is invariant (memory records above);
  it is taken as input, not recomputed.
* Gluonic Fock states of eta, eta' are not included.

Steps executed
--------------
1-2. Order counting for tree diagrams with three quark lines and enumeration of
     all diagrams (labelled trees from Pruefer sequences x attachment orders).
3.   Gauge dependence: general covariant gauge (xi), and a probe term
     zeta (K_mu n_nu + n_mu K_nu) added to every gluon propagator.
4.   Feynman-gauge contributions of every diagram to T_sigma (two flows; the
     others follow by renaming and charge conjugation).
5-6. Quark-vertex couplings (Ward identity on the ALP line; mass vertices) and
     one quark-mass insertion: the c_q^A, c_q^V, c_q^P, c_q^S tree terms vanish
     at leading twist to first order in m_q.
7.   One meson with the twist-3 projector gamma_5: zero (helicity rule).
8-9. Charge conjugation, renaming of mesons.
10.  Selection rules with the flavour words of the physical generators lambda_P
     of Alda:2026nrd (symbolic entries, no isospin symmetry): exact zeros from
     charge and strangeness; the isospin and G-parity zeros only in the limit
     lambda_pi0 -> lambda_3 (m_d - m_u -> 0) and without odd moments.
11-12. End-point power counting (DAs vanishing linearly and DAs that do not
     vanish at the end points) and a numerical convolution with
     phi_as = 6x(1-x) at s_12 = s_13 = s_23 = m_a^2/3 (diagnostic only).
13.  Poles 1/s_ij at a small invariant mass of two mesons: order per flow and
     pair, and the flavour-weighted residues per channel (exact, rational point).
Run time: about 10 minutes.
"""

import collections
import functools
import itertools
from fractions import Fraction

import numpy as np
import sympy as sp
from sympy.combinatorics import Permutation
from sympy.polys.domains import QQ_I
from sympy.polys.rings import ring

NUMBER_OF_COLOURS = 3

POLYNOMIAL_RING, MOMENTUM_SCALE_1, MOMENTUM_SCALE_2, MOMENTUM_SCALE_3, X_1, X_2, X_3, GAUGE_PARAMETER = ring(
    "s_1 s_2 s_3 x_1 x_2 x_3 xi", QQ_I
)
MOMENTUM_SCALES = (MOMENTUM_SCALE_1, MOMENTUM_SCALE_2, MOMENTUM_SCALE_3)
MOMENTUM_FRACTIONS = (X_1, X_2, X_3)
RING_ZERO = POLYNOMIAL_RING.zero
RING_ONE = POLYNOMIAL_RING.one
IMAGINARY_UNIT = POLYNOMIAL_RING(QQ_I(0, 1))

SYMBOL_S12, SYMBOL_S13, SYMBOL_S23 = sp.symbols("s_12 s_13 s_23", positive=True)
SYMBOL_X = sp.symbols("x_1 x_2 x_3", positive=True)
SYMBOL_GAUGE_PARAMETER = sp.Symbol("xi")
SYMBOL_ALPHA_S, SYMBOL_F_A = sp.symbols("alpha_s f_a", positive=True)

METRIC_DIAGONAL = (1, -1, -1, -1)


def show(label: str, expression) -> None:
    """Print a labelled expression with the SymPy LaTeX printer."""
    print(f"{label}:\n{sp.latex(expression)}\n")


# ---------------------------------------------------------------------------
# Dirac algebra with polynomial entries
# ---------------------------------------------------------------------------
def _constant_matrix(rows):
    return [[POLYNOMIAL_RING(QQ_I(*entry)) if isinstance(entry, tuple) else POLYNOMIAL_RING(entry) for entry in row] for row in rows]


I_ = (0, 1)
MINUS_I = (0, -1)
GAMMA_MATRICES = [
    _constant_matrix([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]]),
    _constant_matrix([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]]),
    _constant_matrix([[0, 0, 0, MINUS_I], [0, 0, I_, 0], [0, I_, 0, 0], [MINUS_I, 0, 0, 0]]),
    _constant_matrix([[0, 0, 1, 0], [0, 0, 0, -1], [-1, 0, 0, 0], [0, 1, 0, 0]]),
]
IDENTITY_MATRIX = _constant_matrix([[1 if row == column else 0 for column in range(4)] for row in range(4)])


def matrix_product(first, second):
    """Product of two 4x4 matrices with polynomial entries (zeros skipped)."""
    result = [[RING_ZERO] * 4 for _ in range(4)]
    for row in range(4):
        for middle in range(4):
            left = first[row][middle]
            if not left:
                continue
            right_row = second[middle]
            for column in range(4):
                if right_row[column]:
                    result[row][column] = result[row][column] + left * right_row[column]
    return result


def matrix_chain(*matrices):
    return functools.reduce(matrix_product, matrices)


def matrix_scale(matrix, factor):
    return [[entry * factor for entry in row] for row in matrix]


def matrix_sum(*matrices):
    return [[sum((matrix[row][column] for matrix in matrices), RING_ZERO) for column in range(4)] for row in range(4)]


def trace(matrix):
    return matrix[0][0] + matrix[1][1] + matrix[2][2] + matrix[3][3]


GAMMA_5 = matrix_scale(matrix_chain(*GAMMA_MATRICES), IMAGINARY_UNIT)


def lower_index(vector):
    return tuple(METRIC_DIAGONAL[index] * vector[index] for index in range(4))


def minkowski_product(first, second):
    return sum((METRIC_DIAGONAL[index] * first[index] * second[index] for index in range(4)), RING_ZERO)


def slash(vector):
    """gamma^mu v_mu for a contravariant vector v."""
    return matrix_sum(*[matrix_scale(GAMMA_MATRICES[index], METRIC_DIAGONAL[index] * vector[index]) for index in range(4)])


def vector_sum(*vectors):
    return tuple(sum((vector[index] for vector in vectors), RING_ZERO) for index in range(4))


def vector_scale(vector, factor):
    return tuple(component * factor for component in vector)


LEVI_CIVITA_ENTRIES = [(permutation, int(sp.LeviCivita(*permutation))) for permutation in itertools.permutations(range(4))]


# ---------------------------------------------------------------------------
# Kinematics
# ---------------------------------------------------------------------------
MESON_MOMENTA = (
    (MOMENTUM_SCALE_1, RING_ZERO, RING_ZERO, MOMENTUM_SCALE_1),
    (MOMENTUM_SCALE_2, RING_ZERO, RING_ZERO, -MOMENTUM_SCALE_2),
    (MOMENTUM_SCALE_3, MOMENTUM_SCALE_3, RING_ZERO, RING_ZERO),
)
ALP_MOMENTUM = vector_sum(*MESON_MOMENTA)


def quark_momentum(meson):
    return vector_scale(MESON_MOMENTA[meson], MOMENTUM_FRACTIONS[meson])


def antiquark_momentum(meson):
    return vector_scale(MESON_MOMENTA[meson], RING_ONE - MOMENTUM_FRACTIONS[meson])


def pseudoscalar_projector(meson):
    """Twist-2 projector pslash gamma_5 with the factor i f_P phi_P / (4 N_c) stripped."""
    return matrix_product(slash(MESON_MOMENTA[meson]), GAMMA_5)


# ---------------------------------------------------------------------------
# Feynman rules derived from the Lagrangian monomials
# ---------------------------------------------------------------------------
def _derivative(momentum, index):
    """d_mu acting on a field with incoming momentum k gives -i k_mu (lower index)."""
    return -IMAGINARY_UNIT * METRIC_DIAGONAL[index] * momentum[index]


def density_alp_two_gluons(fields):
    """2 epsilon^{mu nu rho sigma} d_mu A_nu d_rho A_sigma  (from G Gtilde at order A^2)."""
    (first_polarization, first_momentum), (second_polarization, second_momentum) = fields
    total = RING_ZERO
    for (mu, nu, rho, sigma), sign in LEVI_CIVITA_ENTRIES:
        term = _derivative(first_momentum, mu) * first_polarization[nu] * _derivative(second_momentum, rho) * second_polarization[sigma]
        if term:
            total += sign * term
    return 2 * total


def density_alp_three_gluons(fields):
    """2 epsilon^{mu nu rho sigma} d_mu A^A_nu A^B_rho A^C_sigma f^{ABC} (colour stripped)."""
    (first_polarization, first_momentum), (second_polarization, _), (third_polarization, _) = fields
    total = RING_ZERO
    for (mu, nu, rho, sigma), sign in LEVI_CIVITA_ENTRIES:
        term = _derivative(first_momentum, mu) * first_polarization[nu] * second_polarization[rho] * third_polarization[sigma]
        if term:
            total += sign * term
    return 2 * total


def density_three_gluons(fields):
    """-d_mu A^A_nu A^{B mu} A^{C nu} f^{ABC} (from -G^2/4 at order A^3, colour and g_s stripped)."""
    (first_polarization, first_momentum), (second_polarization, _), (third_polarization, _) = fields
    total = RING_ZERO
    for mu in range(4):
        for nu in range(4):
            total += (
                _derivative(first_momentum, mu)
                * first_polarization[nu]
                * METRIC_DIAGONAL[mu]
                * second_polarization[mu]
                * METRIC_DIAGONAL[nu]
                * third_polarization[nu]
            )
    return -total


def _permutation_sign(permutation):
    return int(Permutation(list(permutation)).signature())


def vertex_tensor(density, momenta, colour_symmetric):
    """i x sum over assignments of legs to field slots.

    The colour tensor is delta^{AB} (symmetric) or f^{ABC} (antisymmetric), so
    the sum over assignments factorizes into colour tensor (in leg order) times
    the Lorentz tensor returned here (upper indices, one per leg).
    """
    number_of_legs = len(momenta)
    basis = [tuple(RING_ONE if index == position else RING_ZERO for index in range(4)) for position in range(4)]
    tensor = np.empty((4,) * number_of_legs, dtype=object)
    for indices in itertools.product(range(4), repeat=number_of_legs):
        value = RING_ZERO
        for permutation in itertools.permutations(range(number_of_legs)):
            weight = 1 if colour_symmetric else _permutation_sign(permutation)
            fields = [(basis[indices[leg]], momenta[leg]) for leg in permutation]
            value += weight * density(fields)
        tensor[indices] = IMAGINARY_UNIT * value
    return tensor


GAUGE_PROBE_VECTOR = tuple(POLYNOMIAL_RING(QQ_I.from_sympy(value)) for value in (sp.Integer(1), sp.Rational(2, 3), sp.Rational(1, 5), sp.Rational(-1, 7)))


def gluon_propagator_numerator(momentum, gauge="covariant"):
    """Gluon propagator numerator (lower indices, including the -i) and denominator power.

    gauge = "covariant": -i [g K^2 - (1 - xi) K K] over (K^2)^2 (xi = GAUGE_PARAMETER).
    gauge = "feynman":   -i g over K^2.
    gauge = "probe":     -i [g + zeta (K n + n K)] over K^2, with a fixed generic
                         vector n and zeta = GAUGE_PARAMETER.  Any term with a factor
                         K_mu must drop out of the sum over diagrams; this covers the
                         axial gauges and is not satisfied diagram by diagram.
    """
    lowered = lower_index(momentum)
    probe = lower_index(GAUGE_PROBE_VECTOR)
    momentum_squared = minkowski_product(momentum, momentum)
    tensor = np.empty((4, 4), dtype=object)
    for mu in range(4):
        for nu in range(4):
            metric = METRIC_DIAGONAL[mu] if mu == nu else 0
            if gauge == "feynman":
                tensor[mu, nu] = -IMAGINARY_UNIT * metric
            elif gauge == "probe":
                tensor[mu, nu] = -IMAGINARY_UNIT * (metric + GAUGE_PARAMETER * (lowered[mu] * probe[nu] + probe[mu] * lowered[nu]))
            else:
                tensor[mu, nu] = -IMAGINARY_UNIT * (metric * momentum_squared - (RING_ONE - GAUGE_PARAMETER) * lowered[mu] * lowered[nu])
    return tensor, momentum_squared, (2 if gauge == "covariant" else 1)


ALP_QUARK_VERTEX_STRUCTURES = {
    # (d_mu a/f_a) qbar gamma^mu Gamma q with incoming ALP momentum P: i (-i P_mu) gamma^mu Gamma
    "vector current (c_q^V)": lambda: slash(ALP_MOMENTUM),
    "axial current (c_q^A)": lambda: matrix_product(slash(ALP_MOMENTUM), GAMMA_5),
    # -(a/f_a) qbar (i[c^S,m] - i{c^P,m} gamma_5) q gives ([c^S,m] - {c^P,m} gamma_5)/f_a
    "scalar mass vertex ([c_q^S, m_q])": lambda: IDENTITY_MATRIX,
    "pseudoscalar mass vertex ({c_q^P, m_q})": lambda: matrix_scale(GAMMA_5, -RING_ONE),
}


# ---------------------------------------------------------------------------
# Order counting and diagram enumeration
# ---------------------------------------------------------------------------
GLUON_VERTEX_KINDS = {
    # name: (number of gluon legs, power of g_s, is the ALP vertex)
    "alp_two_gluons": (2, 0, True),
    "alp_three_gluons": (3, 1, True),
    "three_gluons": (3, 1, False),
    "four_gluons": (4, 2, False),
}


def count_tree_solutions(alp_vertex, maximum_power=6, number_of_lines=3):
    """Tree-level solutions of the leg and tree conditions for 3 quark lines.

    alp_vertex is 'alp_two_gluons', 'alp_three_gluons' or 'quark' (ALP on a quark
    line).  Unknowns: number of three-gluon (n3) and four-gluon (n4) vertices and
    of quark-gluon vertices (n_qg).  Conditions: gluon legs = 2 x propagators,
    propagators = nodes - 1 (tree; nodes are the gluon vertices and the quark
    lines), every quark line has at least one gluon.  Returns {power: [solutions]}.
    """
    solutions = collections.defaultdict(list)
    for three_gluon_count in range(4):
        for four_gluon_count in range(3):
            alp_node = 0 if alp_vertex == "quark" else 1
            nodes = alp_node + three_gluon_count + four_gluon_count + number_of_lines
            propagators = nodes - 1
            alp_legs = 0 if alp_vertex == "quark" else GLUON_VERTEX_KINDS[alp_vertex][0]
            quark_gluon_count = 2 * propagators - alp_legs - 3 * three_gluon_count - 4 * four_gluon_count
            if quark_gluon_count < number_of_lines:
                continue
            alp_power = 0 if alp_vertex == "quark" else GLUON_VERTEX_KINDS[alp_vertex][1]
            power = alp_power + quark_gluon_count + three_gluon_count + 2 * four_gluon_count
            if power <= maximum_power:
                solutions[power].append(
                    {"three_gluon_vertices": three_gluon_count, "four_gluon_vertices": four_gluon_count, "quark_gluon_vertices": quark_gluon_count}
                )
    return dict(solutions)


def labelled_trees(nodes, required_degrees):
    """All labelled trees on `nodes` (Pruefer sequences) with degree constraints.

    required_degrees maps node -> exact degree or None (any degree >= 1).
    """
    number_of_nodes = len(nodes)
    trees = []
    for sequence in itertools.product(nodes, repeat=number_of_nodes - 2):
        degree = {node: 1 + sequence.count(node) for node in nodes}
        if any(required_degrees.get(node) is not None and degree[node] != required_degrees[node] for node in nodes):
            continue
        remaining_degree = dict(degree)
        edges = []
        for element in sequence:
            leaf = min((node for node in nodes if remaining_degree[node] == 1), key=nodes.index)
            edges.append((leaf, element))
            remaining_degree[leaf] -= 1
            remaining_degree[element] -= 1
        last = [node for node in nodes if remaining_degree[node] == 1]
        edges.append((last[0], last[1]))
        trees.append(tuple(edges))
    return trees


def enumerate_diagrams(alp_vertex):
    """Tree diagrams at order g_s^4 for one ALP vertex and three quark lines.

    A diagram is a tree (edges = gluon propagators) on the nodes 'A' (gluonic
    ALP vertex), 'G0' (three-gluon vertex) and the quark lines 0, 1, 2, together
    with an ordering of the attachments on every line (from the quark end).
    For alp_vertex == 'quark' the ALP sits on line `alp_line` as an extra
    attachment 'alp'.  The line index is the meson whose quark ends the line.
    """
    solutions = count_tree_solutions(alp_vertex)
    minimal_power = min(solutions)
    diagrams = []
    for solution in solutions[minimal_power]:
        assert solution["four_gluon_vertices"] == 0
        gluon_vertices = ["G%d" % index for index in range(solution["three_gluon_vertices"])]
        lines = [0, 1, 2]
        if alp_vertex == "quark":
            nodes = gluon_vertices + lines
            degrees = {vertex: 3 for vertex in gluon_vertices}
            alp_lines = lines
        else:
            nodes = ["A"] + gluon_vertices + lines
            degrees = {"A": GLUON_VERTEX_KINDS[alp_vertex][0], **{vertex: 3 for vertex in gluon_vertices}}
            alp_lines = [None]
        for tree in labelled_trees(nodes, degrees):
            for alp_line in alp_lines:
                attachments = {line: [edge for edge in tree if line in edge] for line in lines}
                if alp_line is not None:
                    attachments[alp_line] = attachments[alp_line] + ["alp"]
                orderings = [list(itertools.permutations(attachments[line])) for line in lines]
                for choice in itertools.product(*orderings):
                    diagrams.append(
                        {
                            "alp_vertex": alp_vertex,
                            "tree": tree,
                            "alp_line": alp_line,
                            "line_orderings": {line: choice[line] for line in lines},
                            "power_of_g_s": minimal_power,
                            "three_gluon_vertices": solution["three_gluon_vertices"],
                        }
                    )
    return diagrams


# ---------------------------------------------------------------------------
# Colour factors (exact rationals)
# ---------------------------------------------------------------------------
def _elementary_matrix(row, column):
    matrix = np.zeros((3, 3), dtype=np.int64)
    matrix[row, column] = 1
    return matrix


# sum_A T^A_ab T^A_cd = (1/2) sum_ij (E_ij)_ab (E_ji)_cd - (1/6) delta_ab delta_cd
COMPLETENESS_TERMS = [(Fraction(1, 2), _elementary_matrix(i, j), _elementary_matrix(j, i)) for i in range(3) for j in range(3)] + [
    (Fraction(-1, 2 * NUMBER_OF_COLOURS), np.eye(3, dtype=np.int64), np.eye(3, dtype=np.int64))
]


def colour_factor(diagram, flow):
    """Colour factor including the singlet projections delta/N_c of the three mesons.

    Returned as (rational, power of -2i): f^{ABC} = -2i tr(T^A [T^B, T^C]) and
    delta^{AB} = 2 tr(T^A T^B) are used at the gluon vertices, and the gluon
    propagators are summed with the completeness relation.
    """
    edges = diagram["tree"]
    node_legs = collections.defaultdict(list)
    for edge in edges:
        for node in edge:
            if isinstance(node, str):
                node_legs[node].append(edge)
    antisymmetric_vertices = sum(1 for node in node_legs if node.startswith("G")) + (1 if diagram["alp_vertex"] == "alp_three_gluons" else 0)
    total = Fraction(0)
    for choice in itertools.product(COMPLETENESS_TERMS, repeat=len(edges)):
        weight = Fraction(1)
        end_matrix = {}
        for edge, (term_weight, first_matrix, second_matrix) in zip(edges, choice):
            weight *= term_weight
            end_matrix[(edge, edge[0])] = first_matrix
            end_matrix[(edge, edge[1])] = second_matrix
        value = 1
        for node, legs in node_legs.items():
            matrices = [end_matrix[(edge, node)] for edge in legs]
            if node == "A" and diagram["alp_vertex"] == "alp_two_gluons":
                value *= 2 * int(np.trace(matrices[0] @ matrices[1]))
            else:
                first, second, third = matrices
                value *= int(np.trace(first @ (second @ third - third @ second)))
            if value == 0:
                break
        if value == 0:
            continue
        strings = {}
        for line in range(3):
            product = np.eye(3, dtype=np.int64)
            for attachment in diagram["line_orderings"][line]:
                if attachment != "alp":
                    product = product @ end_matrix[(attachment, line)]
            strings[line] = product
        for cycle in permutation_cycles(flow):
            product = np.eye(3, dtype=np.int64)
            for line in cycle:
                product = product @ strings[line]
            value *= int(np.trace(product))
        total += weight * value
    return total / NUMBER_OF_COLOURS**3, antisymmetric_vertices


def permutation_cycles(flow):
    """Cycles of the flow (line i: quark of meson i -> antiquark of meson flow[i])."""
    seen, cycles = set(), []
    for start in range(len(flow)):
        if start in seen:
            continue
        cycle, current = [], start
        while current not in seen:
            seen.add(current)
            cycle.append(current)
            current = flow[current]
        cycles.append(tuple(cycle))
    return cycles


def flow_sign(flow):
    """Fermion sign from reordering the quark fields into meson bilinears."""
    return _permutation_sign(flow)


# ---------------------------------------------------------------------------
# Momentum routing and the Lorentz/Dirac part of one diagram
# ---------------------------------------------------------------------------
def line_external_momentum(line, flow):
    return vector_sum(quark_momentum(line), antiquark_momentum(flow[line]))


def _component(tree, start, removed_edge):
    adjacency = collections.defaultdict(list)
    for edge in tree:
        if edge == removed_edge:
            continue
        adjacency[edge[0]].append(edge[1])
        adjacency[edge[1]].append(edge[0])
    seen, stack = {start}, [start]
    while stack:
        node = stack.pop()
        for neighbour in adjacency[node]:
            if neighbour not in seen:
                seen.add(neighbour)
                stack.append(neighbour)
    return seen


def momentum_into_node(diagram, flow, node, edge):
    """Momentum flowing into `node` through `edge` (from the rest of the tree)."""
    component = _component(diagram["tree"], node, edge)
    momentum = vector_sum(*[line_external_momentum(line, flow) for line in component if isinstance(line, int)])
    contains_alp = ("A" in component) if diagram["alp_vertex"] != "quark" else (diagram["alp_line"] in component)
    if contains_alp:
        momentum = vector_sum(momentum, vector_scale(ALP_MOMENTUM, -RING_ONE))
    return momentum


def _normalized_factor(polynomial):
    """Split a polynomial into (constant, monic polynomial)."""
    leading = polynomial.LC
    return leading, polynomial.quo_ground(leading)


class Denominator:
    """Product of polynomial factors with multiplicities and a constant."""

    def __init__(self):
        self.constant = QQ_I(1)
        self.factors = collections.Counter()

    def multiply(self, polynomial, power=1):
        constant, monic = _normalized_factor(polynomial)
        self.constant = self.constant * constant**power
        self.factors[monic] += power


def diagram_lorentz_dirac(diagram, flow, alp_quark_structure=None, mass_insertion=None, gauge="covariant", twist_three_meson=None):
    """Numerator (polynomial) and Denominator of the Lorentz/Dirac part of a diagram.

    Includes every factor i from vertices and propagators, the fermion sign of
    the flow, and the projectors pslash gamma_5 (constants i f/(4 N_c) stripped);
    colour and couplings are not included.  alp_quark_structure selects the ALP
    quark vertex for alp_vertex == 'quark'.  mass_insertion = (line, segment)
    replaces the numerator of that quark propagator by the unit matrix (first
    order in a quark mass), used for the chirality check.  gauge selects the
    gluon propagator (see gluon_propagator_numerator).  twist_three_meson replaces the
    projector of that meson by the twist-3 structure gamma_5 (coefficient mu_P
    stripped), used for the helicity check.
    """
    tree = diagram["tree"]
    denominator = Denominator()
    letters = iter("abcdefghijklmnopqrstuvwxyz")
    endpoint_letter = {}
    for edge in tree:
        for node in edge:
            endpoint_letter[(edge, node)] = next(letters)

    operands, subscripts = [], []
    # gluon propagators
    for edge in tree:
        momentum = momentum_into_node(diagram, flow, edge[1], edge)
        numerator, momentum_squared, power = gluon_propagator_numerator(momentum, gauge)
        denominator.multiply(momentum_squared, power)
        operands.append(numerator)
        subscripts.append(endpoint_letter[(edge, edge[0])] + endpoint_letter[(edge, edge[1])])
    # gluon vertices
    for node in sorted({node for edge in tree for node in edge if isinstance(node, str)}):
        legs = [edge for edge in tree if node in edge]
        momenta = [momentum_into_node(diagram, flow, node, edge) for edge in legs]
        if node == "A":
            if diagram["alp_vertex"] == "alp_two_gluons":
                tensor = vertex_tensor(density_alp_two_gluons, momenta, colour_symmetric=True)
            else:
                tensor = vertex_tensor(density_alp_three_gluons, momenta, colour_symmetric=False)
        else:
            tensor = vertex_tensor(density_three_gluons, momenta, colour_symmetric=False)
        operands.append(tensor)
        subscripts.append("".join(endpoint_letter[(edge, node)] for edge in legs))
    # quark lines: one Dirac string per line, closed into traces by the projectors
    line_strings = {}
    for line in range(3):
        factors = []
        running = quark_momentum(line)
        ordering = diagram["line_orderings"][line]
        for position, attachment in enumerate(ordering):
            if attachment == "alp":
                factors.append(("matrix", ALP_QUARK_VERTEX_STRUCTURES[alp_quark_structure]()))
                injected = ALP_MOMENTUM
            else:
                factors.append(("gamma", endpoint_letter[(attachment, line)]))
                factors.append(("matrix", matrix_scale(IDENTITY_MATRIX, IMAGINARY_UNIT)))  # i from i g gamma^mu
                injected = momentum_into_node(diagram, flow, line, attachment)
            if position < len(ordering) - 1:
                running = vector_sum(running, vector_scale(injected, -RING_ONE))
                momentum_squared = minkowski_product(running, running)
                denominator.multiply(momentum_squared, 1)
                if mass_insertion == (line, position):
                    numerator = IDENTITY_MATRIX
                else:
                    numerator = slash(running)
                factors.append(("matrix", matrix_scale(numerator, IMAGINARY_UNIT)))
        line_strings[line] = factors
    for cycle in permutation_cycles(flow):
        factors = []
        for line in cycle:
            factors.extend(line_strings[line])
            if flow[line] == twist_three_meson:
                factors.append(("matrix", GAMMA_5))
            else:
                factors.append(("matrix", pseudoscalar_projector(flow[line])))
        tensor, open_letters = trace_tensor(factors)
        operands.append(tensor)
        subscripts.append(open_letters)
    value = np.einsum(",".join(subscripts) + "->", *operands, optimize="greedy")
    value = value.item() if isinstance(value, np.ndarray) else value
    return flow_sign(flow) * value, denominator


def trace_tensor(factors):
    """tr of a product of fixed matrices and gamma^mu slots, as a tensor in the slots."""
    open_letters = "".join(entry for kind, entry in factors if kind == "gamma")
    partial = {(): IDENTITY_MATRIX}
    for kind, entry in factors:
        if kind == "matrix":
            partial = {indices: matrix_product(matrix, entry) for indices, matrix in partial.items()}
        else:
            partial = {indices + (mu,): matrix_product(matrix, GAMMA_MATRICES[mu]) for indices, matrix in partial.items() for mu in range(4)}
    tensor = np.empty((4,) * len(open_letters), dtype=object)
    for indices, matrix in partial.items():
        tensor[indices] = trace(matrix)
    return tensor, open_letters




# ---------------------------------------------------------------------------
# Summation of diagrams
# ---------------------------------------------------------------------------
def combine(terms):
    """Sum of (coefficient in QQ_I, numerator, Denominator) over a common denominator.

    Returns (numerator, Counter of monic denominator factors with powers).
    """
    common = collections.Counter()
    for _, numerator, denominator in terms:
        if not numerator:
            continue
        for factor, power in denominator.factors.items():
            common[factor] = max(common[factor], power)
    total = RING_ZERO
    for coefficient, numerator, denominator in terms:
        if not numerator:
            continue
        multiplier = POLYNOMIAL_RING(coefficient / denominator.constant)
        for factor, power in common.items():
            missing = power - denominator.factors.get(factor, 0)
            if missing:
                multiplier = multiplier * factor**missing
        total += numerator * multiplier
    return total, common


ALL_FLOWS = list(itertools.permutations(range(3)))
FLOW_NAMES = {flow: "(" + ",".join(str(flow[i] + 1) for i in range(3)) + ")" for flow in ALL_FLOWS}
GLUONIC_ALP_VERTICES = ("alp_two_gluons", "alp_three_gluons")


def describe_diagram(diagram):
    """Short text description: tree edges and the attachment order on every line."""
    def name(node):
        if isinstance(node, int):
            return f"L{node + 1}"
        return {"A": "ALP", "G0": "3g"}[node]

    edges = ", ".join(f"{name(u)}-{name(v)}" for u, v in diagram["tree"])
    orderings = "; ".join(
        f"L{line + 1}: " + " ".join("ALP" if attachment == "alp" else "g(" + "-".join(name(node) for node in attachment) + ")" for attachment in ordering)
        for line, ordering in diagram["line_orderings"].items()
    )
    return f"[{diagram['alp_vertex']}] edges {edges} | {orderings}"


def diagram_terms(flow, alp_vertex_kinds=GLUONIC_ALP_VERTICES, alp_quark_structure=None, gauge="feynman", mass_insertion=False, twist_three_meson=None):
    """Colour-weighted diagrams of one flow: list of dicts with coefficient, numerator, denominator."""
    terms = []
    for alp_vertex in alp_vertex_kinds:
        for diagram in enumerate_diagrams(alp_vertex):
            colour, antisymmetric_vertices = colour_factor(diagram, flow)
            entry = {"diagram": diagram, "colour": colour, "antisymmetric_vertices": antisymmetric_vertices}
            if colour == 0:
                entry.update(coefficient=QQ_I(0), numerator=RING_ZERO, denominator=Denominator(), pieces=[])
                terms.append(entry)
                continue
            coefficient = QQ_I(colour.numerator, 0) / QQ_I(colour.denominator, 0) * QQ_I(0, -2) ** antisymmetric_vertices
            if mass_insertion:
                pieces = []
                for line in range(3):
                    for position in range(len(diagram["line_orderings"][line]) - 1):
                        pieces.append(diagram_lorentz_dirac(diagram, flow, alp_quark_structure, (line, position), gauge, twist_three_meson))
                numerator, _ = combine([(QQ_I(1), piece_numerator, piece_denominator) for piece_numerator, piece_denominator in pieces])
                entry.update(coefficient=coefficient, numerator=numerator, denominator=None, pieces=pieces)
            else:
                numerator, denominator = diagram_lorentz_dirac(diagram, flow, alp_quark_structure, None, gauge, twist_three_meson)
                entry.update(coefficient=coefficient, numerator=numerator, denominator=denominator)
            terms.append(entry)
    return terms


def flow_sum(terms):
    return combine([(term["coefficient"], term["numerator"], term["denominator"]) for term in terms if term["numerator"]])


def gauge_parameter_degree(polynomial):
    return polynomial.degree(GAUGE_PARAMETER) if polynomial else 0


def ward_identity_groups(flow, structure):
    """Quark-vertex diagrams grouped by everything except the ALP position on its line.

    Returns the number of groups, the number of groups with a nonzero sum, and the
    number of diagrams that are nonzero by themselves (Feynman gauge).
    """
    groups = collections.defaultdict(list)
    for term in diagram_terms(flow, ("quark",), structure, gauge="feynman"):
        diagram = term["diagram"]
        stripped = {line: tuple(a for a in ordering if a != "alp") for line, ordering in diagram["line_orderings"].items()}
        key = (diagram["tree"], diagram["alp_line"], tuple(sorted(stripped.items())))
        groups[key].append(term)
    nonzero_groups = collections.Counter({line: 0 for line in range(3)})
    nonzero_diagrams = 0
    for key, members in groups.items():
        nonzero_diagrams += sum(1 for term in members if term["numerator"])
        numerator, _ = flow_sum(members)
        if numerator:
            nonzero_groups[key[1]] += 1
    return len(groups), sum(nonzero_groups.values()), nonzero_diagrams, dict(nonzero_groups)


# ---------------------------------------------------------------------------
# Amplitude in terms of the unreduced couplings (field-redefinition check)
# ---------------------------------------------------------------------------
QUARK_VERTEX_FLAVOUR_MATRIX = {
    "vector current (c_q^V)": lambda couplings: couplings["c_q^V"],
    "axial current (c_q^A)": lambda couplings: couplings["c_q^A"],
    "scalar mass vertex ([c_q^S, m_q])": lambda couplings: couplings["c_q^S"] * couplings["m_q"] - couplings["m_q"] * couplings["c_q^S"],
    "pseudoscalar mass vertex ({c_q^P, m_q})": lambda couplings: couplings["c_q^P"] * couplings["m_q"] + couplings["m_q"] * couplings["c_q^P"],
}


def quark_vertex_word(flow, alp_line, source, outgoing_matrices):
    """Flavour word with the ALP source matrix on line alp_line: tr(... omega_i X omega_sigma(i) ...)."""
    value = sp.Integer(1)
    for cycle in permutation_cycles(flow):
        product = sp.eye(3)
        for meson in cycle:
            product = product * outgoing_matrices[meson]
            if meson == alp_line:
                product = product * source
        value *= product.trace()
    return sp.expand(value)


def unreduced_amplitude(outgoing_matrices, couplings, gluonic_flow_values, quark_vertex_coefficients):
    """M / (f_1 f_2 f_3) at one point, in terms of c_G, c_q^A, c_q^V, c_q^P, c_q^S and m_q.

    Gluonic part: (c_G + tr c_q^A) sum_sigma W_sigma T_sigma; the tr c_q^A is the
    anomaly (closed quark loop) contribution, input from the memory records.
    Quark part: sum over flows and lines of the computed tree coefficients times
    the word with the source matrix of each ALP-quark vertex.
    """
    total = (couplings["c_G"] + couplings["c_q^A"].trace()) * sum(
        flavour_word(flow, outgoing_matrices) * gluonic_flow_values[flow] for flow in ALL_FLOWS
    )
    for (structure, flow, alp_line), coefficient in quark_vertex_coefficients.items():
        if coefficient != 0:
            total += coefficient * quark_vertex_word(flow, alp_line, QUARK_VERTEX_FLAVOUR_MATRIX[structure](couplings), outgoing_matrices)
    return sp.expand(total)


def redefined_couplings(couplings, axial_generator, vector_generator):
    """q -> exp(i (a/f_a)(delta + kappa gamma_5)) q at first order in 1/f_a (Alda:2026nrd)."""
    return {
        "c_G": couplings["c_G"] - axial_generator.trace(),
        "c_q^A": couplings["c_q^A"] + axial_generator,
        "c_q^P": couplings["c_q^P"] + axial_generator,
        "c_q^V": couplings["c_q^V"] + vector_generator,
        "c_q^S": couplings["c_q^S"] + vector_generator,
        "m_q": couplings["m_q"],
    }


# ---------------------------------------------------------------------------
# Conversion to Lorentz invariants and exact evaluation
# ---------------------------------------------------------------------------
def to_invariants(polynomial):
    """Rewrite a polynomial in s_1, s_2, s_3 as a rational function of s_12, s_13, s_23.

    s_1 s_2 = s_12/4, s_1 s_3 = s_13/2, s_2 s_3 = s_23/2; a Lorentz-invariant
    polynomial has integer exponents of these three products.
    """
    pair_values = (SYMBOL_S12 / 4, SYMBOL_S13 / 2, SYMBOL_S23 / 2)
    result = 0
    for monomial, coefficient in polynomial.terms():
        power_1, power_2, power_3 = monomial[:3]
        twice = (power_1 + power_2 - power_3, power_1 - power_2 + power_3, -power_1 + power_2 + power_3)
        assert all(value % 2 == 0 for value in twice), "not a Lorentz invariant"
        factor = sp.Mul(*[pair_values[k] ** (twice[k] // 2) for k in range(3)])
        rest = sp.Mul(*[symbol**exponent for symbol, exponent in zip(SYMBOL_X + (SYMBOL_GAUGE_PARAMETER,), monomial[3:])])
        result += POLYNOMIAL_RING.domain.to_sympy(coefficient) * factor * rest
    return result


def normalization_prefactor():
    """Constant multiplying the colour-weighted Lorentz/Dirac sum to give T_sigma.

    iM = (i/4)^3 x kappa g_s^4 x [sum], kappa = alpha_s c_GA/(4 pi f_a),
    g_s^4 = (4 pi alpha_s)^2, so T = -i (i/4)^3 (4 pi) alpha_s^3 c_GA/f_a x [sum].
    The 1/N_c of each projector is inside the colour factor.
    """
    return sp.nsimplify(-sp.I * (sp.I / 4) ** 3 * 4 * sp.pi) * SYMBOL_ALPHA_S**3 / SYMBOL_F_A


def diagram_expression(term):
    """Contribution of one diagram to T_sigma / c_GA in invariants (Feynman gauge)."""
    numerator = to_invariants(term["numerator"])
    denominator = sp.Mul(*[to_invariants(factor) ** power for factor, power in term["denominator"].factors.items()])
    constant = POLYNOMIAL_RING.domain.to_sympy(term["coefficient"] / term["denominator"].constant)
    return sp.factor(normalization_prefactor() * constant * numerator / denominator)


def frame_scales(invariants):
    """Frame parameters (s_1, s_2, s_3) for given (s_12, s_13, s_23); rational for the points used."""
    s12, s13, s23 = invariants
    scale_1 = sp.sqrt(sp.Rational(s12) * s13 / (4 * s23))
    assert scale_1.is_Rational
    return scale_1, sp.Rational(s12) / (4 * scale_1), sp.Rational(s13) / (2 * scale_1)


def evaluate_rational(numerator, common, invariants, fractions):
    """Exact value of numerator / prod(common) at a kinematic point and momentum fractions."""
    point = [QQ_I.from_sympy(value) for value in frame_scales(invariants)] + [QQ_I.from_sympy(sp.Rational(value)) for value in fractions] + [QQ_I(1)]
    value = numerator(*point) if numerator else QQ_I(0)
    for factor, power in common.items():
        value = value / factor(*point) ** power
    return QQ_I.to_sympy(value)


def relabelled_invariants(invariants, relabelling):
    """Invariants after renaming meson i -> relabelling[i]."""
    pair = {(0, 1): invariants[0], (0, 2): invariants[1], (1, 2): invariants[2]}
    renamed = {}
    for (i, j), value in pair.items():
        renamed[tuple(sorted((relabelling[i], relabelling[j])))] = value
    return renamed[(0, 1)], renamed[(0, 2)], renamed[(1, 2)]


def conjugate_flow(flow, relabelling):
    """tau sigma tau^{-1}: the flow after renaming meson i -> relabelling[i]."""
    new = [None] * 3
    for i in range(3):
        new[relabelling[i]] = relabelling[flow[i]]
    return tuple(new)


def inverse_flow(flow):
    inverse = [None] * 3
    for i, image in enumerate(flow):
        inverse[image] = i
    return tuple(inverse)


def reflect_fractions(polynomial):
    """x_i -> 1 - x_i for all three mesons (charge conjugation of the partons)."""
    return polynomial.compose([(X_1, RING_ONE - X_1), (X_2, RING_ONE - X_2), (X_3, RING_ONE - X_3)])


def reflected_denominator(common):
    denominator = Denominator()
    for factor, power in common.items():
        denominator.multiply(reflect_fractions(factor), power)
    return denominator


def common_to_denominator(common):
    denominator = Denominator()
    for factor, power in common.items():
        denominator.multiply(factor, power)
    return denominator


# ---------------------------------------------------------------------------
# Flavour words (pqcd-alp-flavour-projection.md conventions)
# ---------------------------------------------------------------------------
def flavour_word(flow, outgoing_matrices):
    """W_sigma = prod over cycles of tr(omega_i omega_sigma(i) ...)."""
    value = sp.Integer(1)
    for cycle in permutation_cycles(flow):
        product = sp.eye(3)
        for meson in cycle:
            product = product * outgoing_matrices[meson]
        value *= product.trace()
    return sp.expand(value)


def channel_amplitude_at_point(flow_values, outgoing_matrices):
    """sum_sigma W_sigma T_sigma at one point (T values given per flow)."""
    return sp.expand(sum(flavour_word(flow, outgoing_matrices) * flow_values[flow] for flow in ALL_FLOWS))


# ---------------------------------------------------------------------------
# End-point behaviour
# ---------------------------------------------------------------------------
CORNERS = [
    corner
    for size in (1, 2, 3)
    for mesons in itertools.combinations(range(3), size)
    for corner in [tuple(zip(mesons, ends)) for ends in itertools.product((0, 1), repeat=size)]
]


def endpoint_singularity_power(numerator, common, invariants, direction_seed=(sp.Rational(2, 7), sp.Rational(5, 11), sp.Rational(3, 13))):
    """Power p of the singularity T ~ lambda^{-p} at each corner of the x cube.

    At a corner, the k chosen fractions approach their end points as
    x_i = lambda a_i (end 0) or x_i = 1 - lambda a_i (end 1), with generic
    rational a_i; the other fractions keep generic values.  With distribution
    amplitudes vanishing linearly at the end points, the convolution converges
    at that corner if and only if p < 2k.
    """
    scales = [POLYNOMIAL_RING(QQ_I.from_sympy(value)) for value in frame_scales(invariants)]
    generic_values = (sp.Rational(1, 3), sp.Rational(3, 5), sp.Rational(2, 9))
    results = {}
    for corner in CORNERS:
        substitution = [(MOMENTUM_SCALES[k], scales[k]) for k in range(3)]
        chosen = dict(corner)
        for meson in range(3):
            if meson in chosen:
                direction = POLYNOMIAL_RING(QQ_I.from_sympy(direction_seed[meson]))
                value = GAUGE_PARAMETER * direction if chosen[meson] == 0 else RING_ONE - GAUGE_PARAMETER * direction
            else:
                value = POLYNOMIAL_RING(QQ_I.from_sympy(generic_values[meson]))
            substitution.append((MOMENTUM_FRACTIONS[meson], value))

        def lowest_order(polynomial):
            composed = polynomial.compose(substitution)
            return min(monomial[POLYNOMIAL_RING.gens.index(GAUGE_PARAMETER)] for monomial in composed.monoms())

        numerator_order = lowest_order(numerator)
        denominator_order = sum(power * lowest_order(factor) for factor, power in common.items())
        results[corner] = denominator_order - numerator_order
    return results


# ---------------------------------------------------------------------------
# Numerical convolution with the asymptotic distribution amplitude (diagnostic)
# ---------------------------------------------------------------------------
def convolution_asymptotic(numerator, common, invariants, number_of_points):
    """int [dx] phi_as(x_1) phi_as(x_2) phi_as(x_3) N/D, phi_as = 6 x (1 - x), Gauss-Legendre product rule."""
    scales = [QQ_I.from_sympy(value) for value in frame_scales(invariants)]

    def at_kinematics(polynomial):
        expression = 0
        for monomial, coefficient in polynomial.terms():
            value = coefficient
            for k in range(3):
                value = value * scales[k] ** monomial[k]
            expression += QQ_I.to_sympy(value) * sp.Mul(*[SYMBOL_X[k] ** monomial[3 + k] for k in range(3)])
        return expression

    numerator_function = sp.lambdify(SYMBOL_X, at_kinematics(numerator), "numpy")
    denominator_functions = [(sp.lambdify(SYMBOL_X, at_kinematics(factor), "numpy"), power) for factor, power in common.items()]
    nodes, weights = np.polynomial.legendre.leggauss(number_of_points)
    nodes, weights = (nodes + 1) / 2, weights / 2
    grid = np.meshgrid(nodes, nodes, nodes, indexing="ij")
    weight = weights[:, None, None] * weights[None, :, None] * weights[None, None, :]
    integrand = np.asarray(numerator_function(*grid), dtype=complex)
    for function, power in denominator_functions:
        integrand = integrand / np.asarray(function(*grid), dtype=complex) ** power
    for k in range(3):
        integrand = integrand * 6 * grid[k] * (1 - grid[k])
    return complex(np.sum(weight * integrand))


# ---------------------------------------------------------------------------
# Poles at a small invariant mass of two mesons
# ---------------------------------------------------------------------------
MESON_PAIRS = ((0, 1), (0, 2), (1, 2))
PAIR_INVARIANT_INDEX = {(0, 1): 0, (0, 2): 1, (1, 2): 2}  # position of s_ij in (s_12, s_13, s_23)
POLE_POINT_INVARIANTS = (sp.Rational(3, 7), sp.Rational(5, 11), sp.Rational(2, 3))  # values of the two invariants kept fixed
POLE_POINT_FRACTIONS = (sp.Rational(1, 5), sp.Rational(2, 7), sp.Rational(5, 9))
SMALL_INVARIANT = sp.Symbol("varepsilon", positive=True)


def joined_by_quark_line(flow, pair):
    """True if the quark of one meson of the pair and the antiquark of the other end the same quark line."""
    first, second = pair
    return flow[first] == second or flow[second] == first


def pole_order_and_residue(diagram_expressions, pair, invariants, fractions):
    """Order of the pole of T_sigma at s_ij -> 0 and the coefficient of 1/s_ij (exact).

    s_ij = varepsilon, the two other invariants and the momentum fractions take the given rational
    values; every diagram is then a rational function of varepsilon only.  Returns (order, residue)
    with residue = lim varepsilon^order T_sigma (alpha_s = f_a = 1); order 0 means no pole.
    """
    index = PAIR_INVARIANT_INDEX[pair]
    substitution = {symbol: (SMALL_INVARIANT if position == index else invariants[position]) for position, symbol in enumerate((SYMBOL_S12, SYMBOL_S13, SYMBOL_S23))}
    substitution.update({symbol: value for symbol, value in zip(SYMBOL_X, fractions)})
    substitution.update({SYMBOL_ALPHA_S: 1, SYMBOL_F_A: 1})
    total = sp.together(sum(sp.together(expression.subs(substitution)) for expression in diagram_expressions))
    numerator, denominator = (sp.Poly(part, SMALL_INVARIANT) for part in sp.fraction(total))
    if numerator.is_zero:
        return 0, sp.Integer(0)
    lowest_numerator = min(monomial[0] for monomial in numerator.monoms())
    lowest_denominator = min(monomial[0] for monomial in denominator.monoms())
    order = lowest_denominator - lowest_numerator
    residue = numerator.coeff_monomial(SMALL_INVARIANT**lowest_numerator) / denominator.coeff_monomial(SMALL_INVARIANT**lowest_denominator)
    return order, sp.nsimplify(residue)


SELECTION_RULE_CHANNELS = {
    "pi0 pi+ pi-": ["pi0", "pi+", "pi-"],
    "pi0 pi0 pi0": ["pi0", "pi0", "pi0"],
    "eta eta pi0": ["eta", "eta", "pi0"],
    "eta eta' pi0": ["eta", "eta'", "pi0"],
    "K+ K- pi0": ["K+", "K-", "pi0"],
    "K0 K0bar pi0": ["K0", "K0bar", "pi0"],
    "K+ K0bar pi-": ["K+", "K0bar", "pi-"],
    "eta pi+ pi-": ["eta", "pi+", "pi-"],
    "eta' eta' eta'": ["eta'", "eta'", "eta'"],
    "pi+ pi0 pi0": ["pi+", "pi0", "pi0"],  # charge
    "K+ pi- pi0": ["K+", "pi-", "pi0"],  # strangeness
}


# ---------------------------------------------------------------------------
# Main derivation
# ---------------------------------------------------------------------------
REFERENCE_INVARIANTS = (sp.Integer(1), sp.Integer(1), sp.Integer(1))  # s_12 = s_13 = s_23 = m_a^2/3, m_a^2 = 3
TEST_POINTS = [
    ((sp.Rational(4 * 3 * 5, 7 * 11), sp.Rational(2 * 3 * 2, 7 * 13), sp.Rational(2 * 5 * 2, 11 * 13)), (sp.Rational(1, 5), sp.Rational(2, 7), sp.Rational(5, 9))),
    ((sp.Rational(4 * 2 * 1, 3), sp.Rational(2 * 2 * 3, 4), sp.Rational(2 * 1 * 3, 3 * 4)), (sp.Rational(3, 8), sp.Rational(7, 10), sp.Rational(1, 6))),
]


def derive(verbose=True):
    results = {}
    say = show if verbose else (lambda *args: None)
    printer = print if verbose else (lambda *args: None)

    printer("Step 1. Order counting for tree diagrams with three quark lines (power of g_s beyond the ALP-vertex normalization)")
    for alp_vertex in ("alp_two_gluons", "alp_three_gluons", "quark"):
        solutions = count_tree_solutions(alp_vertex)
        results.setdefault("order_counting", {})[alp_vertex] = solutions
        printer(f"  ALP vertex {alp_vertex}: lowest power {min(solutions)}; solutions {solutions[min(solutions)]}")
    printer("  (alpha_s/4pi) c_G G Gtilde times g_s^4 = (4 pi alpha_s)^2: T_H for c_GA is of order alpha_s^3.\n")

    printer("Step 2. Diagram enumeration (Pruefer trees x attachment orders on the quark lines), per flavour flow")
    for alp_vertex in ("alp_two_gluons", "alp_three_gluons", "quark"):
        results.setdefault("diagram_counts", {})[alp_vertex] = len(enumerate_diagrams(alp_vertex))
        printer(f"  {alp_vertex}: {results['diagram_counts'][alp_vertex]} diagrams")
    printer()

    printer("Step 3. c_GA: gauge dependence of the sum over diagrams, for every flow")
    printer("  (a) general covariant gauge, parameter xi")
    general_gauge = {}
    for flow in ALL_FLOWS:
        terms = diagram_terms(flow, gauge="covariant")
        numerator, common = flow_sum(terms)
        individually_dependent = sum(1 for term in terms if gauge_parameter_degree(term["numerator"]) > 0)
        general_gauge[flow] = {
            "sum_xi_degree": gauge_parameter_degree(numerator),
            "diagrams_xi_dependent": individually_dependent,
            "nonzero_colour": sum(1 for term in terms if term["colour"] != 0),
            "sum_is_zero": not numerator,
        }
        printer(
            f"  flow {FLOW_NAMES[flow]}: {general_gauge[flow]['nonzero_colour']} of {len(terms)} diagrams with nonzero colour, "
            f"{individually_dependent} of them depend on xi; degree in xi of the sum: {general_gauge[flow]['sum_xi_degree']}"
        )
    results["general_gauge"] = general_gauge
    printer("  (b) propagator numerator g + zeta (K n + n K) with a fixed generic n")
    gauge_probe = {}
    for flow in ALL_FLOWS:
        terms = diagram_terms(flow, gauge="probe")
        numerator, common = flow_sum(terms)
        gauge_probe[flow] = {
            "sum_zeta_degree": gauge_parameter_degree(numerator),
            "diagrams_zeta_dependent": sum(1 for term in terms if gauge_parameter_degree(term["numerator"]) > 0),
        }
        printer(
            f"  flow {FLOW_NAMES[flow]}: {gauge_probe[flow]['diagrams_zeta_dependent']} diagrams depend on zeta; "
            f"degree in zeta of the sum: {gauge_probe[flow]['sum_zeta_degree']}"
        )
    results["gauge_probe"] = gauge_probe
    printer()

    printer("Step 4. c_GA in Feynman gauge: diagram-by-diagram contributions to T_sigma / c_GA")
    feynman = {}
    for flow in ALL_FLOWS:
        terms = diagram_terms(flow, gauge="feynman")
        numerator, common = flow_sum(terms)
        feynman[flow] = {"terms": terms, "numerator": numerator, "common": common}
    results["feynman"] = feynman
    results["diagram_expressions"] = {}
    for flow in [(1, 2, 0), (0, 2, 1)]:
        printer(f"  flow {FLOW_NAMES[flow]} (word {'tr(w1 w2 w3)' if flow == (1, 2, 0) else 'tr(w1) tr(w2 w3)'}):")
        expressions = []
        for term in feynman[flow]["terms"]:
            if not term["numerator"]:
                continue
            expression = diagram_expression(term)
            expressions.append((describe_diagram(term["diagram"]), term["colour"], expression))
            printer(f"    {describe_diagram(term['diagram'])}; colour factor {term['colour']} x (-2i)^{term['antisymmetric_vertices']}")
            say("      contribution", expression)
        results["diagram_expressions"][flow] = expressions
    printer("  The other flows follow from these by renaming the mesons (Step 9) and by charge conjugation (Step 8).\n")

    printer("Step 5. Quark-vertex couplings: sums over the ALP position on its quark line (Ward identity), Feynman gauge")
    quark_vertex = {}
    for structure in ALP_QUARK_VERTEX_STRUCTURES:
        for flow in ALL_FLOWS:
            quark_vertex[(structure, flow)] = ward_identity_groups(flow, structure)
        for flow in ALL_FLOWS:
            for line in range(3):
                nonzero = quark_vertex[(structure, flow)][3][line]
                results.setdefault("quark_vertex_coefficients", {})[(structure, flow, line)] = (
                    sp.Integer(0) if nonzero == 0 else sp.Symbol(f"unreduced_{len(results.get('quark_vertex_coefficients', {}))}")
                )
        groups = sum(value[0] for key, value in quark_vertex.items() if key[0] == structure)
        nonzero_groups = sum(value[1] for key, value in quark_vertex.items() if key[0] == structure)
        nonzero_diagrams = sum(value[2] for key, value in quark_vertex.items() if key[0] == structure)
        printer(f"  {structure}: {groups} groups over all flows, {nonzero_diagrams} diagrams nonzero by themselves, {nonzero_groups} groups with nonzero sum")
    results["quark_vertex"] = quark_vertex
    printer()

    printer("Step 6. First order in a quark mass: one mass term in a quark propagator of the c_GA diagrams")
    mass_insertion = {}
    for flow in ALL_FLOWS:
        terms = diagram_terms(flow, gauge="feynman", mass_insertion=True)
        mass_insertion[flow] = sum(1 for term in terms for piece_numerator, _ in term["pieces"] if piece_numerator)
    results["mass_insertion_nonzero"] = mass_insertion
    printer(f"  nonzero mass-inserted diagrams per flow: {mass_insertion}\n")

    printer("Step 7. Helicity check: one meson with the twist-3 projector gamma_5 (helicity-flip quark pair), c_GA")
    twist_three = {}
    for flow in ALL_FLOWS:
        for meson in range(3):
            terms = diagram_terms(flow, gauge="feynman", twist_three_meson=meson)
            twist_three[(flow, meson)] = sum(1 for term in terms if term["numerator"])
    results["twist_three_nonzero"] = twist_three
    printer(f"  nonzero diagrams with one twist-3 projector: {sum(twist_three.values())}\n")

    printer("Step 8. Charge conjugation: T_{sigma^-1}(x) = T_sigma(1 - x), exact polynomial identity")
    charge_conjugation = {}
    for flow in ALL_FLOWS:
        partner = inverse_flow(flow)
        numerator, common = feynman[flow]["numerator"], feynman[flow]["common"]
        partner_numerator, partner_common = feynman[partner]["numerator"], feynman[partner]["common"]
        difference, _ = combine(
            [
                (QQ_I(1), partner_numerator, common_to_denominator(partner_common)),
                (QQ_I(-1), reflect_fractions(numerator), reflected_denominator(common)),
            ]
        )
        charge_conjugation[flow] = not difference
        printer(f"  flow {FLOW_NAMES[flow]} -> {FLOW_NAMES[partner]}: identity holds: {not difference}")
    results["charge_conjugation"] = charge_conjugation
    printer()

    printer("Step 9. Renaming of the mesons (Bose symmetry), exact values at rational points")
    renaming = {}
    for invariants, fractions in TEST_POINTS:
        values = {flow: evaluate_rational(feynman[flow]["numerator"], feynman[flow]["common"], invariants, fractions) for flow in ALL_FLOWS}
        for relabelling in itertools.permutations(range(3)):
            new_invariants = relabelled_invariants(invariants, relabelling)
            new_fractions = [None] * 3
            for i in range(3):
                new_fractions[relabelling[i]] = fractions[i]
            for flow in ALL_FLOWS:
                new_flow = conjugate_flow(flow, relabelling)
                new_value = evaluate_rational(feynman[new_flow]["numerator"], feynman[new_flow]["common"], new_invariants, new_fractions)
                renaming.setdefault(flow, []).append(sp.simplify(new_value - values[flow]) == 0)
    results["renaming"] = {flow: all(checks) for flow, checks in renaming.items()}
    printer(f"  all renaming relations hold: {all(results['renaming'].values())}\n")

    printer("Step 10. Selection rules with the flavour words of the physical generators lambda_P (no isospin symmetry)")
    printer("  pi0, eta, eta' are lambda_P with symbolic diagonal entries (pqcd-alp-flavour-projection.md); the isospin")
    printer("  limit replaces them by lambda_3 and by equal u u and d d entries.  A(x) = sum_sigma W_sigma T_sigma(x).")
    printer("  With DAs symmetric under x -> 1 - x only A(x) + A(1-x) contributes; odd moments of charged mesons")
    printer("  multiply A(x) - A(1-x) (times an odd Gegenbauer polynomial).")
    from derive_alp_pqcd_flavour_projection import isospin_limit_generators
    from derive_alp_pqcd_flavour_projection import meson as flavour_meson

    invariants, fractions = TEST_POINTS[0]
    reflected = [1 - value for value in fractions]
    values = {flow: evaluate_rational(feynman[flow]["numerator"], feynman[flow]["common"], invariants, fractions) for flow in ALL_FLOWS}
    values_reflected = {flow: evaluate_rational(feynman[flow]["numerator"], feynman[flow]["common"], invariants, reflected) for flow in ALL_FLOWS}
    results["flow_values_at_test_point"] = values
    results["flow_values_at_reflected_point"] = values_reflected
    selection = {}
    for channel, names in SELECTION_RULE_CHANNELS.items():
        matrices = [flavour_meson(name).outgoing_matrix for name in names]
        direct = channel_amplitude_at_point(values, matrices)
        mirrored = channel_amplitude_at_point(values_reflected, matrices)
        even, odd = sp.expand(direct + mirrored), sp.expand(direct - mirrored)
        selection[channel] = {
            "amplitude": direct,
            "charge_even": even,
            "charge_even_isospin_limit": isospin_limit_generators(even),
            "charge_odd": odd,
            "charge_odd_isospin_limit": isospin_limit_generators(odd),
            "amplitude_isospin_limit": isospin_limit_generators(direct),
        }
        printer(
            f"  {channel}: A(x) identically zero: {direct == 0}; A(x)+A(1-x) zero for general lambda_P: {even == 0}, "
            f"in the isospin limit: {selection[channel]['charge_even_isospin_limit'] == 0}; "
            f"A(x)-A(1-x) zero in the isospin limit: {selection[channel]['charge_odd_isospin_limit'] == 0}"
        )
    results["selection_rules"] = selection
    pion_even = selection["pi0 pi+ pi-"]["charge_even"]
    say("  pi0 pi+ pi-: A(x)+A(1-x) at the test point, exact in the entries of lambda_{pi0}", sp.factor(pion_even))
    printer()

    printer("Step 11. End points: power p of T ~ lambda^{-p} at the corners of the x cube (convergent with phi ~ x(1-x) iff p < 2k)")
    endpoint = {}
    for flow in [(1, 2, 0), (0, 2, 1)]:
        powers = endpoint_singularity_power(feynman[flow]["numerator"], feynman[flow]["common"], REFERENCE_INVARIANTS)
        endpoint[flow] = powers
        worst = max(power - 2 * len(corner) for corner, power in powers.items())
        flat_excess = max(power - len(corner) for corner, power in powers.items())
        printer(f"  flow {FLOW_NAMES[flow]}: powers {dict((tuple(f'x{m + 1}->{e}' for m, e in corner), p) for corner, p in powers.items())}")
        printer(f"    largest p - 2k = {worst} (convergent if negative)")
        printer(
            f"    DA that does not vanish at the end points: convergent iff p < k; largest p - k = {flat_excess} "
            "(p - k = 0: logarithm; p - k = 1: power divergence 1/delta with the cut x in [delta, 1 - delta])"
        )
    results["endpoint"] = endpoint
    printer()

    printer("Step 12. Convolution with phi_as = 6x(1-x) at s_12 = s_13 = s_23 = m_a^2/3 (numerical diagnostic)")
    prefactor = normalization_prefactor() * SYMBOL_F_A / SYMBOL_ALPHA_S**3
    convolution = {}
    for flow in [(1, 2, 0), (0, 2, 1)]:
        values_by_points = {}
        # diagram by diagram: the combined numerator loses floating-point precision near the end points
        for points in (40, 80):
            raw = 0
            for term in feynman[flow]["terms"]:
                if not term["numerator"]:
                    continue
                constant = complex(QQ_I.to_sympy(term["coefficient"] / term["denominator"].constant))
                raw += constant * convolution_asymptotic(term["numerator"], dict(term["denominator"].factors), REFERENCE_INVARIANTS, points)
            values_by_points[points] = complex(sp.N(prefactor)) * raw * 3  # times m_a^2 = 3
        convolution[flow] = values_by_points
        printer(f"  m_a^2 f_a/(alpha_s^3 c_GA) x int phi phi phi T_{FLOW_NAMES[flow]}: 40 points {values_by_points[40]:.6g}, 80 points {values_by_points[80]:.6g}")
    results["convolution"] = convolution
    printer()

    printer("Step 13. Poles at a small invariant mass of two mesons: s_ij -> 0 at fixed other invariants (exact, rational point)")
    expressions = {flow: [diagram_expression(term) for term in feynman[flow]["terms"] if term["numerator"]] for flow in ALL_FLOWS}
    pole_orders, flow_residues, flow_residues_reflected = {}, {}, {}
    for flow in ALL_FLOWS:
        for pair in MESON_PAIRS:
            order, residue = pole_order_and_residue(expressions[flow], pair, POLE_POINT_INVARIANTS, POLE_POINT_FRACTIONS)
            _, residue_reflected = pole_order_and_residue(expressions[flow], pair, POLE_POINT_INVARIANTS, [1 - value for value in POLE_POINT_FRACTIONS])
            pole_orders[(flow, pair)] = order
            flow_residues[(flow, pair)] = residue if order == 1 else sp.Integer(0)
            flow_residues_reflected[(flow, pair)] = residue_reflected if order == 1 else sp.Integer(0)
            printer(
                f"  flow {FLOW_NAMES[flow]}, pair ({pair[0] + 1},{pair[1] + 1}): pole order {order}; "
                f"mesons joined by a quark line: {joined_by_quark_line(flow, pair)}"
            )
    results["pole_orders"] = pole_orders
    printer("  A pole 1/s_ij appears exactly in the flows in which the quark of one meson and the antiquark of the other")
    printer("  are the two ends of one quark line (sigma(i) = j or sigma(j) = i); it is a simple pole in every such flow.")
    channel_residues = {}
    for channel, names in SELECTION_RULE_CHANNELS.items():
        matrices = [flavour_meson(name).outgoing_matrix for name in names]
        for pair in MESON_PAIRS:
            residue = sp.expand(sum(flavour_word(flow, matrices) * flow_residues[(flow, pair)] for flow in ALL_FLOWS))
            residue_mirrored = sp.expand(sum(flavour_word(flow, matrices) * flow_residues_reflected[(flow, pair)] for flow in ALL_FLOWS))
            joining = [FLOW_NAMES[flow] for flow in ALL_FLOWS if joined_by_quark_line(flow, pair) and flavour_word(flow, matrices) != 0]
            channel_residues[(channel, pair)] = {
                "residue": residue,
                "residue_charge_even": sp.expand(residue + residue_mirrored),
                "residue_charge_even_isospin_limit": isospin_limit_generators(residue + residue_mirrored),
                "joining_flows_with_nonzero_word": joining,
            }
            printer(
                f"  {channel}, pair ({names[pair[0]]}, {names[pair[1]]}): flows joining the pair with nonzero word {joining}; "
                f"residue zero: {residue == 0}; charge-even residue zero in the isospin limit: "
                f"{channel_residues[(channel, pair)]['residue_charge_even_isospin_limit'] == 0}"
            )
    results["channel_residues"] = channel_residues
    return results


if __name__ == "__main__":
    derive()
