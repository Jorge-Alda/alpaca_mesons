"""Flavour projection of the perturbative-QCD ALP -> mesons amplitude without isospin symmetry.

Run:   .venv/bin/python scripts/derive_alp_pqcd_flavour_projection.py
Tests: .venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_flavour_projection.py

Question
--------
At large m_a the collinear amplitude of an exclusive decay a -> M_1 ... M_n is a
sum over quark-flavour flows.  How does its flavour dependence on the invariant
couplings c_GA, c_q^AP, c_q^VS of Alda:2026nrd look when m_u != m_d, so that the
neutral pseudoscalars pi0, eta, eta' are admixtures of the flavour states, and
when every meson has its own distribution amplitude (DA) for each flavour
component?  Which zeros are exact (charge, strangeness, C; parity is
kinematic) and which hold only in the isospin limit (isospin, G-parity)?  What
is the amplitude of a -> 3 pi through c_GA, exactly in the neutral-meson
admixtures?

Conventions and units
---------------------
* Quark flavour order (u, d, s).  m_q = diag(m_u, m_d, m_s), symbols (MSbar,
  mu = 2 GeV when numbers are inserted; numbers enter only as function
  arguments).
* Generators as in Alda:2026nrd: Phi = sum_P lambda_P P, tr(lambda_i lambda_j)
  = 2 delta_ij, neutral basis lambda_3 = diag(1,-1,0), lambda_8 =
  diag(1,1,-2)/sqrt3, lambda_0 = sqrt(2/3) 1 (memory/nlo/neutral-meson-matrices.md).
  The physical neutral generators lambda_{pi0}, lambda_eta, lambda_eta' are
  the diagonal matrices of memory/extracts/Alda:2026nrd/neutral-meson-generators.md.
* LO neutral mass-squared matrix (memory/alp/shared/finite-alp-meson-mixing.md
  without the ALP): M^2_ij = tr({lambda_i, lambda_j} chi_0)/4
  + m_0^2 tr(lambda_i) tr(lambda_j)/(2 N_f), chi_0 = 2 B_0 m_q, i.e.
  M^2_ij = tr(lambda_i M(lambda_j))/2 with the operator
      M(X) = B_0 {m_q, X} + (m_0^2/N_f) tr(X) 1
  (Alda's pole operator M_a at m_a = 0).  The physical generators are its
  eigenvectors, M(lambda_P) = m_P^2 lambda_P, tr(lambda_P^2) = 2, sign fixed as
  in Alda:2026nrd (positive u u entry for pi0 and eta, positive s s entry for eta').
* An outgoing meson carries omega = lambda^dagger
  (memory/alp/shared/chi-minus-meson-source-convention.md): row index =
  antiquark flavour, column index = quark flavour.
* Charge conjugation: pseudoscalar matrix P -> P^T, vector matrix V -> -V^T.
* DA of flavour component (antiquark b, quark a) of meson H:
      phi_H^{(ba)}(x) = 6 x (1-x) sum_n a_n^{(ba)} C_n^{3/2}(2x-1),  a_0 = 1,
  x = momentum fraction of the quark.  The moment matrix of order n is the
  meson matrix with each entry multiplied by the moment of that component,
      (omega_H^{(n)})_{ba} = (omega_H)_{ba} a_n^{(ba)}.
  Moments are truncated at n = 2 (enough to show the effect of odd and even
  moments; the statements on zeros hold order by order in n).
* Hard coefficients: t_sigma^{(n_1...n_k)} = int [dx] T_sigma prod_i
  6 x_i (1-x_i) C_{n_i}^{3/2}(2 x_i - 1), free symbols (T_H is not used here).

Physics input
-------------
* For m_u != m_d the physical pi0, eta, eta' are admixtures of the flavour
  states, so the leading-twist DA of each contains the flavour components
  with the weights given by the diagonal entries of lambda_P.  In the
  amplitudes these entries are kept as symbols (lambda_P)_qq; their values
  follow from the eigenvalue equation above.  The decay constants of the
  flavour components are attached outside this script (in the convolution).

Approximations (stated, not derived here)
-----------------------------------------
* Collinear factorization at lowest order in alpha_s, one ALP vertex, leading
  twist, valence DAs; gluonic Fock states of eta, eta' not included.
* lambda_P from the leading-order chiral mass matrix (quark masses and the
  topological term m_0^2 only).
* QCD conserves C; G Gtilde, qbar i gamma5 q and qbar q are C-even (the Dirac
  part is derived in Step 1).  The hard amplitude obeys
  T_{sigma^{-1}}(x) = eta T_sigma(1-x) (pqcd-alp-three-pseudoscalar-hard-
  scattering.md), eta = C of the operator times prod_i C sign of meson i.
* Not included: rho-omega mixing, isospin breaking in decay constants.
"""
from __future__ import annotations

import functools
import itertools
from dataclasses import dataclass

import numpy as np
import sympy as sp
from sympy.physics.matrices import mgamma

# ---------------------------------------------------------------------------
# Symbols
# ---------------------------------------------------------------------------
FLAVOURS = ("u", "d", "s")
up_mass, down_mass, strange_mass = sp.symbols("m_u m_d m_s", positive=True)
QUARK_MASSES = sp.diag(up_mass, down_mass, strange_mass)
ELECTRIC_CHARGE = sp.diag(sp.Rational(2, 3), -sp.Rational(1, 3), -sp.Rational(1, 3))
STRANGENESS = sp.diag(0, 0, -1)
vector_mixing_angle = sp.Symbol("theta_V", real=True)
average_light_mass = (up_mass + down_mass) / 2
B0, singlet_mass, alp_mass = sp.symbols("B_0 m_0 m_a", positive=True)
number_of_flavours = sp.Integer(3)
GLUON_COUPLING = sp.Symbol("c_GA", real=True)
MAXIMUM_GEGENBAUER_ORDER = 2


def show(label, expression=None, verbose=True):
    if not verbose:
        return
    if expression is None:
        print(label)
    else:
        text = sp.latex(expression) if isinstance(expression, sp.Basic) else str(expression)
        print(f"{label}:\n  {text}")


def matrix_unit(row: str, column: str) -> sp.Matrix:
    unit = sp.zeros(3, 3)
    unit[FLAVOURS.index(row), FLAVOURS.index(column)] = 1
    return unit


def anticommutator(left, right):
    return left * right + right * left


def commutator(left, right):
    return left * right - right * left


# ---------------------------------------------------------------------------
# Step 1: C-parity of quark bilinears and the x <-> 1-x symmetry of DAs
# ---------------------------------------------------------------------------
GAMMA = [mgamma(index) for index in range(4)]  # Dirac representation, metric (+,-,-,-)
GAMMA_FIVE = mgamma(5)
CHARGE_CONJUGATION_MATRIX = sp.I * GAMMA[2] * GAMMA[0]


def bilinear_charge_conjugation_sign(dirac_matrix: sp.Matrix) -> int:
    """Sign eta_Gamma in  qbar_a(z) Gamma q_b(-z) -> eta_Gamma qbar_b(-z) Gamma q_a(z)  under C.

    Field transformation: q -> C qbar^T and qbar = q^dagger gamma^0 -> q^T R with
    R = gamma^{0*} C^dagger gamma^0 (computed).  Then
    qbar_a Gamma q_b -> q_a^T R Gamma C qbar_b^T = - qbar_b (R Gamma C)^T q_a,
    where the explicit minus sign is the reordering of the two anticommuting
    fields (the c-number from the anticommutator does not contribute to the
    matrix elements between a meson and the vacuum).
    """
    conjugated_row = GAMMA[0].conjugate() * CHARGE_CONJUGATION_MATRIX.H * GAMMA[0]
    transformed = -(conjugated_row * dirac_matrix * CHARGE_CONJUGATION_MATRIX).T
    for sign in (+1, -1):
        if (transformed - sign * dirac_matrix).applyfunc(sp.simplify) == sp.zeros(4, 4):
            return sign
    raise ValueError("not a C eigen-structure")


def dirac_structures():
    sigma_01 = sp.I / 2 * commutator(GAMMA[0], GAMMA[1])
    return {
        "1 (scalar)": sp.eye(4),
        "i gamma5 (pseudoscalar)": sp.I * GAMMA_FIVE,
        "gamma^mu (vector), mu=0..3": [GAMMA[mu] for mu in range(4)],
        "gamma^mu gamma5 (axial vector), mu=0..3": [GAMMA[mu] * GAMMA_FIVE for mu in range(4)],
        "sigma^{01} (tensor)": sigma_01,
    }


def charge_conjugation_table():
    table = {}
    for label, structure in dirac_structures().items():
        if isinstance(structure, list):
            signs = {bilinear_charge_conjugation_sign(item) for item in structure}
            assert len(signs) == 1
            table[label] = signs.pop()
        else:
            table[label] = bilinear_charge_conjugation_sign(structure)
    return table


momentum_fraction = sp.Symbol("x", real=True)
light_cone_distance = sp.Symbol("pz", real=True)  # p.z


def distribution_amplitude(moments: dict, order: int = 4) -> sp.Expr:
    xi = 2 * momentum_fraction - 1
    total = sum(
        (moments.get(n, 0) * sp.gegenbauer(n, sp.Rational(3, 2), xi) for n in range(order + 1)), sp.Integer(0)
    )
    return 6 * momentum_fraction * (1 - momentum_fraction) * total


def derive_da_symmetry(verbose=True):
    """From the C sign of the leading-twist operators, derive which Gegenbauer moments can be nonzero."""
    results = {}
    show("Step 1: C-parity of the quark bilinears (Dirac representation, C = i gamma^2 gamma^0)", verbose=verbose)
    table = charge_conjugation_table()
    results["bilinear_signs"] = table
    for label, sign in table.items():
        show(f"  eta_Gamma for {label}", sp.Integer(sign), verbose)
    # z -> -z in the Fourier factor equals x -> 1-x
    phase = sp.exp(sp.I * (2 * momentum_fraction - 1) * light_cone_distance)
    mirrored = phase.subs(momentum_fraction, 1 - momentum_fraction)
    results["z_reflection_is_x_reflection"] = sp.simplify(mirrored - phase.subs(light_cone_distance, -light_cone_distance)) == 0
    show("  exp(i(2x-1)p.z) with x -> 1-x equals the same with z -> -z", results["z_reflection_is_x_reflection"], verbose)
    # <H|qbar_q(z) Gamma q_q(-z)|0> = eta_H eta_Gamma <H|qbar_q(-z) Gamma q_q(z)|0>  =>  phi(x) = eta_H eta_Gamma phi(1-x)
    moments = {n: sp.Symbol(f"a_{n}") for n in range(1, 5)}
    moments[0] = 1
    phi = distribution_amplitude(moments)
    phi_mirrored = phi.subs(momentum_fraction, 1 - momentum_fraction)
    neutral = {}
    for meson_label, meson_sign, gamma_label in (
        ("pi0, eta, eta' (C=+1), Gamma = gamma^mu gamma5", +1, "gamma^mu gamma5 (axial vector), mu=0..3"),
        ("rho0, omega, phi longitudinal (C=-1), Gamma = gamma^mu", -1, "gamma^mu (vector), mu=0..3"),
        ("rho0, omega, phi transverse (C=-1), Gamma = sigma^{mu nu}", -1, "sigma^{01} (tensor)"),
    ):
        overall = meson_sign * table[gamma_label]
        equations = sp.Poly(sp.expand(phi - overall * phi_mirrored), momentum_fraction).coeffs()
        solution = sp.solve(equations, [moments[n] for n in range(1, 5)], dict=True)[0]
        neutral[meson_label] = (overall, solution)
        show(f"  flavour-diagonal component of {meson_label}: phi(x) = {overall:+d} phi(1-x) gives", solution, verbose)
    results["neutral"] = neutral
    # antiparticle: phi_{Hbar}(x) = phi_H(1-x)
    conjugate_moments = {n: sp.Symbol(f"abar_{n}") for n in range(1, 5)}
    conjugate_moments[0] = 1
    equations = sp.Poly(sp.expand(distribution_amplitude(conjugate_moments) - phi_mirrored), momentum_fraction).coeffs()
    antiparticle = sp.solve(equations, [conjugate_moments[n] for n in range(1, 5)], dict=True)[0]
    results["antiparticle"] = antiparticle
    show("  antiparticle (C maps H to Hbar, flavour indices exchanged): phi_Hbar(x) = phi_H(1-x) gives", antiparticle, verbose)
    return results


# ---------------------------------------------------------------------------
# Step 2: physical neutral generators from the LO mass matrix
# ---------------------------------------------------------------------------
LAMBDA_3 = sp.diag(1, -1, 0)
LAMBDA_8 = sp.diag(1, 1, -2) / sp.sqrt(3)
LAMBDA_0 = sp.sqrt(sp.Rational(2, 3)) * sp.eye(3)
NEUTRAL_BASIS = (LAMBDA_3, LAMBDA_8, LAMBDA_0)
NEUTRAL_PION = LAMBDA_3  # pi0 in the isospin limit
PHYSICAL_NEUTRAL_NAMES = ("pi0", "eta", "eta'")
GENERATOR_LATEX = {"pi0": r"\pi^0", "eta": r"\eta", "eta'": r"\eta'"}


def generator_entry(name: str, flavour: str) -> sp.Symbol:
    """Diagonal entry (lambda_P)_{qq} of a physical neutral generator of Alda:2026nrd."""
    return sp.Symbol(f"(\\lambda_{{{GENERATOR_LATEX[name]}}})_{{{flavour}{flavour}}}", real=True)


def physical_generator_symbols(name: str) -> sp.Matrix:
    return sp.diag(*(generator_entry(name, flavour) for flavour in FLAVOURS))


def isospin_limit_generator_map() -> dict:
    """Entries of lambda_P at m_u = m_d: pi0 -> lambda_3; eta, eta' have equal u u and d d entries (checked in Step 2)."""
    mapping = {generator_entry("pi0", flavour): value for flavour, value in zip(FLAVOURS, (1, -1, 0))}
    for name in ("eta", "eta'"):
        mapping[generator_entry(name, "d")] = generator_entry(name, "u")
    return mapping


def mass_operator(matrix, masses=QUARK_MASSES):
    """M(X) = B_0 {m_q, X} + (m_0^2/N_f) tr(X) 1, the LO neutral mass operator of Alda:2026nrd (m_a = 0)."""
    return B0 * (masses * matrix + matrix * masses) + singlet_mass**2 / number_of_flavours * matrix.trace() * sp.eye(3)


def leading_order_neutral_mass_matrix(masses=QUARK_MASSES) -> sp.Matrix:
    """M^2_ij = tr(lambda_i M(lambda_j))/2 in the basis (lambda_3, lambda_8, lambda_0)."""
    return sp.Matrix(3, 3, lambda i, j: sp.expand((NEUTRAL_BASIS[i] * mass_operator(NEUTRAL_BASIS[j], masses)).trace() / 2))


def mass_matrix_on_diagonal_entries(masses=QUARK_MASSES) -> sp.Matrix:
    """M acting on the diagonal entries (x_u, x_d, x_s) of a diagonal generator: diag(2 B_0 m_q) + (m_0^2/N_f) J."""
    return sp.diag(*(2 * B0 * masses[k, k] for k in range(3))) + singlet_mass**2 / number_of_flavours * sp.ones(3, 3)


def exact_physical_generator(eigenvalue) -> sp.Matrix:
    """Exact eigenvector for an eigenvalue m_P^2 that is not one of the 2 B_0 m_q:

    (lambda_P)_qq = sqrt2 w_q / sqrt(sum_q' w_q'^2),  w_q = 1/(m_P^2 - 2 B_0 m_q),
    with m_P^2 a root of 1 - (m_0^2/N_f) sum_q w_q = 0 (secular_function).
    """
    weights = [1 / (eigenvalue - 2 * B0 * QUARK_MASSES[k, k]) for k in range(3)]
    norm = sp.sqrt(sum(weight**2 for weight in weights))
    return sp.diag(*(sp.sqrt(2) * weight / norm for weight in weights))


def secular_function(eigenvalue):
    return 1 - singlet_mass**2 / number_of_flavours * sum(1 / (eigenvalue - 2 * B0 * QUARK_MASSES[k, k]) for k in range(3))


def numerical_physical_generators(up_mass_term, down_mass_term, strange_mass_term, singlet_mass_squared):
    """Numerical lambda_P and m_P from the inputs B_0 m_u, B_0 m_d, B_0 m_s and m_0^2 (same units, e.g. MeV^2).

    No default values: the inputs must be supplied with their source (e.g. the fit of Alda:2026nrd,
    memory/extracts/Alda:2026nrd/neutral-meson-generators.md, or quark masses from
    memory/alp/pqcd/pqcd-isospin-breaking-inputs.md with a value of B_0).
    Returns {name: (mass, array of the diagonal entries of lambda_P)} ordered pi0, eta, eta'.
    """
    matrix = np.diag(2 * np.array([up_mass_term, down_mass_term, strange_mass_term], dtype=float))
    matrix += singlet_mass_squared / 3.0 * np.ones((3, 3))
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    result = {}
    for index, name in enumerate(PHYSICAL_NEUTRAL_NAMES):
        vector = np.sqrt(2.0) * eigenvectors[:, index]
        reference = 2 if name == "eta'" else 0  # sign convention of Alda:2026nrd
        vector = vector * np.sign(vector[reference])
        result[name] = (float(np.sqrt(eigenvalues[index])), vector)
    return result


up_down_difference, light_mass = sp.symbols("delta m_ell", positive=True)  # m_u = m_ell - delta/2, m_d = m_ell + delta/2
SPLIT_MASSES = {up_mass: light_mass - up_down_difference / 2, down_mass: light_mass + up_down_difference / 2}


def first_order_generator(unperturbed_entries, unperturbed_eigenvalue, masses=QUARK_MASSES):
    """First order in delta = m_d - m_u of an eigenvector of M (non-degenerate perturbation theory).

    x = x_0 + delta x_1 with x_1 . x_0 = 0 (keeps tr lambda^2 = 2), from (A_0 - m_0^2) x_1 = -(A_1 - m_1^2) x_0,
    A = mass_matrix_on_diagonal_entries.  Returns (diag(x_1), m_1^2).
    """
    matrix = mass_matrix_on_diagonal_entries(masses).subs(SPLIT_MASSES)
    unperturbed_matrix = matrix.subs(up_down_difference, 0)
    perturbation = matrix.diff(up_down_difference)
    shift = sp.Matrix(sp.symbols("x_1u x_1d x_1s"))
    eigenvalue_shift = sp.Symbol("m_1_squared")
    start = sp.Matrix(unperturbed_entries)
    equations = list((unperturbed_matrix - unperturbed_eigenvalue * sp.eye(3)) * shift + (perturbation - eigenvalue_shift * sp.eye(3)) * start)
    equations.append((start.T * shift)[0, 0])
    solution = sp.solve(equations, list(shift) + [eigenvalue_shift], dict=True)[0]
    return sp.diag(*(sp.factor(solution[s]) for s in shift)), sp.factor(solution[eigenvalue_shift])


def first_order_neutral_pion():
    """lambda_{pi0} = lambda_3 + delta * (returned matrix) + O(delta^2)."""
    return first_order_generator([1, -1, 0], 2 * B0 * light_mass)


# Gan:2020aco, linear in its epsilon; lambda = 2 T (memory/extracts/Gan:2020aco/pi0-eta-etaprime-mixing-leading-order.md)
GAN_EPSILON = sp.sqrt(3) * (down_mass - up_mass) / (4 * (strange_mass - average_light_mass))
GAN_EPSILON_SYMBOL = sp.Symbol("epsilon")
_e = GAN_EPSILON_SYMBOL
GAN_GENERATORS = {
    "pi0": 2 * sp.diag((1 + sp.sqrt(3) * _e) / 2, -(1 - sp.sqrt(3) * _e) / 2, -_e / sp.sqrt(3)),
    "eta": 2 * sp.diag(1 / sp.sqrt(6) - 2 * sp.sqrt(2) * _e / 3, 1 / sp.sqrt(6) + 2 * sp.sqrt(2) * _e / 3, -1 / sp.sqrt(6)),
    "eta'": 2 * sp.diag((sp.sqrt(3) - _e) / 6, (sp.sqrt(3) + _e) / 6, 1 / sp.sqrt(3)),
}


def gan_comparison():
    """Compare the printed generators of Gan:2020aco with the first-order eigenvectors of M.

    Returns the first-order lambda_{pi0} - lambda_3 per delta, the value of m_0^2 for which it equals
    Gan's, and the check that at that m_0^2 all three printed generators are first-order eigenvectors.
    """
    pion_shift, _ = first_order_neutral_pion()
    epsilon_per_delta = sp.simplify(GAN_EPSILON.subs(SPLIT_MASSES) / up_down_difference)
    gan_pion_shift = (GAN_GENERATORS["pi0"].diff(_e)) * epsilon_per_delta
    singlet_squared = sp.Symbol("m0sq", positive=True)
    equation = sp.simplify((pion_shift - gan_pion_shift)[0, 0].subs(singlet_mass, sp.sqrt(singlet_squared)))
    special = sp.solve(sp.numer(sp.together(equation)), singlet_squared)
    special_value = sp.factor(special[0]) if special else None
    checks = {}
    if special_value is not None:
        at_special = {singlet_mass: sp.sqrt(special_value)}
        for name in PHYSICAL_NEUTRAL_NAMES:
            start = GAN_GENERATORS[name].subs(_e, 0)
            entries = [start[k, k] for k in range(3)]
            matrix = mass_matrix_on_diagonal_entries().subs(SPLIT_MASSES).subs(up_down_difference, 0).subs(at_special)
            eigen_check = (matrix * sp.Matrix(entries) - (sp.Matrix(entries).T * matrix * sp.Matrix(entries))[0, 0] / 2 * sp.Matrix(entries))
            eigenvalue = sp.simplify((sp.Matrix(entries).T * matrix * sp.Matrix(entries))[0, 0] / 2)
            shift, _ = first_order_generator(entries, eigenvalue, masses=QUARK_MASSES)
            shift = shift.subs(at_special)
            gan_shift = GAN_GENERATORS[name].diff(_e) * epsilon_per_delta
            checks[name] = {
                "isospin_limit_eigenvector": eigen_check.applyfunc(sp.simplify) == sp.zeros(3, 1),
                "first_order_agrees": (shift - gan_shift).applyfunc(sp.simplify) == sp.zeros(3, 3),
            }
    return {"pion_shift_per_delta": pion_shift, "gan_pion_shift_per_delta": gan_pion_shift.applyfunc(sp.simplify),
            "singlet_mass_squared_for_agreement": special_value, "checks_at_that_value": checks}


VECTOR_NAMES = {"rho+", "rho-", "rho0", "K*+", "K*-", "K*0", "K*0bar", "omega", "phi"}
NEUTRAL_NAMES = {"pi0", "eta", "eta'", "rho0", "omega", "phi"}
# antiparticle -> (particle whose moments are used, sign (-1)^n applied)
ANTIPARTICLE_OF = {"pi-": "pi+", "K-": "K+", "K0bar": "K0", "rho-": "rho+", "K*-": "K*+", "K*0bar": "K*0"}
LATEX_NAME = {
    "pi+": r"\pi^+", "pi0": r"\pi^0", "K+": "K^+", "K0": "K^0", "eta": r"\eta", "eta'": r"\eta'",
    "rho+": r"\rho^+", "rho0": r"\rho^0", "K*+": "K^{*+}", "K*0": "K^{*0}", "omega": r"\omega", "phi": r"\phi",
}


@functools.lru_cache(maxsize=None)
def generators(include_mixing: bool):
    if include_mixing:
        neutral = {name: physical_generator_symbols(name) for name in PHYSICAL_NEUTRAL_NAMES}
    else:
        neutral = {name: physical_generator_symbols(name).xreplace(isospin_limit_generator_map()) for name in PHYSICAL_NEUTRAL_NAMES}
    return {
        "pi+": sp.sqrt(2) * matrix_unit("u", "d"),
        "pi-": sp.sqrt(2) * matrix_unit("d", "u"),
        "pi0": neutral["pi0"],
        "K+": sp.sqrt(2) * matrix_unit("u", "s"),
        "K-": sp.sqrt(2) * matrix_unit("s", "u"),
        "K0": sp.sqrt(2) * matrix_unit("d", "s"),
        "K0bar": sp.sqrt(2) * matrix_unit("s", "d"),
        "eta": neutral["eta"],
        "eta'": neutral["eta'"],
        "rho+": sp.sqrt(2) * matrix_unit("u", "d"),
        "rho-": sp.sqrt(2) * matrix_unit("d", "u"),
        "rho0": LAMBDA_3,
        "K*+": sp.sqrt(2) * matrix_unit("u", "s"),
        "K*-": sp.sqrt(2) * matrix_unit("s", "u"),
        "K*0": sp.sqrt(2) * matrix_unit("d", "s"),
        "K*0bar": sp.sqrt(2) * matrix_unit("s", "d"),
        "omega": sp.cos(vector_mixing_angle) * sp.diag(1, 1, 0) - sp.sin(vector_mixing_angle) * sp.sqrt(2) * sp.diag(0, 0, 1),
        "phi": sp.sin(vector_mixing_angle) * sp.diag(1, 1, 0) + sp.cos(vector_mixing_angle) * sp.sqrt(2) * sp.diag(0, 0, 1),
    }


@dataclass(frozen=True)
class Meson:
    name: str
    outgoing_matrix: sp.Matrix  # lambda^dagger: row = antiquark, column = quark
    charge_conjugation_sign: int  # +1 pseudoscalar (P -> P^T), -1 vector (V -> -V^T)


@functools.lru_cache(maxsize=None)
def meson(name: str, include_mixing: bool = True) -> Meson:
    """Outgoing meson.

    include_mixing=True: pi0, eta, eta' are the physical generators lambda_P with symbolic entries (lambda_P)_qq.
    include_mixing=False: their isospin-limit form (pi0 = lambda_3; equal u u and d d entries of eta, eta').
    """
    generator = generators(include_mixing)[name]
    return Meson(name, sp.ImmutableMatrix(generator.H), -1 if name in VECTOR_NAMES else +1)


# ---------------------------------------------------------------------------
# Step 3: flavour-dependent DAs (moment matrices)
# ---------------------------------------------------------------------------
def moment_symbol(particle: str, order: int, flavour: str | None = None) -> sp.Symbol:
    label = LATEX_NAME[particle] + ("," + flavour if flavour else "")
    return sp.Symbol(f"a_{order}^{{{label}}}", real=True)


@functools.lru_cache(maxsize=None)
def moment_matrix(name: str, order: int, include_mixing: bool = True, impose_charge_conjugation: bool = True) -> sp.ImmutableMatrix:
    """omega_H^{(n)}: each entry of omega_H times the Gegenbauer moment of that flavour component.

    impose_charge_conjugation=True applies the exact consequences of C (Step 1):
    odd moments of the flavour-diagonal components of neutral C eigenstates
    vanish, and a_n(Hbar) = (-1)^n a_n(H).
    """
    matrix = sp.Matrix(meson(name, include_mixing).outgoing_matrix)
    if order == 0:
        return sp.ImmutableMatrix(matrix)
    result = sp.zeros(3, 3)
    for row in range(3):
        for column in range(3):
            if matrix[row, column] == 0:
                continue
            if name in NEUTRAL_NAMES:
                if impose_charge_conjugation and order % 2 == 1:
                    value = 0
                else:
                    value = moment_symbol(name, order, FLAVOURS[row])
            elif name in ANTIPARTICLE_OF:
                if impose_charge_conjugation:
                    value = (-1) ** order * moment_symbol(ANTIPARTICLE_OF[name], order)
                else:  # independent moments for the antiparticle (used only to show what C removes)
                    value = sp.Symbol(f"a_{order}^{{{name}}}", real=True)
            else:
                value = moment_symbol(name, order)
            result[row, column] = matrix[row, column] * value
    return sp.ImmutableMatrix(result)


def isospin_limit_moment_map(order_maximum: int = MAXIMUM_GEGENBAUER_ORDER) -> dict:
    """Moments in the isospin limit (sources: a_1^pi = 0, G-parity; isospin multiplets share their DA).

    d components -> u components; pi+ -> pi0,u (odd: 0); K0 -> K+; rho+ -> rho0,u; K*0 -> K*+;
    the s component of pi0 -> pi0,u.
    """
    mapping = {}
    for order in range(1, order_maximum + 1):
        for name in ("pi0", "eta", "eta'", "rho0", "omega", "phi"):
            mapping[moment_symbol(name, order, "d")] = moment_symbol(name, order, "u")
        mapping[moment_symbol("pi0", order, "s")] = moment_symbol("pi0", order, "u")
        mapping[moment_symbol("pi+", order)] = 0 if order % 2 else moment_symbol("pi0", order, "u")
        mapping[moment_symbol("rho+", order)] = 0 if order % 2 else moment_symbol("rho0", order, "u")
        mapping[moment_symbol("K0", order)] = moment_symbol("K+", order)
        mapping[moment_symbol("K*0", order)] = moment_symbol("K*+", order)
    return mapping


def isospin_limit_generators(expression):
    """Replace the entries of lambda_P by their isospin-limit form (quark masses and DAs untouched)."""
    return sp.expand(sp.sympify(expression).xreplace(isospin_limit_generator_map()))


def isospin_limit(expression):
    """m_d -> m_u: isospin-limit lambda_P, m_d = m_u in the sources, and isospin-symmetric DAs."""
    expression = isospin_limit_generators(expression).subs(down_mass, up_mass)
    return sp.expand(expression.xreplace(isospin_limit_moment_map()))


def central_value_inputs(expression):
    """lambda_P kept, isospin-symmetric DA shapes, odd pi+ moments set to 0.

    The odd moments of pi+-, rho+- and the K+ - K0 differences have no source for m_u != m_d
    (pqcd-isospin-breaking-inputs.md); they are set to their isospin-limit value here
    and are conjecture parameters for the uncertainty budget.
    """
    return sp.expand(sp.sympify(expression).xreplace(isospin_limit_moment_map()))


def first_order_neutral_pion_values():
    """Entries of lambda_{pi0} at first order in delta = m_d - m_u, derived from the mass matrix (Step 2)."""
    shift, _ = first_order_neutral_pion()
    return {generator_entry("pi0", flavour): LAMBDA_3[k, k] + up_down_difference * shift[k, k] for k, flavour in enumerate(FLAVOURS)}


def first_order_in_mass_difference(expression):
    """Limit check: insert the first-order lambda_{pi0} and keep the terms up to first order in delta."""
    value = sp.expand(sp.sympify(expression).xreplace(first_order_neutral_pion_values()))
    return sp.expand(value.subs(up_down_difference, 0) + up_down_difference * value.diff(up_down_difference).subs(up_down_difference, 0))


# ---------------------------------------------------------------------------
# ALP source matrices
# ---------------------------------------------------------------------------
def neutral_hermitian_coupling(label: str) -> sp.Matrix:
    """Generic Hermitian 3x3 coupling commuting with the electric charge (u-d, u-s entries zero)."""
    diagonal = [sp.Symbol(f"c^{label}_{f}", real=True) for f in FLAVOURS]
    down_strange = sp.Symbol(f"c^{label}_ds")
    matrix = sp.diag(*diagonal)
    matrix[1, 2] = down_strange
    matrix[2, 1] = sp.conjugate(down_strange)
    return matrix


AXIAL_MINUS_PSEUDOSCALAR = neutral_hermitian_coupling("AP")
VECTOR_MINUS_SCALAR = neutral_hermitian_coupling("VS")
SOURCE_MATRICES = {
    "c_GA": None,  # gluon vertex: no quark-flavour matrix
    "c_q^AP": anticommutator(QUARK_MASSES, AXIAL_MINUS_PSEUDOSCALAR),
    "c_q^VS": commutator(QUARK_MASSES, VECTOR_MINUS_SCALAR),
}
SOURCE_PARITY = {"c_GA": -1, "c_q^AP": -1, "c_q^VS": +1}
SOURCE_CHARGE_CONJUGATION = {"c_GA": +1, "c_q^AP": +1, "c_q^VS": +1}  # checked in Step 1 for qbar q, qbar i gamma5 q


# ---------------------------------------------------------------------------
# Flavour flows and trace words
# ---------------------------------------------------------------------------
def cycles_of(permutation):
    seen, cycles = set(), []
    for start in range(len(permutation)):
        if start in seen:
            continue
        cycle, current = [], start
        while current not in seen:
            seen.add(current)
            cycle.append(current)
            current = permutation[current]
        cycles.append(cycle)
    return cycles


def inverse_permutation(permutation):
    inverse = [0] * len(permutation)
    for index, image in enumerate(permutation):
        inverse[image] = index
    return tuple(inverse)


def flavour_flows(number_of_mesons: int, quark_vertex: bool):
    """Object 0 = ALP quark vertex (never a fixed point), 1..n = mesons; a flow = 'next object on the quark line'."""
    objects = list(range(number_of_mesons + 1)) if quark_vertex else list(range(1, number_of_mesons + 1))
    flows = []
    for images in itertools.permutations(objects):
        mapping = dict(zip(objects, images))
        if quark_vertex and mapping[0] == 0:
            continue
        flows.append(tuple(mapping.get(index, index) for index in range(number_of_mesons + 1)))
    return flows


def word_value(flow, source, matrices):
    objects = {0: source}
    objects.update({index + 1: matrix for index, matrix in enumerate(matrices)})
    value = sp.Integer(1)
    for cycle in cycles_of(flow):
        if cycle == [0] and source is None:
            continue
        product = sp.eye(3)
        for index in cycle:
            product = product * objects[index]
        value *= product.trace()
    return sp.expand(value)


def flow_label(flow, names, quark_vertex):
    labels = {0: "X"}
    labels.update({index + 1: name for index, name in enumerate(names)})
    pieces = []
    for cycle in cycles_of(flow):
        if cycle == [0] and not quark_vertex:
            continue
        if 0 in cycle:
            position = cycle.index(0)
            cycle = cycle[position:] + cycle[:position]
        pieces.append("tr(" + " ".join(labels[i] for i in cycle) + ")")
    return " ".join(pieces)


def flow_name(flow, quark_vertex):
    """Name of a flow as in pqcd-alp-three-pseudoscalar-hard-scattering.md: (sigma(1),...,sigma(k)).

    For a quark vertex the ALP vertex is object 0 and the name is (sigma(0),sigma(1),...,sigma(k)).
    The name does not depend on the mesons, so hard coefficients are shared between channels.
    """
    images = flow if quark_vertex else flow[1:]
    return "(" + ",".join(str(image) for image in images) + ")"


def word_labels(names, quark_vertex):
    """Flow name -> trace word with the meson names (for display only; not unique for identical mesons)."""
    return {flow_name(flow, quark_vertex): flow_label(flow, names, quark_vertex) for flow in flavour_flows(len(names), quark_vertex)}


def charge_conjugate_pairs(flows):
    pairs, used = [], set()
    for flow in flows:
        if flow in used:
            continue
        reverse = inverse_permutation(flow)
        used.update({flow, reverse})
        pairs.append((flow, reverse))
    return pairs


def resolve_source(coupling, source):
    return SOURCE_MATRICES[coupling] if isinstance(source, str) else source


def hard_coefficient(label, orders):
    return sp.Symbol(f"t_{{{label}}}^{{({''.join(map(str, orders))})}}")


def flavour_projection(coupling, names, source="default", include_mixing=True, impose_charge_conjugation=True,
                       maximum_order=MAXIMUM_GEGENBAUER_ORDER):
    """C-even flavour combinations of the pQCD amplitude, one per (flow pair, moment multi-index).

    M = sum_{sigma, n} t_sigma^{(n)} W_sigma[X; omega_1^{(n_1)}, ..., omega_k^{(n_k)}] with
    t_{sigma^{-1}}^{(n)} = eta (-1)^{|n|} t_sigma^{(n)}.  Each pair {sigma, sigma^{-1}} therefore
    contributes t_sigma^{(n)} (W_sigma + eta (-1)^{|n|} W_{sigma^{-1}}); a flow equal to its reverse
    contributes t_sigma^{(n)} W_sigma if eta (-1)^{|n|} = +1 and nothing otherwise.
    Returns {(flow name of the representative of the pair, n): combination}.
    """
    source = resolve_source(coupling, source)
    quark_vertex = source is not None
    moment_matrices = [
        [moment_matrix(name, order, include_mixing, impose_charge_conjugation) for order in range(maximum_order + 1)]
        for name in names
    ]
    eta = SOURCE_CHARGE_CONJUGATION[coupling]
    for name in names:
        eta *= -1 if name in VECTOR_NAMES else +1
    combinations = {}
    for flow, reverse in charge_conjugate_pairs(flavour_flows(len(names), quark_vertex)):
        label = flow_name(flow, quark_vertex)
        for orders in itertools.product(range(maximum_order + 1), repeat=len(names)):
            matrices = [moment_matrices[i][orders[i]] for i in range(len(names))]
            sign = eta * (-1) ** sum(orders)
            if flow == reverse:
                value = word_value(flow, source, matrices) if sign == 1 else sp.Integer(0)
            else:
                value = word_value(flow, source, matrices) + sign * word_value(reverse, source, matrices)
            combinations[(label, orders)] = sp.expand(value)
    return combinations


def amplitude(coupling, names, source="default", **options):
    """Flavour part of the amplitude with free hard coefficients t_sigma^{(n)}, exact in the entries of lambda_P."""
    combinations = flavour_projection(coupling, names, source, **options)
    return sp.expand(sum((hard_coefficient(*key) * value for key, value in combinations.items()), sp.Integer(0)))


def is_zero(expression) -> bool:
    """Exact zero test: polynomial in the symbols and in cos, sin of theta_V, reduced modulo cos^2 + sin^2 = 1.

    The entries (lambda_P)_qq are treated as independent symbols, so a zero found here holds for any values
    of them (in particular for the eigenvectors of the mass matrix).
    """
    expression = sp.expand(sp.expand_trig(sp.sympify(expression)))
    if expression == 0:
        return True
    cosine, sine = sp.symbols("cos_theta_V sin_theta_V")
    polynomial = sp.expand(expression.xreplace({sp.cos(vector_mixing_angle): cosine, sp.sin(vector_mixing_angle): sine}))
    if cosine not in polynomial.free_symbols:
        return False
    remainder = sp.rem(sp.Poly(polynomial, cosine), sp.Poly(cosine**2 + sine**2 - 1, cosine)).as_expr()
    return sp.expand(remainder) == 0


def reduce_with_normalization(expression, name="pi0"):
    """Use tr(lambda_P^2) = 2, i.e. (lambda_P)_uu^2 = 2 - (lambda_P)_dd^2 - (lambda_P)_ss^2."""
    entries = [generator_entry(name, flavour) for flavour in FLAVOURS]
    polynomial = sp.Poly(sp.expand(expression), entries[0])
    return sp.expand(sp.rem(polynomial, sp.Poly(entries[0]**2 + entries[1]**2 + entries[2]**2 - 2, entries[0])).as_expr())


def moment_orders(hard_symbol):
    """Moment multi-index of a hard coefficient symbol t_{flow}^{(n_1...n_k)}."""
    return tuple(int(c) for c in hard_symbol.name.split("^{(")[1].rstrip(")}"))


def single_moment_part(expression, order):
    """Coefficients of the hard coefficients with one moment of the given order and all others zero."""
    return {k: v for k, v in coefficients_by_hard_coefficient(expression).items()
            if sorted(moment_orders(k)) == [0] * (len(moment_orders(k)) - 1) + [order]}


def lowest_moment_part(expression):
    """Coefficients of the hard coefficients with all moment orders zero, t^{(00...0)}."""
    return {k: v for k, v in coefficients_by_hard_coefficient(expression).items() if set(k.name.split("^{(")[1].rstrip(")}")) == {"0"}}


def coefficients_by_hard_coefficient(expression):
    expression = sp.expand(expression)
    hard = sorted((s for s in expression.free_symbols if s.name.startswith("t_")), key=lambda s: s.name)
    return {symbol: sp.factor(expression.coeff(symbol)) for symbol in hard if expression.coeff(symbol) != 0}


def parity_allows(coupling: str, names) -> bool:
    """Parity for a spin-zero operator -> n pseudoscalars (pqcd-alp-helicity-counting.md, steps 6-7)."""
    if any(name in VECTOR_NAMES for name in names):
        raise ValueError("parity rule implemented for pseudoscalar final states only")
    required = SOURCE_PARITY[coupling] * (-1) ** len(names)
    return required == +1 or len(names) >= 4


VECTOR_PSEUDOSCALAR_PARITY_ALLOWED = {"c_GA": True, "c_q^AP": True, "c_q^VS": False}


# ---------------------------------------------------------------------------
# Selection rules from quantum numbers
# ---------------------------------------------------------------------------
def additive_quantum_number(names, quark_values):
    total = 0
    for name in names:
        matrix = sp.Matrix(meson(name, include_mixing=False).outgoing_matrix)
        weight = matrix * quark_values - quark_values * matrix
        row, column = next((i, j) for i in range(3) for j in range(3) if matrix[i, j] != 0)
        total += sp.simplify(weight[row, column] / matrix[row, column])
    return sp.simplify(total)


CHARGE_CONJUGATION_TYPES = {"C": None, "G (isospin)": ("u", "d"), "G (V-spin)": ("u", "s"), "G (U-spin)": ("d", "s")}


def rotation_matrix(flavour_pair):
    rotation = sp.eye(3)
    if flavour_pair is None:
        return rotation
    first, second = (FLAVOURS.index(name) for name in flavour_pair)
    rotation[first, first] = rotation[second, second] = 0
    rotation[first, second] = 1
    rotation[second, first] = -1
    return rotation


def eigenvalue_under(matrix, sign, flavour_pair):
    rotation = rotation_matrix(flavour_pair)
    image = sign * rotation * matrix.T * rotation.H
    for candidate in (+1, -1):
        if all(sp.simplify(entry) == 0 for entry in (image - candidate * matrix)):
            return candidate
    return None


def strangeness_supplied(source):
    if source is None:
        return {0}
    values = set()
    for row in range(3):
        for column in range(3):
            if sp.simplify(source[row, column]) != 0:
                values.add(STRANGENESS[row, row] - STRANGENESS[column, column])
    return values


def restrict_to_strangeness(source, strangeness_change):
    restricted = sp.zeros(3, 3)
    for row in range(3):
        for column in range(3):
            if STRANGENESS[row, row] - STRANGENESS[column, column] == strangeness_change:
                restricted[row, column] = source[row, column]
    return restricted


def symmetry_reasons(coupling, names, source="default", include_mixing=True):
    """Reasons from quantum numbers alone.  C and G-type parities need all mesons and the source to be eigenstates."""
    source = resolve_source(coupling, source)
    reasons = []
    if additive_quantum_number(names, ELECTRIC_CHARGE) != 0:
        reasons.append("charge")
    final_strangeness = additive_quantum_number(names, STRANGENESS)
    if final_strangeness not in strangeness_supplied(source):
        reasons.append("strangeness")
    if source is not None:
        source = restrict_to_strangeness(source, final_strangeness)
        if all(sp.simplify(entry) == 0 for entry in source):
            return reasons
    for label, flavour_pair in CHARGE_CONJUGATION_TYPES.items():
        if source is None:
            source_eigenvalue = SOURCE_CHARGE_CONJUGATION[coupling]
        else:
            source_eigenvalue = eigenvalue_under(source, SOURCE_CHARGE_CONJUGATION[coupling], flavour_pair)
        meson_eigenvalues = [
            eigenvalue_under(sp.Matrix(meson(name, include_mixing).outgoing_matrix), -1 if name in VECTOR_NAMES else 1, flavour_pair)
            for name in names
        ]
        if source_eigenvalue is None or None in meson_eigenvalues:
            continue
        if source_eigenvalue != sp.prod(meson_eigenvalues):
            reasons.append(label)
    return reasons


EXACT_REASONS = {"charge", "strangeness", "C"}

CHANNELS = {
    "a -> pi+ pi-": ["pi+", "pi-"],
    "a -> pi0 pi0": ["pi0", "pi0"],
    "a -> K0 pi0": ["K0", "pi0"],
    "a -> K0 eta": ["K0", "eta"],
    "a -> pi0 pi+ pi-": ["pi0", "pi+", "pi-"],
    "a -> pi0 pi0 pi0": ["pi0", "pi0", "pi0"],
    "a -> pi+ pi0 pi0": ["pi+", "pi0", "pi0"],
    "a -> K+ K- pi0": ["K+", "K-", "pi0"],
    "a -> K0 K0bar pi0": ["K0", "K0bar", "pi0"],
    "a -> K+ K0bar pi-": ["K+", "K0bar", "pi-"],
    "a -> K- K0 pi+": ["K-", "K0", "pi+"],
    "a -> K+ pi- pi0": ["K+", "pi-", "pi0"],
    "a -> eta pi0 pi0": ["eta", "pi0", "pi0"],
    "a -> eta pi+ pi-": ["eta", "pi+", "pi-"],
    "a -> eta eta pi0": ["eta", "eta", "pi0"],
    "a -> eta eta' pi0": ["eta", "eta'", "pi0"],
    "a -> rho0 pi0": ["rho0", "pi0"],
    "a -> rho0 eta": ["rho0", "eta"],
    "a -> rho+ pi-": ["rho+", "pi-"],
    "a -> K*+ K-": ["K*+", "K-"],
}


def classify(channel, coupling, source="default"):
    names = CHANNELS[channel]
    source = resolve_source(coupling, source)
    # the amplitude is linear in the independent hard coefficients: test each flavour combination (exact mixing)
    combinations = flavour_projection(coupling, names, source)
    limits = {key: isospin_limit(value) for key, value in combinations.items()}
    full = sp.expand(sum((hard_coefficient(*key) * value for key, value in combinations.items()), sp.Integer(0)))
    limit = sp.expand(sum((hard_coefficient(*key) * value for key, value in limits.items()), sp.Integer(0)))
    if any(name in VECTOR_NAMES for name in names):
        parity = VECTOR_PSEUDOSCALAR_PARITY_ALLOWED[coupling]
    else:
        parity = parity_allows(coupling, names)
    exact = symmetry_reasons(coupling, names, source, include_mixing=True)
    limit_source = None if source is None else source.subs(down_mass, up_mass)
    in_limit = symmetry_reasons(coupling, names, limit_source, include_mixing=False)
    return dict(
        amplitude=full,
        isospin_limit_amplitude=limit,
        zero=all(is_zero(value) for value in combinations.values()),
        zero_in_isospin_limit=all(is_zero(value) for value in limits.values()),
        exact_reasons=[r for r in exact if r in EXACT_REASONS],
        isospin_limit_reasons=in_limit,
        parity_allowed=parity,
    )


# ---------------------------------------------------------------------------
# a -> 3 pi through c_GA, exact in lambda_{pi0}
# ---------------------------------------------------------------------------
THREE_PION = ["pi0", "pi+", "pi-"]
THREE_NEUTRAL_PION = ["pi0", "pi0", "pi0"]


def three_pion_analysis(verbose=True):
    results = {}
    full = amplitude("c_GA", THREE_PION)
    results["full"] = full
    results["central"] = central_value_inputs(full)
    # odd moments of the charged pions (conjecture), part linear in a_1^{pi+}, isospin-symmetric otherwise
    odd = moment_symbol("pi+", 1)
    odd_part = sp.expand(full).coeff(odd)
    odd_part = sp.expand(odd_part.xreplace({k: v for k, v in isospin_limit_moment_map().items() if k != odd}))
    results["charged_odd_moment_coefficient"] = odd_part
    # even moments with different u and d components of pi0 (conjecture)
    difference = sp.Symbol("delta_2", real=True)
    shifted = full.xreplace({moment_symbol("pi0", 2, "d"): moment_symbol("pi0", 2, "u") - difference})
    shifted = sp.expand(shifted.xreplace({k: v for k, v in isospin_limit_moment_map().items() if k != moment_symbol("pi0", 2, "d")}))
    results["neutral_even_difference_coefficient"] = sp.expand(shifted.coeff(difference))
    # 3 pi0
    neutral = amplitude("c_GA", THREE_NEUTRAL_PION)
    results["three_neutral_full"] = neutral
    results["three_neutral_central"] = lowest_moment_part(central_value_inputs(neutral))
    results["three_neutral_odd_moment_free"] = all(moment_symbol("pi0", 1, f) not in neutral.free_symbols for f in FLAVOURS)
    shifted_neutral = neutral.xreplace({moment_symbol("pi0", 2, "d"): moment_symbol("pi0", 2, "u") - difference})
    shifted_neutral = sp.expand(shifted_neutral.xreplace({k: v for k, v in isospin_limit_moment_map().items() if k != moment_symbol("pi0", 2, "d")}))
    results["three_neutral_even_difference_coefficient"] = sp.expand(shifted_neutral.coeff(difference))
    results["difference_symbol"] = difference
    # first order in m_d - m_u (limit check)
    results["first_order_charged"] = lowest_moment_part(first_order_in_mass_difference(results["central"]))
    results["first_order_neutral"] = lowest_moment_part(first_order_in_mass_difference(central_value_inputs(neutral)))
    show("Step 6: a -> pi0 pi+ pi- through c_GA, exact in lambda_pi0 (coefficients of t^{(000)}; a term with moment"
         " orders n carries in addition the product of the moments of the mesons, e.g. a_2^{pi0,u})", verbose=verbose)
    show("  flow names and words (mesons 1, 2, 3 = pi0, pi+, pi-)", word_labels(THREE_PION, False), verbose)
    show("  central value", lowest_moment_part(results["central"]), verbose)
    show("  coefficient of a_1^{pi+} (conjecture), lowest orders", single_moment_part(odd_part, 1), verbose)
    show("  coefficient of a_2^{pi0,u} - a_2^{pi0,d} (conjecture), lowest orders",
         single_moment_part(results["neutral_even_difference_coefficient"], 2), verbose)
    show("  a -> 3 pi0 central value", results["three_neutral_central"], verbose)
    show("  a -> 3 pi0: odd moments of pi0 absent (C)", results["three_neutral_odd_moment_free"], verbose)
    show("  a -> 3 pi0: coefficient of a_2^{pi0,u} - a_2^{pi0,d} (conjecture), lowest orders",
         single_moment_part(results["three_neutral_even_difference_coefficient"], 2), verbose)
    show("  first order in delta = m_d - m_u (lambda_pi0 from Step 2), pi0 pi+ pi-", results["first_order_charged"], verbose)
    show("  first order in delta, 3 pi0", results["first_order_neutral"], verbose)
    return results


# ---------------------------------------------------------------------------
# Comparison with the LO ChPT amplitude
# ---------------------------------------------------------------------------
def chpt_three_meson_word_coefficients():
    """Decompose the LO ChPT tensors of alp-three-meson-amplitudes-widths.md onto words tr(X w_a w_b w_c)."""
    source = sp.Symbol("X", commutative=False)
    w = sp.symbols("w_1 w_2 w_3", commutative=False)
    p_dot = sp.symbols("pp_1 pp_2 pp_3")

    def nested(first, second, third):
        return commutator(first, commutator(second, third)) + commutator(second, commutator(first, third))

    kinetic = nested(w[0], w[1], w[2]) * p_dot[2] + nested(w[0], w[2], w[1]) * p_dot[1] + nested(w[1], w[2], w[0]) * p_dot[0]
    mass = sum((w[a] * w[b] * w[c] for a, b, c in itertools.permutations(range(3))), sp.Integer(0))
    coefficients = {}
    for part_name, part in (("kinetic", kinetic), ("mass", mass)):
        for term in sp.expand(source * part).as_ordered_terms():
            commuting, noncommuting = term.args_cnc()
            factors = []
            for factor in noncommuting:
                base, exponent = factor.as_base_exp()
                factors.extend([base] * int(exponent))
            assert factors[0] == source
            order = tuple(w.index(factor) + 1 for factor in factors[1:])
            flow = [0, 0, 0, 0]
            chain = (0,) + order
            for position, item in enumerate(chain):
                flow[item] = chain[(position + 1) % 4]
            key = tuple(flow)
            coefficients.setdefault(key, {"kinetic": 0, "mass": 0})
            coefficients[key][part_name] += sp.Mul(*commuting)
    return coefficients, p_dot


def chpt_pair_coefficients():
    """Coefficient of each C-even single-trace pair, labelled by the meson not adjacent to X."""
    coefficients, p_dot = chpt_three_meson_word_coefficients()
    pairs = {}
    for flow, values in coefficients.items():
        pairs.setdefault(flow[flow[0]], []).append((flow, inverse_permutation(flow), values))
    result = {}
    for middle, entries in pairs.items():
        values = {flow: entry for flow, _, entry in entries}
        flow, reverse = entries[0][0], entries[0][1]
        result[middle] = {
            "C_even": all(sp.simplify(values[flow][p] - values[reverse][p]) == 0 for p in ("kinetic", "mass")),
            "kinetic": sp.simplify(values[flow]["kinetic"]),
            "mass": sp.simplify(values[flow]["mass"]),
        }
    return result, p_dot


def alda_pole_operator(matrix, alp_mass_squared):
    """M_a(X) = B0 {m_q, X} + (m_0^2/N_f) tr(X) 1 - m_a^2 X (alp-finite-mixing-three-pion-amplitudes.md)."""
    return B0 * anticommutator(QUARK_MASSES, matrix) + singlet_mass**2 / number_of_flavours * matrix.trace() * sp.eye(3) - alp_mass_squared * matrix


def invariant_mixing_matrix():
    """Alda:2026nrd's C = -B0 {m_q, c_q^AP} - (m_0^2/N_f) c_GA 1."""
    return -B0 * anticommutator(QUARK_MASSES, AXIAL_MINUS_PSEUDOSCALAR) - singlet_mass**2 / number_of_flavours * GLUON_COUPLING * sp.eye(3)


def solve_pole_operator_inverse(right_hand_side, alp_mass_squared):
    unknowns = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"Y_{i}{j}"))
    solution = sp.solve(list(alda_pole_operator(unknowns, alp_mass_squared) - right_hand_side), list(unknowns), dict=True)[0]
    return unknowns.subs(solution)


def chpt_sources_large_alp_mass(order=2):
    """c_hat_A = -M_a^{-1}(C), {c_hat_P, m_q} with c_hat_P = -c_q^AP - M_a^{-1}(C), expanded in t = 1/m_a^2."""
    inverse_mass_squared = sp.Symbol("t", positive=True)
    exact_inverse = solve_pole_operator_inverse(invariant_mixing_matrix(), 1 / inverse_mass_squared)
    expanded = exact_inverse.applyfunc(lambda e: sp.series(sp.simplify(e), inverse_mass_squared, 0, order + 1).removeO())
    axial_source = -expanded
    mass_term_source = anticommutator(-AXIAL_MINUS_PSEUDOSCALAR - expanded, QUARK_MASSES).applyfunc(sp.expand)
    return dict(t=inverse_mass_squared, axial_source=axial_source.applyfunc(sp.expand), mass_term_source=mass_term_source)


def chpt_gluon_sources_exact():
    """c_GA parts at finite m_a: kinetic source Y = -M_a^{-1}(C_GA) and mass-term source {Y, m_q}."""
    gluon_part = -(singlet_mass**2 / number_of_flavours) * GLUON_COUPLING * sp.eye(3)
    kinetic = (-solve_pole_operator_inverse(gluon_part, alp_mass**2)).applyfunc(sp.simplify)
    return kinetic, anticommutator(kinetic, QUARK_MASSES).applyfunc(sp.simplify)


def chpt_gluon_mass_term_source_exact():
    return chpt_gluon_sources_exact()[1]


def chpt_single_trace_pairs(source, names, include_mixing=True, matrices=None):
    """C-even single-trace words W_b[X] (b = meson not adjacent to X) for three mesons, as used by ChPT."""
    if matrices is None:
        matrices = [sp.Matrix(meson(name, include_mixing).outgoing_matrix) for name in names]
    pairs = {}
    for flow, reverse in charge_conjugate_pairs(flavour_flows(3, True)):
        if len(cycles_of(flow)) != 1:
            continue
        middle = flow[flow[0]]
        pairs[middle] = sp.expand(word_value(flow, source, matrices) + word_value(reverse, source, matrices))
    return pairs


def chpt_three_pion_gluon(verbose=True):
    """LO ChPT c_GA -> pi0 pi+ pi- to first order in delta = m_d - m_u: direct term and mixing term.

    lambda_{pi0} = lambda_3 + delta * S + O(delta^2) with S from first_order_neutral_pion (Step 2).
    Direct term: the words with lambda_3 (the source depends on delta).  Mixing term: delta times the words with S
    at delta = 0.
    """
    delta = up_down_difference
    kinetic_source, mass_source = chpt_gluon_sources_exact()
    p_dot = sp.symbols("pp_1 pp_2 pp_3")
    kinetic_constant, mass_constant = sp.symbols("K M")
    charged = [sp.Matrix(meson(name).outgoing_matrix) for name in ("pi+", "pi-")]
    pion_shift, _ = first_order_neutral_pion()

    def word_sum(part, source, pion_matrix):
        pairs = chpt_single_trace_pairs(source, None, matrices=[pion_matrix] + charged)
        if part == "kinetic":
            return kinetic_constant * sum(((sum(p_dot) - 3 * p_dot[b - 1]) * pairs[b] for b in pairs), sp.Integer(0))
        return mass_constant * sum(pairs.values(), sp.Integer(0))

    results = {"direct": {}, "mixing only": {}}
    for part, source in (("kinetic", kinetic_source), ("mass", mass_source)):
        direct = sp.simplify(word_sum(part, source, LAMBDA_3).subs(SPLIT_MASSES))
        results["direct"][part] = sp.factor(sp.simplify(sp.series(direct, delta, 0, 2).removeO().coeff(delta)))
        mixing = sp.simplify(word_sum(part, source, pion_shift).subs(SPLIT_MASSES).subs(delta, 0))
        results["mixing only"][part] = sp.factor(mixing)
    results["pion_shift"] = pion_shift
    inverse_alp_mass = sp.Symbol("u", positive=True)

    def leading_power(value):
        value = sp.simplify(value.subs(alp_mass, 1 / inverse_alp_mass))
        return sp.factor(sp.series(value, inverse_alp_mass, 0, 5).removeO().subs(inverse_alp_mass, 1 / alp_mass))

    results["large_alp_mass"] = {(label, part): leading_power(results[label][part])
                                 for label in ("direct", "mixing only") for part in ("kinetic", "mass")}
    show("Step 8: LO ChPT a -> pi0 pi+ pi- through c_GA, coefficient of delta = m_d - m_u (m_u = m_ell - delta/2)", verbose=verbose)
    for label in ("direct", "mixing only"):
        for part in ("kinetic", "mass"):
            show(f"  {label}, {part} term", results[label][part], verbose)
            show("     expansion at large m_a up to 1/m_a^4", results["large_alp_mass"][(label, part)], verbose)
    return results


# ---------------------------------------------------------------------------
# Derivation driver
# ---------------------------------------------------------------------------
def derive(verbose=True, with_table=True):
    results = {}
    results["da_symmetry"] = derive_da_symmetry(verbose)

    show("\nStep 2: physical neutral generators from the LO mass matrix (Alda:2026nrd)", verbose=verbose)
    results["mass_matrix"] = leading_order_neutral_mass_matrix()
    show("  M^2 in the basis (lambda_3, lambda_8, lambda_0)", results["mass_matrix"], verbose)
    # same operator on the diagonal entries (u, d, s): orthogonal change of basis
    change = sp.Matrix(3, 3, lambda i, k: NEUTRAL_BASIS[i][k, k] / sp.sqrt(2))
    on_entries = mass_matrix_on_diagonal_entries()
    results["entry_form_agrees"] = (change * on_entries * change.T - results["mass_matrix"]).applyfunc(sp.simplify) == sp.zeros(3, 3)
    show("  on the diagonal entries (x_u, x_d, x_s): diag(2 B0 m_q) + (m_0^2/3) J; same matrix", results["entry_form_agrees"], verbose)
    eigenvalue = sp.Symbol("m_P^2", positive=True)
    exact = exact_physical_generator(eigenvalue)
    residual = (mass_operator(exact) - eigenvalue * exact).applyfunc(sp.simplify)
    weight_norm = sp.sqrt(sum((1 / (eigenvalue - 2 * B0 * QUARK_MASSES[k, k]))**2 for k in range(3)))
    results["exact_residual_over_secular"] = (residual + secular_function(eigenvalue) * sp.sqrt(2) / weight_norm * sp.eye(3)).applyfunc(sp.simplify)
    results["exact_normalization"] = sp.simplify((exact * exact).trace())
    show("  exact eigenvector (lambda_P)_qq = sqrt2 w_q/|w|, w_q = 1/(m_P^2 - 2 B0 m_q)", exact, verbose)
    show("  M(lambda_P) - m_P^2 lambda_P + (secular function) sqrt2/|w| 1 (zero)", results["exact_residual_over_secular"], verbose)
    show("  secular function (its three roots are m_pi0^2, m_eta^2, m_eta'^2)", secular_function(eigenvalue), verbose)
    isospin_operator = lambda matrix: mass_operator(matrix, QUARK_MASSES.subs(down_mass, up_mass))
    results["lambda3_is_eigenvector_in_isospin_limit"] = (isospin_operator(LAMBDA_3) - 2 * B0 * up_mass * LAMBDA_3) == sp.zeros(3, 3)
    show("  m_u = m_d: lambda_3 is an eigenvector (eigenvalue 2 B0 m_u); the others are orthogonal to it, so their"
         " u u and d d entries are equal", results["lambda3_is_eigenvector_in_isospin_limit"], verbose)
    shift, mass_shift = first_order_neutral_pion()
    results["first_order_pion_shift"], results["first_order_pion_mass_shift"] = shift, mass_shift
    show("  lambda_pi0 = lambda_3 + delta S + O(delta^2), delta = m_d - m_u; S", shift, verbose)
    show("  first-order shift of m_pi0^2", mass_shift, verbose)
    comparison = gan_comparison()
    results["gan_comparison"] = comparison
    show("  printed lambda_pi0 = 2 T_pi0 of Gan:2020aco, first-order part per delta", comparison["gan_pion_shift_per_delta"], verbose)
    show("  the two agree only for m_0^2 =", comparison["singlet_mass_squared_for_agreement"], verbose)
    show("  at that m_0^2: Gan's pi0, eta, eta' are the isospin-limit eigenvectors and their first-order parts agree",
         comparison["checks_at_that_value"], verbose)

    show("\nStep 3: ALP source matrices of the hard process (pqcd-alp-helicity-counting.md)", verbose=verbose)
    for coupling, matrix in SOURCE_MATRICES.items():
        show(f"  {coupling}", "identity (gluon vertex)" if matrix is None else matrix, verbose)
    mixing_difference = (invariant_mixing_matrix() + B0 * SOURCE_MATRICES["c_q^AP"] + singlet_mass**2 / number_of_flavours * GLUON_COUPLING * sp.eye(3)).applyfunc(sp.expand)
    results["mixing_matrix_identity"] = mixing_difference == sp.zeros(3, 3)
    show("  C + B0 {m_q,c_q^AP} + (m_0^2/N_f) c_GA 1", mixing_difference, verbose)

    show("\nStep 4: LO ChPT a->3P tensors decomposed onto words tr(X w_a w_b w_c)", verbose=verbose)
    pairs, _ = chpt_pair_coefficients()
    results["chpt_pairs"] = pairs
    for middle, entry in sorted(pairs.items()):
        show(f"  pair with meson {middle} not adjacent to X: C-even={entry['C_even']}, kinetic", entry["kinetic"], verbose)
        show("     mass", entry["mass"], verbose)
    sources = chpt_sources_large_alp_mass()
    t = sources["t"]
    results["leading_axial_source"] = sources["axial_source"].applyfunc(lambda e: sp.expand(e).coeff(t, 1))
    results["mass_source_order0"] = sources["mass_term_source"].applyfunc(lambda e: sp.expand(e).coeff(t, 0))
    results["mass_source_order1"] = sources["mass_term_source"].applyfunc(lambda e: sp.expand(e).coeff(t, 1))
    show("  coefficient of 1/m_a^2 in c_hat_A", results["leading_axial_source"], verbose)
    show("  {c_hat_P, m_q} at order m_a^0", results["mass_source_order0"], verbose)
    show("  {c_hat_P, m_q} at order 1/m_a^2, c_GA part", results["mass_source_order1"].applyfunc(lambda e: e.coeff(GLUON_COUPLING)), verbose)

    if with_table:
        show("\nStep 5: channel table (general flavour-dependent DAs, physical neutral generators)", verbose=verbose)
        table = {}
        for channel in CHANNELS:
            for coupling in SOURCE_MATRICES:
                entry = classify(channel, coupling)
                table[(channel, coupling)] = entry
                if verbose:
                    parity = "parity allowed" if entry["parity_allowed"] else "PARITY FORBIDDEN"
                    status = "zero" if entry["zero"] else ("zero only in isospin limit" if entry["zero_in_isospin_limit"] else "nonzero in isospin limit")
                    print(f"  {channel:20s} {coupling:7s} | {status:26s} | exact: {', '.join(entry['exact_reasons']) or '-'} | "
                          f"isospin limit: {', '.join(entry['isospin_limit_reasons']) or '-'} | {parity}")
        results["table"] = table

    results["three_pion"] = three_pion_analysis(verbose)

    show("\nStep 7: c_q^AP -> pi0 pi+ pi- with an isoscalar coupling c^AP_u = c^AP_d", verbose=verbose)
    c_u, c_d = (sp.Symbol(f"c^AP_{f}", real=True) for f in "ud")
    isoscalar = central_value_inputs(amplitude("c_q^AP", THREE_PION).subs(c_d, c_u))
    results["axial_pseudoscalar_isoscalar_three_pion"] = isoscalar
    show("  central value", lowest_moment_part(isoscalar), verbose)
    show("  isospin limit", isospin_limit(isoscalar), verbose)

    results["chpt_three_pion"] = chpt_three_pion_gluon(verbose)
    return results


if __name__ == "__main__":
    derive()
