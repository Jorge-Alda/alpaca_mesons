"""Convolution of meson distribution amplitudes with the LO hard-scattering amplitude of a -> P1 P2 P3.

Run: .venv/bin/python scripts/derive_alp_pqcd_da_convolution.py
Tests: .venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_da_convolution.py

Question
--------
Evaluate, at leading twist and lowest order (alpha_s^3),
    M(a -> P1 P2 P3) = c_GA f_1 f_2 f_3 sum_sigma W_sigma int [dx] phi_1(x_1) phi_2(x_2) phi_3(x_3) T_sigma / c_GA
with T_sigma taken unchanged from scripts/derive_alp_pqcd_three_pseudoscalar_hard_scattering.py
(memory record pqcd-alp-three-pseudoscalar-hard-scattering.md), for
  (i)  the asymptotic distribution amplitude 6x(1-x), and
  (ii) Gegenbauer-truncated amplitudes 6x(1-x)[1 + a_1 C_1^{3/2}(2x-1) + a_2 C_2^{3/2}(2x-1)],
and diagnose the end-point behaviour (convergence, divergence for a flat amplitude, dependence on a_2,
weight of the regions with a small invariant mass of two mesons).

Conventions and units
---------------------
* Natural units, energies in GeV.  Metric (+,-,-,-).  Amplitude convention S = 1 + iT, vertex i M,
  as in memory/alp/three-pseudoscalar/alp-three-meson-amplitudes-widths.md.
* Dalitz invariants s_ij = (p_i + p_j)^2 of the repository; s_13 = m_a^2 + sum m_i^2 - s_12 - s_23.
  T_sigma is written in terms of 2 p_i.p_j (massless mesons).  Prescription used here (stated choice,
  a power correction of order m_P^2/m_a^2): T_sigma is evaluated at 2 p_i.p_j = s_ij - m_i^2 - m_j^2.
  With the default zero meson masses this is s_ij itself.
* Decay constants in the f_pi = 93 MeV convention of Alda:2026nrd (the flavour matrices omega_i of
  pqcd-alp-flavour-projection.md carry the sqrt(2) relative to the 131 MeV convention).
* x_i is the momentum fraction of the quark of meson i (the antiquark carries 1 - x_i).  Gegenbauer
  coefficients are given per meson in this variable: "pi+" (u quark), "K+" (u quark), "K0" (d quark);
  the antiparticles follow from C, a_n(Hbar) = (-1)^n a_n(H) (pqcd-alp-flavour-projection.md, Step 1).
  The sourced kaon coefficients refer to a kaon containing an s quark (a_1^K > 0: the strange quark is
  harder, Ball:2006wn), so a_1(K+) = a_1(K0) = -a_1^K.
* No isospin symmetry.  pi0, eta, eta' are the physical generators lambda_P of Alda:2026nrd, the
  eigenvectors of the leading-order neutral mass matrix with inputs m_u, m_d, m_s, B_0 and m_0^2
  (numerical_physical_generators of derive_alp_pqcd_flavour_projection.py; only the products B_0 m_q
  and m_0^2 enter).  Each flavour component q qbar of a neutral meson has its own DA (even moments
  only: odd moments of a flavour-diagonal component of a C eigenstate vanish exactly by C).
* eta, eta' (choice, parameter eta_scheme): "leading-order mass matrix" (default) uses f_pi lambda_P as
  for pi0, in the conventions of Alda:2026nrd; "quark-flavour basis" uses Feldmann:1998vh,
  f_eta omega_eta = f_q cos(phi) omega_q - f_s sin(phi) omega_s, f_eta' omega_eta' = f_q sin(phi) omega_q
  + f_s cos(phi) omega_s, omega_q = diag(1,1,0), omega_s = sqrt(2) diag(0,0,1) (isospin symmetric,
  sourced decay constants).  Gluonic Fock states are not included (missing piece stated in the
  hard-scattering record).

Assumptions and approximations (stated, not derived)
----------------------------------------------------
* Leading twist, leading power, lowest order in alpha_s (inherited from the T_H record).
* Gegenbauer series truncated at n = 2; no a_4 (not provided by the sources, see
  pqcd-da-inputs-pseudoscalar-kaon.md).
* The flavour components of pi0, eta, eta' (and eta_q, eta_s) use the pion value of a_2 unless set
  otherwise (assumption; the quark amplitudes of pi, eta_8, eta_1 agree within errors in Kroll:2002nt
  and RQCD:2019osh; different even shapes of the u ubar and d dbar components have no source).
* One decay constant per meson (f_pi for pi0 and, in the default scheme, for eta, eta'); isospin
  breaking in decay constants has no source (pqcd-isospin-breaking-inputs.md, item 7).
* Odd moments without a source (a_1 of pi+ for m_u != m_d, a_1(K+) - a_1(K0)) are explicit parameters;
  no value is assigned to them here.
* alpha_s(mu) has no default: it is an explicit input.  The Gegenbauer coefficients are used at the
  scale of the chosen input set; leading-log evolution (Ball:2006wn) is available as a helper.

Numerical method
----------------
Product Gauss-Legendre rule in t on [0, 1]^3 with the end-point smoothing map
x = t^3 (10 - 15 t + 6 t^2), dx/dt = 30 t^2 (1 - t)^2, which removes the non-smooth behaviour of the
integrand at the faces and corners of the x cube.  The convolution is linear in each distribution
amplitude, so the code computes the tensor of integrals of T_sigma against the basis functions
b_n(x) = 6x(1-x) C_n^{3/2}(2x-1), and contracts it with the coefficients.  The quadrature error is
estimated from the difference between N and N/2 points per variable.
An exact reduction (sympy) is done for every momentum fraction that enters a diagram only through
x_i and 1 - x_i; it is used as an independent check of the quadrature.
"""

from __future__ import annotations

import dataclasses
import functools
import itertools
import math
import sys
import time

import numpy as np
import sympy as sp

import derive_alp_pqcd_three_pseudoscalar_hard_scattering as hard
from derive_alp_pqcd_flavour_projection import meson as flavour_meson
from derive_alp_pqcd_flavour_projection import numerical_physical_generators

# ---------------------------------------------------------------------------
# Sourced inputs (values, units, scale, BibTeX key)
# ---------------------------------------------------------------------------
PION_DECAY_CONSTANT = 0.093  # GeV, f_pi = 93 MeV convention of Alda:2026nrd
KAON_DECAY_CONSTANT_131_CONVENTION = 0.160  # GeV, Ball:2006wn Sec. 2 (f_pi ~ 131 MeV convention)
KAON_DECAY_CONSTANT = KAON_DECAY_CONSTANT_131_CONVENTION / math.sqrt(2)  # GeV, 93 MeV convention
# Feldmann:1998vh phenomenological set: f_q/f_pi, f_s/f_pi, mixing angle phi (convention independent ratios)
ETA_LIGHT_DECAY_CONSTANT_RATIO = 1.07
ETA_STRANGE_DECAY_CONSTANT_RATIO = 1.34
ETA_MIXING_ANGLE_DEGREES = 39.3

# Gegenbauer coefficients per input set: {species: {n: a_n}}.  "kaon" refers to a kaon with an s quark.
GEGENBAUER_INPUT_SETS = {
    "asymptotic": {"scale_GeV": None, "source": "asymptotic form", "pion": {}, "kaon": {}},
    "Ball:2006wn, mu = 1 GeV": {"scale_GeV": 1.0, "source": "Ball:2006wn", "pion": {2: 0.25}, "kaon": {1: 0.06, 2: 0.25}},
    "Ball:2006wn, mu = 2 GeV": {"scale_GeV": 2.0, "source": "Ball:2006wn", "pion": {2: 0.17}, "kaon": {1: 0.05, 2: 0.17}},
    "RQCD:2019osh, mu = 2 GeV": {"scale_GeV": 2.0, "source": "RQCD:2019osh", "pion": {2: 0.116}, "kaon": {1: 0.0525, 2: 0.106}},
}
# Isospin-breaking inputs of the physical generators lambda_P (pqcd-isospin-breaking-inputs.md).
# Alda:2026nrd LO fit (extract neutral-meson-generators.md): B_0 m_u, B_0 m_d, B_0 m_s in GeV^2, m_0^2 in GeV^2.
ALDA_FIT_B0_TIMES_QUARK_MASSES = (6568e-6, 11740e-6, 235921e-6)
ALDA_FIT_SINGLET_MASS_SQUARED = 0.67124
# FLAG:2024 (FlavourLatticeAveragingGroupFLAG:2024oxs), N_f = 2+1+1, MSbar at mu = 2 GeV, in GeV.
FLAG_QUARK_MASSES = (2.14e-3, 4.70e-3, 93.46e-3)
# Alda:2026nrd gives only the products B_0 m_q.  B_0 alone is fixed here by B_0 m_s of the fit divided by
# the FLAG m_s (stated choice; it only fixes how the products are split, both sets below share it).
CONDENSATE_PARAMETER_FROM_ALDA_AND_FLAG = ALDA_FIT_B0_TIMES_QUARK_MASSES[2] / FLAG_QUARK_MASSES[2]  # GeV
ISOSPIN_BREAKING_INPUT_SETS = {
    # m_q = (B_0 m_q)_fit / B_0: reproduces the generators and products of the fit exactly
    "Alda:2026nrd fit": {
        "up_quark_mass": ALDA_FIT_B0_TIMES_QUARK_MASSES[0] / CONDENSATE_PARAMETER_FROM_ALDA_AND_FLAG,
        "down_quark_mass": ALDA_FIT_B0_TIMES_QUARK_MASSES[1] / CONDENSATE_PARAMETER_FROM_ALDA_AND_FLAG,
        "strange_quark_mass": FLAG_QUARK_MASSES[2],
        "condensate_parameter": CONDENSATE_PARAMETER_FROM_ALDA_AND_FLAG,
        "singlet_mass_squared": ALDA_FIT_SINGLET_MASS_SQUARED,
    },
    # FLAG masses with the same B_0 and m_0^2
    "FLAG 2+1+1 masses, B_0 and m_0^2 of Alda:2026nrd": {
        "up_quark_mass": FLAG_QUARK_MASSES[0],
        "down_quark_mass": FLAG_QUARK_MASSES[1],
        "strange_quark_mass": FLAG_QUARK_MASSES[2],
        "condensate_parameter": CONDENSATE_PARAMETER_FROM_ALDA_AND_FLAG,
        "singlet_mass_squared": ALDA_FIT_SINGLET_MASS_SQUARED,
    },
}

GEGENBAUER_UNCERTAINTIES = {
    "Ball:2006wn, mu = 1 GeV": {"pion": {2: 0.15}, "kaon": {1: 0.03, 2: 0.15}},
    "Ball:2006wn, mu = 2 GeV": {"pion": {2: 0.10}, "kaon": {1: 0.02, 2: 0.10}},
    "RQCD:2019osh, mu = 2 GeV": {"pion": {2: 0.020}, "kaon": {1: 0.0033, 2: 0.016}},
}

MAXIMUM_GEGENBAUER_INDEX = 2
FLOWS = hard.ALL_FLOWS
SYMBOL_S12, SYMBOL_S13, SYMBOL_S23 = hard.SYMBOL_S12, hard.SYMBOL_S13, hard.SYMBOL_S23
SYMBOL_X = hard.SYMBOL_X
GEGENBAUER_SYMBOLS = {meson_index: sp.symbols(f"a_1^({meson_index + 1}) a_2^({meson_index + 1})") for meson_index in range(3)}


def show(label: str, expression) -> None:
    """Print a labelled expression with the SymPy LaTeX printer."""
    print(f"{label}:\n{sp.latex(expression)}\n")


# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
@dataclasses.dataclass
class ConvolutionParameters:
    """Explicit inputs of the convolution (the isospin-breaking inputs have no default values).

    alpha_s:              strong coupling at the scale `scale` (no default; it is an input).
    scale:                renormalization/factorization scale in GeV, the scale of the Gegenbauer set.
    alp_mass:             m_a in GeV.
    up_quark_mass, down_quark_mass, strange_quark_mass:  m_u, m_d, m_s in GeV.
    condensate_parameter: B_0 in GeV (chi_0 = 2 B_0 m_q of Alda:2026nrd).
    singlet_mass_squared: m_0^2 in GeV^2 (topological term of Alda:2026nrd).
                          These five give lambda_pi0, lambda_eta, lambda_eta'.
    gegenbauer:           Gegenbauer moments, x = quark fraction of the named meson:
                          {"pi+": {n: a_n}, "K+": {n: a_n}, "K0": {n: a_n}} (odd n allowed; antiparticles by C),
                          {"pi0" | "eta" | "eta'": {"u" | "d" | "s": {n: a_n}}} (flavour components, even n only),
                          {"eta_light" | "eta_strange": {n: a_n}} (only for eta_scheme = "quark-flavour basis").
    c_GA, f_a:            ALP coupling and decay constant (f_a in GeV).
    decay_constants:      {species: f} in GeV, 93 MeV convention; eta_light/eta_strange are f_q, f_s.
    eta_scheme:           "leading-order mass matrix" (f_pi lambda_P) or "quark-flavour basis" (Feldmann:1998vh).
    eta_mixing_angle:     phi of the quark-flavour basis, in radians.
    meson_masses:         {meson name: mass in GeV} for the Dalitz kinematics (default massless).
    number_of_points:     Gauss-Legendre points per momentum fraction.
    """

    alpha_s: float
    scale: float
    alp_mass: float
    up_quark_mass: float
    down_quark_mass: float
    strange_quark_mass: float
    condensate_parameter: float
    singlet_mass_squared: float
    gegenbauer: dict
    c_GA: float = 1.0
    f_a: float = 1.0
    eta_scheme: str = "leading-order mass matrix"
    decay_constants: dict = dataclasses.field(
        default_factory=lambda: {
            "pion": PION_DECAY_CONSTANT,
            "kaon": KAON_DECAY_CONSTANT,
            "eta_light": ETA_LIGHT_DECAY_CONSTANT_RATIO * PION_DECAY_CONSTANT,
            "eta_strange": ETA_STRANGE_DECAY_CONSTANT_RATIO * PION_DECAY_CONSTANT,
        }
    )
    eta_mixing_angle: float = math.radians(ETA_MIXING_ANGLE_DEGREES)
    meson_masses: dict = dataclasses.field(default_factory=dict)
    number_of_points: int = 48


def gegenbauer_from_input_set(input_set: str, charged_pion_odd_moments: dict, neutral_kaon_odd_moments: dict | None = None) -> dict:
    """Per-meson Gegenbauer moments from a named sourced set.

    Even moments: the pion a_2 for pi+-, for every flavour component of pi0, eta, eta' and for eta_q, eta_s
    (assumption stated in the module docstring); the kaon a_2 for K.  Odd moments: a_1(K+) = -a_1^K of
    the set (sourced, isospin average); a_1(K0) the same unless neutral_kaon_odd_moments is given (no
    source for the difference); pi+ odd moments are the explicit argument charged_pion_odd_moments
    (no source: conjecture parameter).
    """
    data = GEGENBAUER_INPUT_SETS[input_set]
    pion_even = {n: value for n, value in data["pion"].items() if n % 2 == 0}
    kaon = {n: (-value if n % 2 else value) for n, value in data["kaon"].items()}
    neutral_kaon = dict(kaon)
    if neutral_kaon_odd_moments is not None:
        neutral_kaon.update(neutral_kaon_odd_moments)
    components = {flavour: dict(pion_even) for flavour in ("u", "d", "s")}
    return {
        "pi+": {**pion_even, **charged_pion_odd_moments},
        "K+": kaon,
        "K0": neutral_kaon,
        "pi0": {flavour: dict(moments) for flavour, moments in components.items()},
        "eta": {flavour: dict(moments) for flavour, moments in components.items()},
        "eta'": {flavour: dict(moments) for flavour, moments in components.items()},
        "eta_light": dict(pion_even),
        "eta_strange": dict(pion_even),
    }


def parameters_from_input_set(input_set: str, alpha_s: float, alp_mass: float, isospin_breaking_inputs: dict,
                              charged_pion_odd_moments: dict, neutral_kaon_odd_moments: dict | None = None,
                              **overrides) -> ConvolutionParameters:
    """Parameters with the Gegenbauer coefficients of a named set and explicit isospin-breaking inputs.

    isospin_breaking_inputs: dict with up_quark_mass, down_quark_mass, strange_quark_mass,
    condensate_parameter, singlet_mass_squared (e.g. an entry of ISOSPIN_BREAKING_INPUT_SETS).
    charged_pion_odd_moments: {n: a_n(pi+)} for odd n, no source (pass {} or {1: value} explicitly).
    """
    data = GEGENBAUER_INPUT_SETS[input_set]
    scale = data["scale_GeV"] if data["scale_GeV"] is not None else alp_mass
    gegenbauer = gegenbauer_from_input_set(input_set, charged_pion_odd_moments, neutral_kaon_odd_moments)
    return ConvolutionParameters(alpha_s=alpha_s, scale=scale, alp_mass=alp_mass, gegenbauer=gegenbauer,
                                 **isospin_breaking_inputs, **overrides)


def leading_log_evolution_exponent(n: int, number_of_flavours: int) -> sp.Expr:
    """gamma_n^(0)/(2 beta_0), gamma_n^(0) = 8 C_F (psi(n+2) + gamma_E - 3/4 - 1/(2(n+1)(n+2))),
    beta_0 = (11 N_c - 2 N_f)/3 (Ball:2006wn, extract k-pi-leading-twist-da-definition.md)."""
    colour_factor = sp.Rational(4, 3)
    harmonic = sp.harmonic(n + 1)  # psi(n+2) + gamma_E
    anomalous_dimension = 8 * colour_factor * (harmonic - sp.Rational(3, 4) - sp.Rational(1, 2) / ((n + 1) * (n + 2)))
    beta_0 = sp.Rational(11 * 3 - 2 * number_of_flavours, 3)
    return sp.nsimplify(anomalous_dimension / (2 * beta_0))


def evolve_gegenbauer_coefficient(value: float, n: int, alpha_s_at_scale: float, alpha_s_at_reference: float, number_of_flavours: int) -> float:
    """a_n(mu) = [alpha_s(mu)/alpha_s(mu_0)]^{gamma_n/(2 beta_0)} a_n(mu_0), leading log (Ball:2006wn)."""
    return value * (alpha_s_at_scale / alpha_s_at_reference) ** float(leading_log_evolution_exponent(n, number_of_flavours))


# ---------------------------------------------------------------------------
# Hard-scattering amplitude, reused from the T_H derivation
# ---------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def diagram_expressions():
    """{flow: [T_sigma diagram contributions / c_GA]} in s_12, s_13, s_23, x_i, alpha_s, f_a (Feynman gauge)."""
    expressions = {}
    for flow in FLOWS:
        terms = hard.diagram_terms(flow, gauge="feynman")
        expressions[flow] = [hard.diagram_expression(term) for term in terms if term["numerator"]]
    return expressions


SYMBOL_X_COMPLEMENT = sp.symbols("xbar_1 xbar_2 xbar_3", positive=True)


def bernstein_form(polynomial: sp.Expr) -> sp.Expr:
    """Rewrite a polynomial in x_i as a polynomial in x_i and xbar_i = 1 - x_i, homogeneous in each pair.

    x_i -> x_i/(x_i + xbar_i) times (x_i + xbar_i)^{degree}.  The coefficients are the Bernstein
    coefficients.  A factor of the denominator that has one sign on the cube then has coefficients of one
    sign, so its numerical value has no cancellation near the corners (floating-point safety only; the
    value is identical for xbar_i = 1 - x_i).
    """
    result = sp.expand(polynomial)
    for variable, complement in zip(SYMBOL_X, SYMBOL_X_COMPLEMENT):
        degree = sp.Poly(result, variable).degree()
        if degree <= 0:
            continue
        result = sp.expand(sp.cancel(result.subs(variable, variable / (variable + complement)) * (variable + complement) ** degree))
    return result


def stable_diagram_expression(expression: sp.Expr) -> sp.Expr:
    """Diagram expression with numerator and every denominator factor in Bernstein form."""
    numerator, denominator = sp.fraction(sp.together(expression))
    constant, factors = sp.factor_list(denominator)
    stable_denominator = constant * sp.Mul(*[bernstein_form(factor) ** power for factor, power in factors])
    return bernstein_form(numerator) / stable_denominator


@functools.lru_cache(maxsize=None)
def flow_functions():
    """Numerical T_sigma / c_GA at alpha_s = f_a = 1, functions of (s_12, s_13, s_23, x_1, x_2, x_3, xbar_1, xbar_2, xbar_3)."""
    unit = {hard.SYMBOL_ALPHA_S: 1, hard.SYMBOL_F_A: 1}
    functions = {}
    for flow, expressions in diagram_expressions().items():
        if not expressions:
            functions[flow] = None
            continue
        # one function per diagram, summed numerically (a common denominator loses precision)
        diagram_functions = [
            sp.lambdify((SYMBOL_S12, SYMBOL_S13, SYMBOL_S23) + SYMBOL_X + SYMBOL_X_COMPLEMENT, stable_diagram_expression(expression.subs(unit)), modules="numpy")
            for expression in expressions
        ]

        def summed(*arguments, diagram_functions=diagram_functions):
            return sum(function(*arguments) for function in diagram_functions)

        functions[flow] = summed
    return functions


# ---------------------------------------------------------------------------
# Distribution amplitudes
# ---------------------------------------------------------------------------
def gegenbauer_basis_expression(n: int, variable: sp.Symbol) -> sp.Expr:
    """b_n(x) = 6 x (1 - x) C_n^{3/2}(2x - 1)."""
    return sp.expand(6 * variable * (1 - variable) * sp.gegenbauer(n, sp.Rational(3, 2), 2 * variable - 1))


@functools.lru_cache(maxsize=None)
def gegenbauer_basis_functions(maximum_index: int = MAXIMUM_GEGENBAUER_INDEX):
    variable = sp.Symbol("x")
    return tuple(sp.lambdify(variable, gegenbauer_basis_expression(n, variable), "numpy") for n in range(maximum_index + 1))


def flat_distribution_amplitude(x):
    """phi(x) = 1: normalized, does not vanish at the end points (diagnostic only)."""
    return np.ones_like(x)


# ---------------------------------------------------------------------------
# Quadrature
# ---------------------------------------------------------------------------
def _smoothing_map(t):
    return t**3 * (10 - 15 * t + 6 * t**2)


@functools.lru_cache(maxsize=None)
def smoothed_nodes_with_complement(number_of_points: int, lower: float = 0.0):
    """Nodes x, complements 1 - x (computed without cancellation) and weights on [lower, 1 - lower].

    x = lower + (1 - 2 lower) g(t), g = t^3 (10 - 15 t + 6 t^2), with Gauss-Legendre nodes in t; since
    g(1 - t) = 1 - g(t), the complement is lower + (1 - 2 lower) g(1 - t).
    """
    t, w = np.polynomial.legendre.leggauss(number_of_points)
    t, w = (t + 1) / 2, w / 2
    width = 1.0 - 2.0 * lower
    jacobian = 30 * t**2 * (1 - t) ** 2
    return lower + width * _smoothing_map(t), lower + width * _smoothing_map(1 - t), w * jacobian * width


def smoothed_nodes(number_of_points: int, lower: float = 0.0):
    """Nodes and weights on [lower, 1 - lower] (see smoothed_nodes_with_complement)."""
    nodes, _, weights = smoothed_nodes_with_complement(number_of_points, lower)
    return nodes, weights


def hard_invariants(channel, s12, s23, parameters: ConvolutionParameters):
    """(2 p1.p2, 2 p1.p3, 2 p2.p3) from the Dalitz invariants, with the stated mass prescription."""
    masses = [parameters.meson_masses.get(name, 0.0) for name in channel]
    s13 = parameters.alp_mass**2 + sum(m**2 for m in masses) - s12 - s23
    return (s12 - masses[0] ** 2 - masses[1] ** 2, s13 - masses[0] ** 2 - masses[2] ** 2, s23 - masses[1] ** 2 - masses[2] ** 2)


def integral_tensors(invariants, number_of_points, basis_functions=None, lower=0.0, flows=FLOWS):
    """{flow: tensor[n1, n2, n3]} = int [dx] b_n1(x1) b_n2(x2) b_n3(x3) T_sigma / c_GA at alpha_s = f_a = 1.

    invariants = (2p1.p2, 2p1.p3, 2p2.p3) in GeV^2; the result has units GeV^-2 (times alpha_s^3/f_a).
    `lower` cuts the integration to [lower, 1 - lower]^3 (used only for the flat-amplitude diagnostic).
    """
    if basis_functions is None:
        basis_functions = gegenbauer_basis_functions()
    nodes, complements, weights = smoothed_nodes_with_complement(number_of_points, lower)
    basis = np.array([weights * function(nodes) for function in basis_functions])
    grid = np.meshgrid(nodes, nodes, nodes, indexing="ij")
    complement_grid = np.meshgrid(complements, complements, complements, indexing="ij")
    tensors = {}
    for flow in flows:
        function = flow_functions()[flow]
        if function is None:
            tensors[flow] = np.zeros((len(basis_functions),) * 3)
            continue
        values = np.real_if_close(np.asarray(function(*invariants, *grid, *complement_grid), dtype=complex), tol=1e6)
        tensors[flow] = np.einsum("ijk,ai,bj,ck->abc", values, basis, basis, basis)
    return tensors


def integral_tensors_with_error(invariants, number_of_points, **keywords):
    """Tensors with N points and |difference| from N/2 points as error estimate."""
    fine = integral_tensors(invariants, number_of_points, **keywords)
    coarse = integral_tensors(invariants, number_of_points // 2, **keywords)
    return fine, {flow: np.abs(fine[flow] - coarse[flow]) for flow in fine}


# ---------------------------------------------------------------------------
# Mesons: flavour matrices times decay constants, and DA coefficients in the quark-fraction variable
# ---------------------------------------------------------------------------
LIGHT_ETA_MATRIX = np.diag([1.0, 1.0, 0.0])
STRANGE_ETA_MATRIX = math.sqrt(2) * np.diag([0.0, 0.0, 1.0])
# charged and strange mesons: (name whose moments are used, sign (-1)^n applied to odd n: C relation)
CHARGED_MESON_MOMENTS = {"pi+": ("pi+", 1), "pi-": ("pi+", -1), "K+": ("K+", 1), "K-": ("K+", -1), "K0": ("K0", 1), "K0bar": ("K0", -1)}
CHARGED_MESON_DECAY_CONSTANT = {"pi+": "pion", "pi-": "pion", "K+": "kaon", "K-": "kaon", "K0": "kaon", "K0bar": "kaon"}
NEUTRAL_GENERATOR_NAMES = ("pi0", "eta", "eta'")
FLAVOUR_LABELS = ("u", "d", "s")


def coefficient_vector(coefficients: dict, odd_sign: int = 1) -> np.ndarray:
    vector = np.zeros(MAXIMUM_GEGENBAUER_INDEX + 1)
    vector[0] = 1.0
    for n, value in coefficients.items():
        vector[n] = value * (odd_sign if n % 2 else 1)
    return vector


def neutral_generators(parameters: ConvolutionParameters) -> dict:
    """Diagonal entries of lambda_pi0, lambda_eta, lambda_eta' from m_q, B_0, m_0^2 (Alda:2026nrd LO mass matrix)."""
    products = [parameters.condensate_parameter * mass for mass in (parameters.up_quark_mass, parameters.down_quark_mass, parameters.strange_quark_mass)]
    return {name: entries for name, (_, entries) in numerical_physical_generators(*products, parameters.singlet_mass_squared).items()}


def derive_triple_product_of_generators():
    """sum_q (lambda_P)_qq (lambda_Q)_qq (lambda_R)_qq = 0 for the three eigenvectors of the LO mass matrix.

    (lambda_P)_qq = N_P/(m_P^2 - 2 B_0 m_q) (exact_physical_generator of the flavour-projection script).
    Step (a): partial fractions in the three eigenvalues, an identity for any symbols.  Step (b): the
    secular equation sum_q 1/(m_P^2 - 2 B_0 m_q) = N_f/m_0^2, the same for every root, so the sum
    becomes (N_f/m_0^2) sum_P 1/prod_{Q != P}(m_Q^2 - m_P^2), which vanishes.
    Returns the expressions of both steps and the final result.
    """
    eigenvalues = sp.symbols("m_{\\pi^0}^2 m_\\eta^2 m_{\\eta'}^2")
    diagonal_masses = sp.symbols("chi_u chi_d chi_s")  # 2 B_0 m_q
    flavours, singlet = 3, sp.Symbol("m_0^2", positive=True)
    triple = sum(sp.Mul(*[1 / (eigenvalue - mass) for eigenvalue in eigenvalues]) for mass in diagonal_masses)
    partial_fractions = sum(
        sum(1 / (eigenvalue - mass) for mass in diagonal_masses) / sp.Mul(*[(other - eigenvalue) for other in eigenvalues if other != eigenvalue])
        for eigenvalue in eigenvalues
    )
    identity = sp.simplify(triple - partial_fractions)
    secular = {sum(1 / (eigenvalue - mass) for mass in diagonal_masses): flavours / singlet for eigenvalue in eigenvalues}
    after_secular = sum(
        secular[sum(1 / (eigenvalue - mass) for mass in diagonal_masses)] / sp.Mul(*[(other - eigenvalue) for other in eigenvalues if other != eigenvalue])
        for eigenvalue in eigenvalues
    )
    return {"triple_sum": triple, "partial_fractions": partial_fractions, "identity_difference": identity,
            "after_secular_equation": after_secular, "result": sp.simplify(after_secular)}


def meson_components(name: str, parameters: ConvolutionParameters, generators: dict | None = None):
    """List of (f omega as a 3x3 array, coefficient vector) whose sum describes the meson.

    Neutral mesons: one component per flavour q, f_pi (lambda_P)_qq E_qq with the DA of that component.
    """
    constants, gegenbauer = parameters.decay_constants, parameters.gegenbauer
    if name in CHARGED_MESON_MOMENTS:
        source, odd_sign = CHARGED_MESON_MOMENTS[name]
        matrix = np.array(flavour_meson(name).outgoing_matrix, dtype=complex)
        return [(constants[CHARGED_MESON_DECAY_CONSTANT[name]] * matrix, coefficient_vector(gegenbauer[source], odd_sign))]
    if name in ("eta", "eta'") and parameters.eta_scheme == "quark-flavour basis":
        angle = parameters.eta_mixing_angle
        light_weight, strange_weight = {"eta": (math.cos(angle), -math.sin(angle)), "eta'": (math.sin(angle), math.cos(angle))}[name]
        return [
            (light_weight * constants["eta_light"] * LIGHT_ETA_MATRIX, coefficient_vector(gegenbauer["eta_light"])),
            (strange_weight * constants["eta_strange"] * STRANGE_ETA_MATRIX, coefficient_vector(gegenbauer["eta_strange"])),
        ]
    if generators is None:
        generators = neutral_generators(parameters)
    components = []
    for index, flavour in enumerate(FLAVOUR_LABELS):
        moments = gegenbauer[name][flavour]
        if any(n % 2 for n, value in moments.items() if value != 0):
            raise ValueError(f"odd moment for the {flavour} component of {name}: forbidden by C")
        matrix = np.zeros((3, 3), dtype=complex)
        matrix[index, index] = generators[name][index]
        components.append((constants["pion"] * matrix, coefficient_vector(moments)))
    return components


def channel_components(channel, parameters: ConvolutionParameters):
    generators = neutral_generators(parameters)
    return [meson_components(name, parameters, generators) for name in channel]


def numerical_flavour_word(flow, matrices) -> complex:
    """W_sigma = prod over cycles of tr(omega_i omega_sigma(i) ...), numerically."""
    value = 1.0 + 0j
    for cycle in hard.permutation_cycles(flow):
        product = np.eye(3, dtype=complex)
        for meson_index in cycle:
            product = product @ matrices[meson_index]
        value *= np.trace(product)
    return value


def contract(tensors, channel, parameters: ConvolutionParameters) -> complex:
    """sum_components sum_sigma W_sigma(f omega) tensor_sigma . v1 v2 v3 (no c_GA alpha_s^3 / f_a)."""
    total = 0j
    for components in itertools.product(*channel_components(channel, parameters)):
        matrices = [component[0] for component in components]
        vectors = [component[1] for component in components]
        for flow, tensor in tensors.items():
            word = numerical_flavour_word(flow, matrices)
            if word != 0:
                total += word * np.einsum("abc,a,b,c->", tensor, *vectors)
    return total


# ---------------------------------------------------------------------------
# Public amplitude
# ---------------------------------------------------------------------------
def amplitude_with_error(channel, s12, s23, parameters: ConvolutionParameters):
    """M(a -> channel) in GeV^0 (three-body amplitude, mass dimension 0) and its quadrature error.

    channel: tuple of three names among pi+, pi-, pi0, K+, K-, K0, K0bar, eta, eta' (order = labels 1,2,3).
    s12, s23: Dalitz invariants (p_i + p_j)^2 in GeV^2.
    parameters: ConvolutionParameters; the isospin-breaking inputs m_u, m_d, m_s, B_0, m_0^2 (which fix
    lambda_pi0, lambda_eta, lambda_eta') and the odd moments (gegenbauer["pi+"], ["K+"], ["K0"]) are
    explicit fields without default values.
    """
    invariants = hard_invariants(channel, s12, s23, parameters)
    fine, error = integral_tensors_with_error(invariants, parameters.number_of_points)
    prefactor = parameters.c_GA * parameters.alpha_s**3 / parameters.f_a
    value = prefactor * contract(fine, channel, parameters)
    # error: same contraction with absolute values (upper estimate)
    error_value = 0.0
    for components in itertools.product(*channel_components(channel, parameters)):
        matrices = [component[0] for component in components]
        vectors = [np.abs(component[1]) for component in components]
        for flow in error:
            error_value += abs(numerical_flavour_word(flow, matrices)) * np.einsum("abc,a,b,c->", error[flow], *vectors)
    return value, abs(prefactor) * error_value


def amplitude(channel, s12, s23, parameters: ConvolutionParameters) -> complex:
    """M(a -> P1 P2 P3) at leading twist and order alpha_s^3; see amplitude_with_error."""
    invariants = hard_invariants(channel, s12, s23, parameters)
    tensors = integral_tensors(invariants, parameters.number_of_points)
    return parameters.c_GA * parameters.alpha_s**3 / parameters.f_a * contract(tensors, channel, parameters)


def reduced_flow_integral(flow, fractions, coefficient_vectors, number_of_points):
    """m_a^2 f_a / (alpha_s^3 c_GA) int [dx] phi_1 phi_2 phi_3 T_sigma at s_ij = fractions_ij m_a^2 (m_a = 1)."""
    tensors = integral_tensors(fractions, number_of_points, flows=(flow,))
    return float(np.real(np.einsum("abc,a,b,c->", tensors[flow], *coefficient_vectors)))


# ---------------------------------------------------------------------------
# Exact reduction over momentum fractions that appear only through x_i and 1 - x_i
# ---------------------------------------------------------------------------
def symbolic_distribution_amplitude(meson_index: int) -> sp.Expr:
    """6 x(1-x)[1 + a_1 C_1 + a_2 C_2] with symbolic coefficients for meson meson_index."""
    variable = SYMBOL_X[meson_index]
    first, second = GEGENBAUER_SYMBOLS[meson_index]
    return gegenbauer_basis_expression(0, variable) + first * gegenbauer_basis_expression(1, variable) + second * gegenbauer_basis_expression(2, variable)


def endpoint_only_fractions(expression: sp.Expr):
    """Momentum fractions whose dependence in the denominator is only through x_i and x_i - 1."""
    denominator = sp.denom(sp.together(expression))
    simple = []
    for meson_index, variable in enumerate(SYMBOL_X):
        factors = sp.factor_list(denominator)[1]
        if all(sp.Poly(factor, variable).degree() <= 0 or sp.expand(factor - variable) == 0 or sp.expand(factor - (variable - 1)) == 0 or sp.expand(factor - (1 - variable)) == 0 for factor, _ in factors):
            simple.append(meson_index)
    return simple


def exact_reduction(expression: sp.Expr):
    """Integrate exactly over every end-point-only fraction, weighted by its symbolic amplitude.

    Returns (reduced expression, list of fractions still to be integrated).  The remaining fractions
    carry no amplitude factor yet.
    """
    simple = endpoint_only_fractions(expression)
    reduced = expression
    for meson_index in simple:
        variable = SYMBOL_X[meson_index]
        integrand = sp.cancel(sp.together(reduced * symbolic_distribution_amplitude(meson_index)))
        numerator, denominator = sp.fraction(integrand)
        assert sp.Poly(denominator, variable).degree() == 0
        polynomial = sp.Poly(sp.expand(numerator), variable)
        integral = sum(coefficient / (power[0] + 1) for power, coefficient in zip(polynomial.monoms(), polynomial.coeffs()))
        reduced = sp.together(integral / denominator)
    remaining = [index for index in range(3) if index not in simple]
    return reduced, remaining


def reduced_numerical_value(reduced, remaining, invariants, coefficient_vectors, number_of_points):
    """Quadrature over the remaining fractions of an exactly reduced expression (alpha_s = f_a = 1)."""
    substitution = {SYMBOL_S12: invariants[0], SYMBOL_S13: invariants[1], SYMBOL_S23: invariants[2], hard.SYMBOL_ALPHA_S: 1, hard.SYMBOL_F_A: 1}
    for meson_index in range(3):
        substitution[GEGENBAUER_SYMBOLS[meson_index][0]] = coefficient_vectors[meson_index][1]
        substitution[GEGENBAUER_SYMBOLS[meson_index][1]] = coefficient_vectors[meson_index][2]
    expression = sp.nsimplify(0) + reduced.subs(substitution)
    if not remaining:
        return complex(sp.N(expression, 30))
    variables = [SYMBOL_X[index] for index in remaining] + [SYMBOL_X_COMPLEMENT[index] for index in remaining]
    stable = stable_diagram_expression(expression)
    function = sp.lambdify(variables, stable, "numpy")
    nodes, complements, weights = smoothed_nodes_with_complement(number_of_points)
    basis = gegenbauer_basis_functions()
    grid = np.meshgrid(*([nodes] * len(remaining)), indexing="ij")
    complement_grid = np.meshgrid(*([complements] * len(remaining)), indexing="ij")
    weight = 1.0
    for axis, index in enumerate(remaining):
        amplitude_values = weights * sum(coefficient_vectors[index][n] * basis[n](nodes) for n in range(MAXIMUM_GEGENBAUER_INDEX + 1))
        shape = [1] * len(remaining)
        shape[axis] = len(nodes)
        weight = weight * amplitude_values.reshape(shape)
    return complex(np.sum(weight * np.asarray(function(*grid, *complement_grid), dtype=complex)))


def direct_numerical_value(expression, invariants, coefficient_vectors, number_of_points):
    """Full three-dimensional quadrature of one diagram expression with the given amplitudes."""
    substituted = expression.subs({SYMBOL_S12: invariants[0], SYMBOL_S13: invariants[1], SYMBOL_S23: invariants[2], hard.SYMBOL_ALPHA_S: 1, hard.SYMBOL_F_A: 1})
    function = sp.lambdify(SYMBOL_X + SYMBOL_X_COMPLEMENT, stable_diagram_expression(substituted), "numpy")
    nodes, complements, weights = smoothed_nodes_with_complement(number_of_points)
    basis = gegenbauer_basis_functions()
    amplitude_values = [weights * sum(coefficient_vectors[m][n] * basis[n](nodes) for n in range(MAXIMUM_GEGENBAUER_INDEX + 1)) for m in range(3)]
    grid = np.meshgrid(nodes, nodes, nodes, indexing="ij")
    complement_grid = np.meshgrid(complements, complements, complements, indexing="ij")
    values = np.asarray(function(*grid, *complement_grid), dtype=complex)
    return complex(np.einsum("ijk,i,j,k->", values, *amplitude_values))


# ---------------------------------------------------------------------------
# Soft sub-system: weight of the Dalitz regions with a small s_ij / m_a^2 (massless kinematics)
# ---------------------------------------------------------------------------
def dalitz_region_integrals(channel, parameters: ConvolutionParameters, lower_cut: float, cut: float, number_of_nodes: int = 8):
    """int |M|^2 ds12 ds23 / m_a^4 over the massless Dalitz triangle, split by min(s_ij)/m_a^2.

    Returns (integral over lower_cut < min y < cut, integral over min y > cut), with y_ij = s_ij/m_a^2.
    Each of the three sub-regions (y_12, y_13 or y_23 smallest) is mapped to y in [lower, 1/3]
    (logarithmic Gauss-Legendre variable) and the second variable in [y, 1 - 2y] (linear).
    """
    mass_squared = parameters.alp_mass**2
    nodes, weights = np.polynomial.legendre.leggauss(number_of_nodes)

    def piece(lowest, highest):
        total = 0.0
        log_low, log_high = math.log(lowest), math.log(highest)
        for smallest in range(3):
            for u, wu in zip(nodes, weights):
                y_small = math.exp(log_low + (log_high - log_low) * (u + 1) / 2)
                jacobian_small = y_small * (log_high - log_low) / 2
                low, high = y_small, 1 - 2 * y_small
                for v, wv in zip(nodes, weights):
                    y_other = low + (high - low) * (v + 1) / 2
                    y_last = 1 - y_small - y_other
                    if smallest == 0:
                        y12, y23 = y_small, y_other
                    elif smallest == 2:
                        y23, y12 = y_small, y_other
                    else:
                        y12, y23 = y_other, y_last
                    value = amplitude(channel, y12 * mass_squared, y23 * mass_squared, parameters)
                    total += wu * wv * jacobian_small * (high - low) / 2 * abs(value) ** 2
        return total

    return piece(lower_cut, cut), piece(cut, 1.0 / 3.0)


# ---------------------------------------------------------------------------
# Main derivation
# ---------------------------------------------------------------------------
SYMMETRIC_POINT = (1.0, 1.0, 1.0)  # s_12 = s_13 = s_23 = m_a^2/3 with m_a^2 = 3 (as in the T_H record)
ASYMMETRIC_FRACTIONS = (0.5, 0.2)  # (s_12, s_23)/m_a^2 used for channel tables
REFERENCE_ALPHA_S = 1.0  # tables are given per unit alpha_s^3, c_GA and 1/f_a (no value of alpha_s is chosen)
CENTRAL_ISOSPIN_SET = "Alda:2026nrd fit"  # reproduces the generators lambda_P of Alda:2026nrd
CHANNELS = {
    "K+ K- pi0": ("K+", "K-", "pi0"),
    "K0 K0bar pi0": ("K0", "K0bar", "pi0"),
    "K+ K0bar pi-": ("K+", "K0bar", "pi-"),
    "eta pi+ pi-": ("eta", "pi+", "pi-"),
    "eta pi0 pi0": ("eta", "pi0", "pi0"),
    "eta' eta' eta'": ("eta'", "eta'", "eta'"),
    "pi0 pi+ pi-": ("pi0", "pi+", "pi-"),
    "pi0 pi0 pi0": ("pi0", "pi0", "pi0"),
    "eta eta pi0": ("eta", "eta", "pi0"),
    "eta eta' pi0": ("eta", "eta'", "pi0"),
    "pi+ pi0 pi0": ("pi+", "pi0", "pi0"),
    "K+ pi- pi0": ("K+", "pi-", "pi0"),
}


def central_parameters(input_set: str, alp_mass: float, number_of_points: int, isospin_set: str = CENTRAL_ISOSPIN_SET,
                       charged_pion_odd_moments: dict | None = None, **overrides) -> ConvolutionParameters:
    """Sourced inputs only: Gegenbauer set, isospin-breaking set, a_1(pi+) = 0 unless given (isospin-limit value)."""
    return parameters_from_input_set(input_set, REFERENCE_ALPHA_S, alp_mass, ISOSPIN_BREAKING_INPUT_SETS[isospin_set],
                                     charged_pion_odd_moments or {}, number_of_points=number_of_points, **overrides)


def uniform_second_moment(second: float) -> dict:
    """The same a_2 for every meson and flavour component, no odd moments."""
    components = {flavour: {2: second} for flavour in FLAVOUR_LABELS}
    return {"pi+": {2: second}, "K+": {2: second}, "K0": {2: second}, "eta_light": {2: second}, "eta_strange": {2: second},
            **{name: {flavour: dict(moments) for flavour, moments in components.items()} for name in NEUTRAL_GENERATOR_NAMES}}


def pair_point(pair, small_fraction):
    """(y_12, y_23) with y_ij = small_fraction for the given pair and the two other y equal (massless)."""
    other = (1 - small_fraction) / 2
    values = {(0, 1): (small_fraction, other), (0, 2): (other, other), (1, 2): (other, small_fraction)}
    return values[pair]


def edge_products(channel, parameters: ConvolutionParameters, pair, small_fractions):
    """{y: (y M, y error)} with y = s_ij/m_a^2 for the pair, the two other invariants equal."""
    mass_squared = parameters.alp_mass**2
    products = {}
    for small in small_fractions:
        y12, y23 = pair_point(pair, small)
        value, error = amplitude_with_error(channel, y12 * mass_squared, y23 * mass_squared, parameters)
        products[small] = (small * value.real, small * error)
    return products


def three_pion_coefficients(input_set: str, isospin_set: str, fractions, number_of_points: int, alp_mass: float = 1.0):
    """(M_0, M_1, M_2) of M(pi0 pi+ pi-) = M_0 + a M_1 + a^2 M_2, a = a_1(pi+), at (y_12, y_23) = fractions.

    The amplitude is a polynomial of degree two in a (a enters the pi+ and the pi- DA), so the three
    evaluations at a = 0, +1, -1 give the coefficients exactly.
    """
    values = {}
    for first_moment in (0.0, 1.0, -1.0):
        parameters = central_parameters(input_set, alp_mass, number_of_points, isospin_set, {1: first_moment})
        values[first_moment] = amplitude(CHANNELS["pi0 pi+ pi-"], fractions[0] * alp_mass**2, fractions[1] * alp_mass**2, parameters).real
    return values[0.0], (values[1.0] - values[-1.0]) / 2, (values[1.0] + values[-1.0]) / 2 - values[0.0]


def derive(verbose: bool = True, flow_sum_corners: bool = True):
    say = print if verbose else (lambda *args, **keywords: None)
    results = {}
    start = time.time()

    say("Step 1. Inputs (GeV, f_pi = 93 MeV convention)")
    say(f"  f_pi = {PION_DECAY_CONSTANT} (Alda:2026nrd); f_K = 0.160/sqrt(2) = {KAON_DECAY_CONSTANT:.5f} (Ball:2006wn)")
    say(f"  f_q/f_pi = {ETA_LIGHT_DECAY_CONSTANT_RATIO}, f_s/f_pi = {ETA_STRANGE_DECAY_CONSTANT_RATIO}, phi = {ETA_MIXING_ANGLE_DEGREES} deg (Feldmann:1998vh)")
    for name, data in GEGENBAUER_INPUT_SETS.items():
        say(f"  {name}: pion {data['pion']}, kaon {data['kaon']}")
    say(f"  B_0 = (B_0 m_s)_Alda / m_s^FLAG = {CONDENSATE_PARAMETER_FROM_ALDA_AND_FLAG:.5f} GeV; m_0^2 = {ALDA_FIT_SINGLET_MASS_SQUARED} GeV^2 (Alda:2026nrd)")
    generator_table = {}
    for set_name, inputs in ISOSPIN_BREAKING_INPUT_SETS.items():
        products = [inputs["condensate_parameter"] * inputs[key] for key in ("up_quark_mass", "down_quark_mass", "strange_quark_mass")]
        generator_table[set_name] = numerical_physical_generators(*products, inputs["singlet_mass_squared"])
        say(f"  [{set_name}] m_u = {inputs['up_quark_mass'] * 1e3:.4f} MeV, m_d = {inputs['down_quark_mass'] * 1e3:.4f} MeV, "
            f"m_s = {inputs['strange_quark_mass'] * 1e3:.2f} MeV; B_0 m_q = {[round(p * 1e6, 1) for p in products]} MeV^2")
        for name, (mass, entries) in generator_table[set_name].items():
            say(f"      lambda_{name} = diag({entries[0]:+.5f}, {entries[1]:+.5f}, {entries[2]:+.5f}), m = {mass * 1e3:.2f} MeV")
    results["neutral_generators"] = generator_table
    triple = derive_triple_product_of_generators()
    results["triple_product"] = triple
    if verbose:
        show("  sum_q prod_P 1/(m_P^2 - chi_q), chi_q = 2 B_0 m_q (entries of lambda_P up to normalization)", triple["triple_sum"])
        show("  partial fractions in the eigenvalues (difference to the sum above simplifies to)", triple["identity_difference"])
        show("  after the secular equation sum_q 1/(m_P^2 - chi_q) = N_f/m_0^2", triple["after_secular_equation"])
        show("  result: sum_q (lambda_pi0)_qq (lambda_eta)_qq (lambda_eta')_qq", triple["result"])
    numerical_triple = {}
    for set_name, table_entries in generator_table.items():
        numerical_triple[set_name] = float(np.sum(table_entries["pi0"][1] * table_entries["eta"][1] * table_entries["eta'"][1]))
    results["numerical_triple_product"] = numerical_triple
    say(f"  numerical sum_q (lambda_pi0 lambda_eta lambda_eta')_qq: {numerical_triple}")
    say("  so tr(omega_pi0 omega_eta omega_eta') = 0 and, by tr(lambda_P lambda_Q) = 2 delta_PQ, every word of eta eta' pi0 vanishes")
    say("  when all flavour components share one DA shape and one decay constant\n")
    variable = sp.Symbol("x")
    for n in range(MAXIMUM_GEGENBAUER_INDEX + 1):
        show(f"  basis function b_{n}(x) = 6x(1-x) C_{n}^(3/2)(2x-1)", gegenbauer_basis_expression(n, variable)) if verbose else None
    exponent = leading_log_evolution_exponent(2, 3)
    results["evolution_exponent_n2_nf3"] = exponent
    show("  leading-log exponent gamma_2/(2 beta_0) for N_f = 3", exponent) if verbose else None

    say("Step 2. T_sigma from derive_alp_pqcd_three_pseudoscalar_hard_scattering.py (Feynman gauge, gauge-independent sum)")
    counts = {hard.FLOW_NAMES[flow]: len(expressions) for flow, expressions in diagram_expressions().items()}
    results["diagram_counts"] = counts
    say(f"  nonzero diagrams per flow: {counts}  ({time.time() - start:.0f} s)\n")

    say("Step 3. Exact reduction over momentum fractions that enter a diagram only through x_i and 1 - x_i")
    reductions = {}
    for flow in [(1, 2, 0), (0, 2, 1)]:
        for index, expression in enumerate(diagram_expressions()[flow]):
            reduced, remaining = exact_reduction(expression)
            reductions[(flow, index)] = (reduced, remaining)
        dimension_counts = {d: sum(1 for (f, _), (_, r) in reductions.items() if f == flow and len(r) == d) for d in range(4)}
        say(f"  flow {hard.FLOW_NAMES[flow]}: number of diagrams left with 0, 1, 2, 3 integrations: {dimension_counts}")
    results["reductions"] = reductions
    fully_exact = [key for key, (reduced, remaining) in reductions.items() if not remaining]
    for key in fully_exact:
        show(f"  fully exact: flow {hard.FLOW_NAMES[key[0]]}, diagram {key[1] + 1} (ALP-three-gluon vertex), int [dx] phi phi phi T / c_GA", sp.factor(reductions[key][0])) if verbose else None
    say()

    say("Step 4. Convergence with the asymptotic amplitude at s_12 = s_13 = s_23 = m_a^2/3 (m_a^2 = 3)")
    asymptotic = [coefficient_vector({})] * 3
    convergence = {}
    for flow in [(1, 2, 0), (0, 2, 1)]:
        values = {points: 3 * reduced_flow_integral(flow, SYMMETRIC_POINT, asymptotic, points) for points in (16, 32, 64, 96)}
        convergence[flow] = values
        say(f"  m_a^2 f_a/(alpha_s^3 c_GA) int phi phi phi T_{hard.FLOW_NAMES[flow]}: " + ", ".join(f"N={n}: {v:.8f}" for n, v in values.items()))
    results["convergence"] = convergence
    say("  T_H record (plain Gauss-Legendre): -1257.50 and -110.3 (slower convergence there)\n")

    say("Step 5. Exact reduction against full quadrature (diagram by diagram, Gegenbauer amplitudes)")
    test_invariants = (0.9, 1.4, 0.7)
    test_vectors = [coefficient_vector({1: 0.05, 2: 0.17}), coefficient_vector({2: 0.116}), coefficient_vector({1: -0.0525, 2: 0.106})]
    comparison = []
    for (flow, index), (reduced, remaining) in reductions.items():
        if len(remaining) == 3:
            continue
        exact_value = reduced_numerical_value(reduced, remaining, test_invariants, test_vectors, 96)
        direct_value = direct_numerical_value(diagram_expressions()[flow][index], test_invariants, test_vectors, 96)
        comparison.append((hard.FLOW_NAMES[flow], index + 1, len(remaining), exact_value.real, direct_value.real))
    worst = max(abs(c[3] - c[4]) / max(abs(c[3]), 1e-30) for c in comparison)
    results["reduction_comparison"] = comparison
    results["reduction_worst_relative_difference"] = worst
    say(f"  {len(comparison)} diagrams compared at (2p1p2, 2p1p3, 2p2p3) = {test_invariants} GeV^2; largest relative difference {worst:.2e}\n")

    say("Step 6. Flat amplitude phi = 1: integral over [delta, 1 - delta]^3 (end-point divergence)")
    if flow_sum_corners:
        corner_powers = {}
        for flow in [(1, 2, 0), (0, 2, 1)]:
            numerator, common = hard.flow_sum(hard.diagram_terms(flow, gauge="feynman"))
            powers = hard.endpoint_singularity_power(numerator, common, hard.REFERENCE_INVARIANTS)
            corner_powers[flow] = powers
            say(f"  flow {hard.FLOW_NAMES[flow]}: largest p - k = {max(p - len(c) for c, p in powers.items())}, "
                f"corners with p - k = 1: {[tuple(f'x{m + 1}->{e}' for m, e in c) for c, p in powers.items() if p - len(c) == 1]}")
        results["flow_corner_powers"] = corner_powers
        say("  flat amplitude: a corner with k fractions converges iff p < k; p = k gives a logarithm, p = k + 1 a power 1/delta")
    flat = {}
    for flow in [(1, 2, 0), (0, 2, 1)]:
        flat[flow] = {}
        for delta in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
            tensors, errors = integral_tensors_with_error(SYMMETRIC_POINT, 128, basis_functions=(flat_distribution_amplitude,), lower=delta, flows=(flow,))
            flat[flow][delta] = (3 * float(np.real(tensors[flow][0, 0, 0])), 3 * float(errors[flow][0, 0, 0]))
        say(f"  flow {hard.FLOW_NAMES[flow]} (times m_a^2 f_a/(alpha_s^3 c_GA)): "
            + ", ".join(f"delta={d:g}: I={v:.6g} (err {e:.1g}), delta*I={d * v:.5g}" for d, (v, e) in flat[flow].items()))
    results["flat"] = flat
    say("  single trace: delta*I tends to a constant (1/delta divergence); transposition: delta*I grows by about 9 per decade (log(1/delta)/delta)")
    gegenbauer_cut = {}
    for delta in (1e-2, 1e-3, 1e-4, 1e-5, 0.0):
        tensors = integral_tensors(SYMMETRIC_POINT, 96, basis_functions=(gegenbauer_basis_functions()[0],), lower=delta, flows=((1, 2, 0),))
        gegenbauer_cut[delta] = 3 * float(np.real(tensors[(1, 2, 0)][0, 0, 0]))
    results["asymptotic_with_cut"] = gegenbauer_cut
    say("  asymptotic amplitude with the same cut, flow (2,3,1): " + ", ".join(f"delta={d:g}: {v:.8f}" for d, v in gegenbauer_cut.items()) + "\n")

    say("Step 7. Channel amplitudes: (m_a^2 f_a/(alpha_s^3 c_GA)) M, massless mesons, (s_12, s_23)/m_a^2 = (1/3, 1/3) and (0.5, 0.2)")
    say(f"  isospin-breaking inputs: {CENTRAL_ISOSPIN_SET}; a_1(pi+) = 0 (isospin-limit value, no source)")
    table = {}
    for input_set in GEGENBAUER_INPUT_SETS:
        parameters = central_parameters(input_set, alp_mass=1.0, number_of_points=64)
        for label, channel in CHANNELS.items():
            row = []
            for fractions in ((1 / 3, 1 / 3), ASYMMETRIC_FRACTIONS):
                value, error = amplitude_with_error(channel, fractions[0], fractions[1], parameters)
                row.append((value.real, error))
            table[(input_set, label)] = row
            say(f"  [{input_set}] {label}: " + "; ".join(f"{v:+.6e} (quadrature error {e:.1e})" for v, e in row) + "  GeV^3")
    results["channel_table"] = table
    eta_scheme_comparison = {}
    for label in ("eta pi+ pi-", "eta pi0 pi0", "eta' eta' eta'", "eta eta pi0"):
        parameters = central_parameters("Ball:2006wn, mu = 2 GeV", alp_mass=1.0, number_of_points=64, eta_scheme="quark-flavour basis")
        eta_scheme_comparison[label] = amplitude(CHANNELS[label], ASYMMETRIC_FRACTIONS[0], ASYMMETRIC_FRACTIONS[1], parameters).real
        say(f"  [Ball:2006wn, mu = 2 GeV; eta, eta' in the quark-flavour basis of Feldmann:1998vh] {label} at (0.5, 0.2): {eta_scheme_comparison[label]:+.6e} GeV^3")
    results["eta_scheme_comparison"] = eta_scheme_comparison
    say("  (values are M m_a^2 f_a/(alpha_s^3 c_GA) and carry the product of the three decay constants, GeV^3)\n")

    say("Step 8. Dependence on a_2 (all mesons and flavour components share a_2, a_1^K = 0), K+ K- pi0 and eta pi+ pi- at (0.5, 0.2)")
    sensitivity = {}
    for label in ("K+ K- pi0", "eta pi+ pi-"):
        values = {}
        for second in (0.0, 0.106, 0.116, 0.17, 0.25, 0.40):
            parameters = central_parameters("asymptotic", alp_mass=1.0, number_of_points=64)
            parameters.gegenbauer = uniform_second_moment(second)
            values[second] = amplitude(CHANNELS[label], ASYMMETRIC_FRACTIONS[0], ASYMMETRIC_FRACTIONS[1], parameters).real
        sensitivity[label] = values
        say(f"  {label}: " + ", ".join(f"a_2={a:g}: ratio to asymptotic {v / values[0.0]:.4f}" for a, v in values.items()))
    results["a2_sensitivity"] = sensitivity
    say()

    say("Step 9. Scaling with m_a at fixed s_ij/m_a^2 and alpha_s (counting rule M ~ m_a^{4-N}, N = 6)")
    scaling = {}
    for label in ("K+ K- pi0", "pi0 pi+ pi-"):
        scaling[label] = {}
        for mass in (2.0, 4.0, 8.0):
            parameters = central_parameters("Ball:2006wn, mu = 2 GeV", alp_mass=mass, number_of_points=48)
            scaling[label][mass] = amplitude(CHANNELS[label], 0.5 * mass**2, 0.2 * mass**2, parameters).real
        slope = math.log(abs(scaling[label][8.0] / scaling[label][2.0])) / math.log(4.0)
        results.setdefault("scaling_slope", {})[label] = slope
        say(f"  {label} values {scaling[label]}; slope d ln|M| / d ln m_a = {slope:.10f}")
    say()

    say("Step 10. Small invariant mass of two mesons: y_ij M for y_ij = s_ij/m_a^2 -> 0, the other two invariants equal")
    edge = {}
    parameters = central_parameters("Ball:2006wn, mu = 2 GeV", alp_mass=1.0, number_of_points=96)
    for label in ("pi0 pi+ pi-", "pi0 pi0 pi0", "K+ K- pi0", "K+ K0bar pi-", "eta pi+ pi-"):
        for pair in hard.MESON_PAIRS:
            edge[(label, pair)] = edge_products(CHANNELS[label], parameters, pair, (1e-2, 1e-3, 1e-4))
            names = CHANNELS[label]
            say(f"  {label}, pair ({names[pair[0]]}, {names[pair[1]]}): " + ", ".join(f"y={y:g}: y M={v:+.5e} (err {e:.1e})" for y, (v, e) in edge[(label, pair)].items()))
    results["edge"] = edge
    say("  y M tends to a nonzero constant for every pair: simple pole 1/s_ij in all three pairs (flows of Step 13 of the T_H script)")
    soft = {}
    parameters = central_parameters("Ball:2006wn, mu = 2 GeV", alp_mass=1.0, number_of_points=32)
    for label in ("K+ K- pi0", "eta pi+ pi-", "pi0 pi+ pi-"):
        soft[label] = {}
        for lower_cut, cut in ((0.05, 0.1), (0.01, 0.1), (0.001, 0.1)):
            inside, outside = dalitz_region_integrals(CHANNELS[label], parameters, lower_cut, cut, number_of_nodes=6)
            soft[label][(lower_cut, cut)] = (inside, outside, inside / (inside + outside))
            say(f"  {label}: int |M|^2 over {lower_cut} < min y < {cut}: {inside:.4e}; over min y > {cut}: {outside:.4e}; fraction {inside / (inside + outside):.3f}")
    results["soft_fractions"] = soft
    say()

    say("Step 11. a -> pi0 pi+ pi- through c_GA without isospin symmetry: M = M_0 + a_1(pi+) M_1 + a_1(pi+)^2 M_2")
    say("  M_0: lambda_pi0 from the mass matrix (central value, all inputs sourced); M_1, M_2: coefficients of the")
    say("  conjectured a_1(pi+) (no source, no value assigned).  Units: M m_a^2 f_a/(alpha_s^3 c_GA) in GeV^3.")
    three_pion = {}
    for set_name in ISOSPIN_BREAKING_INPUT_SETS:
        for input_set in ("asymptotic", "Ball:2006wn, mu = 2 GeV", "RQCD:2019osh, mu = 2 GeV"):
            for fractions in ((1 / 3, 1 / 3), ASYMMETRIC_FRACTIONS, (0.2, 0.5)):
                coefficients = three_pion_coefficients(input_set, set_name, fractions, number_of_points=64)
                three_pion[(set_name, input_set, fractions)] = coefficients
                say(f"  [{set_name}; {input_set}] (y_12, y_23) = ({fractions[0]:.3g}, {fractions[1]:.3g}): "
                    f"M_0 = {coefficients[0]:+.5e}, M_1 = {coefficients[1]:+.5e}, M_2 = {coefficients[2]:+.5e}")
    results["three_pion"] = three_pion
    reference = amplitude(CHANNELS["K+ K- pi0"], ASYMMETRIC_FRACTIONS[0], ASYMMETRIC_FRACTIONS[1], central_parameters("Ball:2006wn, mu = 2 GeV", alp_mass=1.0, number_of_points=64)).real
    central = three_pion[(CENTRAL_ISOSPIN_SET, "Ball:2006wn, mu = 2 GeV", ASYMMETRIC_FRACTIONS)][0]
    results["three_pion_over_kaon"] = central / reference
    say(f"  ratio M_0(pi0 pi+ pi-)/M(K+ K- pi0) at (0.5, 0.2), Ball:2006wn 2 GeV, {CENTRAL_ISOSPIN_SET}: {central / reference:+.4e}")
    limit = {}
    for difference in (0.0, 1e-4, 0.5e-4):
        inputs = dict(ISOSPIN_BREAKING_INPUT_SETS[CENTRAL_ISOSPIN_SET])
        average = 0.5 * (inputs["up_quark_mass"] + inputs["down_quark_mass"])
        inputs["up_quark_mass"], inputs["down_quark_mass"] = average - difference / 2, average + difference / 2
        parameters = parameters_from_input_set("Ball:2006wn, mu = 2 GeV", REFERENCE_ALPHA_S, 1.0, inputs, {}, number_of_points=64)
        limit[difference] = amplitude(CHANNELS["pi0 pi+ pi-"], ASYMMETRIC_FRACTIONS[0], ASYMMETRIC_FRACTIONS[1], parameters).real
    results["three_pion_limit"] = limit
    say("  limit m_d - m_u -> 0 at fixed (m_u + m_d)/2: " + ", ".join(f"m_d - m_u = {d * 1e3:g} MeV: M = {v:+.4e}" for d, v in limit.items()))
    say(f"\nTotal run time {time.time() - start:.0f} s")
    return results


if __name__ == "__main__":
    derive(flow_sum_corners="--skip-flow-sums" not in sys.argv)
