"""Symbolic mapping of Kampf:2011ty odd-parity RChT operators onto the doubly virtual ALP TFF.

Invocation:
    .venv/bin/python scripts/derive_alp_kampf_tff_mapping.py
    .venv/bin/python scripts/derive_alp_kampf_tff_mapping.py --test

Inputs and provenance:
    - memory/extracts/Alda:2026nrd/appendix-a-expansion.md
    - memory/extracts/Alda:2026nrd/neutral-meson-generators.md
    - memory/alp/lepton-pair/alp-doubly-virtual-tff.md
    - memory/extracts/Kampf:2011ty/conventions-and-odd-basis.md
    - memory/extracts/Kampf:2011ty/short-distance-constraints-and-couplings.md
    - memory/extracts/Kampf:2011ty/pion-transition-form-factor.md
    - memory/extracts/Roig:2013baa/anomalous-rcht-bases-and-double-trace.md
    - memory/extracts/Roig:2013baa/tff-correlator-compatibility.md
    - memory/rcht/odd-parity/levi-civita-convention.md

Conventions and units:
    - Natural units, energy/mass in GeV, metric g = diag(+1, -1, -1, -1).
    - Repository canonical Levi-Civita orientation: epsilon^{0123} = +1,
      hence epsilon_{0123} = -1 (Bauer:2020jbp).
    - Source orientation of Kampf:2011ty and Ruiz-Femenia:2003jdx:
      epsilon_{0123}^{source} = +1, hence kappa_i^{X,canon} = -kappa_i^{X,source},
      c_i^{canon} = -c_i^{source}, d_i^{canon} = -d_i^{source}; even parameters
      (F, F_V, G_V, d_m, d_{m0}, M_V, M_i, M_{P_k}) are unchanged.
    - All-incoming momenta p + q_1 + q_2 = 0 with p^2 = m_a^2, q_1^2 = s_1,
      q_2^2 = s_2, and Fourier rule d_mu -> i k_mu.
    - Unnormalized scalar TFF convention (Messerli:2025rnv Eq. (9)):
      i M = i e^2 R F_{a gamma* gamma*}(s_1, s_2), where
      R = epsilon_{mu nu rho sigma} eps_1^mu eps_2^nu q_1^rho q_2^sigma,
      E = epsilon_{mu nu rho sigma} q_1^mu eps_1^nu q_2^rho eps_2^sigma = -R.
    - Independent diagonal no-mixing ALP sources (U_a, Y_a, widehat{c}_gamma)
      of Alda:2026nrd obeying the LO U(3) equation of motion
      Y_a + 2 m_a^2 U_a - 2 Z_a 1 = 0 (nabla^mu u_mu = (i/2) chi_- - i a Z_a 1).
    - U(3) vs SU(3) EOM consistency: Kampf:2011ty eliminated nabla^mu u_mu from
      Ruiz-Femenia:2003jdx's O_{VJP}^1 and O_{VVP}^1 via the SU(3) octet EOM
      nabla^mu u_mu = (i/2)(chi_- - <chi_->/N_F), shifting O(N_C) terms into
      O_{14}^V and O_2^{VV}. In U(3) nonet ChPT (Alda:2026nrd), those two
      EOM-reduced single-trace vector operators must carry
      chi_-^{EOM} = -2 i nabla^mu u_mu = +2 i m_a^2 a U_a (i.e. Y_a^{EOM} = -2 m_a^2 U_a
      = Y_a - 2 Z_a 1), while the genuine quark-mass spurion chi_- = -i a Y_a is
      retained in excited-pseudoscalar mixing i d_m <P chi_-> + i (d_{m0}/N_F)<P><chi_->
      and in optional OZI double-trace operators O_{13}^V, O_1^{VV}.
    - Tree level, leading electromagnetic order, stable neutral vector poles
      W_i(s) = R_i / (M_i^2 - s), and tree-level excited pseudoscalar P exchange.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import permutations
import sys
import unittest
import numpy as np
import sympy as sp

import derive_alp_doubly_virtual_tff as legacy_tff
import derive_radiative_tff_amplitude as legacy_tensor


# ---------------------------------------------------------------------------
# Symbols and kinematics
# ---------------------------------------------------------------------------

METRIC = (1, -1, -1, -1)
EPS_PERMS = [(idx, sp.LeviCivita(*idx)) for idx in permutations(range(4))]

m_a, s1, s2, p_z = sp.symbols("m_a s_1 s_2 b", real=True)
f_a, F, F_V, M_V, N_C, N_F = sp.symbols("f_a F F_V M_V N_C N_F", positive=True)
d_m, d_m0 = sp.symbols("d_m d_{m0}", real=True)
delta_BL, delta_A = sp.symbols(r"\delta_{\mathrm{BL}} \delta_A", real=True)
c_gamma_hat = sp.Symbol(r"\widehat{c}_\gamma", real=True)
c_gamma_uv = sp.Symbol(r"c_\gamma", real=True)
Z_a = sp.Symbol("Z_a", real=True)

# Canonical Kampf:2011ty odd-intrinsic-parity couplings (epsilon^{0123} = +1)
kappa_12_V = sp.Symbol(r"\kappa_{12}^{V}", real=True)
kappa_13_V = sp.Symbol(r"\kappa_{13}^{V}", real=True)
kappa_14_V = sp.Symbol(r"\kappa_{14}^{V}", real=True)
kappa_16_V = sp.Symbol(r"\kappa_{16}^{V}", real=True)
kappa_17_V = sp.Symbol(r"\kappa_{17}^{V}", real=True)
kappa_1_VV = sp.Symbol(r"\kappa_{1}^{VV}", real=True)
kappa_2_VV = sp.Symbol(r"\kappa_{2}^{VV}", real=True)
kappa_3_VV = sp.Symbol(r"\kappa_{3}^{VV}", real=True)
kappa_4_VV = sp.Symbol(r"\kappa_{4}^{VV}", real=True)
kappa_3_PV = sp.Symbol(r"\kappa_{3}^{PV}", real=True)
kappa_5_P = sp.Symbol(r"\kappa_{5}^{P}", real=True)
kappa_VVP = sp.Symbol(r"\kappa^{VVP}", real=True)

# Excited pseudoscalar masses (degenerate and channel-split)
M_P = sp.Symbol("M_P", positive=True)
M_P1, M_P2, M_P3 = sp.symbols("M_{P_1} M_{P_2} M_{P_3}", positive=True)

# Neutral vector masses, residues, and residue shifts
M_rho, M_omega, M_phi = sp.symbols(r"M_\rho M_\omega M_\phi", positive=True)
R_rho, R_omega, R_phi = sp.symbols(r"R_\rho R_\omega R_\phi", real=True)
dR_rho = sp.Symbol(r"\Delta R_\rho", real=True)
dR_omega = sp.Symbol(r"\Delta R_\omega", real=True)
dR_phi = sp.Symbol(r"\Delta R_\phi", real=True)
theta_V = sp.Symbol(r"\theta_V", real=True)

# Diagonal ALP source and excited-P response components
u_u = sp.Symbol("U_{a,u}", real=True)
u_d = sp.Symbol("U_{a,d}", real=True)
u_s = sp.Symbol("U_{a,s}", real=True)
y_u = sp.Symbol("Y_{a,u}", real=True)
y_d = sp.Symbol("Y_{a,d}", real=True)
y_s = sp.Symbol("Y_{a,s}", real=True)
p_u = sp.Symbol(r"\mathcal{P}_{a,u}", real=True)
p_d = sp.Symbol(r"\mathcal{P}_{a,d}", real=True)
p_s = sp.Symbol(r"\mathcal{P}_{a,s}", real=True)

# Kinematics in the ALP rest frame (all incoming: p + q1 + q2 = 0)
energy_1 = (m_a**2 + s1 - s2) / (2 * m_a)
Q1_VEC = sp.Matrix([energy_1, 0, 0, p_z])
Q2_VEC = sp.Matrix([m_a - energy_1, 0, 0, -p_z])
P_VEC = sp.Matrix([-m_a, 0, 0, 0])
EPS1_VEC = sp.Matrix([0, 1, 0, 0])
EPS2_VEC = sp.Matrix([0, 0, 1, 0])

CHARGE_MATRIX = sp.diag(sp.Rational(2, 3), -sp.Rational(1, 3), -sp.Rational(1, 3))


def show(label: str, expression: sp.Expr) -> None:
    """Print deterministic LaTeX with SymPy's standard renderer."""
    print(f"{label}:\n{sp.latex(expression)}\n")


def reduce_kinematics(expression: sp.Expr) -> sp.Expr:
    """Eliminate the spatial momentum b via b^2 = energy_1^2 - s_1."""
    return sp.factor(sp.cancel(sp.expand(expression).subs(p_z**2, energy_1**2 - s1)))


def field_strength_upper(momentum: sp.Matrix, polarization: sp.Matrix) -> sp.Matrix:
    """Contravariant photon field strength F^{mu nu} = i (q^mu eps^nu - q^nu eps^mu)."""
    return sp.I * (momentum * polarization.T - polarization * momentum.T)


def canonical_epsilon_sign(indices: tuple[int, int, int, int]) -> sp.Integer:
    """Lower-index canonical Levi-Civita tensor epsilon_{mu nu rho sigma} with epsilon^{0123}=+1."""
    return -sp.LeviCivita(*indices)


def source_epsilon_sign(indices: tuple[int, int, int, int]) -> sp.Integer:
    """Lower-index Kampf:2011ty Levi-Civita tensor epsilon_{mu nu rho sigma}^{source} with epsilon_{0123}=+1."""
    return sp.LeviCivita(*indices)


def reference_tensors(
    q1: sp.Matrix, q2: sp.Matrix, eps1: sp.Matrix, eps2: sp.Matrix, canonical: bool = True
) -> tuple[sp.Expr, sp.Expr]:
    """Compute R = eps_{mu nu rho sigma} eps1^mu eps2^nu q1^rho q2^sigma and E = eps(q1,eps1,q2,eps2)."""
    sign_fn = canonical_epsilon_sign if canonical else source_epsilon_sign
    tensor_R = sum(
        sign_fn((mu, nu, rho, sigma)) * eps1[mu] * eps2[nu] * q1[rho] * q2[sigma]
        for (mu, nu, rho, sigma), _ in EPS_PERMS
    )
    tensor_E = sum(
        sign_fn((mu, nu, rho, sigma)) * q1[mu] * eps1[nu] * q2[rho] * eps2[sigma]
        for (mu, nu, rho, sigma), _ in EPS_PERMS
    )
    return sp.expand(tensor_R), sp.expand(tensor_E)


# ---------------------------------------------------------------------------
# Section 1: Orientation conversion and Kampf:2011ty Eq. (35) constraints
# ---------------------------------------------------------------------------

def kampf_source_eq35_constraints() -> dict[sp.Symbol, sp.Expr]:
    """Kampf:2011ty Eq. (35) in the original source orientation epsilon_{0123}=+1."""
    k3_pv_src = sp.Symbol(r"\kappa_3^{PV,\mathrm{source}}", real=True)
    k12_v_src = sp.Symbol(r"\kappa_{12}^{V,\mathrm{source}}", real=True)
    k2_vv_src = (
        (F**2 + 16 * sp.sqrt(2) * d_m * F_V * k3_pv_src) / (32 * F_V**2)
        - N_C * M_V**2 / (512 * sp.pi**2 * F_V**2)
    )
    k3_vv_src = 8 * k2_vv_src - F**2 / (8 * F_V**2)
    return {
        sp.Symbol(r"\kappa_{14}^{V,\mathrm{source}}", real=True): N_C / (256 * sp.sqrt(2) * sp.pi**2 * F_V),
        sp.Symbol(r"\kappa_{16}^{V,\mathrm{source}}", real=True): (
            -N_C / (32 * sp.sqrt(2) * sp.pi**2 * F_V) - 2 * k12_v_src
        ),
        sp.Symbol(r"\kappa_{17}^{V,\mathrm{source}}", real=True): -N_C / (64 * sp.sqrt(2) * sp.pi**2 * F_V),
        sp.Symbol(r"\kappa_{5}^{P,\mathrm{source}}", real=True): sp.Integer(0),
        sp.Symbol(r"\kappa_{2}^{VV,\mathrm{source}}", real=True): sp.expand(k2_vv_src),
        sp.Symbol(r"\kappa_{3}^{VV,\mathrm{source}}", real=True): sp.expand(k3_vv_src),
    }


def kampf_canonical_eq35_constraints() -> dict[sp.Symbol, sp.Expr]:
    """Derive canonical Kampf:2011ty Eq. (35) by applying kappa^{canon} = -kappa^{source}."""
    source_map = kampf_source_eq35_constraints()
    source_to_canon_free = {
        sp.Symbol(r"\kappa_3^{PV,\mathrm{source}}", real=True): -kappa_3_PV,
        sp.Symbol(r"\kappa_{12}^{V,\mathrm{source}}", real=True): -kappa_12_V,
    }
    symbol_pairs = [
        (sp.Symbol(r"\kappa_{14}^{V,\mathrm{source}}", real=True), kappa_14_V),
        (sp.Symbol(r"\kappa_{16}^{V,\mathrm{source}}", real=True), kappa_16_V),
        (sp.Symbol(r"\kappa_{17}^{V,\mathrm{source}}", real=True), kappa_17_V),
        (sp.Symbol(r"\kappa_{5}^{P,\mathrm{source}}", real=True), kappa_5_P),
        (sp.Symbol(r"\kappa_{2}^{VV,\mathrm{source}}", real=True), kappa_2_VV),
        (sp.Symbol(r"\kappa_{3}^{VV,\mathrm{source}}", real=True), kappa_3_VV),
    ]
    return {
        canon_sym: sp.expand(-source_map[src_sym].subs(source_to_canon_free))
        for src_sym, canon_sym in symbol_pairs
    }


def kampf_canonical_bl_and_piprime() -> dict[sp.Symbol, sp.Expr]:
    """Canonical-orientation Brodsky-Lepage Eq. (54) and pi(1300) Eq. (74) parameterizations."""
    k3_pv_source = -F**2 / (32 * sp.sqrt(2) * d_m * F_V) * (1 + delta_BL)
    k_vvp_source = -F**2 * M_V**2 / (16 * d_m * F_V**2) * (1 + delta_A)
    return {
        kappa_3_PV: sp.expand(-k3_pv_source),
        kappa_VVP: sp.expand(-k_vvp_source),
    }


# ---------------------------------------------------------------------------
# Section 2: Explicit Lorentz contractions of Kampf:2011ty odd operators
# ---------------------------------------------------------------------------

def contract_kampf_single_vector_lorentz(
    q_vec: sp.Matrix,
    q_phot: sp.Matrix,
    eps_vec: sp.Matrix,
    eps_phot: sp.Matrix,
    p_alp: sp.Matrix,
    normalize: bool = True,
) -> dict[str, sp.Expr]:
    """Explicitly contract Kampf:2011ty single-vector operators in canonical epsilon^{0123}=+1."""
    F_v = field_strength_upper(q_vec, eps_vec)
    F_f = field_strength_upper(q_phot, eps_phot)
    u_up = sp.I * p_alp
    h_up = sp.I * (p_alp * u_up.T + u_up * p_alp.T)

    raw = {name: sp.Integer(0) for name in ("O12_V", "O13_V", "O14_V", "O16_V", "O17_V", "O3_PV")}
    for (mu, nu, alpha, beta), _ in EPS_PERMS:
        eps_val = canonical_epsilon_sign((mu, nu, alpha, beta))
        base_vf = eps_val * F_v[mu, nu] * F_f[alpha, beta]
        raw["O14_V"] += base_vf
        raw["O13_V"] += base_vf
        raw["O3_PV"] += base_vf

        # O12_V = eps_{mu nu alpha beta} <V^{mu nu} {f_+^{alpha rho}, h^{beta sigma}}> g_{rho sigma}
        for rho in range(4):
            raw["O12_V"] += eps_val * F_v[mu, nu] * F_f[alpha, rho] * h_up[beta, rho] * METRIC[rho]

        # O16_V = eps_{mu nu alpha beta} <V^{mu nu} {nabla^alpha f_+^{beta sigma}, u_sigma}>
        for sigma in range(4):
            raw["O16_V"] += (
                eps_val
                * F_v[mu, nu]
                * (sp.I * q_phot[alpha] * F_f[beta, sigma])
                * (METRIC[sigma] * u_up[sigma])
            )

        # O17_V = eps_{mu nu alpha beta} <V^{mu nu} {nabla_sigma f_+^{alpha sigma}, u^beta}>
        for sigma in range(4):
            raw["O17_V"] += (
                eps_val
                * F_v[mu, nu]
                * (sp.I * METRIC[sigma] * q_phot[sigma] * F_f[alpha, sigma])
                * u_up[beta]
            )

    if not normalize:
        return {k: sp.expand(v) for k, v in raw.items()}

    tensor_R, _ = reference_tensors(Q1_VEC, Q2_VEC, EPS1_VEC, EPS2_VEC, canonical=True)
    return {k: reduce_kinematics(v / tensor_R) for k, v in raw.items()}


def contract_kampf_two_vector_lorentz(
    q_first: sp.Matrix,
    q_second: sp.Matrix,
    eps_first: sp.Matrix,
    eps_second: sp.Matrix,
    p_alp: sp.Matrix,
    normalize: bool = True,
) -> dict[str, sp.Expr]:
    """Explicitly contract Kampf:2011ty two-vector operators for one ordered assignment (first, second)."""
    F_1 = field_strength_upper(q_first, eps_first)
    F_2 = field_strength_upper(q_second, eps_second)
    u_up = sp.I * p_alp

    raw = {name: sp.Integer(0) for name in ("O1_VV", "O2_VV", "O3_VV", "O4_VV", "O_VVP", "O5_P")}
    for (mu, nu, alpha, beta), _ in EPS_PERMS:
        eps_val = canonical_epsilon_sign((mu, nu, alpha, beta))
        base_vv = eps_val * F_1[mu, nu] * F_2[alpha, beta]
        raw["O1_VV"] += base_vv
        raw["O2_VV"] += base_vv
        raw["O_VVP"] += base_vv
        raw["O5_P"] += base_vv

        # O3_VV = eps_{mu nu alpha beta} <{nabla_sigma V^{mu nu}, V^{alpha sigma}} u^beta>
        for sigma in range(4):
            raw["O3_VV"] += (
                eps_val
                * (sp.I * METRIC[sigma] * q_first[sigma] * F_1[mu, nu])
                * F_2[alpha, sigma]
                * u_up[beta]
            )

        # O4_VV = eps_{mu nu alpha beta} <{nabla^beta V^{mu nu}, V^{alpha sigma}} u_sigma>
        for sigma in range(4):
            raw["O4_VV"] += (
                eps_val
                * (sp.I * q_first[beta] * F_1[mu, nu])
                * F_2[alpha, sigma]
                * (METRIC[sigma] * u_up[sigma])
            )

    if not normalize:
        return {k: sp.expand(v) for k, v in raw.items()}

    tensor_R, _ = reference_tensors(Q1_VEC, Q2_VEC, EPS1_VEC, EPS2_VEC, canonical=True)
    return {k: reduce_kinematics(v / tensor_R) for k, v in raw.items()}


@lru_cache(maxsize=1)
def standard_lorentz_contractions() -> tuple[dict[str, sp.Expr], dict[str, sp.Expr], dict[str, sp.Expr]]:
    """Cached normalized Lorentz contractions for standard (1,2) and (2,1) photon assignments."""
    v12 = contract_kampf_single_vector_lorentz(Q1_VEC, Q2_VEC, EPS1_VEC, EPS2_VEC, P_VEC)
    vv12 = contract_kampf_two_vector_lorentz(Q1_VEC, Q2_VEC, EPS1_VEC, EPS2_VEC, P_VEC)
    vv21 = contract_kampf_two_vector_lorentz(Q2_VEC, Q1_VEC, EPS2_VEC, EPS1_VEC, P_VEC)
    return v12, vv12, vv21


# ---------------------------------------------------------------------------
# Section 3: Tree-level excited pseudoscalar P response and amplitude assembly
# ---------------------------------------------------------------------------

def solve_excited_pseudoscalar_response() -> tuple[sp.Expr, sp.Expr]:
    """Solve the tree-level quadratic+linear excited pseudoscalar field equation for mode P_k."""
    P_k = sp.Symbol("P_k", real=True)
    M_Pk = sp.Symbol("M_{P_k}", positive=True)
    tr_Pk_Ya = sp.Symbol(r"\operatorname{tr}(T_{P_k} Y_a)", real=True)
    tr_Pk = sp.Symbol(r"\operatorname{tr}(T_{P_k})", real=True)
    tr_Ya = sp.Symbol(r"\operatorname{tr}(Y_a)", real=True)
    lagrangian_Pk = (
        -sp.Rational(1, 2) * (M_Pk**2 - m_a**2) * P_k**2
        + P_k * (d_m * tr_Pk_Ya + (d_m0 / N_F) * tr_Pk * tr_Ya)
    )
    solution_Pk = sp.solve(sp.diff(lagrangian_Pk, P_k), P_k)[0]
    return lagrangian_Pk, sp.cancel(solution_Pk)


def excited_pseudoscalar_matrix(
    Y_mat: sp.Matrix,
    P_generators: list[sp.Matrix],
    P_masses: list[sp.Expr],
    nf_value: sp.Expr = sp.Integer(3),
) -> sp.Matrix:
    """Construct the diagonal matrix P_a(m_a^2) = sum_k P_k(m_a^2) T_{P_k} from tree-level EOM."""
    tr_Y = sp.trace(Y_mat)
    result = sp.zeros(3, 3)
    for gen, mass in zip(P_generators, P_masses):
        num = sp.expand(d_m * sp.trace(gen * Y_mat) + (d_m0 / nf_value) * sp.trace(gen) * tr_Y)
        result += (num / (mass**2 - m_a**2)) * gen
    return result


def ordered_kampf_vertices(
    tr_Ti_Q_Ua: sp.Expr,
    tr_Ti_Q_Ya: sp.Expr,
    tr_Ti_Q: sp.Expr,
    tr_Ya: sp.Expr,
    tr_Ti_Q_Pa: sp.Expr,
    tr_Ti_Tj_Ua: sp.Expr,
    tr_Ti_Tj_Ya: sp.Expr,
    tr_Ti_Tj: sp.Expr,
    tr_Ti_Tj_Pa: sp.Expr,
    tr_Q2_Pa: sp.Expr,
    use_u3_eom: bool = True,
) -> dict[str, sp.Expr]:
    """Assemble the Kampf:2011ty scalar coefficients (in R convention) from explicit contractions.

    When use_u3_eom=True (the U(3)-consistent baseline for Alda:2026nrd), the EOM-reduced
    single-trace vector operators O_{14}^V and O_2^{VV} receive
    Y_a^{EOM} = -2 m_a^2 U_a (= i chi_-^{EOM} / a with chi_-^{EOM} = -2 i nabla^mu u_mu),
    whereas excited-P mixing (in P_a) and optional OZI double-trace operators O_{13}^V, O_1^{VV}
    retain the genuine quark-mass spurion Y_a.
    Setting use_u3_eom=False evaluates O_{14}^V and O_2^{VV} with bare Y_a as a diagnostic.
    """
    v12, vv12, vv21 = standard_lorentz_contractions()

    tr_Ti_Q_Y_vec = -2 * m_a**2 * tr_Ti_Q_Ua if use_u3_eom else tr_Ti_Q_Ya
    tr_Ti_Tj_Y_vec = -2 * m_a**2 * tr_Ti_Tj_Ua if use_u3_eom else tr_Ti_Tj_Ya

    pref_vf = -2 * sp.sqrt(2)
    single_vec_12 = sp.expand(
        pref_vf
        * (
            2 * tr_Ti_Q_Ua * (
                kappa_12_V * v12["O12_V"]
                + kappa_16_V * v12["O16_V"]
                + kappa_17_V * v12["O17_V"]
            )
            + 2 * tr_Ti_Q_Y_vec * kappa_14_V * v12["O14_V"]
            + tr_Ti_Q * tr_Ya * kappa_13_V * v12["O13_V"]
            + 2 * tr_Ti_Q_Pa * kappa_3_PV * v12["O3_PV"]
        )
    )

    pref_vv = sp.Integer(2)
    two_vec_12 = sp.expand(
        pref_vv
        * (
            2 * tr_Ti_Tj_Ua * (
                kappa_3_VV * (vv12["O3_VV"] + vv21["O3_VV"])
                + kappa_4_VV * (vv12["O4_VV"] + vv21["O4_VV"])
            )
            + 2 * tr_Ti_Tj_Y_vec * kappa_2_VV * (vv12["O2_VV"] + vv21["O2_VV"])
            + tr_Ti_Tj * tr_Ya * kappa_1_VV * (vv12["O1_VV"] + vv21["O1_VV"])
            + tr_Ti_Tj_Pa * kappa_VVP * (vv12["O_VVP"] + vv21["O_VVP"])
        )
    )

    direct_P = sp.expand(4 * 2 * tr_Q2_Pa * kappa_5_P * (vv12["O5_P"] + vv21["O5_P"]))

    return {
        "v12_lorentz": v12,
        "vv12_lorentz": vv12,
        "vv21_lorentz": vv21,
        "single_vector_coeff_W1": single_vec_12,
        "two_vector_coeff_W1W2": two_vec_12,
        "direct_P_scalar": direct_P,
    }


# ---------------------------------------------------------------------------
# Section 4: Exact algebraic dictionary to (c_i, d_i) in alp-doubly-virtual-tff.md
# ---------------------------------------------------------------------------

def derive_ruiz_femenia_dictionary(use_u3_eom: bool = True) -> dict[str, object]:
    """Compare Kampf:2011ty single/two-vector coefficients directly against derive_alp_doubly_virtual_tff.py."""
    tr_Ti_Q_Ua = sp.Symbol(r"\operatorname{tr}(T_i Q U_a)", real=True)
    tr_Ti_Q_Ya = sp.Symbol(r"\operatorname{tr}(T_i Q Y_a)", real=True)
    tr_Ti_Tj_Ua = sp.Symbol(r"\operatorname{tr}(T_i T_j U_a)", real=True)
    tr_Ti_Tj_Ya = sp.Symbol(r"\operatorname{tr}(T_i T_j Y_a)", real=True)
    zero = sp.Integer(0)

    kampf_res = ordered_kampf_vertices(
        tr_Ti_Q_Ua=tr_Ti_Q_Ua,
        tr_Ti_Q_Ya=tr_Ti_Q_Ya,
        tr_Ti_Q=zero,
        tr_Ya=zero,
        tr_Ti_Q_Pa=zero,
        tr_Ti_Tj_Ua=tr_Ti_Tj_Ua,
        tr_Ti_Tj_Ya=tr_Ti_Tj_Ya,
        tr_Ti_Tj=zero,
        tr_Ti_Tj_Pa=zero,
        tr_Q2_Pa=zero,
        use_u3_eom=use_u3_eom,
    )

    vjp_legacy_num, _ = legacy_tff.ordered_numerators(tr_Ti_Q_Ua, tr_Ti_Q_Ya)
    _, vvp_legacy_num = legacy_tff.ordered_numerators(tr_Ti_Tj_Ua, tr_Ti_Tj_Ya)
    legacy_single_W1 = sp.expand(2 * sp.sqrt(2) * vjp_legacy_num.subs(legacy_tensor.m, m_a))
    legacy_double_W1W2 = sp.expand(-2 * vvp_legacy_num.subs(legacy_tensor.m, m_a))

    c1, c2, c3, c4, c5, c6, c7 = legacy_tensor.c
    d1, d2, d3, d4 = legacy_tensor.d

    diff_vjp = sp.expand(kampf_res["single_vector_coeff_W1"] - legacy_single_W1)
    diff_vvp = sp.expand(kampf_res["two_vector_coeff_W1W2"] - legacy_double_W1W2)

    eq_vjp_ma2 = sp.cancel(diff_vjp.coeff(tr_Ti_Q_Ua).coeff(m_a, 2))
    eq_vjp_s1 = sp.cancel(diff_vjp.coeff(tr_Ti_Q_Ua).coeff(s1, 1))
    eq_vjp_s2 = sp.cancel(diff_vjp.coeff(tr_Ti_Q_Ua).coeff(s2, 1))
    eq_vjp_Ya = sp.cancel(diff_vjp.coeff(tr_Ti_Q_Ya))

    eq_vvp_ma2 = sp.cancel(diff_vvp.coeff(tr_Ti_Tj_Ua).coeff(m_a, 2))
    eq_vvp_s1 = sp.cancel(diff_vvp.coeff(tr_Ti_Tj_Ua).coeff(s1, 1))
    eq_vvp_s2 = sp.cancel(diff_vvp.coeff(tr_Ti_Tj_Ua).coeff(s2, 1))
    eq_vvp_Ya = sp.cancel(diff_vvp.coeff(tr_Ti_Tj_Ya))

    comb_c125_plus = sp.Symbol("comb_c1_plus_c2_minus_c5")
    comb_c125_minus = sp.Symbol("comb_c1_minus_c2_plus_c5")
    comb_c56 = sp.Symbol("comb_c5_minus_c6")

    sol_vjp_direct = sp.solve(
        [
            sp.Eq(c1 + c2 - c5, comb_c125_plus),
            sp.Eq(c1 - c2 + c5, comb_c125_minus),
            sp.Eq(c5 - c6, comb_c56),
            eq_vjp_ma2,
            eq_vjp_s1,
            eq_vjp_s2,
            eq_vjp_Ya,
        ],
        [comb_c125_plus, comb_c125_minus, comb_c56, c3, c1, c2, c6],
        dict=True,
    )[0]

    sol_vvp_direct = sp.solve(
        [eq_vvp_ma2, eq_vvp_s1, eq_vvp_s2, eq_vvp_Ya],
        [d1, d2, d3],
        dict=True,
    )[0]

    exact_dict_independent = {
        "c_1 + c_2 - c_5": sp.factor(sol_vjp_direct[comb_c125_plus]),
        "c_1 - c_2 + c_5": sp.factor(sol_vjp_direct[comb_c125_minus]),
        "c_5 - c_6": sp.factor(sol_vjp_direct[comb_c56]),
        "c_3": sp.factor(sol_vjp_direct[c3]),
        "c_1 + c_2 - c_5 + 8 c_3": sp.expand(sol_vjp_direct[comb_c125_plus] + 8 * sol_vjp_direct[c3]),
        "d_1": sp.factor(sol_vvp_direct[d1]),
        "d_2": sp.factor(sol_vvp_direct[d2]),
        "d_3": sp.factor(sol_vvp_direct[d3]),
        "d_1 + 8 d_2": sp.factor(sol_vvp_direct[d1] + 8 * sol_vvp_direct[d2]),
        "d_1 + 8 d_2 - d_3": sp.expand(sol_vvp_direct[d1] + 8 * sol_vvp_direct[d2] - sol_vvp_direct[d3]),
    }

    rep_subs = {
        c1: sp.expand((exact_dict_independent["c_1 + c_2 - c_5"] + exact_dict_independent["c_1 - c_2 + c_5"]) / 2),
        c2: sp.expand((exact_dict_independent["c_1 + c_2 - c_5"] - exact_dict_independent["c_1 - c_2 + c_5"]) / 2),
        c3: exact_dict_independent["c_3"],
        c4: sp.Integer(0),
        c5: sp.Integer(0),
        c6: sp.expand(-exact_dict_independent["c_5 - c_6"]),
        c7: sp.Integer(0),
        d1: exact_dict_independent["d_1"],
        d2: exact_dict_independent["d_2"],
        d3: exact_dict_independent["d_3"],
        d4: sp.Integer(0),
    }

    check_vjp_independent = sp.expand(diff_vjp.subs(rep_subs))
    check_vvp_independent = sp.expand(diff_vvp.subs(rep_subs))

    eq35 = kampf_canonical_eq35_constraints()
    rf_ope_check = {
        "c_1 - c_2 + c_5": sp.cancel(exact_dict_independent["c_1 - c_2 + c_5"].subs(eq35)),
        "c_1 + c_2 - c_5": sp.cancel(exact_dict_independent["c_1 + c_2 - c_5"].subs(eq35)),
        "c_3": sp.cancel(exact_dict_independent["c_3"].subs(eq35)),
        "c_1 + c_2 - c_5 + 8 c_3": sp.cancel(exact_dict_independent["c_1 + c_2 - c_5 + 8 c_3"].subs(eq35)),
        "c_5 - c_6": sp.cancel(exact_dict_independent["c_5 - c_6"].subs(eq35)),
        "d_1 (general k3PV)": sp.expand(exact_dict_independent["d_1"].subs(eq35)),
        "d_2 (general k3PV)": sp.expand(exact_dict_independent["d_2"].subs(eq35)),
        "d_1 + 8 d_2 (general k3PV)": sp.expand(exact_dict_independent["d_1 + 8 d_2"].subs(eq35)),
        "d_3 (general k3PV)": sp.expand(exact_dict_independent["d_3"].subs(eq35)),
        "d_1 + 8 d_2 - d_3 (general k3PV)": sp.cancel(exact_dict_independent["d_1 + 8 d_2 - d_3"].subs(eq35)),
        "d_1 + 8 d_2 (k3PV=0)": sp.expand(exact_dict_independent["d_1 + 8 d_2"].subs(eq35).subs(kappa_3_PV, 0)),
        "d_3 (k3PV=0)": sp.expand(exact_dict_independent["d_3"].subs(eq35).subs(kappa_3_PV, 0)),
    }

    return {
        "kampf_single_W1": kampf_res["single_vector_coeff_W1"],
        "kampf_double_W1W2": kampf_res["two_vector_coeff_W1W2"],
        "legacy_single_W1": legacy_single_W1,
        "legacy_double_W1W2": legacy_double_W1W2,
        "dictionary": exact_dict_independent,
        "representative_subs": rep_subs,
        "check_vjp_independent": check_vjp_independent,
        "check_vvp_independent": check_vvp_independent,
        "rf_ope_check": rf_ope_check,
    }


# ---------------------------------------------------------------------------
# Section 5: Full partial-fraction decomposition after Kampf:2011ty Eq. (35)
# ---------------------------------------------------------------------------

def neutral_vector_basis(angle: sp.Expr = theta_V) -> dict[str, sp.Matrix]:
    """Orthonormal neutral vector generators T_rho, T_omega, T_phi with mixing angle theta_V."""
    T_rho = sp.diag(1, -1, 0) / sp.sqrt(2)
    T_omega_I = sp.diag(1, 1, 0) / sp.sqrt(2)
    T_phi_I = sp.diag(0, 0, 1)
    T_omega = sp.cos(angle) * T_omega_I - sp.sin(angle) * T_phi_I
    T_phi = sp.sin(angle) * T_omega_I + sp.cos(angle) * T_phi_I
    return {"rho": T_rho, "omega": T_omega, "phi": T_phi}


def excited_pseudoscalar_basis() -> list[sp.Matrix]:
    """Standard orthonormal diagonal U(3) basis for neutral excited pseudoscalars P_1, P_2, P_3."""
    T_P1 = sp.diag(1, -1, 0) / sp.sqrt(2)
    T_P2 = sp.diag(1, 1, -2) / sp.sqrt(6)
    T_P3 = sp.diag(1, 1, 1) / sp.sqrt(3)
    return [T_P1, T_P2, T_P3]


def partial_fraction_decomposition(
    U_mat: sp.Matrix,
    Y_mat: sp.Matrix,
    vector_gens: list[sp.Matrix],
    vector_masses: list[sp.Expr],
    vector_residues: list[sp.Expr],
    P_mat: sp.Matrix,
    c_gamma_hat_expr: sp.Expr,
    apply_eq35: bool = True,
    use_u3_eom: bool = True,
) -> dict[str, object]:
    """Perform exact partial-fraction decomposition of F_{a gamma* gamma*}(s_1, s_2).

    Uses the exact identity s W_i(s) = -R_i + M_i^2 W_i(s) to decompose
        F(s_1, s_2) = C_UV
                    + sum_i A_i [W_i(s_1) + W_i(s_2)]
                    + sum_i L_i [s_2 W_i(s_1) + s_1 W_i(s_2)]
                    + sum_{i,j} B_{ij} W_i(s_1) W_j(s_2).
    """
    eq35 = kampf_canonical_eq35_constraints() if apply_eq35 else {}
    n_vec = len(vector_gens)
    tr_Ya = sp.trace(Y_mat)
    tr_Q2_Pa = sp.trace(CHARGE_MATRIX**2 * P_mat)
    Y_vec_mat = -2 * m_a**2 * U_mat if use_u3_eom else Y_mat

    v12, vv12, vv21 = standard_lorentz_contractions()

    direct_const = c_gamma_hat_expr / (4 * sp.pi**2 * f_a)
    direct_P = 8 * tr_Q2_Pa * kappa_5_P * (vv12["O5_P"] + vv21["O5_P"])
    if apply_eq35:
        direct_P = direct_P.subs(eq35)

    C_UV = sp.expand(direct_const + direct_P)
    A_vec = [sp.Integer(0) for _ in range(n_vec)]
    L_vec = [sp.Integer(0) for _ in range(n_vec)]
    B_mat = [[sp.Integer(0) for _ in range(n_vec)] for _ in range(n_vec)]

    pref_vf = -2 * sp.sqrt(2)
    for i in range(n_vec):
        Ti = vector_gens[i]
        tr_Ti_Q_Ua = sp.trace(Ti * CHARGE_MATRIX * U_mat)
        tr_Ti_Q_Y_vec = sp.trace(Ti * CHARGE_MATRIX * Y_vec_mat)
        tr_Ti_Q = sp.trace(Ti * CHARGE_MATRIX)
        tr_Ti_Q_Pa = sp.trace(Ti * CHARGE_MATRIX * P_mat)

        poly_i = sp.expand(
            pref_vf
            * (
                2 * tr_Ti_Q_Ua * (
                    kappa_12_V * v12["O12_V"]
                    + kappa_16_V * v12["O16_V"]
                    + kappa_17_V * v12["O17_V"]
                )
                + 2 * tr_Ti_Q_Y_vec * kappa_14_V * v12["O14_V"]
                + tr_Ti_Q * tr_Ya * kappa_13_V * v12["O13_V"]
                + 2 * tr_Ti_Q_Pa * kappa_3_PV * v12["O3_PV"]
            )
        )
        if apply_eq35:
            poly_i = sp.expand(poly_i.subs(eq35))

        v1_i = sp.expand(poly_i.coeff(s1, 1))
        v2_i = sp.expand(poly_i.coeff(s2, 1))
        v0_i = sp.expand(poly_i.subs({s1: 0, s2: 0}))

        if sp.expand(poly_i - (v0_i + v1_i * s1 + v2_i * s2)) != 0:
            raise ValueError("Unexpected higher-order (s1, s2) term in single-vector vertex")

        C_UV += -2 * v1_i * vector_residues[i]
        A_vec[i] += v0_i + v1_i * vector_masses[i] ** 2
        L_vec[i] += v2_i

    pref_vv = sp.Integer(2)
    for i in range(n_vec):
        Ti = vector_gens[i]
        for j in range(n_vec):
            Tj = vector_gens[j]
            tr_Ti_Tj_Ua = sp.trace(Ti * Tj * U_mat)
            tr_Ti_Tj_Y_vec = sp.trace(Ti * Tj * Y_vec_mat)
            tr_Ti_Tj = sp.trace(Ti * Tj)
            tr_Ti_Tj_Pa = sp.trace(Ti * Tj * P_mat)

            poly_ij = sp.expand(
                pref_vv
                * (
                    2 * tr_Ti_Tj_Ua * (
                        kappa_3_VV * (vv12["O3_VV"] + vv21["O3_VV"])
                        + kappa_4_VV * (vv12["O4_VV"] + vv21["O4_VV"])
                    )
                    + 2 * tr_Ti_Tj_Y_vec * kappa_2_VV * (vv12["O2_VV"] + vv21["O2_VV"])
                    + tr_Ti_Tj * tr_Ya * kappa_1_VV * (vv12["O1_VV"] + vv21["O1_VV"])
                    + tr_Ti_Tj_Pa * kappa_VVP * (vv12["O_VVP"] + vv21["O_VVP"])
                )
            )
            if apply_eq35:
                poly_ij = sp.expand(poly_ij.subs(eq35))

            p_s1 = sp.expand(poly_ij.coeff(s1, 1))
            p_s2 = sp.expand(poly_ij.coeff(s2, 1))
            p0_ij = sp.expand(poly_ij.subs({s1: 0, s2: 0}))

            if sp.expand(p_s1 - p_s2) != 0:
                raise ValueError("Two-vector polynomial is not symmetric in s1, s2")
            if sp.expand(poly_ij - (p0_ij + p_s1 * (s1 + s2))) != 0:
                raise ValueError("Unexpected higher-order (s1, s2) term in two-vector vertex")

            A_vec[i] += -p_s1 * vector_residues[j]
            B_mat[i][j] += p0_ij + p_s1 * (vector_masses[i] ** 2 + vector_masses[j] ** 2)

    return {
        "C_UV": sp.expand(sp.expand(C_UV).subs(sp.cos(theta_V) ** 2, 1 - sp.sin(theta_V) ** 2)),
        "A_single": [sp.expand(expr) for expr in A_vec],
        "L_cross": [sp.expand(expr) for expr in L_vec],
        "B_double": [[sp.expand(expr) for expr in row] for row in B_mat],
    }


def assemble_from_partial_fractions(
    pf: dict[str, object],
    vector_masses: list[sp.Expr],
    vector_residues: list[sp.Expr],
) -> sp.Expr:
    """Reconstruct F(s_1, s_2) from its partial-fraction coefficients."""
    W1 = [res / (mass**2 - s1) for mass, res in zip(vector_masses, vector_residues)]
    W2 = [res / (mass**2 - s2) for mass, res in zip(vector_masses, vector_residues)]
    n_vec = len(vector_masses)
    expr = pf["C_UV"]
    for i in range(n_vec):
        expr += pf["A_single"][i] * (W1[i] + W2[i])
        expr += pf["L_cross"][i] * (s2 * W1[i] + s1 * W2[i])
    for i in range(n_vec):
        for j in range(n_vec):
            expr += pf["B_double"][i][j] * W1[i] * W2[j]
    return expr


def assemble_direct_rational(
    U_mat: sp.Matrix,
    Y_mat: sp.Matrix,
    vector_gens: list[sp.Matrix],
    vector_masses: list[sp.Expr],
    vector_residues: list[sp.Expr],
    P_mat: sp.Matrix,
    c_gamma_hat_expr: sp.Expr,
    apply_eq35: bool = True,
    use_u3_eom: bool = True,
) -> sp.Expr:
    """Assemble F(s_1, s_2) directly before partial-fractioning (independent cross-check)."""
    eq35 = kampf_canonical_eq35_constraints() if apply_eq35 else {}
    v12, vv12, vv21 = standard_lorentz_contractions()
    Y_vec_mat = -2 * m_a**2 * U_mat if use_u3_eom else Y_mat

    W1 = [res / (mass**2 - s1) for mass, res in zip(vector_masses, vector_residues)]
    W2 = [res / (mass**2 - s2) for mass, res in zip(vector_masses, vector_residues)]
    tr_Ya = sp.trace(Y_mat)
    tr_Q2_Pa = sp.trace(CHARGE_MATRIX**2 * P_mat)

    total = c_gamma_hat_expr / (4 * sp.pi**2 * f_a)
    total += 8 * tr_Q2_Pa * kappa_5_P * (vv12["O5_P"] + vv21["O5_P"])

    for i, Ti in enumerate(vector_gens):
        tr_Ti_Q_Ua = sp.trace(Ti * CHARGE_MATRIX * U_mat)
        tr_Ti_Q_Y_vec = sp.trace(Ti * CHARGE_MATRIX * Y_vec_mat)
        tr_Ti_Q = sp.trace(Ti * CHARGE_MATRIX)
        tr_Ti_Q_Pa = sp.trace(Ti * CHARGE_MATRIX * P_mat)
        poly_12 = -2 * sp.sqrt(2) * (
            2 * tr_Ti_Q_Ua * (
                kappa_12_V * v12["O12_V"] + kappa_16_V * v12["O16_V"] + kappa_17_V * v12["O17_V"]
            )
            + 2 * tr_Ti_Q_Y_vec * kappa_14_V * v12["O14_V"]
            + tr_Ti_Q * tr_Ya * kappa_13_V * v12["O13_V"]
            + 2 * tr_Ti_Q_Pa * kappa_3_PV * v12["O3_PV"]
        )
        poly_21 = poly_12.xreplace({s1: s2, s2: s1})
        total += W1[i] * poly_12 + W2[i] * poly_21

    for i, Ti in enumerate(vector_gens):
        for j, Tj in enumerate(vector_gens):
            tr_Ti_Tj_Ua = sp.trace(Ti * Tj * U_mat)
            tr_Ti_Tj_Y_vec = sp.trace(Ti * Tj * Y_vec_mat)
            tr_Ti_Tj = sp.trace(Ti * Tj)
            tr_Ti_Tj_Pa = sp.trace(Ti * Tj * P_mat)
            poly_ij = 2 * (
                2 * tr_Ti_Tj_Ua * (
                    kappa_3_VV * (vv12["O3_VV"] + vv21["O3_VV"])
                    + kappa_4_VV * (vv12["O4_VV"] + vv21["O4_VV"])
                )
                + 2 * tr_Ti_Tj_Y_vec * kappa_2_VV * (vv12["O2_VV"] + vv21["O2_VV"])
                + tr_Ti_Tj * tr_Ya * kappa_1_VV * (vv12["O1_VV"] + vv21["O1_VV"])
                + tr_Ti_Tj_Pa * kappa_VVP * (vv12["O_VVP"] + vv21["O_VVP"])
            )
            total += W1[i] * W2[j] * poly_ij

    if apply_eq35:
        total = total.subs(eq35)
    return total


# ---------------------------------------------------------------------------
# Section 6: Abstract-trace partial-fraction formulas and audits
# ---------------------------------------------------------------------------

@lru_cache(maxsize=2)
def derive_abstract_partial_fractions_eq35(use_u3_eom: bool = True) -> dict[str, object]:
    """Derive exact closed-form partial-fraction coefficients using diagonal completeness."""
    U_mat = sp.diag(u_u, u_d, u_s)
    Y_eom = -2 * m_a**2 * U_mat + 2 * Z_a * sp.eye(3)
    c_gamma_hat_general = c_gamma_uv - N_C * f_a * sp.trace(CHARGE_MATRIX**2 * U_mat)

    vec_dict = neutral_vector_basis(theta_V)
    vec_gens = [vec_dict["rho"], vec_dict["omega"], vec_dict["phi"]]
    vec_masses = [M_rho, M_omega, M_phi]

    univ_residues = [sp.cancel(F_V * sp.trace(T * CHARGE_MATRIX)) for T in vec_gens]
    split_residues = [
        univ_residues[0] + dR_rho,
        univ_residues[1] + dR_omega,
        univ_residues[2] + dR_phi,
    ]

    P_gens = excited_pseudoscalar_basis()
    P_deg = excited_pseudoscalar_matrix(Y_eom, P_gens, [M_P, M_P, M_P], nf_value=sp.Integer(3))
    P_split = excited_pseudoscalar_matrix(Y_eom, P_gens, [M_P1, M_P2, M_P3], nf_value=sp.Integer(3))

    pf_univ_deg = partial_fraction_decomposition(
        U_mat, Y_eom, vec_gens, vec_masses, univ_residues, P_deg, c_gamma_hat_general,
        apply_eq35=True, use_u3_eom=use_u3_eom,
    )
    pf_split_res = partial_fraction_decomposition(
        U_mat, Y_eom, vec_gens, vec_masses, split_residues, P_deg, c_gamma_hat_general,
        apply_eq35=True, use_u3_eom=use_u3_eom,
    )
    pf_univ_splitP = partial_fraction_decomposition(
        U_mat, Y_eom, vec_gens, [M_V, M_V, M_V], univ_residues, P_split, c_gamma_hat_general,
        apply_eq35=True, use_u3_eom=use_u3_eom,
    )

    # Abstract per-channel A_i and B_{ij} using diagonal completeness sum_j tr(T_i T_j A) tr(T_j Q) = tr(T_i Q A)
    tr_Ti_Q_Ua = sp.Symbol(r"\operatorname{tr}(T_i Q U_a)", real=True)
    tr_Ti_Q_Ya = sp.Symbol(r"\operatorname{tr}(T_i Q Y_a)", real=True)
    tr_Ti_Q = sp.Symbol(r"\operatorname{tr}(T_i Q)", real=True)
    tr_Ti_Q_Pa = sp.Symbol(r"\operatorname{tr}(T_i Q \mathcal{P}_a)", real=True)
    tr_Ya_sym = sp.Symbol(r"\operatorname{tr}(Y_a)", real=True)
    tr_Ti_Tj_Ua = sp.Symbol(r"\operatorname{tr}(T_i T_j U_a)", real=True)
    tr_Ti_Tj_Ya = sp.Symbol(r"\operatorname{tr}(T_i T_j Y_a)", real=True)
    tr_Ti_Tj = sp.Symbol(r"\operatorname{tr}(T_i T_j)", real=True)
    tr_Ti_Tj_Pa = sp.Symbol(r"\operatorname{tr}(T_i T_j \mathcal{P}_a)", real=True)
    M_i, M_j = sp.symbols("M_i M_j", positive=True)

    tr_Ti_Q_Y_vec = -2 * m_a**2 * tr_Ti_Q_Ua if use_u3_eom else tr_Ti_Q_Ya
    tr_Ti_Tj_Y_vec = -2 * m_a**2 * tr_Ti_Tj_Ua if use_u3_eom else tr_Ti_Tj_Ya

    eq35 = kampf_canonical_eq35_constraints()
    bl_subs = kampf_canonical_bl_and_piprime()
    v12, vv12, vv21 = standard_lorentz_contractions()

    poly_v_i = sp.expand(
        -2 * sp.sqrt(2) * (
            2 * tr_Ti_Q_Ua * (kappa_12_V * v12["O12_V"] + kappa_16_V * v12["O16_V"] + kappa_17_V * v12["O17_V"])
            + 2 * tr_Ti_Q_Y_vec * kappa_14_V * v12["O14_V"]
            + tr_Ti_Q * tr_Ya_sym * kappa_13_V * v12["O13_V"]
            + 2 * tr_Ti_Q_Pa * kappa_3_PV * v12["O3_PV"]
        )
    ).subs(eq35)

    poly_vv_ij = sp.expand(
        2 * (
            2 * tr_Ti_Tj_Ua * kappa_3_VV * (vv12["O3_VV"] + vv21["O3_VV"])
            + 2 * tr_Ti_Tj_Y_vec * kappa_2_VV * (vv12["O2_VV"] + vv21["O2_VV"])
            + tr_Ti_Tj * tr_Ya_sym * kappa_1_VV * (vv12["O1_VV"] + vv21["O1_VV"])
            + tr_Ti_Tj_Pa * kappa_VVP * (vv12["O_VVP"] + vv21["O_VVP"])
        )
    ).subs(eq35)

    v1_i = sp.expand(poly_v_i.coeff(s1, 1))
    v2_i = sp.expand(poly_v_i.coeff(s2, 1))
    v0_i = sp.expand(poly_v_i.subs({s1: 0, s2: 0}))

    p1_ij = sp.expand(poly_vv_ij.coeff(s1, 1))
    p0_ij = sp.expand(poly_vv_ij.subs({s1: 0, s2: 0}))

    sum_j_p1_Rj_univ = sp.expand(p1_ij.subs(tr_Ti_Tj_Ua, F_V * tr_Ti_Q_Ua))

    A_i_abstract = sp.cancel(v0_i + v1_i * M_i**2 - sum_j_p1_Rj_univ)
    B_ij_abstract = sp.cancel(p0_ij + p1_ij * (M_i**2 + M_j**2))

    tr_Ti_Q_Pa_deg = (d_m * tr_Ti_Q_Ya + (d_m0 / 3) * tr_Ya_sym * tr_Ti_Q) / (M_P**2 - m_a**2)
    tr_Ti_Tj_Pa_deg = (d_m * tr_Ti_Tj_Ya + (d_m0 / 3) * tr_Ya_sym * tr_Ti_Tj) / (M_P**2 - m_a**2)

    A_i_degP_general_k3PV = sp.cancel(A_i_abstract.subs(tr_Ti_Q_Pa, tr_Ti_Q_Pa_deg))
    A_i_degP_BL = sp.cancel(A_i_degP_general_k3PV.subs(bl_subs))
    A_i_degP_BL_degMV = sp.cancel(A_i_degP_BL.subs(M_i, M_V))

    B_ij_degP_general = sp.cancel(B_ij_abstract.subs(tr_Ti_Tj_Pa, tr_Ti_Tj_Pa_deg))
    B_ij_degP_BL = sp.cancel(B_ij_degP_general.subs(bl_subs))
    B_ij_degP_BL_degMV = sp.cancel(B_ij_degP_BL.subs({M_i: M_V, M_j: M_V}))

    # Clean separated U(3)-EOM forms written directly in (U_a, Y_a) (under the chosen derivative-source prescription)
    A_i_u3_clean = (
        tr_Ti_Q_Ua * (N_C * (M_V**2 - M_i**2) / (8 * sp.pi**2 * F_V) + F**2 * delta_BL / F_V)
        - tr_Ti_Q_Ya * F**2 * (1 + delta_BL) / (2 * F_V * (M_P**2 - m_a**2))
        - tr_Ti_Q * tr_Ya_sym * (8 * sp.sqrt(2) * kappa_13_V + (d_m0 / d_m) * F**2 * (1 + delta_BL) / (6 * F_V * (M_P**2 - m_a**2)))
    )

    B_ij_u3_clean = (
        tr_Ti_Tj_Ua
        * (
            -(N_C * M_V**2 / (8 * sp.pi**2 * F_V**2) + F**2 * delta_BL / F_V**2) * (M_i**2 + M_j**2)
            + F**2 * m_a**2 / F_V**2
        )
        + tr_Ti_Tj_Ya * F**2 * M_V**2 * (1 + delta_A) / (F_V**2 * (M_P**2 - m_a**2))
        + tr_Ti_Tj * tr_Ya_sym * (16 * kappa_1_VV + (d_m0 / d_m) * F**2 * M_V**2 * (1 + delta_A) / (3 * F_V**2 * (M_P**2 - m_a**2)))
    )

    # Symmetric doubly-virtual 1/Q^2 tail lim_{Q^2->oo} Q^2 F(-Q^2,-Q^2) = 2 sum_i R_i A_i
    tr_Q2_Ua = sp.Symbol(r"\operatorname{tr}(Q^2 U_a)", real=True)
    tr_Q2_Ya = sp.Symbol(r"\operatorname{tr}(Q^2 Y_a)", real=True)
    split_mass_sum = sp.Symbol(r"\sum_i (M_V^2 - M_i^2)\operatorname{tr}(T_i Q)\operatorname{tr}(T_i Q U_a)", real=True)
    sym_tail_u3_clean = (
        2 * F**2 * delta_BL * tr_Q2_Ua
        + N_C / (4 * sp.pi**2) * split_mass_sum
        - F**2 * (1 + delta_BL) / (M_P**2 - m_a**2) * tr_Q2_Ya
        - sp.Rational(2, 3) * tr_Ya_sym * (16 * sp.sqrt(2) * F_V * kappa_13_V + (d_m0 / d_m) * F**2 * (1 + delta_BL) / (3 * (M_P**2 - m_a**2)))
    )

    # Real-photon limit F^{U(3)}(0, 0) at M_i = M_V, universal R_i, OZI = 0:
    # F(0,0) = c_gamma_uv/(4 pi^2 f_a) + (2/M_V^2) sum_i R_i A_i + (1/M_V^4) sum_{i,j} R_i R_j B_{ij}
    F_00_u3_degMV = sp.cancel(
        c_gamma_uv / (4 * sp.pi**2 * f_a)
        + (2 * F_V / M_V**2)
        * A_i_u3_clean.subs(
            {
                M_i: M_V,
                kappa_13_V: 0,
                d_m0: 0,
                tr_Ti_Q_Ua: tr_Q2_Ua,
                tr_Ti_Q_Ya: tr_Q2_Ya,
            }
        )
        + (F_V**2 / M_V**4)
        * B_ij_u3_clean.subs(
            {
                M_i: M_V,
                M_j: M_V,
                kappa_1_VV: 0,
                d_m0: 0,
                tr_Ti_Tj_Ua: tr_Q2_Ua,
                tr_Ti_Tj_Ya: tr_Q2_Ya,
            }
        )
    )
    F_00_u3_expected = (
        c_gamma_uv / (4 * sp.pi**2 * f_a)
        - N_C / (4 * sp.pi**2) * tr_Q2_Ua
        + F**2 * m_a**2 / M_V**4 * tr_Q2_Ua
        + F**2 * (delta_A - delta_BL) / (M_V**2 * (M_P**2 - m_a**2)) * tr_Q2_Ya
    )

    if use_u3_eom:
        diff_A_clean = sp.cancel(A_i_degP_BL - A_i_u3_clean)
        diff_B_clean = sp.cancel(B_ij_degP_BL - B_ij_u3_clean)
        concrete_tail = sum(2 * univ_residues[i] * pf_univ_deg["A_single"][i].subs(bl_subs) for i in range(3))
        expected_concrete_tail = sym_tail_u3_clean.subs(
            {
                tr_Q2_Ua: sp.trace(CHARGE_MATRIX**2 * U_mat),
                tr_Q2_Ya: sp.trace(CHARGE_MATRIX**2 * Y_eom),
                tr_Ya_sym: sp.trace(Y_eom),
                split_mass_sum: sum(
                    (M_V**2 - vec_masses[i] ** 2)
                    * sp.trace(vec_gens[i] * CHARGE_MATRIX)
                    * sp.trace(vec_gens[i] * CHARGE_MATRIX * U_mat)
                    for i in range(3)
                ),
            }
        )
        diff_tail = sp.expand(
            sp.cancel(
                sp.expand(concrete_tail - expected_concrete_tail).subs(
                    sp.cos(theta_V) ** 2, 1 - sp.sin(theta_V) ** 2
                )
            )
        )
    else:
        diff_A_clean = None
        diff_B_clean = None
        diff_tail = None

    return {
        "pf_univ_deg": pf_univ_deg,
        "pf_split_res": pf_split_res,
        "pf_univ_splitP": pf_univ_splitP,
        "v1_i_abstract": sp.cancel(v1_i),
        "v2_i_abstract": sp.cancel(v2_i),
        "A_i_abstract": A_i_abstract,
        "B_ij_abstract": B_ij_abstract,
        "A_i_degP_general_k3PV": A_i_degP_general_k3PV,
        "A_i_degP_BL": A_i_degP_BL,
        "A_i_degP_BL_degMV": A_i_degP_BL_degMV,
        "A_i_u3_clean": A_i_u3_clean,
        "diff_A_clean": diff_A_clean,
        "B_ij_degP_general": B_ij_degP_general,
        "B_ij_degP_BL": B_ij_degP_BL,
        "B_ij_degP_BL_degMV": B_ij_degP_BL_degMV,
        "B_ij_u3_clean": B_ij_u3_clean,
        "diff_B_clean": diff_B_clean,
        "sym_tail_u3_clean": sym_tail_u3_clean,
        "diff_tail": diff_tail,
        "F_00_u3_degMV": F_00_u3_degMV,
        "F_00_u3_expected": F_00_u3_expected,
        "diff_F_00_u3": sp.cancel(F_00_u3_degMV - F_00_u3_expected),
        "dR_symbols": (dR_rho, dR_omega, dR_phi),
    }


def spurious_bare_chi_shift() -> dict[str, sp.Expr]:
    """Derive the exact source-prescription difference Delta F = F^{bare-Y_a} - F^{U(3)-EOM} under Eq. (35)."""
    u3 = derive_abstract_partial_fractions_eq35(use_u3_eom=True)
    bare = derive_abstract_partial_fractions_eq35(use_u3_eom=False)
    tr_Ti_Q_Ua = sp.Symbol(r"\operatorname{tr}(T_i Q U_a)", real=True)
    tr_Ti_Q_Ya = sp.Symbol(r"\operatorname{tr}(T_i Q Y_a)", real=True)
    tr_Ti_Q = sp.Symbol(r"\operatorname{tr}(T_i Q)", real=True)
    tr_Ti_Tj_Ua = sp.Symbol(r"\operatorname{tr}(T_i T_j U_a)", real=True)
    tr_Ti_Tj_Ya = sp.Symbol(r"\operatorname{tr}(T_i T_j Y_a)", real=True)
    tr_Ti_Tj = sp.Symbol(r"\operatorname{tr}(T_i T_j)", real=True)

    eom_trace_subs = {
        tr_Ti_Q_Ya: -2 * m_a**2 * tr_Ti_Q_Ua + 2 * Z_a * tr_Ti_Q,
        tr_Ti_Tj_Ya: -2 * m_a**2 * tr_Ti_Tj_Ua + 2 * Z_a * tr_Ti_Tj,
    }
    delta_A_i = sp.cancel((bare["A_i_degP_BL"] - u3["A_i_degP_BL"]).subs(eom_trace_subs))
    delta_B_ij = sp.cancel((bare["B_ij_degP_BL"] - u3["B_ij_degP_BL"]).subs(eom_trace_subs))
    # Evaluate Delta F_spurious(0, 0) for universal R_i = F_V tr(T_i Q), M_i = M_V:
    # sum_i [tr(T_i Q)]^2 = tr(Q^2) = 2/3.
    delta_F_00 = sp.cancel(
        (2 * F_V / M_V**2) * delta_A_i.subs(tr_Ti_Q, sp.Rational(2, 3))
        + (F_V**2 / M_V**4) * delta_B_ij.subs(tr_Ti_Tj, sp.Rational(2, 3))
    )
    return {
        "delta_A_i_spurious": delta_A_i,
        "delta_B_ij_spurious": delta_B_ij,
        "delta_F_00_spurious": delta_F_00,
    }


# ---------------------------------------------------------------------------
# Section 7: Chiral-limit pi^0 check, low-m_a gluophilic limit, and meson poles
# ---------------------------------------------------------------------------

def chiral_pi0_pole_check() -> dict[str, sp.Expr]:
    """Check chiral-limit pi^0 TFF (m_a -> 0, Y_a -> 0, U_a = -(sqrt(2)/F) T_pi0) vs Kampf:2011ty Eqs. (43)-(45)."""
    T_pi0 = sp.diag(1, -1, 0) / sp.sqrt(2)
    U_pi0 = -(sp.sqrt(2) / F) * T_pi0
    Y_zero = sp.zeros(3, 3)
    c_gamma_hat_pi0 = -N_C * f_a * sp.trace(CHARGE_MATRIX**2 * U_pi0)

    vec_dict = neutral_vector_basis(sp.Integer(0))
    vec_gens = [vec_dict["rho"], vec_dict["omega"], vec_dict["phi"]]
    vec_masses = [M_V, M_V, M_V]
    univ_residues = [sp.cancel(F_V * sp.trace(T * CHARGE_MATRIX)) for T in vec_gens]
    P_zero = sp.zeros(3, 3)

    F_pi0_general = sp.factor(
        assemble_direct_rational(
            U_pi0, Y_zero, vec_gens, vec_masses, univ_residues, P_zero, c_gamma_hat_pi0,
            apply_eq35=True, use_u3_eom=True,
        ).subs({m_a: 0, kappa_13_V: 0, kappa_1_VV: 0, d_m0: 0})
    )

    eq43_canonical = (
        -(F / 3)
        * (
            (s1 + s2) * (1 - 32 * sp.sqrt(2) * d_m * F_V * kappa_3_PV / F**2)
            - N_C * M_V**4 / (4 * sp.pi**2 * F**2)
        )
        / ((s1 - M_V**2) * (s2 - M_V**2))
    )

    bl_subs = kampf_canonical_bl_and_piprime()
    F_pi0_LMD = sp.factor(F_pi0_general.subs(kappa_3_PV, 0))
    F_pi0_VMD = sp.factor(F_pi0_general.subs(bl_subs).subs(delta_BL, 0))
    F_pi0_modBL = sp.factor(F_pi0_general.subs(bl_subs))

    # Off-shell pi^0 at m_a != 0 (Y_a = -2 m_a^2 U_a, Z_a = 0, degenerate M_P) vs Kampf:2011ty Eq. (36)
    Y_pi0_offshell = -2 * m_a**2 * U_pi0
    P_gens = excited_pseudoscalar_basis()
    P_pi0_offshell = excited_pseudoscalar_matrix(
        Y_pi0_offshell, P_gens, [M_P, M_P, M_P], nf_value=sp.Integer(3)
    ).subs(d_m0, 0)
    F_pi0_offshell = sp.factor(
        assemble_direct_rational(
            U_pi0, Y_pi0_offshell, vec_gens, vec_masses, univ_residues, P_pi0_offshell, c_gamma_hat_pi0,
            apply_eq35=True, use_u3_eom=True,
        ).subs({kappa_13_V: 0, kappa_1_VV: 0, d_m0: 0})
    )
    eq36_offshell_canonical = -(2 / (3 * F)) * m_a**2 * (
        (F**2 / 2) * ((s1 + s2 + m_a**2) - N_C * M_V**4 / (4 * sp.pi**2 * F**2))
        / ((s1 - M_V**2) * (s2 - M_V**2) * m_a**2)
        + 16 * d_m * F_V**2 * kappa_VVP / ((m_a**2 - M_P**2) * (s1 - M_V**2) * (s2 - M_V**2))
        + 16 * sp.sqrt(2) * d_m * F_V * kappa_3_PV * ((s1 + s2) * M_P**2 - 2 * m_a**2 * M_V**2)
        / (m_a**2 * (m_a**2 - M_P**2) * (s1 - M_V**2) * (s2 - M_V**2))
    )

    return {
        "F_pi0_general": F_pi0_general,
        "eq43_canonical": sp.factor(eq43_canonical),
        "diff_eq43": sp.cancel(F_pi0_general - eq43_canonical),
        "F_pi0_LMD": F_pi0_LMD,
        "F_pi0_VMD": F_pi0_VMD,
        "F_pi0_modBL": F_pi0_modBL,
        "F_pi0_offshell": F_pi0_offshell,
        "diff_eq36_offshell": sp.cancel(F_pi0_offshell - eq36_offshell_canonical),
    }


def gluophilic_low_mass_limit() -> dict[str, object]:
    """Derive symbolic and numerical m_a -> 0 purely gluophilic ALP sources in Alda:2026nrd's fit."""
    chi_u, chi_d, chi_s, m0_sq, c_G = sp.symbols(r"\chi_u \chi_d \chi_s m_0^2 c_G", positive=True)
    S_u, S_d, S_s = sp.symbols("S_u S_d S_s", real=True)
    g_anom = m0_sq / 3
    trace_S = S_u + S_d + S_s
    sol = sp.solve(
        [
            sp.Eq(chi_u * S_u + g_anom * trace_S, -g_anom * c_G),
            sp.Eq(chi_d * S_d + g_anom * trace_S, -g_anom * c_G),
            sp.Eq(chi_s * S_s + g_anom * trace_S, -g_anom * c_G),
        ],
        [S_u, S_d, S_s],
    )
    S_mat = sp.diag(sp.cancel(sol[S_u]), sp.cancel(sol[S_d]), sp.cancel(sol[S_s]))
    chi_mat = sp.diag(chi_u, chi_d, chi_s)
    U_0 = -2 * S_mat / f_a
    Y_0 = 2 * (S_mat * chi_mat + chi_mat * S_mat) / f_a
    Z_0 = sp.cancel(-2 * g_anom / f_a * (c_G + sp.trace(S_mat)))

    eom_check_0 = sp.Matrix(3, 3, lambda r, c: sp.cancel((Y_0 - 2 * Z_0 * sp.eye(3))[r, c]))

    t_l, t_s = sp.symbols("t_l t_s", real=True)
    T_rho = sp.diag(1, -1, 0) / sp.sqrt(2)
    T_I = sp.diag(t_l, t_l, t_s)
    E_rho_I_0 = sp.factor(sp.trace(T_rho * T_I * U_0))
    H_rho_I_0 = sp.cancel(sp.trace(T_rho * T_I * Y_0))

    c_gamma_hat_0 = sp.cancel(2 * 3 * sp.trace(CHARGE_MATRIX**2 * S_mat))

    # Alda:2026nrd central fit: B_0 m_u = 6568 MeV^2, B_0 m_d = 11740 MeV^2,
    # B_0 m_s = 235921 MeV^2, m_0^2 = 0.67124 GeV^2; chi_q = 2 B_0 m_q.
    alda_num = {
        chi_u: sp.Rational(2 * 6568, 10**6),
        chi_d: sp.Rational(2 * 11740, 10**6),
        chi_s: sp.Rational(2 * 235921, 10**6),
        m0_sq: sp.Rational(67124, 10**5),
    }
    c_gamma_ratio_num = sp.N(sp.cancel(c_gamma_hat_0 / c_G).subs(alda_num), 10)
    c_gamma_ratio_inf_m0 = sp.N(
        sp.limit(sp.cancel(c_gamma_hat_0 / c_G), m0_sq, sp.oo).subs(alda_num), 10
    )

    return {
        "S_0": S_mat,
        "Y_0": sp.Matrix(3, 3, lambda r, c: sp.cancel(Y_0[r, c])),
        "Z_0": Z_0,
        "eom_check_0": eom_check_0,
        "E_rho_I_0": E_rho_I_0,
        "H_rho_I_0": H_rho_I_0,
        "c_gamma_hat_0_over_c_G": sp.cancel(c_gamma_hat_0 / c_G),
        "c_gamma_hat_0_over_c_G_num": c_gamma_ratio_num,
        "c_gamma_hat_0_over_c_G_large_m0_num": c_gamma_ratio_inf_m0,
    }


def meson_pole_residue_check() -> dict[str, dict[str, float]]:
    """Evaluate F_{P gamma gamma}(0, 0) on Alda:2026nrd's diagonalized pi^0, eta, eta' states.

    Compares:
        - WZW leading anomaly term: (N_C / (4 pi^2 F)) tr(Q^2 lambda_P)
        - U(3)-EOM degenerate M_V = 0.775 GeV, delta_BL = delta_A = 0, OZI = 0
        - U(3)-EOM physical split M_rho, M_omega, M_phi (ideal mixing theta_V = 0)
        - Bare-Y_a diagnostic (including the negative eta' value)
    """
    # Alda:2026nrd central fit (GeV^2 and GeV)
    chi_vec = np.array([2.0 * 6568e-6, 2.0 * 11740e-6, 2.0 * 235921e-6])
    m0_sq = 0.67124
    F_val = 0.093
    M_V_val = 0.77526
    M_P_val = 1.300
    N_C_val = 3.0
    vec_masses_split = np.array([0.77526, 0.78266, 1.01946])

    # Mass matrix M = diag(chi) + (m_0^2 / 3) 1 1^T in the flavor basis {u, d, s}
    mass_matrix = np.diag(chi_vec) + (m0_sq / 3.0) * np.ones((3, 3))
    evals, evecs = np.linalg.eigh(mass_matrix)
    # Standard positive-phase conventions matching Alda:2026nrd neutral-meson-generators.md:
    # lambda_P = sqrt(2) T_P with tr(lambda_P^2) = 2:
    #   pi^0: first entry > 0; eta: first entry > 0; eta': third entry > 0.
    state_names = ("pi0", "eta", "etap")
    phase_idx = (0, 0, 2)

    Q_diag = np.array([2.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0])
    T_vecs = [
        np.array([1.0, -1.0, 0.0]) / np.sqrt(2.0),  # rho
        np.array([1.0, 1.0, 0.0]) / np.sqrt(2.0),   # omega (ideal)
        np.array([0.0, 0.0, 1.0]),                   # phi (ideal)
    ]

    results: dict[str, dict[str, float]] = {}
    for idx, name in enumerate(state_names):
        m_sq = float(evals[idx])
        m_phys = float(np.sqrt(m_sq))
        t_P = evecs[:, idx].copy()
        if t_P[phase_idx[idx]] < 0.0:
            t_P = -t_P
        lam_P = np.sqrt(2.0) * t_P

        # Meson source profiles: U_P = -(sqrt(2)/F) T_P, Y_P = (sqrt(2)/F) {T_P, chi}
        U_diag = -(np.sqrt(2.0) / F_val) * t_P
        Y_diag = (2.0 * np.sqrt(2.0) / F_val) * (t_P * chi_vec)
        # Verify exact U(3) EOM: Y_P + 2 m_P^2 U_P = 2 Z_P 1
        eom_vec = Y_diag + 2.0 * m_sq * U_diag
        Z_val = float(np.mean(eom_vec) / 2.0)
        eom_max_err = float(np.max(np.abs(eom_vec - 2.0 * Z_val)))

        tr_Q2_U = float(np.sum((Q_diag**2) * U_diag))
        tr_Q2_Y = float(np.sum((Q_diag**2) * Y_diag))
        F_wzw = -(N_C_val / (4.0 * np.pi**2)) * tr_Q2_U

        # U(3)-EOM degenerate M_V, delta_BL = delta_A = 0, OZI = 0:
        # F(0,0) = -(N_C/(4 pi^2)) tr(Q^2 U) + (F^2 m_P^2 / M_V^4) tr(Q^2 U)
        F_u3_deg = F_wzw + (F_val**2 * m_sq / M_V_val**4) * tr_Q2_U

        # U(3)-EOM split M_rho, M_omega, M_phi (universal R_i = F_V tr(T_i Q), delta_BL = delta_A = 0, OZI = 0):
        # F(0,0) = sum_i 2 (R_i/M_i^2) A_i^{U(3)} + sum_{i,j} (R_i/M_i^2)(R_j/M_j^2) B_{ij}^{U(3)}
        # (F_V cancels out completely for universal R_i!)
        F_u3_split = 0.0
        for i in range(3):
            tr_Ti_Q = float(np.sum(T_vecs[i] * Q_diag))
            tr_Ti_Q_U = float(np.sum(T_vecs[i] * Q_diag * U_diag))
            tr_Ti_Q_Y = float(np.sum(T_vecs[i] * Q_diag * Y_diag))
            M_i = vec_masses_split[i]
            F_V_Ai = (
                (N_C_val * (M_V_val**2 - M_i**2) / (8.0 * np.pi**2)) * tr_Ti_Q_U
                - (F_val**2 / (2.0 * (M_P_val**2 - m_sq))) * tr_Ti_Q_Y
            )
            F_u3_split += 2.0 * (tr_Ti_Q / M_i**2) * F_V_Ai
            for j in range(3):
                tr_Tj_Q = float(np.sum(T_vecs[j] * Q_diag))
                tr_Ti_Tj_U = float(np.sum(T_vecs[i] * T_vecs[j] * U_diag))
                tr_Ti_Tj_Y = float(np.sum(T_vecs[i] * T_vecs[j] * Y_diag))
                M_j = vec_masses_split[j]
                F_V2_Bij = (
                    -(N_C_val * M_V_val**2 / (8.0 * np.pi**2)) * (M_i**2 + M_j**2) * tr_Ti_Tj_U
                    + F_val**2 * m_sq * tr_Ti_Tj_U
                    + (F_val**2 * M_V_val**2 / (M_P_val**2 - m_sq)) * tr_Ti_Tj_Y
                )
                F_u3_split += (tr_Ti_Q / M_i**2) * (tr_Tj_Q / M_j**2) * F_V2_Bij

        # Bare-Y_a diagnostic (degenerate M_V, delta_BL = delta_A = 0):
        delta_F_spurious = Z_val * (
            N_C_val / (4.0 * np.pi**2 * M_V_val**2) - 2.0 * F_val**2 / (3.0 * M_V_val**4)
        )
        F_bare_deg = F_u3_deg + delta_F_spurious

        results[name] = {
            "mass_GeV": m_phys,
            "Z_P_GeV": Z_val,
            "eom_max_err": eom_max_err,
            "lam_u": float(lam_P[0]),
            "lam_d": float(lam_P[1]),
            "lam_s": float(lam_P[2]),
            "F_WZW_GeV_inv": F_wzw,
            "F_U3_degMV_GeV_inv": F_u3_deg,
            "F_U3_splitMV_GeV_inv": F_u3_split,
            "F_bare_degMV_GeV_inv": F_bare_deg,
            "Delta_F_spurious_GeV_inv": delta_F_spurious,
        }
    return results


# ---------------------------------------------------------------------------
# Unit tests (--test)
# ---------------------------------------------------------------------------

class TestKampfALPTFFMapping(unittest.TestCase):
    """Deterministic symbolic and numerical unit tests for the Kampf:2011ty ALP TFF mapping."""

    def test_orientation_and_reference_tensors(self) -> None:
        R_canon, E_canon = reference_tensors(Q1_VEC, Q2_VEC, EPS1_VEC, EPS2_VEC, canonical=True)
        R_source, E_source = reference_tensors(Q1_VEC, Q2_VEC, EPS1_VEC, EPS2_VEC, canonical=False)
        self.assertEqual(sp.expand(E_canon + R_canon), 0)
        self.assertEqual(sp.expand(E_source + R_source), 0)
        self.assertEqual(sp.expand(R_canon + R_source), 0)
        eq35 = kampf_canonical_eq35_constraints()
        self.assertEqual(sp.cancel(eq35[kappa_14_V] + N_C / (256 * sp.sqrt(2) * sp.pi**2 * F_V)), 0)
        self.assertEqual(sp.cancel(eq35[kappa_16_V] + 2 * kappa_12_V - N_C / (32 * sp.sqrt(2) * sp.pi**2 * F_V)), 0)
        self.assertEqual(sp.cancel(eq35[kappa_17_V] - N_C / (64 * sp.sqrt(2) * sp.pi**2 * F_V)), 0)
        self.assertEqual(eq35[kappa_5_P], 0)
        self.assertEqual(sp.cancel(8 * eq35[kappa_2_VV] - eq35[kappa_3_VV] + F**2 / (8 * F_V**2)), 0)

    def test_photon_ward_identities(self) -> None:
        for e1_test, e2_test in ((Q1_VEC, EPS2_VEC), (EPS1_VEC, Q2_VEC)):
            v12_w = contract_kampf_single_vector_lorentz(Q1_VEC, Q2_VEC, e1_test, e2_test, P_VEC, normalize=False)
            v21_w = contract_kampf_single_vector_lorentz(Q2_VEC, Q1_VEC, e2_test, e1_test, P_VEC, normalize=False)
            vv12_w = contract_kampf_two_vector_lorentz(Q1_VEC, Q2_VEC, e1_test, e2_test, P_VEC, normalize=False)
            vv21_w = contract_kampf_two_vector_lorentz(Q2_VEC, Q1_VEC, e2_test, e1_test, P_VEC, normalize=False)
            for name, val in list(v12_w.items()) + list(v21_w.items()) + list(vv12_w.items()) + list(vv21_w.items()):
                self.assertEqual(sp.expand(val), 0, f"Ward identity failed for {name}")

    def test_o4_vv_vanishes(self) -> None:
        _, vv12, vv21 = standard_lorentz_contractions()
        self.assertEqual(sp.expand(vv12["O4_VV"] + vv21["O4_VV"]), 0)

    def test_excited_pseudoscalar_completeness(self) -> None:
        Y_mat = sp.diag(y_u, y_d, y_s)
        P_gens = excited_pseudoscalar_basis()
        P_deg = excited_pseudoscalar_matrix(Y_mat, P_gens, [M_P, M_P, M_P], nf_value=sp.Integer(3))
        expected = (d_m * Y_mat + (d_m0 / 3) * sp.trace(Y_mat) * sp.eye(3)) / (M_P**2 - m_a**2)
        diff = P_deg - expected
        for idx in range(3):
            self.assertEqual(sp.cancel(diff[idx, idx]), 0)

    def test_u3_eom_dictionary_matches_alp_doubly_virtual_tff(self) -> None:
        mapping = derive_ruiz_femenia_dictionary(use_u3_eom=True)
        self.assertEqual(mapping["check_vjp_independent"], 0)
        self.assertEqual(mapping["check_vvp_independent"], 0)
        # U(3)-EOM pre-derivative dictionary: c_3 = d_2 = 0, d_1 = 8 kappa_2^{VV}, d_3 = kappa_3^{VV}
        d = mapping["dictionary"]
        self.assertEqual(d["c_3"], 0)
        self.assertEqual(d["d_2"], 0)
        self.assertEqual(sp.cancel(d["d_1"] - 8 * kappa_2_VV), 0)
        self.assertEqual(sp.cancel(d["d_3"] - kappa_3_VV), 0)
        # Check exact OPE values in vector-only limit kappa_3^{PV} = 0 against Ruiz-Femenia:2003jdx
        ope = mapping["rf_ope_check"]
        self.assertEqual(ope["c_1 - c_2 + c_5"], 0)
        self.assertEqual(ope["c_1 + c_2 - c_5"], 0)
        self.assertEqual(ope["c_1 + c_2 - c_5 + 8 c_3"], 0)
        self.assertEqual(sp.cancel(ope["c_5 - c_6"] + N_C * M_V / (64 * sp.sqrt(2) * sp.pi**2 * F_V)), 0)
        self.assertEqual(
            sp.cancel(ope["d_1 + 8 d_2 (k3PV=0)"] - (N_C * M_V**2 / (64 * sp.pi**2 * F_V**2) - F**2 / (4 * F_V**2))),
            0,
        )
        self.assertEqual(
            sp.cancel(ope["d_3 (k3PV=0)"] - (N_C * M_V**2 / (64 * sp.pi**2 * F_V**2) - F**2 / (8 * F_V**2))),
            0,
        )

    def test_partial_fraction_identity_and_bose_symmetry(self) -> None:
        U_mat = sp.diag(u_u, u_d, u_s)
        Y_mat = sp.diag(y_u, y_d, y_s)
        P_mat = sp.diag(p_u, p_d, p_s)
        vec_dict = neutral_vector_basis(theta_V)
        vec_gens = [vec_dict["rho"], vec_dict["omega"], vec_dict["phi"]]
        vec_masses = [M_rho, M_omega, M_phi]
        vec_residues = [R_rho, R_omega, R_phi]

        pf = partial_fraction_decomposition(
            U_mat, Y_mat, vec_gens, vec_masses, vec_residues, P_mat, c_gamma_hat,
            apply_eq35=True, use_u3_eom=True,
        )
        for idx, coeff in enumerate(pf["L_cross"]):
            self.assertEqual(sp.expand(coeff), 0, f"Nonzero s2 W_{idx}(s1) term under Eq. (35)")

        # 1. Exact algebraic partial-fraction proof in full symbolic parameter space
        W1_syms = sp.symbols("W1_0:3")
        W2_syms = sp.symbols("W2_0:3")
        eq35 = kampf_canonical_eq35_constraints()
        v12, vv12, vv21 = standard_lorentz_contractions()
        tr_Ya = sp.trace(Y_mat)
        tr_Q2_Pa = sp.trace(CHARGE_MATRIX**2 * P_mat)
        Y_vec_mat = -2 * m_a**2 * U_mat

        F_direct_sym = (
            c_gamma_hat / (4 * sp.pi**2 * f_a)
            + 8 * tr_Q2_Pa * kappa_5_P * (vv12["O5_P"] + vv21["O5_P"])
        ).subs(eq35)
        for i, Ti in enumerate(vec_gens):
            p12 = (
                -2
                * sp.sqrt(2)
                * (
                    2
                    * sp.trace(Ti * CHARGE_MATRIX * U_mat)
                    * (
                        kappa_12_V * v12["O12_V"]
                        + kappa_16_V * v12["O16_V"]
                        + kappa_17_V * v12["O17_V"]
                    )
                    + 2 * sp.trace(Ti * CHARGE_MATRIX * Y_vec_mat) * kappa_14_V * v12["O14_V"]
                    + sp.trace(Ti * CHARGE_MATRIX) * tr_Ya * kappa_13_V * v12["O13_V"]
                    + 2 * sp.trace(Ti * CHARGE_MATRIX * P_mat) * kappa_3_PV * v12["O3_PV"]
                )
            ).subs(eq35)
            p21 = p12.xreplace({s1: s2, s2: s1})
            F_direct_sym += W1_syms[i] * p12 + W2_syms[i] * p21
        for i, Ti in enumerate(vec_gens):
            for j, Tj in enumerate(vec_gens):
                pij = (
                    2
                    * (
                        2
                        * sp.trace(Ti * Tj * U_mat)
                        * (
                            kappa_3_VV * (vv12["O3_VV"] + vv21["O3_VV"])
                            + kappa_4_VV * (vv12["O4_VV"] + vv21["O4_VV"])
                        )
                        + 2 * sp.trace(Ti * Tj * Y_vec_mat) * kappa_2_VV * (vv12["O2_VV"] + vv21["O2_VV"])
                        + sp.trace(Ti * Tj) * tr_Ya * kappa_1_VV * (vv12["O1_VV"] + vv21["O1_VV"])
                        + sp.trace(Ti * Tj * P_mat) * kappa_VVP * (vv12["O_VVP"] + vv21["O_VVP"])
                    )
                ).subs(eq35)
                F_direct_sym += W1_syms[i] * W2_syms[j] * pij

        reduce_rules = {}
        for i in range(3):
            reduce_rules[s1 * W1_syms[i]] = vec_masses[i] ** 2 * W1_syms[i] - vec_residues[i]
            reduce_rules[s2 * W2_syms[i]] = vec_masses[i] ** 2 * W2_syms[i] - vec_residues[i]
        F_direct_reduced = sp.expand(sp.expand(F_direct_sym).subs(reduce_rules))

        F_pf_sym = pf["C_UV"]
        for i in range(3):
            F_pf_sym += pf["A_single"][i] * (W1_syms[i] + W2_syms[i])
        for i in range(3):
            for j in range(3):
                F_pf_sym += pf["B_double"][i][j] * W1_syms[i] * W2_syms[j]

        self.assertEqual(
            sp.expand(
                (F_direct_reduced - F_pf_sym).subs(sp.cos(theta_V) ** 2, 1 - sp.sin(theta_V) ** 2)
            ),
            0,
        )

        # 2. Exact Bose symmetry: B_{ij} == B_{ji}
        for i in range(3):
            for j in range(i + 1, 3):
                self.assertEqual(sp.expand(pf["B_double"][i][j] - pf["B_double"][j][i]), 0)

        # 3. Direct rational evaluation at generic rational (s1, s2) points
        generic_point = {
            theta_V: sp.atan(sp.Rational(3, 4)),
            M_rho: sp.Rational(775, 1000),
            M_omega: sp.Rational(783, 1000),
            M_phi: sp.Rational(1019, 1000),
            M_V: sp.Rational(775, 1000),
            R_rho: sp.Rational(11, 100),
            R_omega: sp.Rational(37, 1000),
            R_phi: sp.Rational(-51, 1000),
            F: sp.Rational(93, 1000),
            F_V: sp.Rational(146, 1000),
            N_C: sp.Integer(3),
            f_a: sp.Integer(1000),
            m_a: sp.Rational(3, 10),
            c_gamma_hat: sp.Rational(7, 10),
            d_m: sp.Rational(26, 1000),
            kappa_3_PV: sp.Rational(1, 7),
            kappa_VVP: sp.Rational(57, 100),
            kappa_13_V: sp.Rational(1, 13),
            kappa_1_VV: sp.Rational(1, 17),
            u_u: sp.Rational(2, 5),
            u_d: sp.Rational(-3, 7),
            u_s: sp.Rational(1, 11),
            y_u: sp.Rational(5, 19),
            y_d: sp.Rational(-2, 23),
            y_s: sp.Rational(3, 29),
            p_u: sp.Rational(1, 31),
            p_d: sp.Rational(-1, 37),
            p_s: sp.Rational(2, 41),
        }
        F_pf_rat = assemble_from_partial_fractions(pf, vec_masses, vec_residues).subs(generic_point)
        F_dir_rat = assemble_direct_rational(
            U_mat, Y_mat, vec_gens, vec_masses, vec_residues, P_mat, c_gamma_hat,
            apply_eq35=True, use_u3_eom=True,
        ).subs(generic_point)
        for s1_val, s2_val in (
            (sp.Integer(0), sp.Integer(0)),
            (-sp.Rational(1, 2), -sp.Rational(7, 3)),
            (sp.Rational(1, 5), -sp.Rational(11, 4)),
        ):
            pt = {s1: s1_val, s2: s2_val}
            pt_swap = {s1: s2_val, s2: s1_val}
            self.assertEqual(sp.expand(F_pf_rat.subs(pt) - F_dir_rat.subs(pt)), 0)
            self.assertEqual(sp.expand(F_pf_rat.subs(pt) - F_pf_rat.subs(pt_swap)), 0)

    def test_uv_constant_cancellation_universal_and_split(self) -> None:
        abs_res = derive_abstract_partial_fractions_eq35(use_u3_eom=True)
        C_UV_univ = abs_res["pf_univ_deg"]["C_UV"]
        self.assertEqual(sp.cancel(C_UV_univ - c_gamma_uv / (4 * sp.pi**2 * f_a)), 0)
        self.assertEqual(sp.cancel(C_UV_univ.subs(c_gamma_uv, 0)), 0)
        self.assertEqual(sp.cancel(abs_res["pf_univ_splitP"]["C_UV"].subs(c_gamma_uv, 0)), 0)
        vec_dict = neutral_vector_basis(theta_V)
        U_mat = sp.diag(u_u, u_d, u_s)
        expected_split_residual = (
            c_gamma_uv / (4 * sp.pi**2 * f_a)
            + (N_C / (4 * sp.pi**2 * F_V))
            * (
                dR_rho * sp.trace(vec_dict["rho"] * CHARGE_MATRIX * U_mat)
                + dR_omega * sp.trace(vec_dict["omega"] * CHARGE_MATRIX * U_mat)
                + dR_phi * sp.trace(vec_dict["phi"] * CHARGE_MATRIX * U_mat)
            )
        )
        diff_split = sp.expand(
            (abs_res["pf_split_res"]["C_UV"] - expected_split_residual).subs(
                sp.cos(theta_V) ** 2, 1 - sp.sin(theta_V) ** 2
            )
        )
        self.assertEqual(diff_split, 0)

    def test_u3_eom_partial_fractions_no_spurious_Za_and_real_photon_cancellation(self) -> None:
        abs_res = derive_abstract_partial_fractions_eq35(use_u3_eom=True)
        self.assertEqual(abs_res["diff_A_clean"], 0)
        self.assertEqual(abs_res["diff_B_clean"], 0)
        self.assertEqual(abs_res["diff_tail"], 0)
        self.assertEqual(abs_res["diff_F_00_u3"], 0)

        # Verify A_i^{U(3)} at delta_BL = 0, OZI = 0 reduces to exact closed form without N_C Z_a
        tr_Ti_Q_Ua = sp.Symbol(r"\operatorname{tr}(T_i Q U_a)", real=True)
        tr_Ti_Q_Ya = sp.Symbol(r"\operatorname{tr}(T_i Q Y_a)", real=True)
        M_i = sp.Symbol("M_i", positive=True)
        A_i_exact_BL = sp.cancel(abs_res["A_i_u3_clean"].subs({delta_BL: 0, kappa_13_V: 0, d_m0: 0}))
        expected_A_i_BL = (
            N_C * (M_V**2 - M_i**2) / (8 * sp.pi**2 * F_V) * tr_Ti_Q_Ua
            - F**2 / (2 * F_V * (M_P**2 - m_a**2)) * tr_Ti_Q_Ya
        )
        self.assertEqual(sp.cancel(A_i_exact_BL - expected_A_i_BL), 0)
        # Zero explicit Z_a in A_i^{U(3)} and B_{ij}^{U(3)} when written in (U_a, Y_a)
        self.assertEqual(sp.diff(abs_res["A_i_u3_clean"], Z_a), 0)
        self.assertEqual(sp.diff(abs_res["B_ij_u3_clean"], Z_a), 0)

        # Verify exact cancellation of excited-P exchange at (0, 0) for delta_A = delta_BL (all m_a, all Y_a!)
        tr_Q2_Ua = sp.Symbol(r"\operatorname{tr}(Q^2 U_a)", real=True)
        tr_Q2_Ya = sp.Symbol(r"\operatorname{tr}(Q^2 Y_a)", real=True)
        F_00_equal_delta = sp.cancel(abs_res["F_00_u3_degMV"].subs(delta_A, delta_BL))
        self.assertEqual(sp.diff(F_00_equal_delta, tr_Q2_Ya), 0)
        # At m_a = 0, c_gamma_uv = 0, delta_A = delta_BL: exact low-energy theorem F(0,0) = -(N_C/(4 pi^2)) tr(Q^2 U_a)
        F_00_low_ma = sp.cancel(F_00_equal_delta.subs({m_a: 0, c_gamma_uv: 0}))
        self.assertEqual(sp.cancel(F_00_low_ma + N_C / (4 * sp.pi**2) * tr_Q2_Ua), 0)

        # Verify all off-diagonal channels B_{ij} (i != j) remain strictly independent of Z_a, kappa_1^{VV}, d_{m0}
        B_splitP = abs_res["pf_univ_splitP"]["B_double"]
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                expr = B_splitP[i][j]
                for sym in (Z_a, kappa_1_VV, d_m0):
                    deriv = sp.expand(sp.diff(expr, sym).subs(sp.cos(theta_V) ** 2, 1 - sp.sin(theta_V) ** 2))
                    self.assertEqual(deriv, 0, f"Unexpected {sym} dependence in mixed channel ({i},{j})")

    def test_chiral_pi0_kampf_eqs_43_to_45_and_eq36(self) -> None:
        pi0 = chiral_pi0_pole_check()
        self.assertEqual(pi0["diff_eq43"], 0)
        self.assertEqual(pi0["diff_eq36_offshell"], 0)
        expected_vmd = (N_C / (12 * sp.pi**2 * F)) * M_V**4 / ((M_V**2 - s1) * (M_V**2 - s2))
        self.assertEqual(sp.cancel(pi0["F_pi0_VMD"] - expected_vmd), 0)
        expected_lmd = (
            -(F / 3)
            * ((s1 + s2) - N_C * M_V**4 / (4 * sp.pi**2 * F**2))
            / ((M_V**2 - s1) * (M_V**2 - s2))
        )
        self.assertEqual(sp.cancel(pi0["F_pi0_LMD"] - expected_lmd), 0)

    def test_gluophilic_low_mass_limits(self) -> None:
        gluo = gluophilic_low_mass_limit()
        self.assertEqual(gluo["eom_check_0"], sp.zeros(3, 3))
        self.assertEqual(gluo["H_rho_I_0"], 0)
        self.assertNotEqual(gluo["E_rho_I_0"], 0)
        val_large_m0 = float(gluo["c_gamma_hat_0_over_c_G_large_m0_num"])
        val_finite_m0 = float(gluo["c_gamma_hat_0_over_c_G_num"])
        self.assertAlmostEqual(val_large_m0, -1.927, delta=0.01)
        self.assertAlmostEqual(val_finite_m0, -1.858, delta=0.01)

    def test_alda_meson_pole_residues(self) -> None:
        poles = meson_pole_residue_check()
        # Check exact LO EOM on all three diagonalized eigenstates
        for name in ("pi0", "eta", "etap"):
            self.assertLess(poles[name]["eom_max_err"], 1e-12)
        # Check Alda:2026nrd central generator entries (neutral-meson-generators.md)
        self.assertAlmostEqual(poles["pi0"]["lam_u"], 1.01707, delta=1e-4)
        self.assertAlmostEqual(poles["eta"]["mass_GeV"], 0.49410, delta=1e-3)
        # Check positive, physically sized F_{P gamma gamma}(0,0) under U(3)-EOM (both deg and split M_V)
        self.assertGreater(poles["pi0"]["F_U3_degMV_GeV_inv"], 0.25)
        self.assertLess(poles["pi0"]["F_U3_degMV_GeV_inv"], 0.30)
        self.assertGreater(poles["eta"]["F_U3_degMV_GeV_inv"], 0.20)
        self.assertLess(poles["eta"]["F_U3_degMV_GeV_inv"], 0.35)
        self.assertGreater(poles["etap"]["F_U3_degMV_GeV_inv"], 0.25)
        self.assertLess(poles["etap"]["F_U3_degMV_GeV_inv"], 0.45)
        self.assertGreater(poles["etap"]["F_U3_splitMV_GeV_inv"], 0.25)
        # Confirm that bare-Y_a diagnostic flips eta' to a negative value
        self.assertLess(poles["etap"]["F_bare_degMV_GeV_inv"], -0.15)


# ---------------------------------------------------------------------------
# Deterministic derivation printout
# ---------------------------------------------------------------------------

def main() -> None:
    """Execute the step-by-step symbolic derivation and print all expressions in LaTeX."""
    print("=== Kampf:2011ty Odd-Parity RChT Mapping for Doubly Virtual ALP TFF (U(3)-EOM) ===")
    print("Units: GeV; metric (+---); canonical epsilon^{0123}=+1 (epsilon_{0123}=-1).")
    print("Amplitude convention (Messerli:2025rnv Eq. (9)): i M = i e^2 R F_{a gamma* gamma*}(s_1, s_2),")
    print("with R = epsilon_{mu nu rho sigma} eps_1^mu eps_2^nu q_1^rho q_2^sigma = -E.")
    print("All-incoming momenta p + q_1 + q_2 = 0, p^2 = m_a^2, q_1^2 = s_1, q_2^2 = s_2.")
    print("U(3)-EOM prescription: O_{14}^V and O_2^{VV} carry chi_-^{EOM} = -2 i nabla^mu u_mu (+2 i m_a^2 a U_a);")
    print("excited-P mixing i d_m <P chi_-> and OZI double-trace operators retain genuine quark-mass chi_- = -i a Y_a.\n")

    # Step 1: Canonical orientation conversion
    print("--- Step 1: Orientation conversion (Kampf:2011ty -> canonical) ---")
    R_canon, E_canon = reference_tensors(Q1_VEC, Q2_VEC, EPS1_VEC, EPS2_VEC, canonical=True)
    R_source, _ = reference_tensors(Q1_VEC, Q2_VEC, EPS1_VEC, EPS2_VEC, canonical=False)
    show("Canonical R / E ratio", sp.cancel(R_canon / E_canon))
    show("Canonical R / Source R ratio", sp.cancel(R_canon / R_source))
    eq35_canon = kampf_canonical_eq35_constraints()
    for sym, expr in eq35_canon.items():
        show(f"Canonical Kampf:2011ty Eq. (35) for {sym}", expr)
    bl_canon = kampf_canonical_bl_and_piprime()
    for sym, expr in bl_canon.items():
        show(f"Canonical phenomenological parameterization for {sym}", expr)

    # Step 2: Explicit Lorentz contractions
    print("--- Step 2: Explicit Lorentz contractions (normalized to canonical R) ---")
    v12, vv12, vv21 = standard_lorentz_contractions()
    for name, val in v12.items():
        show(f"Single-vector contraction {name} (V on photon 1, f_+ on photon 2) / R", val)
    for name in ("O1_VV", "O2_VV", "O3_VV", "O4_VV", "O_VVP", "O5_P"):
        show(f"Two-vector/P contraction {name} [(1,2) + (2,1)] / R", sp.factor(vv12[name] + vv21[name]))

    # Step 3: Tree-level excited pseudoscalar response
    print("--- Step 3: Tree-level excited pseudoscalar P response ---")
    lag_Pk, sol_Pk = solve_excited_pseudoscalar_response()
    show("Quadratic + linear excited-P Lagrangian for mode P_k", lag_Pk)
    show("Classical solution P_k(m_a^2) from Euler-Lagrange equation", sol_Pk)

    # Step 4: Exact dictionary to (c_i, d_i)
    print("--- Step 4: Exact U(3)-EOM dictionary between Kampf:2011ty kappa_i^X and (c_i, d_i) ---")
    mapping = derive_ruiz_femenia_dictionary(use_u3_eom=True)
    show("Kampf:2011ty U(3)-EOM single-vector coefficient of W_i(s_1) (single-trace, no P)", mapping["kampf_single_W1"])
    show("Kampf:2011ty U(3)-EOM two-vector coefficient of W_i(s_1) W_j(s_2) (single-trace, no P)", mapping["kampf_double_W1W2"])
    for key, val in mapping["dictionary"].items():
        show(f"Exact U(3)-EOM dictionary: {key}", val)
    for key, val in mapping["rf_ope_check"].items():
        show(f"Kampf:2011ty Eq. (35) image of {key}", val)

    # Step 5: Exact partial-fraction decomposition under Kampf:2011ty Eq. (35)
    print("--- Step 5: Exact U(3)-EOM partial-fraction decomposition under Kampf:2011ty Eq. (35) ---")
    abs_res = derive_abstract_partial_fractions_eq35(use_u3_eom=True)
    show("Single-vector s_1 coefficient v1_i under Eq. (35)", abs_res["v1_i_abstract"])
    show("Single-vector s_2 coefficient v2_i under Eq. (35) (must vanish)", abs_res["v2_i_abstract"])
    show("UV constant residual C_UV (universal R_i = F_V tr(T_i Q))", abs_res["pf_univ_deg"]["C_UV"])
    show(
        "UV constant residual C_UV (universal R_i, c_gamma(mu_had) = 0)",
        sp.cancel(abs_res["pf_univ_deg"]["C_UV"].subs(c_gamma_uv, 0)),
    )
    show(
        "UV constant residual C_UV (SU(3)-split residues R_i = F_V tr(T_i Q) + Delta R_i)",
        sp.collect(sp.expand(abs_res["pf_split_res"]["C_UV"]), [dR_rho, dR_omega, dR_phi]),
    )

    tr_Ti_Q_Ua = sp.Symbol(r"\operatorname{tr}(T_i Q U_a)", real=True)
    tr_Ti_Q = sp.Symbol(r"\operatorname{tr}(T_i Q)", real=True)
    tr_Ti_Q_Pa = sp.Symbol(r"\operatorname{tr}(T_i Q \mathcal{P}_a)", real=True)
    tr_Ti_Tj_Ua = sp.Symbol(r"\operatorname{tr}(T_i T_j U_a)", real=True)
    tr_Ti_Tj = sp.Symbol(r"\operatorname{tr}(T_i T_j)", real=True)
    tr_Ti_Tj_Pa = sp.Symbol(r"\operatorname{tr}(T_i T_j \mathcal{P}_a)", real=True)

    show("Single-propagator A_i^{U(3)} (abstract P_a, universal R_j, split M_i)", sp.collect(sp.expand(abs_res["A_i_abstract"]), [tr_Ti_Q_Ua, tr_Ti_Q, tr_Ti_Q_Pa]))
    show("Single-propagator A_i^{U(3)} (clean separated form: deg M_P, delta_BL, split M_i)", abs_res["A_i_u3_clean"])
    show("Difference A_i_degP_BL - A_i_u3_clean", abs_res["diff_A_clean"])
    show(
        "Single-propagator A_i^{U(3)} (deg M_P, delta_BL = 0, split M_i, OZI = 0)",
        sp.cancel(abs_res["A_i_u3_clean"].subs({delta_BL: 0, kappa_13_V: 0, d_m0: 0})),
    )
    show(
        "Single-propagator A_i^{U(3)} (vector-only LMD: kappa_3^{PV}=0, M_i = M_V, OZI = 0)",
        sp.cancel(
            abs_res["A_i_degP_general_k3PV"].subs(
                {kappa_3_PV: 0, sp.Symbol("M_i", positive=True): M_V, kappa_13_V: 0, d_m0: 0}
            )
        ),
    )

    show("Double-propagator B_{ij}^{U(3)} (abstract P_a, split M_i, M_j)", sp.collect(sp.expand(abs_res["B_ij_abstract"]), [tr_Ti_Tj_Ua, tr_Ti_Tj, tr_Ti_Tj_Pa]))
    show("Double-propagator B_{ij}^{U(3)} (clean separated form: deg M_P, delta_BL & delta_A, split M_i, M_j)", abs_res["B_ij_u3_clean"])
    show("Difference B_ij_degP_BL - B_ij_u3_clean", abs_res["diff_B_clean"])
    show("Symmetric doubly-virtual 1/Q^2 tail lim_{Q^2->oo} Q^2 F^{U(3)}(-Q^2,-Q^2) = 2 sum_i R_i A_i^{U(3)}", abs_res["sym_tail_u3_clean"])
    show("Difference concrete 2 sum_i R_i A_i^{U(3)} - sym_tail_u3_clean", abs_res["diff_tail"])
    show("Real-photon limit F^{U(3)}(0, 0) (M_i = M_V, universal R_i, OZI = 0)", abs_res["F_00_u3_expected"])
    show("Difference F_00_u3_degMV - F_00_u3_expected", abs_res["diff_F_00_u3"])

    # Step 5b: Diagnostic bare-Y_a source-prescription shift
    print("--- Step 5b: Diagnostic source-prescription shift Delta F = F^{bare-Y_a} - F^{U(3)-EOM} ---")
    spurious = spurious_bare_chi_shift()
    show("Source-prescription shift Delta A_i = A_i^{bare-Y_a} - A_i^{U(3)}", spurious["delta_A_i_spurious"])
    show("Source-prescription shift Delta B_{ij} = B_{ij}^{bare-Y_a} - B_{ij}^{U(3)}", spurious["delta_B_ij_spurious"])
    show("Source-prescription real-photon shift Delta F(0, 0) (M_i = M_V, universal R_i)", spurious["delta_F_00_spurious"])

    # Step 6: Chiral pi^0 pole checks, low-m_a gluophilic limits, and Alda:2026nrd meson poles
    print("--- Step 6: Chiral-limit pi^0 checks (Kampf:2011ty Eqs. (36), (43)-(45)) ---")
    pi0 = chiral_pi0_pole_check()
    show("Chiral-limit pi^0 F(s1, s2) for general kappa_3^{PV}", pi0["F_pi0_general"])
    show("Difference vs Kampf:2011ty Eq. (43)", pi0["diff_eq43"])
    show("Vector-only LMD (kappa_3^{PV}=0) Eq. (44)", pi0["F_pi0_LMD"])
    show("Exact Brodsky-Lepage VMD (delta_BL=0) Eq. (45)", pi0["F_pi0_VMD"])
    show("Off-shell pi^0 difference vs Kampf:2011ty Eq. (36)", pi0["diff_eq36_offshell"])

    print("--- Step 7: Low-m_a purely gluophilic source limit (Alda:2026nrd) ---")
    gluo = gluophilic_low_mass_limit()
    show("S(m_a=0)", gluo["S_0"])
    show("Z_a(m_a=0)", gluo["Z_0"])
    show("E_{rho I}(m_a=0) = tr(T_rho T_I U_a(0))", gluo["E_rho_I_0"])
    show("H_{rho I}(m_a=0) = tr(T_rho T_I Y_a(0))", gluo["H_rho_I_0"])
    show("widehat{c}_gamma(0) / c_G (symbolic)", gluo["c_gamma_hat_0_over_c_G"])
    print(f"widehat{{c}}_gamma(0) / c_G (Alda:2026nrd central fit, finite m_0^2) = {gluo['c_gamma_hat_0_over_c_G_num']}")
    print(f"widehat{{c}}_gamma(0) / c_G (Alda:2026nrd quark masses, m_0^2 -> oo) = {gluo['c_gamma_hat_0_over_c_G_large_m0_num']}\n")

    print("--- Step 8: Alda:2026nrd meson-pole F_{P gamma gamma}(0, 0) audit (delta_BL = delta_A = 0, OZI = 0) ---")
    poles = meson_pole_residue_check()
    for name, vals in poles.items():
        print(
            f"{name:4s}: m = {vals['mass_GeV']:.5f} GeV, Z_P = {vals['Z_P_GeV']:+.4f} GeV, "
            f"F_WZW = {vals['F_WZW_GeV_inv']:+.4f}, "
            f"F_U3(deg M_V) = {vals['F_U3_degMV_GeV_inv']:+.4f}, "
            f"F_U3(split M_V) = {vals['F_U3_splitMV_GeV_inv']:+.4f}, "
            f"F_bare(deg M_V) = {vals['F_bare_degMV_GeV_inv']:+.4f} GeV^-1"
        )
    print()


if __name__ == "__main__":
    if "--test" in sys.argv:
        sys.argv = [arg for arg in sys.argv if arg != "--test"]
        unittest.main()
    else:
        main()
