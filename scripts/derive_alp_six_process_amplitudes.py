"""Derive and verify complete tree-level amplitudes for six ALP-hadron/photon processes.

Processes covered:
    1. a(p_a) -> gamma(q_1, eps_1) gamma(q_2, eps_2)
    2. a(p_a) -> 3 pi  (pi^0 pi^0 pi^0 and pi^0 pi^+ pi^-)
    3. a(p_a) -> eta pi pi  (eta pi^0 pi^0 and eta pi^+ pi^-)
    4. a(p_a) -> gamma pi pi  (gamma pi^+ pi^- and gamma pi^0 pi^0)
    5. a(p_a) -> gamma l^+ l^-  (Dalitz conversion + direct lepton bremsstrahlung)
    6. eta(p_eta) -> pi pi a(p_a)  (pi^0 pi^0 a and pi^+ pi^- a)

Invocation:
    .venv/bin/python scripts/derive_alp_six_process_amplitudes.py
    .venv/bin/python scripts/derive_alp_six_process_amplitudes.py --test -v

Inputs and provenance:
    - memory/extracts/Alda:2026nrd/appendix-a-expansion.md
    - memory/alp/photon/alp-photon-invariant-from-mixing.md
    - memory/alp/photon/alp-photon-odd-action-phase-matching.md
    - memory/alp/lepton-pair/alp-doubly-virtual-tff-physics-summary.md
    - memory/alp/lepton-pair/alp-kampf-tff-mapping.md
    - memory/alp/lepton-pair/alp-lepton-pair-normalization.md
    - memory/alp/lepton-pair/alp-isovector-pion-production-amplitude.md
    - memory/alp/three-pseudoscalar/alp-phi3-lo-chipt-derivation.md
    - memory/alp/three-pseudoscalar/alp-three-meson-generic-generators.md
    - memory/alp/three-pseudoscalar/alp-three-meson-amplitudes-widths.md
    - memory/alp/three-pseudoscalar/a3p-vector-exchange-amplitude.md
    - memory/alp/three-pseudoscalar/odd-parity-three-pseudoscalar-audit.md
    - memory/alp/photon-two-pseudoscalar/alp-photon-pp-hypotheses-2-3.md
    - memory/alp/photon-two-pseudoscalar/wzw-alp-photon-pp-amplitude.md

Conventions and units:
    - Natural units (hbar = c = 1), masses and decay constants in GeV.
    - Metric g_{mu nu} = diag(+1, -1, -1, -1), canonical Levi-Civita tensor
      epsilon^{0123} = +1 (hence epsilon_{0123} = -1; Bauer:2020jbp).
    - S-matrix convention S = 1 + i T, QED interaction L_QED = -e Q_f A_mu fbar gamma^mu f
      (with Q_ell = -1 for charged leptons, v_mu = -e Q A_mu for quarks).
    - Alda:2026nrd pseudoscalar nonet Phi = sum_k lambda_k P_k with
      tr(lambda_k lambda_l) = 2 delta_{kl}, u = exp(i Phi / (2 f_pi)), f_pi ~ 0.093 GeV.
    - No-mixing ALP couplings: widehat{c}_q^A = -M_a^{-1}(C),
      widehat{c}_q^P = -c_q^{AP} + widehat{c}_q^A, chi_0 = 2 B_0 m_q = diag(chi_u, chi_d, chi_s),
      widehat{c}_gamma(m_a) = c_gamma(mu_had) - 2 N_C tr(Q^2 widehat{c}_q^A).
    - Odd-parity RChT hypotheses:
      * Hypothesis 2: Kampf:2011ty single/two-vector + excited P(1300) with U(3) EOM
        substitution in O_{14}^V, O_2^{VV} (c_3 = d_2 = 0), plus optional OZI double-trace
        couplings (kappa_{13}^V, kappa_1^{VV}, d_{m0}) and charged c_4 = M_V kappa_{15}^V.
      * Hypothesis 3: pure vector-only double-VMD limit M_P -> oo, delta_BL = 0, OZI = 0.
"""

from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import permutations
import unittest

import sympy as sp
from sympy.combinatorics import Permutation

import derive_alp_kampf_tff_mapping as kampf_tff
import derive_alp_photon_pp_hypotheses_2_3 as photon_pp
import derive_wzw_alp_photon_two_pseudoscalar as wzw_pp


# ---------------------------------------------------------------------------
# Shared symbols and matrices
# ---------------------------------------------------------------------------

METRIC_DIAG = (1, -1, -1, -1)
METRIC_MAT = sp.diag(1, -1, -1, -1)
EPS_LOWER_PERMS = [(idx, -sp.LeviCivita(*idx)) for idx in permutations(range(4))]
EPS_UPPER_PERMS = [(idx, sp.LeviCivita(*idx)) for idx in permutations(range(4))]

e_charge = sp.Symbol("e", positive=True)
alpha_em = sp.Symbol(r"\alpha_{\mathrm{em}}", positive=True)
f_pi = sp.Symbol(r"f_\pi", positive=True)
f_a = sp.Symbol("f_a", positive=True)
F_V = sp.Symbol("F_V", positive=True)
G_V = sp.Symbol("G_V", positive=True)
M_V = sp.Symbol("M_V", positive=True)
M_Vp = sp.Symbol(r"M_{V'}", positive=True)
M_P = sp.Symbol("M_P", positive=True)
N_C = sp.Symbol("N_C", positive=True)

M_rho, M_omega, M_phi = sp.symbols(r"M_\rho M_\omega M_\phi", positive=True)
M_rho_ch = sp.Symbol(r"M_{\rho^\pm}", positive=True)
Gamma_rho_ch = sp.Symbol(r"\Gamma_{\rho^\pm}", nonnegative=True)
Delta_rho_ch = sp.Symbol(r"\Delta_{\rho^\pm}")  # M_{rho^pm}^2 - i M_{rho^pm} Gamma_{rho^pm}

theta_V = sp.Symbol(r"\theta_V", real=True)
theta_eta = sp.Symbol(r"\theta_\eta", real=True)
delta_BL = sp.Symbol(r"\delta_{\mathrm{BL}}", real=True)
delta_A = sp.Symbol(r"\delta_A", real=True)
d_m, d_m0 = sp.symbols("d_m d_{m0}", real=True)
kappa_13_V = sp.Symbol(r"\kappa_{13}^{V}", real=True)
kappa_1_VV = sp.Symbol(r"\kappa_{1}^{VV}", real=True)
c_4 = sp.Symbol("c_4", real=True)

c_gamma_had = sp.Symbol(r"c_\gamma(\mu_{\mathrm{had}})", real=True)
c_gamma_hat = sp.Symbol(r"\widehat{c}_\gamma", real=True)
c_ell = sp.Symbol(r"c_\ell", real=True)
Q_ell = sp.Symbol(r"Q_\ell", real=True)

m_a = sp.Symbol("m_a", positive=True)
m_pi0 = sp.Symbol(r"m_{\pi^0}", positive=True)
m_pip = sp.Symbol(r"m_{\pi^\pm}", positive=True)
m_eta = sp.Symbol(r"m_\eta", positive=True)
m_ell = sp.Symbol(r"m_\ell", positive=True)

s_inv, t_inv, u_inv = sp.symbols("s t u", real=True)
s_ll, t_ell, u_ell = sp.symbols(r"s_{\ell\ell} t_\ell u_\ell", real=True)
cos_theta = sp.Symbol(r"\cos\theta_\ell", real=True)

chi_u, chi_d, chi_s = sp.symbols(r"\chi_u \chi_d \chi_s", real=True)
cA_u = sp.Symbol(r"(\widehat{c}_q^A)_{uu}", real=True)
cA_d = sp.Symbol(r"(\widehat{c}_q^A)_{dd}", real=True)
cA_s = sp.Symbol(r"(\widehat{c}_q^A)_{ss}", real=True)
cP_u = sp.Symbol(r"(\widehat{c}_q^P)_{uu}", real=True)
cP_d = sp.Symbol(r"(\widehat{c}_q^P)_{dd}", real=True)
cP_s = sp.Symbol(r"(\widehat{c}_q^P)_{ss}", real=True)

d_pi0_u = sp.Symbol(r"d_{\pi^0,u}", real=True)
d_pi0_d = sp.Symbol(r"d_{\pi^0,d}", real=True)
d_pi0_s = sp.Symbol(r"d_{\pi^0,s}", real=True)
d_eta_u = sp.Symbol(r"d_{\eta,u}", real=True)
d_eta_d = sp.Symbol(r"d_{\eta,d}", real=True)
d_eta_s = sp.Symbol(r"d_{\eta,s}", real=True)

CHARGE_MATRIX = sp.diag(sp.Rational(2, 3), -sp.Rational(1, 3), -sp.Rational(1, 3))
CHI_0_MAT = sp.diag(chi_u, chi_d, chi_s)
C_Q_A_MAT = sp.diag(cA_u, cA_d, cA_s)
C_Q_P_MAT = sp.diag(cP_u, cP_d, cP_s)

LAMBDA_PI0_GEN = sp.diag(d_pi0_u, d_pi0_d, d_pi0_s)
LAMBDA_ETA_GEN = sp.diag(d_eta_u, d_eta_d, d_eta_s)
LAMBDA_PI0_ISO = sp.diag(1, -1, 0)

ETA_ISO_U = sp.cos(theta_eta) / sp.sqrt(3) - sp.sqrt(sp.Rational(2, 3)) * sp.sin(theta_eta)
ETA_ISO_S = -2 * sp.cos(theta_eta) / sp.sqrt(3) - sp.sqrt(sp.Rational(2, 3)) * sp.sin(theta_eta)
LAMBDA_ETA_ISO = sp.diag(ETA_ISO_U, ETA_ISO_U, ETA_ISO_S)

# Outgoing charged-pion generators lambda_{pi^pm}^dagger = lambda_{pi^mp}
LAMBDA_PIP_OUT = sp.sqrt(2) * sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]])
LAMBDA_PIM_OUT = sp.sqrt(2) * sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])

# Charged vector-meson generators (unit normalized, T_{rho^+} = E_{12}, T_{rho^-} = E_{21})
T_RHO_PLUS = sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])
T_RHO_MINUS = sp.Matrix([[0, 0, 0], [1, 0, 0], [0, 0, 0]])

ISOSPIN_PI0_SUBS = {d_pi0_u: 1, d_pi0_d: -1, d_pi0_s: 0}
ISOSPIN_ETA_SUBS = {d_eta_u: ETA_ISO_U, d_eta_d: ETA_ISO_U, d_eta_s: ETA_ISO_S}


def show(label: str, expression: sp.Expr) -> None:
    """Print deterministic LaTeX output using SymPy's standard renderer."""
    print(f"{label}:\n{sp.latex(expression)}\n")


def fast_reduce_trig(expression: sp.Expr, angle: sp.Expr = theta_V, combine: bool = False) -> sp.Expr:
    """Fast trigonometric reduction replacing cos(angle)^k -> cos^(k%2) * (1 - sin^2)^(k//2)."""
    cos_a = sp.cos(angle)
    sin_a = sp.sin(angle)

    def _strip_cos_powers(poly_expr: sp.Expr) -> sp.Expr:
        ex = sp.expand(poly_expr)
        # Replace all cos(angle)^k for k >= 2 via Wild pattern matching on powers
        k = sp.Wild("k", properties=[lambda p: p.is_Integer and p >= 2])
        return sp.expand(
            ex.replace(
                cos_a**k,
                lambda k: cos_a ** (k % 2) * (1 - sin_a**2) ** (k // 2),
            )
        )

    expr = _strip_cos_powers(expression)
    if expr == 0 or not combine:
        return expr
    num, den = sp.fraction(sp.together(expr))
    num = _strip_cos_powers(num)
    return sp.Integer(0) if num == 0 else sp.cancel(num / den)


def commutator(mat_a: sp.Matrix, mat_b: sp.Matrix) -> sp.Matrix:
    return mat_a * mat_b - mat_b * mat_a


def anticommutator(mat_a: sp.Matrix, mat_b: sp.Matrix) -> sp.Matrix:
    return mat_a * mat_b + mat_b * mat_a


def neutral_vector_basis(angle: sp.Expr = theta_V) -> list[tuple[str, sp.Matrix, sp.Expr]]:
    """Orthonormal neutral vector basis (rho, omega, phi) with tr(T_i T_j) = delta_{ij}."""
    T_rho = sp.diag(1, -1, 0) / sp.sqrt(2)
    T_omega_I = sp.diag(1, 1, 0) / sp.sqrt(2)
    T_phi_I = sp.diag(0, 0, 1)
    T_omega = sp.cos(angle) * T_omega_I - sp.sin(angle) * T_phi_I
    T_phi = sp.sin(angle) * T_omega_I + sp.cos(angle) * T_phi_I
    return [
        ("rho", T_rho, M_rho),
        ("omega", T_omega, M_omega),
        ("phi", T_phi, M_phi),
    ]


def real_photon_conversion_matrix(angle: sp.Expr = theta_V, degenerate: bool = False) -> sp.Matrix:
    """Real-photon vector conversion matrix W_gamma(0) = sum_i (R_i / M_i^2) T_i."""
    if degenerate:
        return (F_V / M_V**2) * CHARGE_MATRIX
    result = sp.zeros(3, 3)
    for _, T_vec, mass_vec in neutral_vector_basis(angle):
        residue = F_V * sp.trace(T_vec * CHARGE_MATRIX)
        result += (residue / mass_vec**2) * T_vec
    return result.applyfunc(sp.expand)


# ---------------------------------------------------------------------------
# Process 1: a(p_a) -> gamma(q_1, eps_1) gamma(q_2, eps_2)
# ---------------------------------------------------------------------------

def derive_process_1_diphoton() -> dict[str, object]:
    """Derive a -> gamma gamma sign convention, F_{a gamma gamma}(0,0), and width."""
    q1_out = sp.Matrix([m_a / 2, 0, 0, m_a / 2])
    q2_out = sp.Matrix([m_a / 2, 0, 0, -m_a / 2])
    eps1_pol = sp.Matrix([0, 1, 0, 0])
    eps2_pol = sp.Matrix([0, 0, 1, 0])

    def contract_FFtilde(q1: sp.Matrix, q2: sp.Matrix, fourier_sign: sp.Expr) -> tuple[sp.Expr, sp.Expr]:
        q1_low = METRIC_MAT * q1
        q2_low = METRIC_MAT * q2
        e1_low = METRIC_MAT * eps1_pol
        e2_low = METRIC_MAT * eps2_pol
        F1_low = fourier_sign * (q1_low * e1_low.T - e1_low * q1_low.T)
        F2_low = fourier_sign * (q2_low * e2_low.T - e2_low * q2_low.T)
        fftilde = sum(
            eps_val * F1_low[mu, nu] * F2_low[rho, sigma]
            for (mu, nu, rho, sigma), eps_val in EPS_UPPER_PERMS
        )
        tensor_R = sum(
            eps_val * eps1_pol[mu] * eps2_pol[nu] * q1[rho] * q2[sigma]
            for (mu, nu, rho, sigma), eps_val in EPS_LOWER_PERMS
        )
        return sp.cancel(fftilde), sp.cancel(tensor_R)

    fftilde_out, R_out = contract_FFtilde(q1_out, q2_out, sp.I)
    fftilde_in, R_in = contract_FFtilde(-q1_out, -q2_out, -sp.I)
    ratio_out = sp.cancel(fftilde_out / R_out)
    ratio_in = sp.cancel(fftilde_in / R_in)

    c_gamma_hat_expr = sp.expand(c_gamma_had - 2 * N_C * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT))
    F_wzw = sp.cancel(ratio_out * c_gamma_hat_expr / (16 * sp.pi**2 * f_a))

    vecs = neutral_vector_basis(theta_V)
    anti_cP_chi = anticommutator(C_Q_P_MAT, CHI_0_MAT)
    tr_anti_cP_chi = sp.trace(anti_cP_chi)

    C_UV_h2 = c_gamma_had / (4 * sp.pi**2 * f_a)
    A_single_h2 = []
    B_double_h2 = []
    for i_idx, (_, T_i, M_i) in enumerate(vecs):
        A_i = (
            sp.trace(T_i * CHARGE_MATRIX * C_Q_A_MAT)
            / f_a
            * (N_C * (M_V**2 - M_i**2) / (4 * sp.pi**2 * F_V) + 2 * f_pi**2 * delta_BL / F_V)
            + f_pi**2 * (1 + delta_BL) / (f_a * F_V * (M_P**2 - m_a**2))
            * sp.trace(T_i * CHARGE_MATRIX * anti_cP_chi)
            + sp.trace(T_i * CHARGE_MATRIX)
            * tr_anti_cP_chi
            / f_a
            * (
                16 * sp.sqrt(2) * kappa_13_V
                + (d_m0 / d_m) * f_pi**2 * (1 + delta_BL) / (3 * F_V * (M_P**2 - m_a**2))
            )
        )
        A_single_h2.append(A_i)

        row = []
        for j_idx, (_, T_j, M_j) in enumerate(vecs):
            delta_ij = sp.Integer(1) if i_idx == j_idx else sp.Integer(0)
            B_ij = (
                sp.trace(T_i * T_j * C_Q_A_MAT)
                / f_a
                * (
                    -(N_C * M_V**2 / (4 * sp.pi**2 * F_V**2) + 2 * f_pi**2 * delta_BL / F_V**2)
                    * (M_i**2 + M_j**2)
                    + 2 * f_pi**2 * m_a**2 / F_V**2
                )
                - 2 * f_pi**2 * M_V**2 * (1 + delta_A) / (f_a * F_V**2 * (M_P**2 - m_a**2))
                * sp.trace(T_i * T_j * anti_cP_chi)
                - delta_ij
                * tr_anti_cP_chi
                / f_a
                * (
                    32 * kappa_1_VV
                    + (d_m0 / d_m) * 2 * f_pi**2 * M_V**2 * (1 + delta_A)
                    / (3 * F_V**2 * (M_P**2 - m_a**2))
                )
            )
            row.append(B_ij)
        B_double_h2.append(row)

    def eval_tff(s1_val: sp.Expr, s2_val: sp.Expr, soften_Vp: bool = False) -> sp.Expr:
        W1 = [F_V * sp.trace(T_i * CHARGE_MATRIX) / (M_i**2 - s1_val) for _, T_i, M_i in vecs]
        W2 = [F_V * sp.trace(T_i * CHARGE_MATRIX) / (M_i**2 - s2_val) for _, T_i, M_i in vecs]
        soft1 = M_Vp**2 / (M_Vp**2 - s1_val) if soften_Vp else sp.Integer(1)
        soft2 = M_Vp**2 / (M_Vp**2 - s2_val) if soften_Vp else sp.Integer(1)
        expr = C_UV_h2
        for i in range(3):
            expr += A_single_h2[i] * (W1[i] * soft2 + soft1 * W2[i])
        for i in range(3):
            for j in range(3):
                expr += B_double_h2[i][j] * W1[i] * W2[j]
        return expr

    F_h2_split_00 = eval_tff(0, 0)
    W_gamma_0 = real_photon_conversion_matrix(theta_V, degenerate=False)
    F_h2_split_00_compact = (
        c_gamma_hat_expr / (4 * sp.pi**2 * f_a)
        + 2 * f_pi**2 * m_a**2 / (f_a * F_V**2) * sp.trace(W_gamma_0**2 * C_Q_A_MAT)
        + 2 * f_pi**2 * (1 + delta_BL) / (f_a * F_V * (M_P**2 - m_a**2))
        * sp.trace(W_gamma_0 * CHARGE_MATRIX * anti_cP_chi)
        - 2 * f_pi**2 * M_V**2 * (1 + delta_A) / (f_a * F_V**2 * (M_P**2 - m_a**2))
        * sp.trace(W_gamma_0**2 * anti_cP_chi)
        + tr_anti_cP_chi / f_a * (
            32 * sp.sqrt(2) * kappa_13_V * sp.trace(W_gamma_0 * CHARGE_MATRIX)
            - 32 * kappa_1_VV * sp.trace(W_gamma_0**2)
            + (d_m0 / d_m) * 2 * f_pi**2 / (3 * F_V * (M_P**2 - m_a**2))
            * (
                (1 + delta_BL) * sp.trace(W_gamma_0 * CHARGE_MATRIX)
                - (M_V**2 / F_V) * (1 + delta_A) * sp.trace(W_gamma_0**2)
            )
        )
    )

    deg_subs = {M_rho: M_V, M_omega: M_V, M_phi: M_V}
    h3_subs = {delta_BL: 0, delta_A: 0, kappa_13_V: 0, kappa_1_VV: 0, d_m0: 0}

    F_h2_deg_00 = F_h2_split_00_compact.subs(deg_subs)
    F_h2_deg_00_compact = (
        c_gamma_hat_expr / (4 * sp.pi**2 * f_a)
        + 2 * f_pi**2 * m_a**2 / (f_a * M_V**4) * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT)
        - 2 * f_pi**2 * (delta_A - delta_BL) / (f_a * M_V**2 * (M_P**2 - m_a**2))
        * sp.trace(CHARGE_MATRIX**2 * anti_cP_chi)
        + sp.trace(CHARGE_MATRIX**2) * tr_anti_cP_chi / f_a * (
            32 * sp.sqrt(2) * F_V / M_V**2 * kappa_13_V
            - 32 * F_V**2 / M_V**4 * kappa_1_VV
            - (d_m0 / d_m) * 2 * f_pi**2 * (delta_A - delta_BL) / (3 * M_V**2 * (M_P**2 - m_a**2))
        )
    )

    # Hypothesis 3 (M_P -> oo, delta_BL = 0, OZI = 0)
    F_h3_split_00 = (
        c_gamma_hat_expr / (4 * sp.pi**2 * f_a)
        + 2 * f_pi**2 * m_a**2 / (f_a * F_V**2) * sp.trace(W_gamma_0**2 * C_Q_A_MAT)
    )
    F_h3_deg_00 = (
        c_gamma_hat_expr / (4 * sp.pi**2 * f_a)
        + 2 * f_pi**2 * m_a**2 / (f_a * M_V**4) * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT)
    )

    # Polarization sum for |eps_{mu nu rho sigma} eps1^{*mu} eps2^{*nu} q1^rho q2^sigma|^2
    pols = [sp.Matrix([0, 1, 0, 0]), sp.Matrix([0, 0, 1, 0])]
    pol_sum_R2 = sp.Integer(0)
    for e1 in pols:
        for e2 in pols:
            val = sum(
                eps_val * e1[mu] * e2[nu] * q1_out[rho] * q2_out[sigma]
                for (mu, nu, rho, sigma), eps_val in EPS_LOWER_PERMS
            )
            pol_sum_R2 += sp.expand(val**2)
    pol_sum_R2 = sp.cancel(pol_sum_R2)

    F_sym = sp.Symbol(r"F_{a\gamma\gamma}(0,0)")
    gamma_a_gg = sp.cancel(
        sp.Rational(1, 2) * (1 / (16 * sp.pi * m_a))
        * (4 * sp.pi * alpha_em) ** 2 * pol_sum_R2 * sp.Abs(F_sym) ** 2
    )

    return {
        "ratio_out": ratio_out,
        "ratio_in": ratio_in,
        "c_gamma_hat": c_gamma_hat_expr,
        "F_wzw": F_wzw,
        "A_single_h2": A_single_h2,
        "B_double_h2": B_double_h2,
        "eval_tff": eval_tff,
        "F_h2_split_00": F_h2_split_00,
        "F_h2_split_00_compact": F_h2_split_00_compact,
        "F_h2_deg_00": F_h2_deg_00,
        "F_h2_deg_00_compact": F_h2_deg_00_compact,
        "F_h3_split_00": F_h3_split_00,
        "F_h3_deg_00": F_h3_deg_00,
        "pol_sum_R2": pol_sum_R2,
        "gamma_a_gg": gamma_a_gg,
    }


# ---------------------------------------------------------------------------
# Generic LO-ChPT & even-parity G_V helpers for processes 2, 3, 6
# ---------------------------------------------------------------------------

def evaluate_lo_chpt_a_to_3p(
    gen_1: sp.Matrix,
    gen_2: sp.Matrix,
    gen_3: sp.Matrix,
    p_a_dot_p1: sp.Expr,
    p_a_dot_p2: sp.Expr,
    p_a_dot_p3: sp.Expr,
    cA_mat: sp.Matrix = C_Q_A_MAT,
    cP_mat: sp.Matrix = C_Q_P_MAT,
    chi_mat: sp.Matrix = CHI_0_MAT,
    outgoing_a: bool = False,
    incoming_leg1: bool = False,
) -> dict[str, sp.Expr]:
    """Derive LO-ChPT amplitude directly by functional differentiation of L_LO|_{a Phi^3}."""
    x1, x2, x3 = sp.symbols("x_1 x_2 x_3")
    a_sign = sp.Integer(1) if outgoing_a else sp.Integer(-1)
    leg_signs = [
        sp.Integer(-1) if incoming_leg1 else sp.Integer(1),
        sp.Integer(1),
        sp.Integer(1),
    ]
    dots = [p_a_dot_p1, p_a_dot_p2, p_a_dot_p3]
    kin_weights = [-a_sign * leg_signs[r] * dots[r] for r in range(3)]

    Phi = x1 * gen_1 + x2 * gen_2 + x3 * gen_3
    dPhi_dot_da = (
        kin_weights[0] * x1 * gen_1
        + kin_weights[1] * x2 * gen_2
        + kin_weights[2] * x3 * gen_3
    )

    L_kin_poly = sp.trace(cA_mat * commutator(Phi, commutator(Phi, dPhi_dot_da))) / (6 * f_a * f_pi)
    L_mass_poly = -sp.trace(Phi**3 * anticommutator(cP_mat, chi_mat)) / (12 * f_a * f_pi)

    M_kin = sp.diff(L_kin_poly, x1, x2, x3)
    M_mass = sp.diff(L_mass_poly, x1, x2, x3)

    T_12_3 = sp.expand(
        sp.trace(
            cA_mat
            * (
                commutator(gen_1, commutator(gen_2, gen_3))
                + commutator(gen_2, commutator(gen_1, gen_3))
            )
        )
    )
    T_13_2 = sp.expand(
        sp.trace(
            cA_mat
            * (
                commutator(gen_1, commutator(gen_3, gen_2))
                + commutator(gen_3, commutator(gen_1, gen_2))
            )
        )
    )
    T_23_1 = sp.expand(
        sp.trace(
            cA_mat
            * (
                commutator(gen_2, commutator(gen_3, gen_1))
                + commutator(gen_3, commutator(gen_2, gen_1))
            )
        )
    )
    return {
        "M_kin": sp.expand(M_kin),
        "M_mass": sp.expand(M_mass),
        "M_total": sp.expand(M_kin + M_mass),
        "T_12_3": T_12_3,
        "T_13_2": T_13_2,
        "T_23_1": T_23_1,
    }


def evaluate_gv_vector_exchange(
    gen_1: sp.Matrix,
    gen_2: sp.Matrix,
    gen_3: sp.Matrix,
    m1_sq: sp.Expr,
    m2_sq: sp.Expr,
    m3_sq: sp.Expr,
    ma_sq: sp.Expr,
    s12: sp.Expr,
    s13: sp.Expr,
    s23: sp.Expr,
    cA_mat: sp.Matrix = C_Q_A_MAT,
) -> dict[str, sp.Expr]:
    """Compute even-parity G_V charged-rho exchange (Proca pole + matching contact)."""
    gens = (gen_1, gen_2, gen_3)
    masses_sq = (m1_sq, m2_sq, m3_sq)
    pair_invs = {
        (0, 1): s12,
        (1, 0): s12,
        (0, 2): s13,
        (2, 0): s13,
        (1, 2): s23,
        (2, 1): s23,
    }
    charged_vectors = [
        (T_RHO_PLUS, T_RHO_MINUS),
        (T_RHO_MINUS, T_RHO_PLUS),
    ]

    prefactor = G_V**2 / (f_pi**3 * f_a * M_rho_ch**2)
    M_pole = sp.Integer(0)
    M_match = sp.Integer(0)

    for k in range(3):
        i, j = [idx for idx in range(3) if idx != k]
        s_ij = pair_invs[(i, j)]
        s_ik = pair_invs[(i, k)]
        s_jk = pair_invs[(j, k)]
        mi2, mj2, mk2 = masses_sq[i], masses_sq[j], masses_sq[k]

        Ja_dot_Jpp = (
            s_ij
            / 4
            * (
                (s_ij + mj2 - mi2) * (s_ik - mi2 - mk2)
                - (s_ij + mi2 - mj2) * (s_jk - mj2 - mk2)
            )
        )
        L_k_ij = (
            (s_ik - mi2 - mk2) * (ma_sq + mj2 - s_ik)
            - (s_jk - mj2 - mk2) * (ma_sq + mi2 - s_jk)
        ) / 4

        for T_V, T_Vbar in charged_vectors:
            X_V_ij = sp.trace(T_Vbar * commutator(gens[i], gens[j]))
            Y_V_k = sp.trace(T_V * commutator(gens[k], cA_mat))
            if X_V_ij == 0 or Y_V_k == 0:
                continue
            M_pole += prefactor * X_V_ij * Y_V_k * Ja_dot_Jpp / (Delta_rho_ch - s_ij)
            M_match += prefactor * X_V_ij * Y_V_k * L_k_ij

    return {
        "M_pole": M_pole,
        "M_match": sp.expand(M_match),
        "M_total": M_pole + sp.expand(M_match),
    }


def prove_four_scalar_odd_tree_zero() -> sp.Expr:
    """Prove epsilon_{mu nu rho sigma} p_a^mu p_1^nu p_2^rho p_3^sigma = 0 for p_a = p_1 + p_2 + p_3."""
    p1 = sp.Matrix(sp.symbols("p1_0:4"))
    p2 = sp.Matrix(sp.symbols("p2_0:4"))
    p3 = sp.Matrix(sp.symbols("p3_0:4"))
    pa = p1 + p2 + p3
    return sp.expand(sp.Matrix.hstack(pa, p1, p2, p3).det())


# ---------------------------------------------------------------------------
# Process 2: a(p_a) -> 3 pi (pi^0 pi^0 pi^0 and pi^0 pi^+ pi^-)
# ---------------------------------------------------------------------------

def derive_process_2_three_pion() -> dict[str, object]:
    """Derive LO-ChPT, odd tree zero, and even-parity G_V amplitudes for a -> 3 pi."""
    d1_000 = (m_a**2 + m_pi0**2 - t_inv) / 2
    d2_000 = (m_a**2 + m_pi0**2 - u_inv) / 2
    d3_000 = (m_a**2 + m_pi0**2 - s_inv) / 2
    lo_3pi0_gen = evaluate_lo_chpt_a_to_3p(
        LAMBDA_PI0_GEN, LAMBDA_PI0_GEN, LAMBDA_PI0_GEN, d1_000, d2_000, d3_000
    )
    lo_3pi0_iso = sp.factor(lo_3pi0_gen["M_total"].subs(ISOSPIN_PI0_SUBS))
    gv_3pi0 = evaluate_gv_vector_exchange(
        LAMBDA_PI0_GEN, LAMBDA_PI0_GEN, LAMBDA_PI0_GEN,
        m_pi0**2, m_pi0**2, m_pi0**2, m_a**2, s_inv, u_inv, t_inv,
    )

    # a(p_a) -> pi^0(p_0) pi^+(p_+) pi^-(p_-): s = (p_+ + p_-)^2, t = (p_0 + p_-)^2, u = (p_0 + p_+)^2
    d0_pm = (m_a**2 + m_pi0**2 - s_inv) / 2
    dp_pm = (m_a**2 + m_pip**2 - t_inv) / 2
    dm_pm = (m_a**2 + m_pip**2 - u_inv) / 2
    lo_pi0pipm_gen = evaluate_lo_chpt_a_to_3p(
        LAMBDA_PI0_GEN, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT, d0_pm, dp_pm, dm_pm
    )
    sum_rule_3pi = m_a**2 + m_pi0**2 + 2 * m_pip**2 - s_inv - t_inv
    lo_pi0pipm_gen_kin_s = sp.factor(lo_pi0pipm_gen["M_kin"].subs(u_inv, sum_rule_3pi))
    lo_pi0pipm_gen_mass = sp.collect(lo_pi0pipm_gen["M_mass"], [chi_u * cP_u, chi_d * cP_d])
    lo_pi0pipm_iso_kin = sp.factor(lo_pi0pipm_gen_kin_s.subs(ISOSPIN_PI0_SUBS))
    lo_pi0pipm_iso_mass = sp.factor(lo_pi0pipm_gen["M_mass"].subs(ISOSPIN_PI0_SUBS))
    lo_pi0pipm_iso = sp.expand(lo_pi0pipm_iso_kin + lo_pi0pipm_iso_mass)

    # Even-parity G_V exchange for a -> pi^0(1) pi^+(2) pi^-(3), s12 = u, s13 = t, s23 = s
    gv_pi0pipm_gen = evaluate_gv_vector_exchange(
        LAMBDA_PI0_GEN, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT,
        m_pi0**2, m_pip**2, m_pip**2, m_a**2, u_inv, t_inv, s_inv,
    )
    gv_pi0pipm_iso_pole = gv_pi0pipm_gen["M_pole"].subs(ISOSPIN_PI0_SUBS)
    gv_pi0pipm_iso_match = sp.factor(gv_pi0pipm_gen["M_match"].subs(ISOSPIN_PI0_SUBS))

    # Extract concise t-channel and u-channel pole numerators directly without slow rational cancel
    inv_t_pole = sp.Symbol("inv_t_pole")
    inv_u_pole = sp.Symbol("inv_u_pole")
    pole_linear = sp.expand(
        gv_pi0pipm_iso_pole.subs({1 / (Delta_rho_ch - t_inv): inv_t_pole, 1 / (Delta_rho_ch - u_inv): inv_u_pole})
    )
    gv_t_num_iso = sp.factor(pole_linear.coeff(inv_t_pole, 1))
    gv_u_num_iso = sp.factor(pole_linear.coeff(inv_u_pole, 1))

    # Concise on-shell forms (using s + t + u = m_a^2 + m_pi0^2 + 2 m_pip^2)
    pref_gv_iso = G_V**2 * (cA_u - cA_d) / (f_pi**3 * f_a * M_rho_ch**2)
    K_t = t_inv * (u_inv - s_inv) - (m_pi0**2 - m_pip**2) * (m_a**2 - m_pip**2)
    K_u = u_inv * (t_inv - s_inv) - (m_pi0**2 - m_pip**2) * (m_a**2 - m_pip**2)
    gv_t_num_iso_onshell = pref_gv_iso * t_inv * K_t
    gv_u_num_iso_onshell = pref_gv_iso * u_inv * K_u
    gv_match_iso_onshell = pref_gv_iso * (K_t + K_u)
    gv_tensor_iso_onshell = pref_gv_iso * Delta_rho_ch * (
        K_t / (Delta_rho_ch - t_inv) + K_u / (Delta_rho_ch - u_inv)
    )

    return {
        "odd_tree_det": prove_four_scalar_odd_tree_zero(),
        "lo_3pi0_gen": lo_3pi0_gen,
        "lo_3pi0_iso": lo_3pi0_iso,
        "gv_3pi0": gv_3pi0,
        "lo_pi0pipm_gen": lo_pi0pipm_gen,
        "lo_pi0pipm_gen_kin_s": lo_pi0pipm_gen_kin_s,
        "lo_pi0pipm_gen_mass": lo_pi0pipm_gen_mass,
        "lo_pi0pipm_iso_kin": lo_pi0pipm_iso_kin,
        "lo_pi0pipm_iso_mass": lo_pi0pipm_iso_mass,
        "lo_pi0pipm_iso": lo_pi0pipm_iso,
        "gv_pi0pipm_gen": gv_pi0pipm_gen,
        "gv_pi0pipm_iso_pole": gv_pi0pipm_iso_pole,
        "gv_pi0pipm_iso_match": gv_pi0pipm_iso_match,
        "gv_t_num_iso": gv_t_num_iso,
        "gv_u_num_iso": gv_u_num_iso,
        "gv_t_num_iso_onshell": gv_t_num_iso_onshell,
        "gv_u_num_iso_onshell": gv_u_num_iso_onshell,
        "gv_match_iso_onshell": gv_match_iso_onshell,
        "gv_tensor_iso_onshell": gv_tensor_iso_onshell,
    }


# ---------------------------------------------------------------------------
# Process 3: a(p_a) -> eta pi pi (eta pi^0 pi^0 and eta pi^+ pi^-)
# ---------------------------------------------------------------------------

def derive_process_3_eta_pipi() -> dict[str, object]:
    """Derive LO-ChPT, odd tree zero, and even-parity G_V amplitudes for a -> eta pi pi."""
    d_eta_00 = (m_a**2 + m_eta**2 - s_inv) / 2
    d_1_00 = (m_a**2 + m_pi0**2 - t_inv) / 2
    d_2_00 = (m_a**2 + m_pi0**2 - u_inv) / 2

    lo_etapi0pi0_gen = evaluate_lo_chpt_a_to_3p(
        LAMBDA_ETA_GEN, LAMBDA_PI0_GEN, LAMBDA_PI0_GEN, d_eta_00, d_1_00, d_2_00
    )
    lo_etapi0pi0_iso = sp.factor(
        lo_etapi0pi0_gen["M_total"].subs(ISOSPIN_PI0_SUBS).subs(d_eta_d, d_eta_u)
    )
    lo_etapi0pi0_theta = sp.factor(lo_etapi0pi0_iso.subs(d_eta_u, ETA_ISO_U))
    gv_etapi0pi0 = evaluate_gv_vector_exchange(
        LAMBDA_ETA_GEN, LAMBDA_PI0_GEN, LAMBDA_PI0_GEN,
        m_eta**2, m_pi0**2, m_pi0**2, m_a**2, u_inv, t_inv, s_inv,
    )

    d_eta_pm = (m_a**2 + m_eta**2 - s_inv) / 2
    d_p_pm = (m_a**2 + m_pip**2 - t_inv) / 2
    d_m_pm = (m_a**2 + m_pip**2 - u_inv) / 2
    sum_rule_etapipi = m_a**2 + m_eta**2 + 2 * m_pip**2 - s_inv - t_inv

    lo_etapipm_gen = evaluate_lo_chpt_a_to_3p(
        LAMBDA_ETA_GEN, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT, d_eta_pm, d_p_pm, d_m_pm
    )
    lo_etapipm_gen_kin_s = sp.factor(lo_etapipm_gen["M_kin"].subs(u_inv, sum_rule_etapipi))
    lo_etapipm_gen_mass = sp.collect(lo_etapipm_gen["M_mass"], [chi_u * cP_u, chi_d * cP_d])
    lo_etapipm_iso_kin = sp.expand(lo_etapipm_gen_kin_s.subs(d_eta_d, d_eta_u))
    lo_etapipm_iso = sp.factor(lo_etapipm_gen["M_total"].subs(u_inv, sum_rule_etapipi).subs(d_eta_d, d_eta_u))
    lo_etapipm_theta = sp.factor(lo_etapipm_iso.subs(d_eta_u, ETA_ISO_U))

    gv_etapipm_gen = evaluate_gv_vector_exchange(
        LAMBDA_ETA_GEN, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT,
        m_eta**2, m_pip**2, m_pip**2, m_a**2, u_inv, t_inv, s_inv,
    )
    gv_etapipm_iso_pole = sp.cancel(gv_etapipm_gen["M_pole"].subs(d_eta_d, d_eta_u))
    gv_etapipm_iso_match = sp.expand(gv_etapipm_gen["M_match"].subs(d_eta_d, d_eta_u))

    return {
        "lo_etapi0pi0_gen": lo_etapi0pi0_gen,
        "lo_etapi0pi0_iso": lo_etapi0pi0_iso,
        "lo_etapi0pi0_theta": lo_etapi0pi0_theta,
        "gv_etapi0pi0": gv_etapi0pi0,
        "lo_etapipm_gen": lo_etapipm_gen,
        "lo_etapipm_gen_kin_s": lo_etapipm_gen_kin_s,
        "lo_etapipm_gen_mass": lo_etapipm_gen_mass,
        "lo_etapipm_iso_kin": lo_etapipm_iso_kin,
        "lo_etapipm_iso": lo_etapipm_iso,
        "lo_etapipm_theta": lo_etapipm_theta,
        "gv_etapipm_gen": gv_etapipm_gen,
        "gv_etapipm_iso_pole": gv_etapipm_iso_pole,
        "gv_etapipm_iso_match": gv_etapipm_iso_match,
    }


# ---------------------------------------------------------------------------
# Process 4: a(p_a) -> gamma(k, eps_gamma) pi pi (pi^+ pi^- and pi^0 pi^0)
# ---------------------------------------------------------------------------

def derive_process_4_gamma_pipi() -> dict[str, object]:
    """Verify LO-ChPT zero, gamma pi^0 pi^0 zero, and coherent gamma pi^+ pi^- amplitude."""
    eps_a, eps_phi = sp.symbols("eps_a eps_phi")
    da_sym = sp.Symbol(r"\partial^\mu a")
    a_sym = sp.Symbol("a")
    pi0_f, pip_f, pim_f = sp.symbols(r"\pi^0 \pi^+ \pi^-")
    dpi0_f, dpip_f, dpim_f = sp.symbols(r"\partial\pi^0 \partial\pi^+ \partial\pi^-")

    phi_3x3 = eps_phi * (
        pi0_f * LAMBDA_PI0_ISO + pip_f * LAMBDA_PIM_OUT + pim_f * LAMBDA_PIP_OUT
    ) / (2 * f_pi)
    dphi_3x3 = eps_phi * (
        dpi0_f * LAMBDA_PI0_ISO + dpip_f * LAMBDA_PIM_OUT + dpim_f * LAMBDA_PIP_OUT
    ) / (2 * f_pi)

    u0_3x3 = -2 * dphi_3x3 + sp.Rational(1, 3) * commutator(phi_3x3, commutator(phi_3x3, dphi_3x3))
    ua_3x3 = eps_a * (2 * da_sym / f_a) * (
        C_Q_A_MAT - sp.Rational(1, 2) * commutator(phi_3x3, commutator(phi_3x3, C_Q_A_MAT))
    )
    chi_P_3x3 = eps_a * (a_sym / f_a) * anticommutator(C_Q_P_MAT, CHI_0_MAT)
    chi_plus_a_3x3 = 2 * anticommutator(phi_3x3, chi_P_3x3)

    L2_a_phi2_kin = sp.expand(sp.trace(u0_3x3 * ua_3x3)).coeff(eps_a, 1).coeff(eps_phi, 2)
    L2_a_phi2_mass = sp.expand(sp.trace(chi_plus_a_3x3)).coeff(eps_a, 1).coeff(eps_phi, 2)

    # Cross-check against scripts/derive_alp_photon_pp_hypotheses_2_3.py
    cA_pp = sp.diag(photon_pp.cA_u, photon_pp.cA_d, photon_pp.cA_s)
    cP_pp = sp.diag(photon_pp.cP_u, photon_pp.cP_d, photon_pp.cP_s)
    gens_pp = photon_pp.outgoing_pseudoscalar_generators()

    ch_pi0pi0_h2_split = photon_pp.build_channel_amplitude(
        gens_pp["pi0"], gens_pp["pi0"], cA_pp, cP_pp,
        mass_1=photon_pp.m_1, mass_2=photon_pp.m_2, hypothesis=2, degenerate_vectors=False, angle=0,
    )
    ch_pipm_h2_deg = photon_pp.build_channel_amplitude(
        gens_pp["pi+"], gens_pp["pi-"], cA_pp, cP_pp,
        mass_1=photon_pp.m_1, mass_2=photon_pp.m_2, hypothesis=2, degenerate_vectors=True, angle=0,
    )
    ch_pipm_h3_deg = photon_pp.build_channel_amplitude(
        gens_pp["pi+"], gens_pp["pi-"], cA_pp, cP_pp,
        mass_1=photon_pp.m_1, mass_2=photon_pp.m_2, hypothesis=3, degenerate_vectors=True, angle=0,
    )
    ch_pipm_h3_split = photon_pp.build_channel_amplitude(
        gens_pp["pi+"], gens_pp["pi-"], cA_pp, cP_pp,
        mass_1=photon_pp.m_1, mass_2=photon_pp.m_2, hypothesis=3, degenerate_vectors=False, angle=0,
    )

    pp_to_local = {
        photon_pp.e_charge: e_charge,
        photon_pp.f_pi: f_pi,
        photon_pp.f_a: f_a,
        photon_pp.F_V: F_V,
        photon_pp.G_V: G_V,
        photon_pp.M_V: M_V,
        photon_pp.M_P: M_P,
        photon_pp.N_C: N_C,
        photon_pp.M_rho: M_rho,
        photon_pp.M_omega: M_omega,
        photon_pp.M_phi: M_phi,
        photon_pp.M_rho_ch: M_rho_ch,
        photon_pp.delta_BL: delta_BL,
        photon_pp.delta_A: delta_A,
        photon_pp.d_m: d_m,
        photon_pp.d_m0: d_m0,
        photon_pp.kappa_13_V: kappa_13_V,
        photon_pp.kappa_1_VV: kappa_1_VV,
        photon_pp.c_4: c_4,
        photon_pp.m_a: m_a,
        photon_pp.m_1: m_pip,
        photon_pp.m_2: m_pip,
        photon_pp.s_inv: s_inv,
        photon_pp.t_inv: t_inv,
        photon_pp.u_inv: u_inv,
        photon_pp.chi_u: chi_u,
        photon_pp.chi_d: chi_d,
        photon_pp.chi_s: chi_s,
        photon_pp.cA_u: cA_u,
        photon_pp.cA_d: cA_d,
        photon_pp.cA_s: cA_s,
        photon_pp.cP_u: cP_u,
        photon_pp.cP_d: cP_d,
        photon_pp.cP_s: cP_s,
    }

    def remap(ch: dict[str, object], do_factor: bool = True) -> dict[str, object]:
        fmt = sp.factor if do_factor else sp.expand
        return {
            "A_wzw": fmt(ch["A_wzw"].subs(pp_to_local)),
            "A_contact": fmt(ch["contact"].subs(pp_to_local)),
            "A_total_rcht": ch["full"].subs(pp_to_local),
            "A_coherent": ch["A_wzw"].subs(pp_to_local) + ch["full"].subs(pp_to_local),
            "R_s": {k.subs(pp_to_local): fmt(v.subs(pp_to_local)) for k, v in ch["s_poles"].items()},
            "R_t": {k.subs(pp_to_local): fmt(v.subs(pp_to_local)) for k, v in ch["t_poles"].items()},
            "R_u": {k.subs(pp_to_local): fmt(v.subs(pp_to_local)) for k, v in ch["u_poles"].items()},
        }

    return {
        "L2_a_phi2_kin": L2_a_phi2_kin,
        "L2_a_phi2_mass": L2_a_phi2_mass,
        "pi0pi0_h2_split": remap(ch_pi0pi0_h2_split, do_factor=False),
        "pipm_h2_deg": remap(ch_pipm_h2_deg, do_factor=True),
        "pipm_h3_deg": remap(ch_pipm_h3_deg, do_factor=True),
        "pipm_h3_split": remap(ch_pipm_h3_split, do_factor=True),
    }


# ---------------------------------------------------------------------------
# Process 5: a(p_a) -> gamma(k, eps_gamma) l^+(p_+) l^-(p_-)
# ---------------------------------------------------------------------------

def dirac_matrices() -> tuple[list[sp.Matrix], sp.Matrix]:
    """Explicit 4x4 Dirac matrices in the Dirac representation (metric +---)."""
    I2 = sp.eye(2)
    Z2 = sp.zeros(2, 2)
    sigma1 = sp.Matrix([[0, 1], [1, 0]])
    sigma2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sigma3 = sp.Matrix([[1, 0], [0, -1]])

    gamma0 = sp.Matrix.vstack(sp.Matrix.hstack(I2, Z2), sp.Matrix.hstack(Z2, -I2))
    gamma1 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sigma1), sp.Matrix.hstack(-sigma1, Z2))
    gamma2 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sigma2), sp.Matrix.hstack(-sigma2, Z2))
    gamma3 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sigma3), sp.Matrix.hstack(-sigma3, Z2))
    gamma5 = sp.I * gamma0 * gamma1 * gamma2 * gamma3
    return [gamma0, gamma1, gamma2, gamma3], gamma5


def slash(vec: sp.Matrix, gammas: list[sp.Matrix]) -> sp.Matrix:
    """Feynman slash p_mu gamma^mu = p^0 gamma^0 - p^1 gamma^1 - p^2 gamma^2 - p^3 gamma^3."""
    return (
        vec[0] * gammas[0]
        - vec[1] * gammas[1]
        - vec[2] * gammas[2]
        - vec[3] * gammas[3]
    )


def derive_process_5_dalitz_dilepton(proc1: dict[str, object]) -> dict[str, object]:
    """Derive a -> gamma l^+ l^- Dalitz amplitude, TFF, bremsstrahlung, Ward identity, and width."""
    dalitz_prefactor = sp.cancel(
        (sp.I * e_charge**2) * (-sp.I / s_ll) * (-sp.I * e_charge * Q_ell) / sp.I
    )
    dalitz_prefactor_lepton = dalitz_prefactor.subs(Q_ell, -1)

    eval_tff = proc1["eval_tff"]
    deg_subs = {M_rho: M_V, M_omega: M_V, M_phi: M_V}
    h3_subs = {delta_BL: 0, delta_A: 0, kappa_13_V: 0, kappa_1_VV: 0, d_m0: 0}

    D_P = sp.Symbol("D_P", positive=True)
    D_V = sp.Symbol("D_V", positive=True)
    D_Vp = sp.Symbol("D_Vp", positive=True)

    F_sv_h2_split_tree = eval_tff(s_ll, 0, soften_Vp=False)
    F_sv_h2_split_soft = eval_tff(s_ll, 0, soften_Vp=True)
    # Collapse denominators to atomic symbols during trig reduction so theta_V cancels cleanly
    denom_pack = {M_P**2: m_a**2 + D_P, M_V**2 - s_ll: D_V, M_Vp**2 - s_ll: D_Vp}
    denom_unpack = {D_P: M_P**2 - m_a**2, D_V: M_V**2 - s_ll, D_Vp: M_Vp**2 - s_ll}

    F_sv_h2_deg_tree_packed = fast_reduce_trig(
        F_sv_h2_split_tree.subs(deg_subs).subs(denom_pack), combine=False
    )
    F_sv_h2_deg_soft_packed = fast_reduce_trig(
        F_sv_h2_split_soft.subs(deg_subs).subs(denom_pack), combine=False
    )
    F_sv_h2_deg_tree = F_sv_h2_deg_tree_packed.subs(denom_unpack)
    F_sv_h2_deg_soft = F_sv_h2_deg_soft_packed.subs(denom_unpack)

    # Hypothesis 3 (M_P -> oo, delta_BL = 0, OZI = 0) directly from single-V and double-V terms
    vecs = neutral_vector_basis(theta_V)
    W_sv = [F_V * sp.trace(T_i * CHARGE_MATRIX) / (M_i**2 - s_ll) for _, T_i, M_i in vecs]
    W_0 = [F_V * sp.trace(T_i * CHARGE_MATRIX) / M_i**2 for _, T_i, M_i in vecs]

    def build_h3_sv(soften_Vp: bool) -> sp.Expr:
        soft_fac = M_Vp**2 / (M_Vp**2 - s_ll) if soften_Vp else sp.Integer(1)
        expr = c_gamma_had / (4 * sp.pi**2 * f_a)
        for i, (_, T_i, M_i) in enumerate(vecs):
            A_i_h3 = N_C * (M_V**2 - M_i**2) / (4 * sp.pi**2 * f_a * F_V) * sp.trace(T_i * CHARGE_MATRIX * C_Q_A_MAT)
            expr += A_i_h3 * (W_sv[i] + soft_fac * W_0[i])
            for j, (_, T_j, M_j) in enumerate(vecs):
                B_ij_h3 = sp.trace(T_i * T_j * C_Q_A_MAT) / f_a * (
                    -N_C * M_V**2 / (4 * sp.pi**2 * F_V**2) * (M_i**2 + M_j**2)
                    + 2 * f_pi**2 * m_a**2 / F_V**2
                )
                expr += B_ij_h3 * W_sv[i] * W_0[j]
        return expr

    F_sv_h3_split = build_h3_sv(soften_Vp=False)
    F_sv_h3_split_soft = build_h3_sv(soften_Vp=True)
    F_sv_h3_deg = fast_reduce_trig(
        F_sv_h3_split.subs(deg_subs).subs(M_V**2 - s_ll, D_V), combine=False
    ).subs(D_V, M_V**2 - s_ll)
    F_sv_h3_deg_soft = fast_reduce_trig(
        F_sv_h3_split_soft.subs(deg_subs).subs({M_V**2 - s_ll: D_V, M_Vp**2 - s_ll: D_Vp}),
        combine=False,
    ).subs({D_V: M_V**2 - s_ll, D_Vp: M_Vp**2 - s_ll})

    F_sv_h3_deg_compact = (
        c_gamma_had / (4 * sp.pi**2 * f_a)
        - N_C * M_V**2 / (2 * sp.pi**2 * f_a * (M_V**2 - s_ll)) * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT)
        + 2 * f_pi**2 * m_a**2 / (f_a * M_V**2 * (M_V**2 - s_ll)) * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT)
    )

    soft_diff_at_0 = fast_reduce_trig(
        (F_sv_h2_split_soft - F_sv_h2_split_tree).subs(s_ll, 0).subs(M_P**2, m_a**2 + D_P),
        combine=False,
    )
    # Large -s_ll behavior of degenerate H2 (unsoftened vs softened): 1/D_V -> 0, 1/D_Vp -> 0
    F_sv_h2_deg_tree_inf = sp.expand(
        (F_sv_h2_deg_tree_packed - c_gamma_had / (4 * sp.pi**2 * f_a)).subs(1 / D_V, 0)
    ).subs(D_P, M_P**2 - m_a**2)
    F_sv_h2_deg_soft_inf = sp.expand(
        (F_sv_h2_deg_soft_packed - c_gamma_had / (4 * sp.pi**2 * f_a)).subs({1 / D_V: 0, 1 / D_Vp: 0})
    )

    # Symbolic proof that F^{asym}(s_ll, 0) = 0 identically (finite m_a and m_a -> 0)
    v_var, v_excess = sp.symbols("v v_excess", positive=True)
    f_asym_at_s0 = (
        (v_var**2 - m_a**2 * v_var) / sp.sqrt((v_var - m_a**2) ** 2) - v_var
    )
    f_asym_at_s0_simplified = sp.simplify(f_asym_at_s0.subs(v_var, m_a**2 + v_excess))

    # Direct ALP-lepton bremsstrahlung (c_ell != 0) via polynomial on-shell Dirac algebra (no square roots!)
    gammas, gamma5 = dirac_matrices()
    I4 = sp.eye(4)

    E_ell, p_ell, E_g, sin_theta = sp.symbols(r"E_\ell p_\ell E_\gamma \sin\theta_\ell", real=True)
    # In the l^+ l^- rest frame: q = (2 E_ell, 0, 0, 0), s_ll = 4 E_ell^2, p_ell^2 = E_ell^2 - m_ell^2,
    # k = (E_g, 0, 0, E_g) is lightlike for arbitrary E_g, and on shell E_g = (m_a^2 - 4 E_ell^2) / (4 E_ell).
    k_vec = sp.Matrix([E_g, 0, 0, E_g])
    q_vec = sp.Matrix([2 * E_ell, 0, 0, 0])
    p_minus = sp.Matrix([E_ell, p_ell * sin_theta, 0, p_ell * cos_theta])
    p_plus = sp.Matrix([E_ell, -p_ell * sin_theta, 0, -p_ell * cos_theta])
    p_a_vec = k_vec + q_vec

    pm_dot_k = sp.factor((p_minus.T * METRIC_MAT * k_vec)[0])
    pp_dot_k = sp.factor((p_plus.T * METRIC_MAT * k_vec)[0])

    P_u = slash(p_minus, gammas) + m_ell * I4
    P_v = slash(p_plus, gammas) - m_ell * I4
    sl_k = slash(k_vec, gammas)
    sl_pm = slash(p_minus, gammas)
    sl_pp = slash(p_plus, gammas)
    sl_pa = slash(p_a_vec, gammas)

    onshell_subs = {sin_theta**2: 1 - cos_theta**2, p_ell**2: E_ell**2 - m_ell**2}

    def reduce_poly_dirac_mat(mat: sp.Matrix) -> sp.Matrix:
        def _red(ex: sp.Expr) -> sp.Expr:
            poly = sp.expand(ex)
            poly = sp.rem(poly, sin_theta**2 - (1 - cos_theta**2), sin_theta)
            poly = sp.rem(poly, p_ell**2 - (E_ell**2 - m_ell**2), p_ell)
            return sp.expand(poly)
        return mat.applyfunc(_red)

    # Clear common denominator (2 pm.k)(2 pp.k) so all Dirac matrix checks are purely polynomial!
    den_m = 2 * pm_dot_k
    den_p = 2 * pp_dot_k
    O_PS_num = [
        den_p * gammas[mu] * (sl_pm + sl_k + m_ell * I4) * gamma5
        + den_m * gamma5 * (-sl_pp - sl_k + m_ell * I4) * gammas[mu]
        for mu in range(4)
    ]
    O_deriv_num = [
        den_p * gammas[mu] * (sl_pm + sl_k + m_ell * I4) * sl_pa * gamma5
        + den_m * sl_pa * gamma5 * (-sl_pp - sl_k + m_ell * I4) * gammas[mu]
        for mu in range(4)
    ]
    O_simp_num = [
        (
            den_p * (2 * p_minus[mu] * I4 + gammas[mu] * sl_k)
            - den_m * (2 * p_plus[mu] * I4 + sl_k * gammas[mu])
        )
        * gamma5
        for mu in range(4)
    ]

    k_dot_O_PS_num = (
        k_vec[0] * O_PS_num[0]
        - k_vec[1] * O_PS_num[1]
        - k_vec[2] * O_PS_num[2]
        - k_vec[3] * O_PS_num[3]
    )
    ward_brem_mat = reduce_poly_dirac_mat(P_u * k_dot_O_PS_num * P_v)

    deriv_vs_ps_diffs = [
        reduce_poly_dirac_mat(P_u * (O_deriv_num[mu] - 2 * m_ell * O_PS_num[mu]) * P_v)
        for mu in range(4)
    ]
    simp_vs_ps_diffs = [
        reduce_poly_dirac_mat(P_u * (O_simp_num[mu] - O_PS_num[mu]) * P_v)
        for mu in range(4)
    ]

    # Spin- and polarization-summed |M_Dalitz|^2 via explicit 4x4 Dirac traces
    A_lower = sp.zeros(4, 4)
    for (mu, nu, rho, sigma), eps_val in EPS_LOWER_PERMS:
        A_lower[mu, nu] += eps_val * k_vec[rho] * q_vec[sigma]
    A_lower = A_lower.applyfunc(sp.expand)

    dalitz_spin_pol_raw = sp.Integer(0)
    for mu in range(4):
        pol_metric = -METRIC_DIAG[mu]
        A_mu_slash_upper = sum((A_lower[mu, nu] * gammas[nu] for nu in range(4)), sp.zeros(4, 4))
        if A_mu_slash_upper == sp.zeros(4, 4):
            continue
        dalitz_spin_pol_raw += pol_metric * sp.trace(P_u * A_mu_slash_upper * P_v * A_mu_slash_upper)

    dalitz_spin_pol_poly = sp.expand(dalitz_spin_pol_raw)
    dalitz_spin_pol_poly = sp.rem(dalitz_spin_pol_poly, sin_theta**2 - (1 - cos_theta**2), sin_theta)
    dalitz_spin_pol_poly = sp.rem(dalitz_spin_pol_poly, p_ell**2 - (E_ell**2 - m_ell**2), p_ell)
    dalitz_spin_pol_sll = sp.factor(
        dalitz_spin_pol_poly.subs(E_g, (m_a**2 - 4 * E_ell**2) / (4 * E_ell)).subs(E_ell**2, s_ll / 4)
    )

    F_sv_sym = sp.Symbol(r"F_{a\gamma^*\gamma}(s_{\ell\ell},0)")
    M_dalitz_sq = sp.factor((e_charge**6 / s_ll**2) * sp.Abs(F_sv_sym) ** 2 * dalitz_spin_pol_sll)

    # Dalitz-bremsstrahlung interference trace (numerator cleared by den_m * den_p)
    O_simp_bar_num = [
        -gamma5
        * (
            den_p * (2 * p_minus[alpha] * I4 + sl_k * gammas[alpha])
            - den_m * (2 * p_plus[alpha] * I4 + gammas[alpha] * sl_k)
        )
        for alpha in range(4)
    ]
    interf_trace = sp.Integer(0)
    for mu in range(4):
        A_mu_slash_upper = sum((A_lower[mu, nu] * gammas[nu] for nu in range(4)), sp.zeros(4, 4))
        if A_mu_slash_upper == sp.zeros(4, 4):
            continue
        interf_trace += (-1) * sp.trace(P_u * A_mu_slash_upper * P_v * O_simp_bar_num[mu])
    num_int = sp.expand(interf_trace)
    num_int = sp.rem(num_int, sin_theta**2 - (1 - cos_theta**2), sin_theta)
    num_int = sp.rem(num_int, p_ell**2 - (E_ell**2 - m_ell**2), p_ell)
    interf_trace_reduced = sp.expand(num_int)

    # Full 2 Re(sum_{pol, spins} M_Dalitz M_brem^*) interference term (for real F_{a gamma* gamma} and c_ell)
    # M_Dalitz = +(e^3 / s_ll) F * A_{mu nu} eps^{*mu} [ubar gamma^nu v]
    # M_brem^* = -i (e m_ell c_ell / f_a) eps_alpha [vbar O_simp_bar^alpha u]
    F_sv_re = sp.Symbol(r"\operatorname{Re}F_{a\gamma^*\gamma}(s_{\ell\ell},0)", real=True)
    denom_brem_prod = sp.expand(
        sp.rem((den_m * den_p).subs(E_g, (m_a**2 - 4 * E_ell**2) / (4 * E_ell)), p_ell**2 - (E_ell**2 - m_ell**2), p_ell)
    )
    interf_full_raw = (
        2
        * (e_charge**3 / s_ll)
        * F_sv_re
        * (-sp.I * e_charge * m_ell * c_ell / f_a)
        * interf_trace_reduced.subs(E_g, (m_a**2 - 4 * E_ell**2) / (4 * E_ell))
        / denom_brem_prod
    )
    M_dalitz_brem_interf = sp.factor(interf_full_raw.subs(E_ell**2, s_ll / 4))

    # Integrate |M_Dalitz|^2 over cos(theta_ell) in [-1, 1] with exact 3-body phase space
    dGamma_ds_dcosth = (
        (m_a**2 - s_ll) * sp.sqrt(1 - 4 * m_ell**2 / s_ll) / (512 * sp.pi**3 * m_a**3)
        * M_dalitz_sq.subs(e_charge**6, (4 * sp.pi * alpha_em) ** 3)
    )
    dGamma_ds_ll = sp.factor(sp.integrate(dGamma_ds_dcosth, (cos_theta, -1, 1)))

    F_00_sym = sp.Symbol(r"F_{a\gamma\gamma}(0,0)")
    gamma_gg = sp.pi * alpha_em**2 * m_a**3 * sp.Abs(F_00_sym) ** 2 / 4
    kroll_wada_ratio = sp.factor(dGamma_ds_ll / gamma_gg)

    return {
        "dalitz_prefactor": dalitz_prefactor,
        "dalitz_prefactor_lepton": dalitz_prefactor_lepton,
        "F_sv_h2_split_tree": F_sv_h2_split_tree,
        "F_sv_h2_split_soft": F_sv_h2_split_soft,
        "F_sv_h2_deg_tree": F_sv_h2_deg_tree,
        "F_sv_h2_deg_soft": F_sv_h2_deg_soft,
        "F_sv_h3_split": F_sv_h3_split,
        "F_sv_h3_split_soft": F_sv_h3_split_soft,
        "F_sv_h3_deg": F_sv_h3_deg,
        "F_sv_h3_deg_soft": F_sv_h3_deg_soft,
        "F_sv_h3_deg_compact": F_sv_h3_deg_compact,
        "soft_diff_at_0": soft_diff_at_0,
        "F_sv_h2_deg_tree_inf": F_sv_h2_deg_tree_inf,
        "F_sv_h2_deg_soft_inf": F_sv_h2_deg_soft_inf,
        "f_asym_at_s0": f_asym_at_s0_simplified,
        "ward_brem_mat": ward_brem_mat,
        "deriv_vs_ps_diffs": deriv_vs_ps_diffs,
        "simp_vs_ps_diffs": simp_vs_ps_diffs,
        "interf_trace_reduced": interf_trace_reduced,
        "M_dalitz_brem_interf": M_dalitz_brem_interf,
        "dalitz_spin_pol_sll": dalitz_spin_pol_sll,
        "M_dalitz_sq": M_dalitz_sq,
        "dGamma_ds_ll": dGamma_ds_ll,
        "kroll_wada_ratio": kroll_wada_ratio,
    }


# ---------------------------------------------------------------------------
# Process 6: eta(p_eta) -> pi pi a(p_a) (pi^0 pi^0 a and pi^+ pi^- a)
# ---------------------------------------------------------------------------

def derive_process_6_eta_to_pipi_a(proc3: dict[str, object]) -> dict[str, object]:
    """Derive eta -> pi pi a directly, verify crossing vs a -> eta pi pi, and isospin ratio."""
    pa_dot_peta = (m_eta**2 + m_a**2 - s_inv) / 2
    pa_dot_p1_00 = (u_inv - m_pi0**2 - m_a**2) / 2
    pa_dot_p2_00 = (t_inv - m_pi0**2 - m_a**2) / 2

    lo_pi0pi0a_gen = evaluate_lo_chpt_a_to_3p(
        LAMBDA_ETA_GEN, LAMBDA_PI0_GEN, LAMBDA_PI0_GEN,
        pa_dot_peta, pa_dot_p1_00, pa_dot_p2_00,
        outgoing_a=True, incoming_leg1=True,
    )
    lo_pi0pi0a_iso = sp.factor(
        lo_pi0pi0a_gen["M_total"].subs(ISOSPIN_PI0_SUBS).subs(d_eta_d, d_eta_u)
    )
    lo_pi0pi0a_theta = sp.factor(lo_pi0pi0a_iso.subs(d_eta_u, ETA_ISO_U))

    pa_dot_pp = (u_inv - m_pip**2 - m_a**2) / 2
    pa_dot_pm = (t_inv - m_pip**2 - m_a**2) / 2
    sum_rule_eta_pipia = m_eta**2 + m_a**2 + 2 * m_pip**2 - s_inv - t_inv

    lo_pipma_gen = evaluate_lo_chpt_a_to_3p(
        LAMBDA_ETA_GEN, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT,
        pa_dot_peta, pa_dot_pp, pa_dot_pm,
        outgoing_a=True, incoming_leg1=True,
    )
    lo_pipma_gen_kin_s = sp.factor(lo_pipma_gen["M_kin"].subs(u_inv, sum_rule_eta_pipia))
    lo_pipma_iso_kin = sp.expand(lo_pipma_gen_kin_s.subs(d_eta_d, d_eta_u))
    lo_pipma_iso = sp.factor(
        lo_pipma_gen["M_total"].subs(u_inv, sum_rule_eta_pipia).subs(d_eta_d, d_eta_u)
    )
    lo_pipma_theta = sp.factor(lo_pipma_iso.subs(d_eta_u, ETA_ISO_U))

    crossing_diff_00 = sp.expand(
        lo_pi0pi0a_gen["M_total"]
        - proc3["lo_etapi0pi0_gen"]["M_total"].subs({t_inv: u_inv, u_inv: t_inv}, simultaneous=True)
    )
    crossing_diff_pm = sp.expand(
        lo_pipma_gen["M_total"]
        - proc3["lo_etapipm_gen"]["M_total"].subs({t_inv: u_inv, u_inv: t_inv}, simultaneous=True)
    )
    isospin_ratio = sp.cancel(lo_pipma_iso / lo_pi0pi0a_iso)

    gv_pi0pi0a = sp.expand(proc3["gv_etapi0pi0"]["M_total"].subs({t_inv: u_inv, u_inv: t_inv}, simultaneous=True))
    gv_pipma_pole = proc3["gv_etapipm_gen"]["M_pole"].subs({t_inv: u_inv, u_inv: t_inv}, simultaneous=True)
    gv_pipma_match = proc3["gv_etapipm_gen"]["M_match"].subs({t_inv: u_inv, u_inv: t_inv}, simultaneous=True)

    return {
        "odd_tree_det": prove_four_scalar_odd_tree_zero(),
        "lo_pi0pi0a_gen": lo_pi0pi0a_gen,
        "lo_pi0pi0a_iso": lo_pi0pi0a_iso,
        "lo_pi0pi0a_theta": lo_pi0pi0a_theta,
        "lo_pipma_gen": lo_pipma_gen,
        "lo_pipma_gen_kin_s": lo_pipma_gen_kin_s,
        "lo_pipma_iso_kin": lo_pipma_iso_kin,
        "lo_pipma_iso": lo_pipma_iso,
        "lo_pipma_theta": lo_pipma_theta,
        "crossing_diff_00": crossing_diff_00,
        "crossing_diff_pm": crossing_diff_pm,
        "isospin_ratio": isospin_ratio,
        "gv_pi0pi0a": gv_pi0pi0a,
        "gv_pipma_pole": gv_pipma_pole,
        "gv_pipma_match": gv_pipma_match,
    }


def alternating_trace_sum(
    charge_or_conv: sp.Matrix,
    mat_1: sp.Matrix,
    mat_2: sp.Matrix,
    mat_3: sp.Matrix,
) -> sp.Expr:
    """Explicit six-term alternating matrix trace sum_{sigma in S_3} sgn(sigma) <M X_{sigma(1)} X_{sigma(2)} X_{sigma(3)}>."""
    mats = (mat_1, mat_2, mat_3)
    return sp.expand(
        sum(
            Permutation(order).signature()
            * sp.trace(charge_or_conv * mats[order[0]] * mats[order[1]] * mats[order[2]])
            for order in permutations(range(3))
        )
    )


def symmetric_trace_sum_3(
    mat_1: sp.Matrix,
    mat_2: sp.Matrix,
    mat_3: sp.Matrix,
    weight_mat: sp.Matrix,
) -> sp.Expr:
    """Explicit six-term symmetric matrix trace sum_{sigma in S_3} <X_{sigma(1)} X_{sigma(2)} X_{sigma(3)} W>."""
    mats = (mat_1, mat_2, mat_3)
    return sp.expand(
        sum(
            sp.trace(mats[order[0]] * mats[order[1]] * mats[order[2]] * weight_mat)
            for order in permutations(range(3))
        )
    )


def derive_matrix_trace_formulas() -> dict[str, object]:
    """Construct all pure matrix-trace amplitude expressions for all six processes."""
    anti_cP_chi = anticommutator(C_Q_P_MAT, CHI_0_MAT)
    tr_anti_cP_chi = sp.trace(anti_cP_chi)
    W_gamma_0 = real_photon_conversion_matrix(theta_V, degenerate=False)
    vecs = neutral_vector_basis(theta_V)

    # --- Process 1: a -> gamma gamma ---
    c_gamma_hat_mat = c_gamma_had - 2 * N_C * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT)
    F_wzw_mat = c_gamma_hat_mat / (4 * sp.pi**2 * f_a)
    F_h2_split_00_mat = (
        c_gamma_hat_mat / (4 * sp.pi**2 * f_a)
        + 2 * f_pi**2 * m_a**2 / (f_a * F_V**2) * sp.trace(W_gamma_0**2 * C_Q_A_MAT)
        + 2 * f_pi**2 * (1 + delta_BL) / (f_a * F_V * (M_P**2 - m_a**2))
        * sp.trace(W_gamma_0 * CHARGE_MATRIX * anti_cP_chi)
        - 2 * f_pi**2 * M_V**2 * (1 + delta_A) / (f_a * F_V**2 * (M_P**2 - m_a**2))
        * sp.trace(W_gamma_0**2 * anti_cP_chi)
        + tr_anti_cP_chi / f_a * (
            32 * sp.sqrt(2) * kappa_13_V * sp.trace(W_gamma_0 * CHARGE_MATRIX)
            - 32 * kappa_1_VV * sp.trace(W_gamma_0**2)
            + (d_m0 / d_m) * 2 * f_pi**2 / (3 * F_V * (M_P**2 - m_a**2))
            * (
                (1 + delta_BL) * sp.trace(W_gamma_0 * CHARGE_MATRIX)
                - (M_V**2 / F_V) * (1 + delta_A) * sp.trace(W_gamma_0**2)
            )
        )
    )
    F_h2_deg_00_mat = (
        c_gamma_hat_mat / (4 * sp.pi**2 * f_a)
        + 2 * f_pi**2 * m_a**2 / (f_a * M_V**4) * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT)
        - 2 * f_pi**2 * (delta_A - delta_BL) / (f_a * M_V**2 * (M_P**2 - m_a**2))
        * sp.trace(CHARGE_MATRIX**2 * anti_cP_chi)
        + sp.trace(CHARGE_MATRIX**2) * tr_anti_cP_chi / f_a * (
            32 * sp.sqrt(2) * F_V / M_V**2 * kappa_13_V
            - 32 * F_V**2 / M_V**4 * kappa_1_VV
            - (d_m0 / d_m) * 2 * f_pi**2 * (delta_A - delta_BL) / (3 * M_V**2 * (M_P**2 - m_a**2))
        )
    )
    F_h3_split_00_mat = (
        c_gamma_hat_mat / (4 * sp.pi**2 * f_a)
        + 2 * f_pi**2 * m_a**2 / (f_a * F_V**2) * sp.trace(W_gamma_0**2 * C_Q_A_MAT)
    )
    F_h3_deg_00_mat = (
        c_gamma_hat_mat / (4 * sp.pi**2 * f_a)
        + 2 * f_pi**2 * m_a**2 / (f_a * M_V**4) * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT)
    )

    # --- Process 2: a -> 3 pi ---
    M_lo_3pi0_gen_mat = -sp.trace(LAMBDA_PI0_GEN**3 * anti_cP_chi) / (2 * f_a * f_pi)
    M_lo_3pi0_iso_mat = -sp.trace(LAMBDA_PI0_ISO**3 * anti_cP_chi) / (2 * f_a * f_pi)

    d0_pm = (m_a**2 + m_pi0**2 - s_inv) / 2
    dp_pm = (m_a**2 + m_pip**2 - t_inv) / 2
    dm_pm = (m_a**2 + m_pip**2 - u_inv) / 2
    M_lo_pi0pipm_kin_noncomm = (
        d0_pm
        * sp.trace(
            C_Q_A_MAT
            * (
                commutator(LAMBDA_PIP_OUT, commutator(LAMBDA_PIM_OUT, LAMBDA_PI0_GEN))
                + commutator(LAMBDA_PIM_OUT, commutator(LAMBDA_PIP_OUT, LAMBDA_PI0_GEN))
            )
        )
        + dp_pm
        * sp.trace(
            C_Q_A_MAT
            * (
                commutator(LAMBDA_PI0_GEN, commutator(LAMBDA_PIM_OUT, LAMBDA_PIP_OUT))
                + commutator(LAMBDA_PIM_OUT, commutator(LAMBDA_PI0_GEN, LAMBDA_PIP_OUT))
            )
        )
        + dm_pm
        * sp.trace(
            C_Q_A_MAT
            * (
                commutator(LAMBDA_PI0_GEN, commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
                + commutator(LAMBDA_PIP_OUT, commutator(LAMBDA_PI0_GEN, LAMBDA_PIM_OUT))
            )
        )
    ) / (6 * f_a * f_pi)
    tr_double_comm_pi0 = sp.trace(
        C_Q_A_MAT
        * (
            commutator(LAMBDA_PIP_OUT, commutator(LAMBDA_PIM_OUT, LAMBDA_PI0_GEN))
            + commutator(LAMBDA_PIM_OUT, commutator(LAMBDA_PIP_OUT, LAMBDA_PI0_GEN))
        )
    )
    tr_single_comm_pi0 = sp.trace(
        commutator(C_Q_A_MAT, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, LAMBDA_PI0_GEN)
    )
    M_lo_pi0pipm_kin_double_mat = (m_a**2 + 3 * m_pi0**2 - 3 * s_inv) / (24 * f_a * f_pi) * tr_double_comm_pi0
    M_lo_pi0pipm_kin_single_mat = (m_a**2 + 3 * m_pi0**2 - 3 * s_inv) / (12 * f_a * f_pi) * tr_single_comm_pi0
    M_lo_pi0pipm_mass_S3_mat = -symmetric_trace_sum_3(
        LAMBDA_PI0_GEN, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT, anti_cP_chi
    ) / (12 * f_a * f_pi)
    M_lo_pi0pipm_mass_diag_mat = -(
        2 * sp.trace(LAMBDA_PI0_GEN * anticommutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT) * anti_cP_chi)
        + sp.trace(
            (
                LAMBDA_PIP_OUT * LAMBDA_PI0_GEN * LAMBDA_PIM_OUT
                + LAMBDA_PIM_OUT * LAMBDA_PI0_GEN * LAMBDA_PIP_OUT
            )
            * anti_cP_chi
        )
    ) / (12 * f_a * f_pi)
    M_lo_pi0pipm_mass_iso_mat = -sp.trace(LAMBDA_PI0_ISO**3 * anti_cP_chi) / (6 * f_a * f_pi)

    K_t_3pi = t_inv * (u_inv - s_inv) - (m_pi0**2 - m_pip**2) * (m_a**2 - m_pip**2)
    K_u_3pi = u_inv * (t_inv - s_inv) - (m_pi0**2 - m_pip**2) * (m_a**2 - m_pip**2)
    gv_sumV_t = sum(
        sp.trace(T_Vbar * commutator(LAMBDA_PI0_GEN, LAMBDA_PIM_OUT))
        * sp.trace(T_V * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
        for T_V, T_Vbar in ((T_RHO_PLUS, T_RHO_MINUS), (T_RHO_MINUS, T_RHO_PLUS))
    )
    gv_sumV_u = sum(
        sp.trace(T_Vbar * commutator(LAMBDA_PI0_GEN, LAMBDA_PIP_OUT))
        * sp.trace(T_V * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
        for T_V, T_Vbar in ((T_RHO_PLUS, T_RHO_MINUS), (T_RHO_MINUS, T_RHO_PLUS))
    )
    gv_single_trace_t = sp.trace(
        commutator(LAMBDA_PI0_GEN, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT)
    )
    gv_single_trace_u = sp.trace(
        commutator(LAMBDA_PI0_GEN, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT)
    )
    gv_pref = G_V**2 / (4 * f_pi**3 * f_a * M_rho_ch**2)
    M_gv_pi0pipm_pole_sumV = gv_pref * (
        gv_sumV_t * t_inv * K_t_3pi / (Delta_rho_ch - t_inv)
        + gv_sumV_u * u_inv * K_u_3pi / (Delta_rho_ch - u_inv)
    )
    M_gv_pi0pipm_pole_single = gv_pref * gv_single_trace_t * (
        t_inv * K_t_3pi / (Delta_rho_ch - t_inv)
        + u_inv * K_u_3pi / (Delta_rho_ch - u_inv)
    )
    M_gv_pi0pipm_match_single = gv_pref * gv_single_trace_t * (K_t_3pi + K_u_3pi)
    M_gv_pi0pipm_tensor_single = gv_pref * Delta_rho_ch * gv_single_trace_t * (
        K_t_3pi / (Delta_rho_ch - t_inv) + K_u_3pi / (Delta_rho_ch - u_inv)
    )

    # --- Process 3: a -> eta pi pi ---
    M_lo_etapi0pi0_noncomm_mat = -sp.trace(
        (
            LAMBDA_PI0_GEN**2 * LAMBDA_ETA_GEN
            + LAMBDA_PI0_GEN * LAMBDA_ETA_GEN * LAMBDA_PI0_GEN
            + LAMBDA_ETA_GEN * LAMBDA_PI0_GEN**2
        )
        * anti_cP_chi
    ) / (6 * f_a * f_pi)
    M_lo_etapi0pi0_comm_mat = -sp.trace(LAMBDA_ETA_GEN * LAMBDA_PI0_GEN**2 * anti_cP_chi) / (2 * f_a * f_pi)
    M_lo_etapi0pi0_iso_mat = -sp.trace(LAMBDA_ETA_ISO * LAMBDA_PI0_ISO**2 * anti_cP_chi) / (2 * f_a * f_pi)

    M_lo_etapipm_kin_single_mat = (
        (m_a**2 + 3 * m_eta**2 - 3 * s_inv)
        / (12 * f_a * f_pi)
        * sp.trace(commutator(C_Q_A_MAT, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, LAMBDA_ETA_GEN))
    )
    M_lo_etapipm_mass_S3_mat = -symmetric_trace_sum_3(
        LAMBDA_ETA_GEN, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT, anti_cP_chi
    ) / (12 * f_a * f_pi)
    M_lo_etapipm_iso_mat = -sp.trace(
        LAMBDA_ETA_ISO * anticommutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT) * anti_cP_chi
    ) / (4 * f_a * f_pi)
    isospin_pion_anticomm_diff = anticommutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT) - 2 * LAMBDA_PI0_ISO**2

    # --- Process 4: a -> gamma pi^+ pi^- ---
    A_wzw_pipm_mat = -N_C * e_charge / (12 * sp.pi**2 * f_a * f_pi**2) * alternating_trace_sum(
        CHARGE_MATRIX, C_Q_A_MAT, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT
    )
    anti_pim_chi = anticommutator(LAMBDA_PIM_OUT, CHI_0_MAT)
    anti_pip_chi = anticommutator(LAMBDA_PIP_OUT, CHI_0_MAT)

    # Split-mass (M_rho, M_omega, M_phi, M_{rho^pm}, arbitrary theta_V) closed-form matrix-trace formulas
    A_pipm_h2_split_contact_mat = (
        G_V * e_charge / (f_a * f_pi**2) * (
            N_C / (8 * sp.pi**2 * F_V) * alternating_trace_sum(CHARGE_MATRIX, C_Q_A_MAT, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT)
            + (N_C * M_V**2 / (8 * sp.pi**2 * F_V**2) + f_pi**2 * delta_BL / F_V**2)
            * alternating_trace_sum(W_gamma_0, C_Q_A_MAT, LAMBDA_PIP_OUT, LAMBDA_PIM_OUT)
        )
    )
    A_pipm_h3_split_contact_mat = A_pipm_h2_split_contact_mat.subs(delta_BL, 0)

    R_s_pipm_h2_split_mat = G_V * e_charge / (f_a * f_pi**2) * (
        N_C * M_rho**2 / (16 * sp.pi**2 * F_V)
        * sp.trace(anticommutator(CHARGE_MATRIX, C_Q_A_MAT) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
        + ((N_C * M_V**2 / (16 * sp.pi**2 * F_V**2) + f_pi**2 * delta_BL / (2 * F_V**2)) * M_rho**2 - f_pi**2 * m_a**2 / (2 * F_V**2))
        * sp.trace(anticommutator(W_gamma_0, C_Q_A_MAT) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
        - f_pi**2 * (1 + delta_BL) / (4 * F_V * (M_P**2 - m_a**2))
        * sp.trace(anticommutator(CHARGE_MATRIX, anti_cP_chi) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
        + f_pi**2 * M_V**2 * (1 + delta_A) / (2 * F_V**2 * (M_P**2 - m_a**2))
        * sp.trace(anticommutator(W_gamma_0, anti_cP_chi) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
        - tr_anti_cP_chi * (
            (8 * sp.sqrt(2) * kappa_13_V + (d_m0 / d_m) * f_pi**2 * (1 + delta_BL) / (6 * F_V * (M_P**2 - m_a**2)))
            * sp.trace(CHARGE_MATRIX * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
            - (16 * kappa_1_VV + (d_m0 / d_m) * f_pi**2 * M_V**2 * (1 + delta_A) / (3 * F_V**2 * (M_P**2 - m_a**2)))
            * sp.trace(W_gamma_0 * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
        )
    )
    R_t_pipm_h2_split_mat = (
        -G_V * e_charge / (f_a * f_pi**2) * (
            N_C * M_rho_ch**2 / (16 * sp.pi**2 * F_V)
            * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
            + ((N_C * M_V**2 / (16 * sp.pi**2 * F_V**2) + f_pi**2 * delta_BL / (2 * F_V**2)) * M_rho_ch**2 - f_pi**2 * m_pip**2 / (2 * F_V**2))
            * sp.trace(anticommutator(W_gamma_0, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
            - f_pi**2 * (1 + delta_BL) / (4 * F_V * (M_P**2 - m_pip**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, anti_pim_chi) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
            + f_pi**2 * M_V**2 * (1 + delta_A) / (2 * F_V**2 * (M_P**2 - m_pip**2))
            * sp.trace(anticommutator(W_gamma_0, anti_pim_chi) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
        )
        - 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V)
        * sp.trace(commutator(commutator(LAMBDA_PIM_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
    )
    R_u_pipm_h2_split_mat = (
        +G_V * e_charge / (f_a * f_pi**2) * (
            N_C * M_rho_ch**2 / (16 * sp.pi**2 * F_V)
            * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
            + ((N_C * M_V**2 / (16 * sp.pi**2 * F_V**2) + f_pi**2 * delta_BL / (2 * F_V**2)) * M_rho_ch**2 - f_pi**2 * m_pip**2 / (2 * F_V**2))
            * sp.trace(anticommutator(W_gamma_0, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
            - f_pi**2 * (1 + delta_BL) / (4 * F_V * (M_P**2 - m_pip**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, anti_pip_chi) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
            + f_pi**2 * M_V**2 * (1 + delta_A) / (2 * F_V**2 * (M_P**2 - m_pip**2))
            * sp.trace(anticommutator(W_gamma_0, anti_pip_chi) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
        )
        + 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V)
        * sp.trace(commutator(commutator(LAMBDA_PIP_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
    )

    R_s_pipm_h3_split_mat = G_V * e_charge / (f_a * f_pi**2) * (
        N_C * M_rho**2 / (16 * sp.pi**2 * F_V)
        * sp.trace(anticommutator(CHARGE_MATRIX, C_Q_A_MAT) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
        + (N_C * M_V**2 * M_rho**2 / (16 * sp.pi**2 * F_V**2) - f_pi**2 * m_a**2 / (2 * F_V**2))
        * sp.trace(anticommutator(W_gamma_0, C_Q_A_MAT) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
    )
    R_t_pipm_h3_split_mat = (
        -G_V * e_charge / (f_a * f_pi**2) * (
            N_C * M_rho_ch**2 / (16 * sp.pi**2 * F_V)
            * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
            + (N_C * M_V**2 * M_rho_ch**2 / (16 * sp.pi**2 * F_V**2) - f_pi**2 * m_pip**2 / (2 * F_V**2))
            * sp.trace(anticommutator(W_gamma_0, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
        )
        - 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V)
        * sp.trace(commutator(commutator(LAMBDA_PIM_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
    )
    R_u_pipm_h3_split_mat = (
        +G_V * e_charge / (f_a * f_pi**2) * (
            N_C * M_rho_ch**2 / (16 * sp.pi**2 * F_V)
            * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
            + (N_C * M_V**2 * M_rho_ch**2 / (16 * sp.pi**2 * F_V**2) - f_pi**2 * m_pip**2 / (2 * F_V**2))
            * sp.trace(anticommutator(W_gamma_0, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
        )
        + 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V)
        * sp.trace(commutator(commutator(LAMBDA_PIP_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
    )

    # Degenerate vector-mass limit (M_i = M_V) closed-form matrix-trace formulas for H2 and H3
    A_pipm_h3_deg_full_mat = (
        G_V * e_charge / (f_a * f_pi**2 * F_V) * (
            (N_C * s_inv / (8 * sp.pi**2) - f_pi**2 * m_a**2 / (2 * M_V**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, C_Q_A_MAT) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
            / (s_inv - M_V**2)
            - (N_C * t_inv / (8 * sp.pi**2) - f_pi**2 * m_pip**2 / (2 * M_V**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
            / (t_inv - M_V**2)
            + (N_C * u_inv / (8 * sp.pi**2) - f_pi**2 * m_pip**2 / (2 * M_V**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
            / (u_inv - M_V**2)
        )
        + 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V) * (
            -sp.trace(commutator(commutator(LAMBDA_PIM_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
            / (t_inv - M_V**2)
            + sp.trace(commutator(commutator(LAMBDA_PIP_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
            / (u_inv - M_V**2)
        )
    )
    R_s_pipm_h3_deg_mat = G_V * e_charge / (f_a * f_pi**2 * F_V) * (
        N_C * M_V**2 / (8 * sp.pi**2) - f_pi**2 * m_a**2 / (2 * M_V**2)
    ) * sp.trace(anticommutator(CHARGE_MATRIX, C_Q_A_MAT) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
    R_t_pipm_h3_deg_mat = (
        -G_V * e_charge / (f_a * f_pi**2 * F_V) * (
            N_C * M_V**2 / (8 * sp.pi**2) - f_pi**2 * m_pip**2 / (2 * M_V**2)
        ) * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
        - 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V)
        * sp.trace(commutator(commutator(LAMBDA_PIM_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
    )
    R_u_pipm_h3_deg_mat = (
        +G_V * e_charge / (f_a * f_pi**2 * F_V) * (
            N_C * M_V**2 / (8 * sp.pi**2) - f_pi**2 * m_pip**2 / (2 * M_V**2)
        ) * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
        + 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V)
        * sp.trace(commutator(commutator(LAMBDA_PIP_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
    )

    R_s_pipm_h2_deg_mat = G_V * e_charge / (f_a * f_pi**2 * F_V) * (
        ((N_C / (8 * sp.pi**2) + f_pi**2 * delta_BL / (2 * M_V**2)) * M_V**2 - f_pi**2 * m_a**2 / (2 * M_V**2))
        * sp.trace(anticommutator(CHARGE_MATRIX, C_Q_A_MAT) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
        + f_pi**2 * (1 + 2 * delta_A - delta_BL) / (4 * (M_P**2 - m_a**2))
        * sp.trace(anticommutator(CHARGE_MATRIX, anti_cP_chi) * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
        + (
            16 * F_V**2 / M_V**2 * kappa_1_VV
            - 8 * sp.sqrt(2) * F_V * kappa_13_V
            + (d_m0 / d_m) * f_pi**2 * (1 + 2 * delta_A - delta_BL) / (6 * (M_P**2 - m_a**2))
        )
        * tr_anti_cP_chi
        * sp.trace(CHARGE_MATRIX * commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
    )
    R_t_pipm_h2_deg_mat = (
        -G_V * e_charge / (f_a * f_pi**2 * F_V) * (
            ((N_C / (8 * sp.pi**2) + f_pi**2 * delta_BL / (2 * M_V**2)) * M_V**2 - f_pi**2 * m_pip**2 / (2 * M_V**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
            + f_pi**2 * (1 + 2 * delta_A - delta_BL) / (4 * (M_P**2 - m_pip**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, anti_pim_chi) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
        )
        - 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V)
        * sp.trace(commutator(commutator(LAMBDA_PIM_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT))
    )
    R_u_pipm_h2_deg_mat = (
        +G_V * e_charge / (f_a * f_pi**2 * F_V) * (
            ((N_C / (8 * sp.pi**2) + f_pi**2 * delta_BL / (2 * M_V**2)) * M_V**2 - f_pi**2 * m_pip**2 / (2 * M_V**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, LAMBDA_PIP_OUT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
            + f_pi**2 * (1 + 2 * delta_A - delta_BL) / (4 * (M_P**2 - m_pip**2))
            * sp.trace(anticommutator(CHARGE_MATRIX, anti_pip_chi) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
        )
        + 8 * sp.sqrt(2) * G_V * e_charge * c_4 / (f_a * f_pi**2 * M_V)
        * sp.trace(commutator(commutator(LAMBDA_PIP_OUT, CHARGE_MATRIX), CHI_0_MAT) * commutator(LAMBDA_PIM_OUT, C_Q_A_MAT))
    )

    # --- Process 5: a -> gamma l^+ l^- (singly virtual TFF in pure matrix traces) ---
    F_sv_h2_deg_soft_mat = (
        c_gamma_had / (4 * sp.pi**2 * f_a)
        + sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT) / f_a * (
            (-N_C * M_V**2 / (2 * sp.pi**2) - 2 * f_pi**2 * delta_BL + 2 * f_pi**2 * m_a**2 / M_V**2) / (M_V**2 - s_ll)
            + 2 * f_pi**2 * delta_BL / M_V**2 * M_Vp**2 / (M_Vp**2 - s_ll)
        )
        + f_pi**2 * sp.trace(CHARGE_MATRIX**2 * anti_cP_chi) / (f_a * (M_P**2 - m_a**2)) * (
            (-1 - 2 * delta_A + delta_BL) / (M_V**2 - s_ll)
            + (1 + delta_BL) / M_V**2 * M_Vp**2 / (M_Vp**2 - s_ll)
        )
        + sp.trace(CHARGE_MATRIX**2) * tr_anti_cP_chi / f_a * (
            (
                16 * sp.sqrt(2) * F_V * kappa_13_V
                - 32 * F_V**2 / M_V**2 * kappa_1_VV
                - (d_m0 / d_m) * f_pi**2 * (1 + 2 * delta_A - delta_BL) / (3 * (M_P**2 - m_a**2))
            ) / (M_V**2 - s_ll)
            + (
                16 * sp.sqrt(2) * F_V / M_V**2 * kappa_13_V
                + (d_m0 / d_m) * f_pi**2 * (1 + delta_BL) / (3 * M_V**2 * (M_P**2 - m_a**2))
            ) * M_Vp**2 / (M_Vp**2 - s_ll)
        )
    )
    F_sv_h2_deg_tree_mat = F_sv_h2_deg_soft_mat.subs(M_Vp**2 / (M_Vp**2 - s_ll), 1)
    F_sv_h3_deg_mat = (
        c_gamma_had / (4 * sp.pi**2 * f_a)
        + M_V**2 / (M_V**2 - s_ll)
        * (-N_C / (2 * sp.pi**2 * f_a) + 2 * f_pi**2 * m_a**2 / (f_a * M_V**4))
        * sp.trace(CHARGE_MATRIX**2 * C_Q_A_MAT)
    )

    # --- Process 6: eta -> pi pi a ---
    pa_dot_peta = (m_eta**2 + m_a**2 - s_inv) / 2
    pa_dot_pp = (u_inv - m_pip**2 - m_a**2) / 2
    pa_dot_pm = (t_inv - m_pip**2 - m_a**2) / 2
    M_lo_pi0pi0a_noncomm_mat = M_lo_etapi0pi0_noncomm_mat
    M_lo_pi0pi0a_comm_mat = M_lo_etapi0pi0_comm_mat
    M_lo_pi0pi0a_iso_mat = M_lo_etapi0pi0_iso_mat
    M_lo_pipma_kin_noncomm_mat = (
        pa_dot_peta
        * sp.trace(
            C_Q_A_MAT
            * (
                commutator(LAMBDA_PIP_OUT, commutator(LAMBDA_PIM_OUT, LAMBDA_ETA_GEN))
                + commutator(LAMBDA_PIM_OUT, commutator(LAMBDA_PIP_OUT, LAMBDA_ETA_GEN))
            )
        )
        - pa_dot_pp
        * sp.trace(
            C_Q_A_MAT
            * (
                commutator(LAMBDA_ETA_GEN, commutator(LAMBDA_PIM_OUT, LAMBDA_PIP_OUT))
                + commutator(LAMBDA_PIM_OUT, commutator(LAMBDA_ETA_GEN, LAMBDA_PIP_OUT))
            )
        )
        - pa_dot_pm
        * sp.trace(
            C_Q_A_MAT
            * (
                commutator(LAMBDA_ETA_GEN, commutator(LAMBDA_PIP_OUT, LAMBDA_PIM_OUT))
                + commutator(LAMBDA_PIP_OUT, commutator(LAMBDA_ETA_GEN, LAMBDA_PIM_OUT))
            )
        )
    ) / (6 * f_a * f_pi)
    M_lo_pipma_kin_single_mat = M_lo_etapipm_kin_single_mat
    M_lo_pipma_mass_S3_mat = M_lo_etapipm_mass_S3_mat
    M_lo_pipma_iso_mat = M_lo_etapipm_iso_mat

    K_t_eta = t_inv * (u_inv - s_inv) - (m_eta**2 - m_pip**2) * (m_a**2 - m_pip**2)
    K_u_eta = u_inv * (t_inv - s_inv) - (m_eta**2 - m_pip**2) * (m_a**2 - m_pip**2)
    gv_eta_trace = sp.trace(
        commutator(LAMBDA_ETA_GEN, LAMBDA_PIM_OUT) * commutator(LAMBDA_PIP_OUT, C_Q_A_MAT)
    )
    M_gv_pipma_pole_single = gv_pref * gv_eta_trace * (
        t_inv * K_t_eta / (Delta_rho_ch - t_inv) + u_inv * K_u_eta / (Delta_rho_ch - u_inv)
    )
    M_gv_pipma_match_single = gv_pref * gv_eta_trace * (K_t_eta + K_u_eta)

    return {
        "F_wzw_mat": F_wzw_mat,
        "F_h2_split_00_mat": F_h2_split_00_mat,
        "F_h2_deg_00_mat": F_h2_deg_00_mat,
        "F_h3_split_00_mat": F_h3_split_00_mat,
        "F_h3_deg_00_mat": F_h3_deg_00_mat,
        "M_lo_3pi0_gen_mat": M_lo_3pi0_gen_mat,
        "M_lo_3pi0_iso_mat": M_lo_3pi0_iso_mat,
        "M_lo_pi0pipm_kin_noncomm": M_lo_pi0pipm_kin_noncomm,
        "tr_double_comm_pi0": tr_double_comm_pi0,
        "tr_single_comm_pi0": tr_single_comm_pi0,
        "M_lo_pi0pipm_kin_double_mat": M_lo_pi0pipm_kin_double_mat,
        "M_lo_pi0pipm_kin_single_mat": M_lo_pi0pipm_kin_single_mat,
        "M_lo_pi0pipm_mass_S3_mat": M_lo_pi0pipm_mass_S3_mat,
        "M_lo_pi0pipm_mass_diag_mat": M_lo_pi0pipm_mass_diag_mat,
        "M_lo_pi0pipm_mass_iso_mat": M_lo_pi0pipm_mass_iso_mat,
        "gv_sumV_t": gv_sumV_t,
        "gv_sumV_u": gv_sumV_u,
        "gv_single_trace_t": gv_single_trace_t,
        "gv_single_trace_u": gv_single_trace_u,
        "M_gv_pi0pipm_pole_sumV": M_gv_pi0pipm_pole_sumV,
        "M_gv_pi0pipm_pole_single": M_gv_pi0pipm_pole_single,
        "M_gv_pi0pipm_match_single": M_gv_pi0pipm_match_single,
        "M_gv_pi0pipm_tensor_single": M_gv_pi0pipm_tensor_single,
        "M_lo_etapi0pi0_noncomm_mat": M_lo_etapi0pi0_noncomm_mat,
        "M_lo_etapi0pi0_comm_mat": M_lo_etapi0pi0_comm_mat,
        "M_lo_etapi0pi0_iso_mat": M_lo_etapi0pi0_iso_mat,
        "M_lo_etapipm_kin_single_mat": M_lo_etapipm_kin_single_mat,
        "M_lo_etapipm_mass_S3_mat": M_lo_etapipm_mass_S3_mat,
        "M_lo_etapipm_iso_mat": M_lo_etapipm_iso_mat,
        "isospin_pion_anticomm_diff": isospin_pion_anticomm_diff,
        "A_wzw_pipm_mat": A_wzw_pipm_mat,
        "A_pipm_h2_split_contact_mat": A_pipm_h2_split_contact_mat,
        "A_pipm_h3_split_contact_mat": A_pipm_h3_split_contact_mat,
        "R_s_pipm_h2_split_mat": R_s_pipm_h2_split_mat,
        "R_t_pipm_h2_split_mat": R_t_pipm_h2_split_mat,
        "R_u_pipm_h2_split_mat": R_u_pipm_h2_split_mat,
        "R_s_pipm_h3_split_mat": R_s_pipm_h3_split_mat,
        "R_t_pipm_h3_split_mat": R_t_pipm_h3_split_mat,
        "R_u_pipm_h3_split_mat": R_u_pipm_h3_split_mat,
        "A_pipm_h3_deg_full_mat": A_pipm_h3_deg_full_mat,
        "R_s_pipm_h3_deg_mat": R_s_pipm_h3_deg_mat,
        "R_t_pipm_h3_deg_mat": R_t_pipm_h3_deg_mat,
        "R_u_pipm_h3_deg_mat": R_u_pipm_h3_deg_mat,
        "R_s_pipm_h2_deg_mat": R_s_pipm_h2_deg_mat,
        "R_t_pipm_h2_deg_mat": R_t_pipm_h2_deg_mat,
        "R_u_pipm_h2_deg_mat": R_u_pipm_h2_deg_mat,
        "F_sv_h2_deg_soft_mat": F_sv_h2_deg_soft_mat,
        "F_sv_h2_deg_tree_mat": F_sv_h2_deg_tree_mat,
        "F_sv_h3_deg_mat": F_sv_h3_deg_mat,
        "M_lo_pi0pi0a_noncomm_mat": M_lo_pi0pi0a_noncomm_mat,
        "M_lo_pi0pi0a_comm_mat": M_lo_pi0pi0a_comm_mat,
        "M_lo_pi0pi0a_iso_mat": M_lo_pi0pi0a_iso_mat,
        "M_lo_pipma_kin_noncomm_mat": M_lo_pipma_kin_noncomm_mat,
        "M_lo_pipma_kin_single_mat": M_lo_pipma_kin_single_mat,
        "M_lo_pipma_mass_S3_mat": M_lo_pipma_mass_S3_mat,
        "M_lo_pipma_iso_mat": M_lo_pipma_iso_mat,
        "M_gv_pipma_pole_single": M_gv_pipma_pole_single,
        "M_gv_pipma_match_single": M_gv_pipma_match_single,
    }


@lru_cache(maxsize=1)
def run_all_derivations() -> dict[str, dict[str, object]]:
    proc1 = derive_process_1_diphoton()
    proc2 = derive_process_2_three_pion()
    proc3 = derive_process_3_eta_pipi()
    proc4 = derive_process_4_gamma_pipi()
    proc5 = derive_process_5_dalitz_dilepton(proc1)
    proc6 = derive_process_6_eta_to_pipi_a(proc3)
    matrix_traces = derive_matrix_trace_formulas()
    return {
        "proc1": proc1,
        "proc2": proc2,
        "proc3": proc3,
        "proc4": proc4,
        "proc5": proc5,
        "proc6": proc6,
        "matrix_traces": matrix_traces,
    }


def print_derivation() -> None:
    """Print deterministic step-by-step LaTeX derivations for all six processes."""
    res = run_all_derivations()
    p1, p2, p3, p4, p5, p6 = (
        res["proc1"], res["proc2"], res["proc3"], res["proc4"], res["proc5"], res["proc6"]
    )

    print("=== Conventions ===")
    print("Natural units (hbar = c = 1), GeV; g_{mu nu} = diag(+1,-1,-1,-1); epsilon^{0123} = +1 (epsilon_{0123} = -1).")
    print("S = 1 + i T; Alda:2026nrd no-mixing basis widehat{c}_q^A = -M_a^{-1}(C), widehat{c}_q^P = -c_q^{AP} + widehat{c}_q^A.\n")

    print("=== Process 1: a -> gamma gamma ===")
    show("Wick ratio <F Ftilde> / R (outgoing photons)", p1["ratio_out"])
    show("Wick ratio <F Ftilde> / R (all-incoming photons)", p1["ratio_in"])
    show("No-mixing photon coupling widehat{c}_gamma(m_a)", p1["c_gamma_hat"])
    show("WZW/contact contribution F_{a gamma gamma}^{WZW}(0,0)", p1["F_wzw"])
    show("Hypothesis 2 F_{a gamma gamma}(0,0) (split M_rho, M_omega, M_phi)", p1["F_h2_split_00_compact"])
    show("Hypothesis 2 F_{a gamma gamma}(0,0) (degenerate M_i = M_V)", p1["F_h2_deg_00_compact"])
    show("Hypothesis 3 F_{a gamma gamma}(0,0) (split M_rho, M_omega, M_phi)", p1["F_h3_split_00"])
    show("Hypothesis 3 F_{a gamma gamma}(0,0) (degenerate M_i = M_V)", p1["F_h3_deg_00"])
    show("Two-photon polarization sum |R|^2", p1["pol_sum_R2"])
    show("Diphoton decay width Gamma(a -> gamma gamma)", p1["gamma_a_gg"])

    print("=== Process 2: a -> 3 pi ===")
    show("Four-scalar odd-parity determinant eps(p_a, p_1, p_2, p_3)", p2["odd_tree_det"])
    show("LO-ChPT M(a -> 3 pi^0) [general diagonal lambda_{pi^0}]", p2["lo_3pi0_gen"]["M_total"])
    show("LO-ChPT M(a -> 3 pi^0) [isospin limit]", p2["lo_3pi0_iso"])
    show("Even-parity G_V M(a -> 3 pi^0)", p2["gv_3pi0"]["M_total"])
    show("LO-ChPT M(a -> pi^0 pi^+ pi^-) kinetic part [general diagonal lambda_{pi^0}]", p2["lo_pi0pipm_gen_kin_s"])
    show("LO-ChPT M(a -> pi^0 pi^+ pi^-) mass part [general diagonal lambda_{pi^0}]", p2["lo_pi0pipm_gen_mass"])
    show("LO-ChPT M(a -> pi^0 pi^+ pi^-) kinetic part [isospin limit]", p2["lo_pi0pipm_iso_kin"])
    show("LO-ChPT M(a -> pi^0 pi^+ pi^-) mass part [isospin limit]", p2["lo_pi0pipm_iso_mass"])
    show("Even-parity G_V t-channel rho^pm pole numerator [isospin limit, on-shell]", p2["gv_t_num_iso_onshell"])
    show("Even-parity G_V u-channel rho^pm pole numerator [isospin limit, on-shell]", p2["gv_u_num_iso_onshell"])
    show("Even-parity G_V representation-matching contact [isospin limit, on-shell]", p2["gv_match_iso_onshell"])
    show("Even-parity G_V antisymmetric-tensor sum (Proca pole + matching) [isospin limit]", p2["gv_tensor_iso_onshell"])

    print("=== Process 3: a -> eta pi pi ===")
    show("LO-ChPT M(a -> eta pi^0 pi^0) [general diagonal lambda_eta, lambda_{pi^0}]", p3["lo_etapi0pi0_gen"]["M_total"])
    show("LO-ChPT M(a -> eta pi^0 pi^0) [isospin limit, d_{eta,u} = d_{eta,d}]", p3["lo_etapi0pi0_iso"])
    show("LO-ChPT M(a -> eta pi^0 pi^0) [theta_eta mixed]", p3["lo_etapi0pi0_theta"])
    show("LO-ChPT M(a -> eta pi^+ pi^-) kinetic part [general diagonal lambda_eta]", p3["lo_etapipm_gen_kin_s"])
    show("LO-ChPT M(a -> eta pi^+ pi^-) mass part [general diagonal lambda_eta]", p3["lo_etapipm_gen_mass"])
    show("LO-ChPT M(a -> eta pi^+ pi^-) kinetic part [isospin limit d_{eta,u}=d_{eta,d}]", p3["lo_etapipm_iso_kin"])
    show("LO-ChPT M(a -> eta pi^+ pi^-) [isospin limit]", p3["lo_etapipm_iso"])
    show("Even-parity G_V M(a -> eta pi^0 pi^0)", p3["gv_etapi0pi0"]["M_total"])
    show("Even-parity G_V M(a -> eta pi^+ pi^-) pole [isospin limit]", p3["gv_etapipm_iso_pole"])
    show("Even-parity G_V M(a -> eta pi^+ pi^-) match [isospin limit]", p3["gv_etapipm_iso_match"])

    print("=== Process 4: a -> gamma pi pi ===")
    show("LO-ChPT L_2|_{a Phi^2} kinetic piece (c_q^V = 0)", p4["L2_a_phi2_kin"])
    show("LO-ChPT L_2|_{a Phi^2} mass piece (c_q^S = 0)", p4["L2_a_phi2_mass"])
    show("a -> gamma pi^0 pi^0 WZW + odd-RChT (Hypothesis 2 split)", p4["pi0pi0_h2_split"]["A_coherent"])
    show("a -> gamma pi^+ pi^- WZW amplitude A_WZW", p4["pipm_h3_deg"]["A_wzw"])
    show("a -> gamma pi^+ pi^- Hypothesis 3 (degenerate) contact", p4["pipm_h3_deg"]["A_contact"])
    show("a -> gamma pi^+ pi^- Hypothesis 3 (degenerate) R_s(M_V)", p4["pipm_h3_deg"]["R_s"][M_V])
    show("a -> gamma pi^+ pi^- Hypothesis 3 (degenerate) R_t(M_V)", p4["pipm_h3_deg"]["R_t"][M_V])
    show("a -> gamma pi^+ pi^- Hypothesis 2 (degenerate) R_s(M_V)", p4["pipm_h2_deg"]["R_s"][M_V])
    show("a -> gamma pi^+ pi^- Hypothesis 3 (split M_rho, M_omega) contact", p4["pipm_h3_split"]["A_contact"])
    show("a -> gamma pi^+ pi^- Hypothesis 3 (split M_rho, M_omega) R_s(M_rho)", p4["pipm_h3_split"]["R_s"][M_rho])
    show("a -> gamma pi^+ pi^- Hypothesis 3 (split M_rho, M_omega) R_t(M_{rho^pm})", p4["pipm_h3_split"]["R_t"][M_rho_ch])

    print("=== Process 5: a -> gamma l^+ l^- ===")
    show("Dalitz amplitude prefactor (general Q_ell)", p5["dalitz_prefactor"])
    show("Dalitz amplitude prefactor (Q_ell = -1)", p5["dalitz_prefactor_lepton"])
    show("Hypothesis 3 singly virtual F_{a gamma* gamma}(s_ll, 0) [degenerate M_i = M_V]", p5["F_sv_h3_deg_compact"])
    show("Hypothesis 2 singly virtual F_{a gamma* gamma}(s_ll, 0) [degenerate M_i = M_V, softened]", p5["F_sv_h2_deg_soft"])
    show("Asymptotic integrand function f_a^{asym}(v, 0)", p5["f_asym_at_s0"])
    show("M_V' softening difference at s_ll = 0", p5["soft_diff_at_0"])
    show("Singly virtual large -s_ll limit (degenerate H2, unsoftened - contact)", p5["F_sv_h2_deg_tree_inf"])
    show("Singly virtual large -s_ll limit (degenerate H2, softened - contact)", p5["F_sv_h2_deg_soft_inf"])
    show("Bremsstrahlung QED Ward identity P_u (k . O_PS) P_v", p5["ward_brem_mat"])
    show("Dalitz-bremsstrahlung spin-summed interference 2 Re(M_Dalitz M_brem^*)", p5["M_dalitz_brem_interf"])
    show("Dalitz spin- and polarization-summed |M_Dalitz|^2", p5["M_dalitz_sq"])
    show("Dalitz differential decay width dGamma(a -> gamma l^+ l^-) / ds_ll", p5["dGamma_ds_ll"])
    show("Kroll-Wada normalized differential ratio (1/Gamma_{gg}) dGamma / ds_ll", p5["kroll_wada_ratio"])

    print("=== Process 6: eta -> pi pi a ===")
    show("LO-ChPT M(eta -> pi^0 pi^0 a) [isospin limit]", p6["lo_pi0pi0a_iso"])
    show("LO-ChPT M(eta -> pi^+ pi^- a) kinetic part [general diagonal lambda_eta]", p6["lo_pipma_gen_kin_s"])
    show("LO-ChPT M(eta -> pi^+ pi^- a) kinetic part [isospin limit]", p6["lo_pipma_iso_kin"])
    show("LO-ChPT M(eta -> pi^+ pi^- a) [isospin limit]", p6["lo_pipma_iso"])
    show("Crossing check M(eta -> pi^0 pi^0 a) - M_crossed(a -> eta pi^0 pi^0)", p6["crossing_diff_00"])
    show("Crossing check M(eta -> pi^+ pi^- a) - M_crossed(a -> eta pi^+ pi^-)", p6["crossing_diff_pm"])
    show("Isospin-limit amplitude ratio M(eta -> pi^+ pi^- a) / M(eta -> pi^0 pi^0 a)", p6["isospin_ratio"])
    show("Even-parity G_V M(eta -> pi^0 pi^0 a)", p6["gv_pi0pi0a"])

    mt = res["matrix_traces"]
    print("=== Matrix-Trace Identity Checks ===")
    show("a -> pi^0 pi^+ pi^- double vs single commutator trace difference", sp.expand(mt["tr_double_comm_pi0"] - 2 * mt["tr_single_comm_pi0"]))
    show("Isospin-limit matrix identity {lambda_{pi^+}^dag, lambda_{pi^-}^dag} - 2 lambda_{pi^0}^2", mt["isospin_pion_anticomm_diff"])
    show("G_V charged-rho U(3) completeness trace difference", sp.expand(mt["gv_sumV_t"] - mt["gv_single_trace_t"]))
    show("a -> gamma pi^+ pi^- WZW alternating-trace amplitude", mt["A_wzw_pipm_mat"])


# ---------------------------------------------------------------------------
# Unit Tests
# ---------------------------------------------------------------------------

class SixProcessAmplitudeTests(unittest.TestCase):
    """Symbolic unit tests cross-checking all six processes against reference scripts."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.res = run_all_derivations()
        # Cache kampf_tff partial-fraction decomposition once for both Process 1 and Process 5 checks
        vecs_k = kampf_tff.neutral_vector_basis(kampf_tff.theta_V)
        vec_gens = [vecs_k["rho"], vecs_k["omega"], vecs_k["phi"]]
        vec_masses = [kampf_tff.M_rho, kampf_tff.M_omega, kampf_tff.M_phi]
        vec_res = [kampf_tff.F_V * sp.trace(T * kampf_tff.CHARGE_MATRIX) for T in vec_gens]
        U_k = sp.diag(kampf_tff.u_u, kampf_tff.u_d, kampf_tff.u_s)
        Y_k = sp.diag(kampf_tff.y_u, kampf_tff.y_d, kampf_tff.y_s)
        P_k = kampf_tff.excited_pseudoscalar_matrix(
            Y_k, kampf_tff.excited_pseudoscalar_basis(), [kampf_tff.M_P] * 3
        )
        c_ghat_k = kampf_tff.c_gamma_uv - kampf_tff.N_C * kampf_tff.f_a * sp.trace(kampf_tff.CHARGE_MATRIX**2 * U_k)
        pf_k = kampf_tff.partial_fraction_decomposition(
            U_k, Y_k, vec_gens, vec_masses, vec_res, P_k, c_ghat_k,
            apply_eq35=True, use_u3_eom=True,
        )
        bl_map = kampf_tff.kampf_canonical_bl_and_piprime()
        cls.pf_k = {
            "C_UV": pf_k["C_UV"].subs(bl_map),
            "A_single": [expr.subs(bl_map) for expr in pf_k["A_single"]],
            "L_cross": [expr.subs(bl_map) for expr in pf_k["L_cross"]],
            "B_double": [[expr.subs(bl_map) for expr in row] for row in pf_k["B_double"]],
        }
        cls.k_to_local = {
            kampf_tff.u_u: 2 * cA_u / f_a,
            kampf_tff.u_d: 2 * cA_d / f_a,
            kampf_tff.u_s: 2 * cA_s / f_a,
            # In kampf_tff: chi_- = -i a Y_a => i chi_- = +a Y_a, whereas in Alda:2026nrd
            # i chi_- = -(2 a / f_a) {widehat{c}_q^P, chi_0}, so Y_a = -(2/f_a){widehat{c}_q^P, chi_0}.
            kampf_tff.y_u: -4 * cP_u * chi_u / f_a,
            kampf_tff.y_d: -4 * cP_d * chi_d / f_a,
            kampf_tff.y_s: -4 * cP_s * chi_s / f_a,
            kampf_tff.c_gamma_uv: c_gamma_had,
            kampf_tff.f_a: f_a,
            kampf_tff.F: f_pi,
            kampf_tff.F_V: F_V,
            kampf_tff.M_V: M_V,
            kampf_tff.M_P: M_P,
            kampf_tff.M_rho: M_rho,
            kampf_tff.M_omega: M_omega,
            kampf_tff.M_phi: M_phi,
            kampf_tff.N_C: N_C,
            kampf_tff.N_F: 3,
            kampf_tff.m_a: m_a,
            kampf_tff.theta_V: theta_V,
            kampf_tff.delta_BL: delta_BL,
            kampf_tff.delta_A: delta_A,
            kampf_tff.d_m: d_m,
            kampf_tff.d_m0: d_m0,
            kampf_tff.kappa_13_V: kappa_13_V,
            kampf_tff.kappa_1_VV: kappa_1_VV,
        }

    def test_1_diphoton_sign_and_kampf_tff_crosscheck(self) -> None:
        """Verify diphoton outgoing/incoming sign, split/degenerate F(0,0), and kampf_tff match."""
        p1 = self.res["proc1"]
        self.assertEqual(p1["ratio_out"], 4)
        self.assertEqual(p1["ratio_in"], 4)

        # Verify exact equality F_h2_split_00 == F_h2_split_00_compact for arbitrary theta_V
        # Substituting M_P^2 -> m_a^2 + D_P makes every 1/(M_P^2 - m_a^2) an atomic symbol 1/D_P.
        D_P = sp.Symbol("D_P", positive=True)
        diff_split = (p1["F_h2_split_00"] - p1["F_h2_split_00_compact"]).subs(M_P**2, m_a**2 + D_P)
        self.assertEqual(fast_reduce_trig(diff_split, combine=False), 0)
        diff_deg = (p1["F_h2_deg_00"] - p1["F_h2_deg_00_compact"]).subs(M_P**2, m_a**2 + D_P)
        self.assertEqual(fast_reduce_trig(diff_deg, combine=False), 0)

        # m_a -> 0 anomaly limit when delta_A = delta_BL and OZI = 0 (both degenerate and split)
        anomaly_h2_deg = fast_reduce_trig(
            p1["F_h2_deg_00_compact"].subs({m_a: 0, delta_A: delta_BL, kappa_13_V: 0, kappa_1_VV: 0, d_m0: 0}),
            combine=False,
        )
        self.assertEqual(fast_reduce_trig(anomaly_h2_deg - p1["F_wzw"], combine=False), 0)
        anomaly_h3_split = fast_reduce_trig(p1["F_h3_split_00"].subs(m_a, 0), combine=False)
        self.assertEqual(fast_reduce_trig(anomaly_h3_split - p1["F_wzw"], combine=False), 0)

        # Direct exact cross-check of ALL partial-fraction coefficients (C_UV, A_i, L_i, B_{ij})
        # against scripts/derive_alp_kampf_tff_mapping.py for arbitrary theta_V and split masses!
        self.assertEqual(
            fast_reduce_trig(self.pf_k["C_UV"].subs(self.k_to_local) - c_gamma_had / (4 * sp.pi**2 * f_a)),
            0,
        )
        for i in range(3):
            self.assertEqual(fast_reduce_trig(self.pf_k["L_cross"][i].subs(self.k_to_local)), 0)
            diff_A = (
                self.pf_k["A_single"][i].subs(self.k_to_local) - p1["A_single_h2"][i]
            ).subs(M_P**2, m_a**2 + D_P)
            self.assertEqual(fast_reduce_trig(diff_A, combine=False), 0)
            for j in range(3):
                diff_B = (
                    self.pf_k["B_double"][i][j].subs(self.k_to_local) - p1["B_double_h2"][i][j]
                ).subs(M_P**2, m_a**2 + D_P)
                self.assertEqual(fast_reduce_trig(diff_B, combine=False), 0)

        # Diphoton width formula
        F_sym = sp.Symbol(r"F_{a\gamma\gamma}(0,0)")
        self.assertEqual(
            sp.cancel(p1["gamma_a_gg"] - sp.pi * alpha_em**2 * m_a**3 * sp.Abs(F_sym) ** 2 / 4),
            0,
        )

    def test_2_three_pion_lo_odd_and_gv(self) -> None:
        """Verify a -> 3 pi LO-ChPT, odd tree zero, and even-parity G_V exchange."""
        p2 = self.res["proc2"]
        self.assertEqual(p2["odd_tree_det"], 0)
        self.assertEqual(p2["gv_3pi0"]["M_total"], 0)

        expected_3pi0 = -(chi_u * cP_u - chi_d * cP_d) / (f_a * f_pi)
        self.assertEqual(sp.expand(p2["lo_3pi0_iso"] - expected_3pi0), 0)

        expected_kin = (cA_u - cA_d) * (m_a**2 + 3 * m_pi0**2 - 3 * s_inv) / (3 * f_a * f_pi)
        expected_mass = -(chi_u * cP_u - chi_d * cP_d) / (3 * f_a * f_pi)
        self.assertEqual(sp.expand(p2["lo_pi0pipm_iso_kin"] - expected_kin), 0)
        self.assertEqual(sp.expand(p2["lo_pi0pipm_iso_mass"] - expected_mass), 0)

        lo_gen = p2["lo_pi0pipm_gen"]
        self.assertEqual(sp.expand(lo_gen["T_12_3"] + lo_gen["T_13_2"] + lo_gen["T_23_1"]), 0)

        # Charge-conjugation symmetry t <-> u of G_V pole and matching contact
        self.assertEqual(
            sp.cancel(
                p2["gv_pi0pipm_iso_pole"].subs({t_inv: u_inv, u_inv: t_inv}, simultaneous=True)
                - p2["gv_pi0pipm_iso_pole"]
            ),
            0,
        )
        self.assertEqual(
            sp.expand(
                p2["gv_pi0pipm_iso_match"].subs({t_inv: u_inv, u_inv: t_inv}, simultaneous=True)
                - p2["gv_pi0pipm_iso_match"]
            ),
            0,
        )
        # Verify concise on-shell G_V forms (using m_a^2 = s + t + u - m_pi0^2 - 2 m_pip^2)
        sum_rule_ma = {m_a**2: s_inv + t_inv + u_inv - m_pi0**2 - 2 * m_pip**2}
        self.assertEqual(sp.expand((p2["gv_t_num_iso"] - p2["gv_t_num_iso_onshell"]).subs(sum_rule_ma)), 0)
        self.assertEqual(sp.expand((p2["gv_u_num_iso"] - p2["gv_u_num_iso_onshell"]).subs(sum_rule_ma)), 0)
        self.assertEqual(sp.expand((p2["gv_pi0pipm_iso_match"] - p2["gv_match_iso_onshell"]).subs(sum_rule_ma)), 0)
        rebuilt_pole = p2["gv_t_num_iso"] / (Delta_rho_ch - t_inv) + p2["gv_u_num_iso"] / (Delta_rho_ch - u_inv)
        self.assertEqual(sp.cancel(rebuilt_pole - p2["gv_pi0pipm_iso_pole"]), 0)
        self.assertEqual(
            sp.cancel(
                (p2["gv_pi0pipm_iso_pole"] + p2["gv_pi0pipm_iso_match"] - p2["gv_tensor_iso_onshell"]).subs(sum_rule_ma)
            ),
            0,
        )
        self.assertEqual(sp.cancel(p2["gv_pi0pipm_iso_pole"].subs(cA_d, cA_u)), 0)
        self.assertEqual(sp.expand(p2["gv_pi0pipm_iso_match"].subs(cA_d, cA_u)), 0)

    def test_3_eta_pipi_isospin_kinetic_cancellation(self) -> None:
        """Verify a -> eta pi pi kinetic cancellation in isospin limit and non-zero isospin breaking."""
        p3 = self.res["proc3"]
        self.assertEqual(p3["lo_etapi0pi0_gen"]["M_kin"], 0)
        self.assertEqual(p3["gv_etapi0pi0"]["M_total"], 0)

        for key in ("T_12_3", "T_13_2", "T_23_1"):
            self.assertEqual(sp.expand(p3["lo_etapipm_gen"][key].subs(d_eta_d, d_eta_u)), 0)
        self.assertEqual(p3["lo_etapipm_iso_kin"], 0)

        expected_iso_break_kin = (
            (d_eta_u - d_eta_d) * (cA_u - cA_d) * (m_a**2 + 3 * m_eta**2 - 3 * s_inv) / (6 * f_a * f_pi)
        )
        self.assertEqual(sp.expand(p3["lo_etapipm_gen_kin_s"] - expected_iso_break_kin), 0)
        self.assertEqual(sp.expand(p3["lo_etapipm_iso"] - p3["lo_etapi0pi0_iso"]), 0)

        self.assertEqual(p3["gv_etapipm_iso_pole"], 0)
        self.assertEqual(p3["gv_etapipm_iso_match"], 0)
        self.assertEqual(sp.cancel(p3["gv_etapipm_gen"]["M_pole"].subs(cA_d, cA_u)), 0)

    def test_4_gamma_pipi_lo_zero_and_hypotheses_2_3(self) -> None:
        """Verify LO-ChPT zero, gamma pi^0 pi^0 zero, WZW cross-check, and contact identity."""
        p4 = self.res["proc4"]
        self.assertEqual(p4["L2_a_phi2_kin"], 0)
        self.assertEqual(p4["L2_a_phi2_mass"], 0)
        self.assertEqual(p4["pi0pi0_h2_split"]["A_wzw"], 0)
        self.assertEqual(p4["pi0pi0_h2_split"]["A_total_rcht"], 0)

        wzw_coeff = wzw_pp.channel_coefficients()[("pi+", "pi-")].subs(wzw_pp.source_up, -cA_u)
        A_wzw_from_ref = sp.factor(
            -(-1) * N_C * e_charge / (12 * sp.pi**2 * f_a * f_pi**2) * wzw_coeff
        )
        self.assertEqual(sp.expand(p4["pipm_h3_deg"]["A_wzw"] - A_wzw_from_ref), 0)

        expected_contact_h2 = (
            -3 * G_V / F_V * (1 + 4 * sp.pi**2 * f_pi**2 * delta_BL / (N_C * M_V**2))
            * p4["pipm_h2_deg"]["A_wzw"]
        )
        self.assertEqual(sp.expand(p4["pipm_h2_deg"]["A_contact"] - expected_contact_h2), 0)
        self.assertEqual(sp.expand(p4["pipm_h3_deg"]["A_contact"] + 3 * G_V / F_V * p4["pipm_h3_deg"]["A_wzw"]), 0)

    def test_5_dalitz_dilepton_tff_brem_ward_and_kroll_wada(self) -> None:
        """Verify singly virtual TFF vs kampf_tff, softening, bremsstrahlung Ward identity, and Kroll-Wada width."""
        p5 = self.res["proc5"]
        self.assertEqual(p5["dalitz_prefactor_lepton"], e_charge**3 / s_ll)

        D_P = sp.Symbol("D_P", positive=True)
        vecs_0 = neutral_vector_basis(0)
        W_sv_0 = [F_V * sp.trace(T * CHARGE_MATRIX) / (M**2 - s_ll) for _, T, M in vecs_0]
        W_0_0 = [F_V * sp.trace(T * CHARGE_MATRIX) / M**2 for _, T, M in vecs_0]
        F_k_sv_0 = self.pf_k["C_UV"].subs(self.k_to_local).subs(theta_V, 0)
        for i in range(3):
            F_k_sv_0 += self.pf_k["A_single"][i].subs(self.k_to_local).subs(theta_V, 0) * (W_sv_0[i] + W_0_0[i])
            for j in range(3):
                F_k_sv_0 += self.pf_k["B_double"][i][j].subs(self.k_to_local).subs(theta_V, 0) * W_sv_0[i] * W_0_0[j]
        diff_sv_0 = (F_k_sv_0 - p5["F_sv_h2_split_tree"].subs(theta_V, 0)).subs(M_P**2, m_a**2 + D_P)
        self.assertEqual(sp.expand(diff_sv_0), 0)

        D_V = sp.Symbol("D_V", positive=True)
        self.assertEqual(sp.expand((p5["F_sv_h3_deg"] - p5["F_sv_h3_deg_compact"]).subs(M_V**2 - s_ll, D_V)), 0)
        self.assertEqual(sp.expand((p5["F_sv_h3_deg_soft"] - p5["F_sv_h3_deg"]).subs(M_V**2 - s_ll, D_V)), 0)

        self.assertEqual(p5["soft_diff_at_0"], 0)
        self.assertEqual(p5["F_sv_h2_deg_soft_inf"], 0)
        self.assertEqual(p5["f_asym_at_s0"], 0)

        self.assertEqual(p5["ward_brem_mat"], sp.zeros(4, 4))
        for diff_mat in p5["deriv_vs_ps_diffs"]:
            self.assertEqual(diff_mat, sp.zeros(4, 4))
        for diff_mat in p5["simp_vs_ps_diffs"]:
            self.assertEqual(diff_mat, sp.zeros(4, 4))
        # Dalitz-bremsstrahlung interference vanishes at c_ell = 0 and equals the derived m_ell^2 term for c_ell != 0
        F_sv_re = sp.Symbol(r"\operatorname{Re}F_{a\gamma^*\gamma}(s_{\ell\ell},0)", real=True)
        expected_interf = (
            -16 * e_charge**4 * m_ell**2 * c_ell * F_sv_re * (m_a**2 - s_ll)
            / (f_a * (s_ll - (s_ll - 4 * m_ell**2) * cos_theta**2))
        )
        self.assertEqual(sp.cancel(p5["M_dalitz_brem_interf"] - expected_interf), 0)
        self.assertEqual(p5["M_dalitz_brem_interf"].subs(c_ell, 0), 0)

        F_sv_sym = sp.Symbol(r"F_{a\gamma^*\gamma}(s_{\ell\ell},0)")
        F_00_sym = sp.Symbol(r"F_{a\gamma\gamma}(0,0)")
        expected_dGamma = (
            alpha_em**3 * m_a**3 / (6 * s_ll)
            * sp.sqrt(1 - 4 * m_ell**2 / s_ll)
            * (1 + 2 * m_ell**2 / s_ll)
            * (1 - s_ll / m_a**2) ** 3
            * sp.Abs(F_sv_sym) ** 2
        )
        expected_kw = (
            2 * alpha_em / (3 * sp.pi * s_ll)
            * sp.sqrt(1 - 4 * m_ell**2 / s_ll)
            * (1 + 2 * m_ell**2 / s_ll)
            * (1 - s_ll / m_a**2) ** 3
            * sp.Abs(F_sv_sym) ** 2 / sp.Abs(F_00_sym) ** 2
        )
        self.assertEqual(sp.cancel(p5["dGamma_ds_ll"] - expected_dGamma), 0)
        self.assertEqual(sp.cancel(p5["kroll_wada_ratio"] - expected_kw), 0)

    def test_6_eta_to_pipi_a_crossing_and_isospin_ratio(self) -> None:
        """Verify eta -> pi pi a crossing symmetry, odd tree zero, and exact isospin ratio = 1."""
        p6 = self.res["proc6"]
        self.assertEqual(p6["odd_tree_det"], 0)
        self.assertEqual(p6["crossing_diff_00"], 0)
        self.assertEqual(p6["crossing_diff_pm"], 0)
        self.assertEqual(p6["lo_pipma_iso_kin"], 0)
        self.assertEqual(p6["isospin_ratio"], 1)
        self.assertEqual(p6["gv_pi0pi0a"], 0)
        self.assertEqual(sp.cancel(p6["gv_pipma_pole"].subs(d_eta_d, d_eta_u)), 0)
        self.assertEqual(sp.expand(p6["gv_pipma_match"].subs(d_eta_d, d_eta_u)), 0)

    def test_7_matrix_trace_formulas_match_components(self) -> None:
        """Symbolically verify every pure matrix-trace formula against the component formulas."""
        p1 = self.res["proc1"]
        p2 = self.res["proc2"]
        p3 = self.res["proc3"]
        p4 = self.res["proc4"]
        p5 = self.res["proc5"]
        p6 = self.res["proc6"]
        mt = self.res["matrix_traces"]

        D_P = sp.Symbol("D_P", positive=True)
        D_Pa = sp.Symbol("D_Pa", positive=True)
        D_Ppi = sp.Symbol("D_Ppi", positive=True)
        D_V = sp.Symbol("D_V", positive=True)
        D_Vp = sp.Symbol("D_Vp", positive=True)
        Ds, Dt, Du = sp.symbols("D_s D_t D_u")

        # 1. Process 1: a -> gamma gamma
        self.assertEqual(sp.expand(mt["F_wzw_mat"] - p1["F_wzw"]), 0)
        self.assertEqual(
            fast_reduce_trig((mt["F_h2_split_00_mat"] - p1["F_h2_split_00"]).subs(M_P**2, m_a**2 + D_P), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig((mt["F_h2_deg_00_mat"] - p1["F_h2_deg_00"]).subs(M_P**2, m_a**2 + D_P), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig(mt["F_h3_split_00_mat"] - p1["F_h3_split_00"], combine=False),
            0,
        )
        self.assertEqual(sp.expand(mt["F_h3_deg_00_mat"] - p1["F_h3_deg_00"]), 0)

        # 2. Process 2: a -> 3 pi
        self.assertEqual(sp.expand(mt["M_lo_3pi0_gen_mat"] - p2["lo_3pi0_gen"]["M_total"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_3pi0_iso_mat"] - p2["lo_3pi0_iso"]), 0)

        # General non-commuting 3x3 matrix verification of LO-ChPT double-commutator + S_3 formula
        A_nc = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"a_{i}{j}"))
        B_nc = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"b_{i}{j}"))
        C_nc = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"c_{i}{j}"))
        cA_nc = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"gA_{i}{j}"))
        cP_nc = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"gP_{i}{j}"))
        dot1, dot2, dot3 = sp.symbols("dot_1 dot_2 dot_3")
        lo_nc_ref = evaluate_lo_chpt_a_to_3p(A_nc, B_nc, C_nc, dot1, dot2, dot3, cA_mat=cA_nc, cP_mat=cP_nc)
        lo_nc_kin = (
            dot1 * sp.trace(cA_nc * (commutator(B_nc, commutator(C_nc, A_nc)) + commutator(C_nc, commutator(B_nc, A_nc))))
            + dot2 * sp.trace(cA_nc * (commutator(A_nc, commutator(C_nc, B_nc)) + commutator(C_nc, commutator(A_nc, B_nc))))
            + dot3 * sp.trace(cA_nc * (commutator(A_nc, commutator(B_nc, C_nc)) + commutator(B_nc, commutator(A_nc, C_nc))))
        ) / (6 * f_a * f_pi)
        lo_nc_mass = -symmetric_trace_sum_3(A_nc, B_nc, C_nc, anticommutator(cP_nc, CHI_0_MAT)) / (12 * f_a * f_pi)
        self.assertEqual(sp.expand(lo_nc_kin - lo_nc_ref["M_kin"]), 0)
        self.assertEqual(sp.expand(lo_nc_mass - lo_nc_ref["M_mass"]), 0)

        # Diagonal & isospin-limit a -> pi^0 pi^+ pi^- LO-ChPT and G_V formulas
        self.assertEqual(sp.expand(mt["M_lo_pi0pipm_kin_noncomm"] - p2["lo_pi0pipm_gen"]["M_kin"]), 0)
        self.assertEqual(sp.expand(mt["tr_double_comm_pi0"] - 2 * mt["tr_single_comm_pi0"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pi0pipm_kin_double_mat"] - p2["lo_pi0pipm_gen_kin_s"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pi0pipm_kin_single_mat"] - p2["lo_pi0pipm_gen_kin_s"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pi0pipm_mass_S3_mat"] - p2["lo_pi0pipm_gen"]["M_mass"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pi0pipm_mass_diag_mat"] - p2["lo_pi0pipm_gen"]["M_mass"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pi0pipm_mass_iso_mat"] - p2["lo_pi0pipm_iso_mass"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pi0pipm_mass_iso_mat"] - mt["M_lo_3pi0_iso_mat"] / 3), 0)

        sum_rule_3pi = {m_a**2: s_inv + t_inv + u_inv - m_pi0**2 - 2 * m_pip**2}
        self.assertEqual(sp.expand(mt["gv_sumV_t"] - mt["gv_single_trace_t"]), 0)
        self.assertEqual(sp.expand(mt["gv_sumV_u"] - mt["gv_single_trace_u"]), 0)
        self.assertEqual(sp.expand(mt["gv_single_trace_t"] - mt["gv_single_trace_u"]), 0)
        self.assertEqual(sp.expand(mt["gv_single_trace_t"] - mt["tr_single_comm_pi0"]), 0)
        self.assertEqual(sp.cancel((mt["M_gv_pi0pipm_pole_sumV"] - p2["gv_pi0pipm_gen"]["M_pole"]).subs(sum_rule_3pi)), 0)
        self.assertEqual(sp.cancel((mt["M_gv_pi0pipm_pole_single"] - p2["gv_pi0pipm_gen"]["M_pole"]).subs(sum_rule_3pi)), 0)
        self.assertEqual(sp.expand((mt["M_gv_pi0pipm_match_single"] - p2["gv_pi0pipm_gen"]["M_match"]).subs(sum_rule_3pi)), 0)
        self.assertEqual(sp.cancel((mt["M_gv_pi0pipm_tensor_single"] - p2["gv_pi0pipm_gen"]["M_total"]).subs(sum_rule_3pi)), 0)

        # 3. Process 3: a -> eta pi pi
        self.assertEqual(sp.expand(mt["M_lo_etapi0pi0_noncomm_mat"] - p3["lo_etapi0pi0_gen"]["M_total"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_etapi0pi0_comm_mat"] - p3["lo_etapi0pi0_gen"]["M_total"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_etapi0pi0_iso_mat"] - p3["lo_etapi0pi0_theta"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_etapipm_kin_single_mat"] - p3["lo_etapipm_gen_kin_s"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_etapipm_mass_S3_mat"] - p3["lo_etapipm_gen"]["M_mass"]), 0)
        self.assertEqual(commutator(LAMBDA_ETA_ISO, LAMBDA_PIP_OUT), sp.zeros(3, 3))
        self.assertEqual(commutator(LAMBDA_ETA_ISO, LAMBDA_PIM_OUT), sp.zeros(3, 3))
        self.assertEqual(mt["isospin_pion_anticomm_diff"], sp.zeros(3, 3))
        self.assertEqual(sp.expand(mt["M_lo_etapipm_iso_mat"] - p3["lo_etapipm_theta"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_etapipm_iso_mat"] - mt["M_lo_etapi0pi0_iso_mat"]), 0)

        # 4. Process 4: a -> gamma pi^+ pi^- (WZW + H2 & H3, both degenerate and split with arbitrary theta_V)
        self.assertEqual(sp.expand(mt["A_wzw_pipm_mat"] - p4["pipm_h3_deg"]["A_wzw"]), 0)
        self.assertEqual(
            sp.expand((mt["A_pipm_h3_deg_full_mat"] - p4["pipm_h3_deg"]["A_total_rcht"]).subs({s_inv: M_V**2 + Ds, t_inv: M_V**2 + Dt, u_inv: M_V**2 + Du})),
            0,
        )
        self.assertEqual(sp.expand(mt["R_s_pipm_h3_deg_mat"] - p4["pipm_h3_deg"]["R_s"][M_V]), 0)
        self.assertEqual(sp.expand(mt["R_t_pipm_h3_deg_mat"] - p4["pipm_h3_deg"]["R_t"][M_V]), 0)
        self.assertEqual(sp.expand(mt["R_u_pipm_h3_deg_mat"] - p4["pipm_h3_deg"]["R_u"][M_V]), 0)
        self.assertEqual(sp.expand((mt["R_s_pipm_h2_deg_mat"] - p4["pipm_h2_deg"]["R_s"][M_V]).subs(M_P**2, m_a**2 + D_Pa)), 0)
        self.assertEqual(sp.expand((mt["R_t_pipm_h2_deg_mat"] - p4["pipm_h2_deg"]["R_t"][M_V]).subs(M_P**2, m_pip**2 + D_Ppi)), 0)
        self.assertEqual(sp.expand((mt["R_u_pipm_h2_deg_mat"] - p4["pipm_h2_deg"]["R_u"][M_V]).subs(M_P**2, m_pip**2 + D_Ppi)), 0)

        # Direct split-mass arbitrary-theta_V check against derive_alp_photon_pp_hypotheses_2_3.py
        cA_pp = sp.diag(photon_pp.cA_u, photon_pp.cA_d, photon_pp.cA_s)
        cP_pp = sp.diag(photon_pp.cP_u, photon_pp.cP_d, photon_pp.cP_s)
        gens_pp = photon_pp.outgoing_pseudoscalar_generators()
        ch_h2_split_th = photon_pp.build_channel_amplitude(
            gens_pp["pi+"], gens_pp["pi-"], cA_pp, cP_pp,
            mass_1=photon_pp.m_1, mass_2=photon_pp.m_2, hypothesis=2, degenerate_vectors=False, angle=photon_pp.theta_V,
        )
        ch_h3_split_th = photon_pp.build_channel_amplitude(
            gens_pp["pi+"], gens_pp["pi-"], cA_pp, cP_pp,
            mass_1=photon_pp.m_1, mass_2=photon_pp.m_2, hypothesis=3, degenerate_vectors=False, angle=photon_pp.theta_V,
        )
        pp_to_local_th = {
            photon_pp.e_charge: e_charge, photon_pp.f_pi: f_pi, photon_pp.f_a: f_a,
            photon_pp.F_V: F_V, photon_pp.G_V: G_V, photon_pp.M_V: M_V, photon_pp.M_P: M_P, photon_pp.N_C: N_C,
            photon_pp.M_rho: M_rho, photon_pp.M_omega: M_omega, photon_pp.M_phi: M_phi, photon_pp.M_rho_ch: M_rho_ch,
            photon_pp.theta_V: theta_V, photon_pp.delta_BL: delta_BL, photon_pp.delta_A: delta_A,
            photon_pp.d_m: d_m, photon_pp.d_m0: d_m0, photon_pp.kappa_13_V: kappa_13_V,
            photon_pp.kappa_1_VV: kappa_1_VV, photon_pp.c_4: c_4,
            photon_pp.m_a: m_a, photon_pp.m_1: m_pip, photon_pp.m_2: m_pip,
            photon_pp.s_inv: s_inv, photon_pp.t_inv: t_inv, photon_pp.u_inv: u_inv,
            photon_pp.chi_u: chi_u, photon_pp.chi_d: chi_d, photon_pp.chi_s: chi_s,
            photon_pp.cA_u: cA_u, photon_pp.cA_d: cA_d, photon_pp.cA_s: cA_s,
            photon_pp.cP_u: cP_u, photon_pp.cP_d: cP_d, photon_pp.cP_s: cP_s,
        }
        self.assertEqual(
            fast_reduce_trig(mt["A_pipm_h2_split_contact_mat"] - ch_h2_split_th["contact"].subs(pp_to_local_th), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig(mt["A_pipm_h3_split_contact_mat"] - ch_h3_split_th["contact"].subs(pp_to_local_th), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig((mt["R_s_pipm_h2_split_mat"] - ch_h2_split_th["s_poles"][photon_pp.M_rho].subs(pp_to_local_th)).subs(M_P**2, m_a**2 + D_Pa), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig((mt["R_t_pipm_h2_split_mat"] - ch_h2_split_th["t_poles"][photon_pp.M_rho_ch].subs(pp_to_local_th)).subs(M_P**2, m_pip**2 + D_Ppi), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig((mt["R_u_pipm_h2_split_mat"] - ch_h2_split_th["u_poles"][photon_pp.M_rho_ch].subs(pp_to_local_th)).subs(M_P**2, m_pip**2 + D_Ppi), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig(mt["R_s_pipm_h3_split_mat"] - ch_h3_split_th["s_poles"][photon_pp.M_rho].subs(pp_to_local_th), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig(mt["R_t_pipm_h3_split_mat"] - ch_h3_split_th["t_poles"][photon_pp.M_rho_ch].subs(pp_to_local_th), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig(mt["R_u_pipm_h3_split_mat"] - ch_h3_split_th["u_poles"][photon_pp.M_rho_ch].subs(pp_to_local_th), combine=False),
            0,
        )
        self.assertEqual(
            fast_reduce_trig((mt["R_t_pipm_h2_split_mat"] - mt["R_u_pipm_h2_split_mat"]).subs(M_P**2, m_pip**2 + D_Ppi), combine=False),
            0,
        )

        # 5. Process 5: a -> gamma l^+ l^- singly virtual TFF
        sv_pack = {M_P**2: m_a**2 + D_P, M_V**2 - s_ll: D_V, M_Vp**2 - s_ll: D_Vp}
        self.assertEqual(sp.expand((mt["F_sv_h2_deg_soft_mat"] - p5["F_sv_h2_deg_soft"]).subs(sv_pack)), 0)
        self.assertEqual(sp.expand((mt["F_sv_h2_deg_tree_mat"] - p5["F_sv_h2_deg_tree"]).subs(sv_pack)), 0)
        self.assertEqual(sp.expand((mt["F_sv_h3_deg_mat"] - p5["F_sv_h3_deg"]).subs({M_V**2 - s_ll: D_V})), 0)

        # 6. Process 6: eta -> pi pi a
        self.assertEqual(sp.expand(mt["M_lo_pi0pi0a_noncomm_mat"] - p6["lo_pi0pi0a_gen"]["M_total"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pi0pi0a_comm_mat"] - p6["lo_pi0pi0a_gen"]["M_total"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pi0pi0a_iso_mat"] - p6["lo_pi0pi0a_theta"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pipma_kin_noncomm_mat"] - p6["lo_pipma_gen"]["M_kin"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pipma_kin_single_mat"] - p6["lo_pipma_gen_kin_s"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pipma_mass_S3_mat"] - p6["lo_pipma_gen"]["M_mass"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pipma_iso_mat"] - p6["lo_pipma_theta"]), 0)
        self.assertEqual(sp.expand(mt["M_lo_pipma_iso_mat"] - mt["M_lo_pi0pi0a_iso_mat"]), 0)
        sum_rule_eta = {m_a**2: s_inv + t_inv + u_inv - m_eta**2 - 2 * m_pip**2}
        self.assertEqual(sp.cancel((mt["M_gv_pipma_pole_single"] - p6["gv_pipma_pole"]).subs(sum_rule_eta)), 0)
        self.assertEqual(sp.expand((mt["M_gv_pipma_match_single"] - p6["gv_pipma_match"]).subs(sum_rule_eta)), 0)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Derive and verify tree-level amplitudes for six ALP processes."
    )
    parser.add_argument("--test", action="store_true", help="Run the symbolic unit-test suite.")
    args, remaining = parser.parse_known_args()
    if args.test:
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(SixProcessAmplitudeTests)
        runner = unittest.TextTestRunner(verbosity=2 if "-v" in remaining else 1)
        result = runner.run(suite)
        raise SystemExit(0 if result.wasSuccessful() else 1)
    print_derivation()


if __name__ == "__main__":
    main()
