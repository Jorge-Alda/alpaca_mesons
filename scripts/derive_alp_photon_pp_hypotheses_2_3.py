"""Derive odd vector-exchange a -> gamma P_i P_j under Hypotheses 2 and 3.

Invocation:
    .venv/bin/python scripts/derive_alp_photon_pp_hypotheses_2_3.py
    .venv/bin/python scripts/derive_alp_photon_pp_hypotheses_2_3.py --test -v

Inputs and provenance:
    - memory/alp/photon-two-pseudoscalar/alp-photon-pp-amplitude.md
    - memory/alp/photon-two-pseudoscalar/wzw-alp-photon-pp-amplitude.md
    - memory/alp/lepton-pair/alp-kampf-tff-mapping.md
    - memory/alp/lepton-pair/alp-doubly-virtual-tff-physics-summary.md
    - memory/extracts/Kampf:2011ty/conventions-and-odd-basis.md
    - memory/extracts/Kampf:2011ty/short-distance-constraints-and-couplings.md
    - memory/extracts/Alda:2026nrd/appendix-a-expansion.md
    - memory/extracts/Roig:2013baa/anomalous-rcht-bases-and-double-trace.md
    - memory/extracts/Roig:2013baa/tff-correlator-compatibility.md

Conventions and units:
    - Natural units (hbar = c = 1), masses and decay constants in GeV.
    - Metric g_{mu nu} = diag(+1, -1, -1, -1), canonical Levi-Civita
      epsilon^{0123} = +1 (hence epsilon_{0123} = -1; Bauer:2020jbp).
    - Process: a(p_a) -> gamma(k, eps_gamma) P_i(p_1) P_j(p_2),
      p_a = k + p_1 + p_2, k^2 = 0,
      s = (p_1 + p_2)^2, t = (k + p_2)^2, u = (k + p_1)^2.
    - Lorentz decomposition:
      M = epsilon_{mu nu rho sigma} eps_gamma^mu p_1^nu p_2^rho k^sigma A_{gamma P_i P_j}.
    - Alda:2026nrd pseudoscalar normalization:
      Phi = sum_k lambda_k P_k, tr(lambda_k lambda_l) = 2 delta_{kl},
      u = exp(i Phi / (2 f_pi)), f_pi = 0.093 GeV.
      No-mixing ALP sources: widehat{c}_q^A = -M_a^{-1}(C),
      widehat{c}_q^P = -c_q^{AP} + widehat{c}_q^A, chi_0 = 2 B_0 m_q,
      Q = diag(2/3, -1/3, -1/3), [Q, widehat{c}_q^A] = [Q, widehat{c}_q^P] = 0.
    - Orthonormal Hermitian vector nonet {T_R}_{R=1}^9 with tr(T_R T_{R'}) = delta_{RR'}.
    - Real-photon vector conversion matrix:
      W_gamma(0) = sum_{V in {rho, omega, phi}} (R_V / M_V^2) T_V,
      with universal residues R_V = F_V tr(T_V Q).
    - Hypothesis 2: Kampf:2011ty single-vector + excited-pseudoscalar P(1300)
      with U(3) chiral-EOM substitution chi_- -> -2 i nabla^mu u_mu inside
      O_{14}^V, O_2^{VV} (c_3 = d_2 = 0), while retaining genuine quark-mass
      spurion i chi_- in i d_m <P chi_-> + i (d_{m0}/3) <P><chi_-> and in
      O_{13}^V, O_1^{VV}, plus charged O_{15}^V (c_4 = M_V kappa_{15}^V).
    - Hypothesis 3: Pure vector-only double-VMD limit M_P -> oo, delta_BL = 0,
      OZI = 0 (retaining c_4 for charged channels, anchored to
      Ruiz-Femenia:2003jdx and Roig:2013baa).
"""

from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import combinations, permutations
import unittest

import sympy as sp
from sympy.combinatorics import Permutation

import derive_alp_kampf_tff_mapping as kampf_tff
import derive_alp_photon_two_pseudoscalar as legacy_photon_pp
import derive_wzw_alp_photon_two_pseudoscalar as wzw_photon_pp


# ---------------------------------------------------------------------------
# Symbols and fundamental constants
# ---------------------------------------------------------------------------

METRIC_DIAG = (1, -1, -1, -1)
METRIC_MAT = sp.diag(1, -1, -1, -1)
EPS_PERMS = [(idx, -sp.LeviCivita(*idx)) for idx in permutations(range(4))]

e_charge = sp.Symbol("e", positive=True)
f_pi = sp.Symbol(r"f_\pi", positive=True)
f_a = sp.Symbol("f_a", positive=True)
F_V = sp.Symbol("F_V", positive=True)
G_V = sp.Symbol("G_V", positive=True)
M_V = sp.Symbol("M_V", positive=True)
M_R = sp.Symbol("M_R", positive=True)
M_P = sp.Symbol("M_P", positive=True)
N_C = sp.Symbol("N_C", positive=True)

d_m, d_m0 = sp.symbols("d_m d_{m0}", real=True)
delta_BL = sp.Symbol(r"\delta_{\mathrm{BL}}", real=True)
delta_A = sp.Symbol(r"\delta_A", real=True)
c_4 = sp.Symbol("c_4", real=True)
kappa_13_V = sp.Symbol(r"\kappa_{13}^{V}", real=True)
kappa_1_VV = sp.Symbol(r"\kappa_{1}^{VV}", real=True)
kappa_15_V = sp.Symbol(r"\kappa_{15}^{V}", real=True)
kappa_3_PV = sp.Symbol(r"\kappa_{3}^{PV}", real=True)
kappa_VVP = sp.Symbol(r"\kappa^{VVP}", real=True)
theta_V = sp.Symbol(r"\theta_V", real=True)
theta_eta = sp.Symbol(r"\theta_\eta", real=True)

m_a, m_1, m_2, m_X = sp.symbols("m_a m_1 m_2 m_X", positive=True)
s_inv, t_inv, u_inv, r_sq = sp.symbols("s t u r^2", real=True)

# Physical split vector-meson masses
M_rho, M_omega, M_phi = sp.symbols(r"M_\rho M_\omega M_\phi", positive=True)
M_rho_ch = sp.Symbol(r"M_{\rho^\pm}", positive=True)
M_Kstar_ch = sp.Symbol(r"M_{K^{*\pm}}", positive=True)
M_Kstar_0 = sp.Symbol(r"M_{K^{*0}}", positive=True)

# Quark masses chi_0 = 2 B_0 m_q and no-mixing ALP couplings (Alda:2026nrd)
chi_u, chi_d, chi_s = sp.symbols(r"\chi_u \chi_d \chi_s", real=True)
cA_u = sp.Symbol(r"(\widehat{c}_q^A)_{uu}", real=True)
cA_d = sp.Symbol(r"(\widehat{c}_q^A)_{dd}", real=True)
cA_s = sp.Symbol(r"(\widehat{c}_q^A)_{ss}", real=True)
cA_ds = sp.Symbol(r"(\widehat{c}_q^A)_{ds}", real=True)
cA_sd = sp.Symbol(r"(\widehat{c}_q^A)_{sd}", real=True)

cP_u = sp.Symbol(r"(\widehat{c}_q^P)_{uu}", real=True)
cP_d = sp.Symbol(r"(\widehat{c}_q^P)_{dd}", real=True)
cP_s = sp.Symbol(r"(\widehat{c}_q^P)_{ss}", real=True)
cP_ds = sp.Symbol(r"(\widehat{c}_q^P)_{ds}", real=True)
cP_sd = sp.Symbol(r"(\widehat{c}_q^P)_{sd}", real=True)

CHARGE_MATRIX = sp.diag(sp.Rational(2, 3), -sp.Rational(1, 3), -sp.Rational(1, 3))
CHI_0_MATRIX = sp.diag(chi_u, chi_d, chi_s)


def show(label: str, expression: sp.Expr) -> None:
    """Print a labelled analytical expression via SymPy's LaTeX renderer."""
    print(f"{label}:\n{sp.latex(expression)}\n")


def anticommutator(mat_a: sp.Matrix, mat_b: sp.Matrix) -> sp.Matrix:
    return mat_a * mat_b + mat_b * mat_a


def commutator(mat_a: sp.Matrix, mat_b: sp.Matrix) -> sp.Matrix:
    return mat_a * mat_b - mat_b * mat_a


def antisymmetric_wzw_trace(
    charge_mat: sp.Matrix, mat_1: sp.Matrix, mat_2: sp.Matrix, mat_3: sp.Matrix
) -> sp.Expr:
    """Exact six-term WZW alternating trace F(Q; A, B, C) without commuting matrices.

    SymPy has no built-in matrix-valued exterior-product trace; this finite
    six-permutation sum uses SymPy's matrix multiplication and permutation
    signatures directly.
    """
    mats = (mat_1, mat_2, mat_3)
    return sp.expand(
        sum(
            Permutation(order).signature()
            * sp.trace(charge_mat * mats[order[0]] * mats[order[1]] * mats[order[2]])
            for order in permutations(range(3))
        )
    )


# ---------------------------------------------------------------------------
# Section 1: Orthonormal vector nonet and Alda:2026nrd pseudoscalar generators
# ---------------------------------------------------------------------------

def elementary_unit(row: int, col: int) -> sp.Matrix:
    mat = sp.zeros(3, 3)
    mat[row, col] = 1
    return mat


def vector_nonet_basis(angle: sp.Expr = theta_V) -> list[tuple[str, sp.Matrix, sp.Expr]]:
    """Complete orthonormal Hermitian 9-member vector nonet with tr(T_R T_{R'}) = delta_{RR'}."""
    T_rho = sp.diag(1, -1, 0) / sp.sqrt(2)
    T_omega_I = sp.diag(1, 1, 0) / sp.sqrt(2)
    T_phi_I = sp.diag(0, 0, 1)
    T_omega = sp.cos(angle) * T_omega_I - sp.sin(angle) * T_phi_I
    T_phi = sp.sin(angle) * T_omega_I + sp.cos(angle) * T_phi_I

    T_rho_1 = (elementary_unit(0, 1) + elementary_unit(1, 0)) / sp.sqrt(2)
    T_rho_2 = (-sp.I * elementary_unit(0, 1) + sp.I * elementary_unit(1, 0)) / sp.sqrt(2)
    T_Kstar_ch_1 = (elementary_unit(0, 2) + elementary_unit(2, 0)) / sp.sqrt(2)
    T_Kstar_ch_2 = (-sp.I * elementary_unit(0, 2) + sp.I * elementary_unit(2, 0)) / sp.sqrt(2)
    T_Kstar_0_1 = (elementary_unit(1, 2) + elementary_unit(2, 1)) / sp.sqrt(2)
    T_Kstar_0_2 = (-sp.I * elementary_unit(1, 2) + sp.I * elementary_unit(2, 1)) / sp.sqrt(2)

    return [
        ("rho0", T_rho, M_rho),
        ("omega", T_omega, M_omega),
        ("phi", T_phi, M_phi),
        ("rho_ch_1", T_rho_1, M_rho_ch),
        ("rho_ch_2", T_rho_2, M_rho_ch),
        ("Kstar_ch_1", T_Kstar_ch_1, M_Kstar_ch),
        ("Kstar_ch_2", T_Kstar_ch_2, M_Kstar_ch),
        ("Kstar_0_1", T_Kstar_0_1, M_Kstar_0),
        ("Kstar_0_2", T_Kstar_0_2, M_Kstar_0),
    ]


def outgoing_pseudoscalar_generators() -> dict[str, sp.Matrix]:
    """Outgoing Alda:2026nrd pseudoscalar generators lambda_k^dagger with tr(lambda_k^dag lambda_k) = 2."""
    eta8 = sp.diag(1, 1, -2) / sp.sqrt(3)
    eta0 = sp.sqrt(sp.Rational(2, 3)) * sp.eye(3)
    return {
        "pi+": sp.sqrt(2) * elementary_unit(1, 0),
        "pi-": sp.sqrt(2) * elementary_unit(0, 1),
        "K+": sp.sqrt(2) * elementary_unit(2, 0),
        "K-": sp.sqrt(2) * elementary_unit(0, 2),
        "K0": sp.sqrt(2) * elementary_unit(2, 1),
        "K0bar": sp.sqrt(2) * elementary_unit(1, 2),
        "pi0": sp.diag(1, -1, 0),
        "eta8": eta8,
        "eta0": eta0,
        "eta": sp.cos(theta_eta) * eta8 - sp.sin(theta_eta) * eta0,
        "etap": sp.sin(theta_eta) * eta8 + sp.cos(theta_eta) * eta0,
    }


def real_photon_conversion_matrix(
    angle: sp.Expr = theta_V, degenerate: bool = False
) -> sp.Matrix:
    """Compute W_gamma(0) = sum_{V in {rho, omega, phi}} (R_V / M_V^2) T_V with universal R_V = F_V tr(T_V Q)."""
    if degenerate:
        return (F_V / M_V**2) * CHARGE_MATRIX
    neutral_vectors = vector_nonet_basis(angle)[:3]
    W_mat = sp.zeros(3, 3)
    for _, T_vec, mass_vec in neutral_vectors:
        residue = sp.trace(T_vec * CHARGE_MATRIX) * F_V
        W_mat += (residue / mass_vec**2) * T_vec
    return W_mat.applyfunc(sp.expand)


# ---------------------------------------------------------------------------
# Section 2: First-principles Lagrangian derivation of three-channel signs
# ---------------------------------------------------------------------------

def solve_tensor_propagator_upper(q_vec: sp.Matrix, J_lower: sp.Matrix, mass_sym: sp.Expr) -> sp.Matrix:
    """Invert the 6x6 antisymmetric-tensor Hessian of L_kin(V) + J_{mu nu} V^{mu nu}."""
    pairs = list(combinations(range(4), 2))
    v_syms = sp.Matrix(sp.symbols("v_0:6"))
    V_up = sp.zeros(4, 4)
    for sym, (mu, nu) in zip(v_syms, pairs):
        V_up[mu, nu] = sym
        V_up[nu, mu] = -sym
    q_low = METRIC_MAT * q_vec
    div_up = V_up.T * q_low
    quadratic = -(div_up.T * METRIC_MAT * div_up)[0] / 2
    quadratic += (
        mass_sym**2
        * sum(METRIC_DIAG[mu] * METRIC_DIAG[nu] * V_up[mu, nu] ** 2 for mu, nu in pairs)
        / 2
    )
    linear = 2 * sum(J_lower[mu, nu] * V_up[mu, nu] for mu, nu in pairs)
    hessian = sp.hessian(quadratic, v_syms)
    gradient = sp.Matrix([sp.diff(linear, sym) for sym in v_syms])
    solution = (-hessian.inv() * gradient).applyfunc(sp.factor)
    V_sol = sp.zeros(4, 4)
    for val, (mu, nu) in zip(solution, pairs):
        V_sol[mu, nu] = val
        V_sol[nu, mu] = -val
    return V_sol


@lru_cache(maxsize=1)
def derive_first_principles_three_channel_signs() -> dict[str, object]:
    """Derive the exact relative and absolute signs of the s, t, u vector-exchange channels.

    Directly solves the 6x6 tensor propagator from L_kin(V) + L_{G_V} and
    contracts L_odd(V_cl) over all 24 Levi-Civita permutations for generic
    four-momenta p_a = k + p_1 + p_2 (k^2 = 0, eps_gamma . k = 0), and
    independently verifies the pion electromagnetic form factor F_V^pi(s).
    """
    k_vec = sp.Matrix([2, 0, 0, 2])
    eps_vec = sp.Matrix([0, 1, 0, 0])
    p1_vec = sp.Matrix([3, 1, 2, -1])
    p2_vec = sp.Matrix([4, -1, 1, 3])
    pa_vec = k_vec + p1_vec + p2_vec

    def dot4(v_a: sp.Matrix, v_b: sp.Matrix) -> sp.Expr:
        return (v_a.T * METRIC_MAT * v_b)[0]

    ref_tensor = sum(
        sgn * eps_vec[a] * p1_vec[b] * p2_vec[c] * k_vec[d]
        for (a, b, c, d), sgn in EPS_PERMS
    )
    s_num = dot4(p1_vec + p2_vec, p1_vec + p2_vec)
    t_num = dot4(k_vec + p2_vec, k_vec + p2_vec)
    u_num = dot4(k_vec + p1_vec, k_vec + p1_vec)
    ma2_num = dot4(pa_vec, pa_vec)
    m12_num = dot4(p1_vec, p1_vec)
    m22_num = dot4(p2_vec, p2_vec)

    # 1. Exact 6x6 tensor propagator solutions for V_gamma, V_s, V_t, V_u
    F_gam_up = sp.I * (k_vec * eps_vec.T - eps_vec * k_vec.T)
    F_gam_low = METRIC_MAT * F_gam_up * METRIC_MAT
    V_gam_unit = solve_tensor_propagator_upper(k_vec, F_gam_low, M_R)
    V_gam_ratio = sp.simplify(V_gam_unit[0, 1] / F_gam_up[0, 1])

    p1_low, p2_low, pa_low = METRIC_MAT * p1_vec, METRIC_MAT * p2_vec, METRIC_MAT * pa_vec
    V_s_unit = solve_tensor_propagator_upper(p1_vec + p2_vec, p1_low * p2_low.T - p2_low * p1_low.T, M_R)
    V_t_unit = solve_tensor_propagator_upper(k_vec + p2_vec, p1_low * pa_low.T - pa_low * p1_low.T, M_R)
    V_u_unit = solve_tensor_propagator_upper(k_vec + p1_vec, p2_low * pa_low.T - pa_low * p2_low.T, M_R)

    V_s_base = p1_vec * p2_vec.T - p2_vec * p1_vec.T
    V_t_base = p1_vec * pa_vec.T - pa_vec * p1_vec.T
    V_u_base = p2_vec * pa_vec.T - pa_vec * p2_vec.T

    prop_checks = {
        "V_gam_ok": sp.simplify(V_gam_unit + (2 / M_R**2) * F_gam_up) == sp.zeros(4, 4),
        "V_s_ok": sp.simplify(V_s_unit - (2 / (s_num - M_R**2)) * V_s_base) == sp.zeros(4, 4),
        "V_t_ok": sp.simplify(V_t_unit - (2 / (t_num - M_R**2)) * V_t_base) == sp.zeros(4, 4),
        "V_u_ok": sp.simplify(V_u_unit - (2 / (u_num - M_R**2)) * V_u_base) == sp.zeros(4, 4),
    }

    # 2. Pion electromagnetic form factor sign verification (fixing F_V, G_V, V_s_cl)
    L_eff_rho_em = (
        (F_V / (2 * sp.sqrt(2))) * (2 * sp.I * e_charge) * (1 / sp.sqrt(2))
        * (2 / (s_inv - M_rho**2)) * (sp.I * G_V / (2 * sp.sqrt(2)))
        * (-1 / f_pi**2) * (-2 * sp.sqrt(2)) * (-s_inv)
    )
    pion_em_ff = sp.simplify(1 + L_eff_rho_em / (-e_charge))

    # 3. Direct 24-permutation contraction of all odd operators on V_s, V_t, V_u
    def contract_channel(V_up: sp.Matrix, q_V_phase: sp.Matrix, p_X_phase: sp.Matrix) -> dict[str, sp.Expr]:
        u_up = sp.I * p_X_phase
        h_up = sp.I * (p_X_phase * u_up.T + u_up * p_X_phase.T)
        out = {name: sp.Integer(0) for name in ("O12_V", "O14_V", "O15_V", "O16_V", "O17_V", "O2_VV", "O3_VV")}
        for (mu, nu, al, be), sgn in EPS_PERMS:
            base = sgn * V_up[mu, nu] * F_gam_up[al, be]
            out["O14_V"] += base
            out["O15_V"] += base
            out["O2_VV"] += 2 * base
            for rho in range(4):
                out["O12_V"] += sgn * V_up[mu, nu] * F_gam_up[al, rho] * h_up[be, rho] * METRIC_DIAG[rho]
            for sig in range(4):
                out["O16_V"] += (
                    sgn * V_up[mu, nu] * (sp.I * k_vec[al] * F_gam_up[be, sig]) * (METRIC_DIAG[sig] * u_up[sig])
                )
                out["O17_V"] += (
                    sgn * V_up[mu, nu] * (sp.I * METRIC_DIAG[sig] * k_vec[sig] * F_gam_up[al, sig]) * u_up[be]
                )
                out["O3_VV"] += (
                    sgn
                    * (sp.I * METRIC_DIAG[sig] * q_V_phase[sig] * V_up[mu, nu])
                    * F_gam_up[al, sig]
                    * u_up[be]
                )
                out["O3_VV"] += (
                    sgn
                    * (sp.I * METRIC_DIAG[sig] * k_vec[sig] * F_gam_up[mu, nu])
                    * V_up[al, sig]
                    * u_up[be]
                )
        return {name: sp.simplify(val / ref_tensor) for name, val in out.items()}

    v12, vv12, vv21 = kampf_tff.standard_lorentz_contractions()
    chan_ops = {
        "s": (contract_channel(V_s_base, p1_vec + p2_vec, -pa_vec), ma2_num, s_num),
        "t": (contract_channel(V_t_base, -(k_vec + p2_vec), p2_vec), m22_num, t_num),
        "u": (contract_channel(V_u_base, -(k_vec + p1_vec), p1_vec), m12_num, u_num),
    }

    # Verify exact ratio (Direct / Kampf_R_convention) across every nonzero operator
    ratios_to_kampf: dict[str, dict[str, sp.Expr]] = {}
    for ch_name, (ops, m2_val, r2_val) in chan_ops.items():
        ratios_to_kampf[ch_name] = {}
        for op_name in ("O12_V", "O14_V", "O16_V", "O2_VV", "O3_VV"):
            k_expr = (vv12[op_name] + vv21[op_name]) if op_name.endswith("VV") else v12[op_name]
            k_val = k_expr.subs({kampf_tff.m_a**2: m2_val, kampf_tff.s1: r2_val, kampf_tff.s2: 0})
            ratios_to_kampf[ch_name][op_name] = sp.simplify(ops[op_name] / k_val)

    # Assemble exact channel prefactors multiplying H_R(X; r^2) * Tr(T_R [...]) / (r^2 - M_R^2):
    # From L_{G_V}:
    #   V_s_coeff = 2 * (i G_V / (2 sqrt(2))) * (-1/f_pi^2) = -i G_V / (sqrt(2) f_pi^2)
    #   V_t_coeff = 2 * (i G_V / (2 sqrt(2))) * (-2/(f_pi f_a)) = -i sqrt(2) G_V / (f_pi f_a)
    #   V_u_coeff = 2 * (i G_V / (2 sqrt(2))) * (-2/(f_pi f_a)) = -i sqrt(2) G_V / (f_pi f_a)
    # And Direct_L_odd = (ratio_to_kampf) * (+e / sqrt(2)) * Kampf_R = (ratio_to_kampf) * (-H_R)
    pref_s = sp.simplify((-sp.I * G_V / (sp.sqrt(2) * f_pi**2)) * ratios_to_kampf["s"]["O14_V"] * (-1))
    pref_t = sp.simplify((-sp.I * sp.sqrt(2) * G_V / (f_pi * f_a)) * ratios_to_kampf["t"]["O14_V"] * (-1))
    pref_u = sp.simplify((-sp.I * sp.sqrt(2) * G_V / (f_pi * f_a)) * ratios_to_kampf["u"]["O14_V"] * (-1))

    return {
        "propagator_checks": prop_checks,
        "V_gam_ratio": V_gam_ratio,
        "pion_em_form_factor": pion_em_ff,
        "ratios_to_kampf": ratios_to_kampf,
        "O15_t_over_ref": chan_ops["t"][0]["O15_V"],
        "O15_u_over_ref": chan_ops["u"][0]["O15_V"],
        "prefactor_s": pref_s,
        "prefactor_t": pref_t,
        "prefactor_u": pref_u,
    }


# ---------------------------------------------------------------------------
# Section 3: Radiative odd vertex H_R(X; r^2) under Hypotheses 2 and 3
# ---------------------------------------------------------------------------

def kampf_eq35_in_local_symbols() -> dict[sp.Symbol, sp.Expr]:
    """Canonical Kampf:2011ty Eq. (35) and Eqs. (54),(74) translated to this script's symbols."""
    sym_map = {
        kampf_tff.F: f_pi,
        kampf_tff.F_V: F_V,
        kampf_tff.M_V: M_V,
        kampf_tff.N_C: N_C,
        kampf_tff.d_m: d_m,
        kampf_tff.delta_BL: delta_BL,
        kampf_tff.delta_A: delta_A,
        kampf_tff.kappa_3_PV: kappa_3_PV,
        kampf_tff.kappa_VVP: kappa_VVP,
    }
    eq35_raw = kampf_tff.kampf_canonical_eq35_constraints()
    bl_raw = kampf_tff.kampf_canonical_bl_and_piprime()
    eq35 = {k: sp.expand(v.subs(sym_map)) for k, v in eq35_raw.items()}
    bl = {k.subs(sym_map): sp.expand(v.subs(sym_map)) for k, v in bl_raw.items()}
    return {"eq35": eq35, "bl": bl}


@lru_cache(maxsize=1)
def derive_radiative_vertex_abstract() -> dict[str, sp.Expr]:
    """Derive H_R(X; r^2) symbolically in terms of abstract non-commuting flavor traces.

    Trace symbols for a general pseudoscalar source X with (U_X, Y_X, m_X):
        D_RQ = (1/2) tr({T_R, Q} U_X)
        D_RW = (1/2) tr({T_R, W_gamma(0)} U_X)
        Y_RQ = (1/2) tr({T_R, Q} Y_X)
        Y_RW = (1/2) tr({T_R, W_gamma(0)} Y_X)
        T_RQ_Y = tr(T_R Q) tr(Y_X)
        T_RW_Y = tr(T_R W_gamma(0)) tr(Y_X)
        C4_R   = tr(T_R [[lambda_k^dag, Q], chi_0])  (nonzero only for X = P_k)
    """
    D_RQ = sp.Symbol("D_{RQ}", real=True)
    D_RW = sp.Symbol("D_{RW}", real=True)
    Y_RQ = sp.Symbol("Y_{RQ}", real=True)
    Y_RW = sp.Symbol("Y_{RW}", real=True)
    T_RQ_Y = sp.Symbol("T_{RQ,Y}", real=True)
    T_RW_Y = sp.Symbol("T_{RW,Y}", real=True)
    C4_R = sp.Symbol("C_{4,R}", real=True)
    is_meson = sp.Symbol(r"\delta_{X=P_k}", real=True)

    # Excited-P(1300) tree response P_X(m_X^2) = [d_m Y_X + (d_{m0}/3) tr(Y_X) 1] / (M_P^2 - m_X^2)
    P_RQ = (d_m * Y_RQ + (d_m0 / 3) * T_RQ_Y) / (M_P**2 - m_X**2)
    P_RW = (d_m * Y_RW + (d_m0 / 3) * T_RW_Y) / (M_P**2 - m_X**2)

    # Build single-vector and two-vector Kampf:2011ty coefficients using U(3) EOM
    # (Y_vec = -2 m_X^2 U_X inside O_{14}^V and O_2^{VV}; genuine Y_X in P_X, O_{13}^V, O_1^{VV}).
    res = kampf_tff.ordered_kampf_vertices(
        tr_Ti_Q_Ua=D_RQ,
        tr_Ti_Q_Ya=-2 * m_X**2 * D_RQ,
        tr_Ti_Q=T_RQ_Y,
        tr_Ya=sp.Integer(1),
        tr_Ti_Q_Pa=P_RQ,
        tr_Ti_Tj_Ua=D_RW,
        tr_Ti_Tj_Ya=-2 * m_X**2 * D_RW,
        tr_Ti_Tj=T_RW_Y,
        tr_Ti_Tj_Pa=P_RW,
        tr_Q2_Pa=sp.Integer(0),
        use_u3_eom=True,
    )

    kin_subs = {
        kampf_tff.m_a: m_X,
        kampf_tff.s1: r_sq,
        kampf_tff.s2: sp.Integer(0),
        kampf_tff.kappa_13_V: kappa_13_V,
        kampf_tff.kappa_1_VV: kappa_1_VV,
        kampf_tff.kappa_3_PV: kappa_3_PV,
        kampf_tff.kappa_VVP: kappa_VVP,
    }
    couplings = kampf_eq35_in_local_symbols()
    eq35_local = {k.subs(kin_subs): v for k, v in couplings["eq35"].items()}
    bl_local = couplings["bl"]

    sv_eq35 = sp.expand(res["single_vector_coeff_W1"].subs(kin_subs).subs(eq35_local))
    tv_eq35 = sp.expand(res["two_vector_coeff_W1W2"].subs(kin_subs).subs(eq35_local))

    # H_R(X; r^2) = -(e / sqrt(2)) * [sv(r^2, 0) + tv(r^2, 0)] - delta_{X=P_k} * 8 e c_4 / (f_pi M_V) * C4_R
    c4_term = -is_meson * (8 * e_charge * c_4 / (f_pi * M_V)) * C4_R

    H_R_h2_before_bl = sp.expand(-e_charge / sp.sqrt(2) * (sv_eq35 + tv_eq35) + c4_term)
    H_R_h2_split = sp.expand(H_R_h2_before_bl.subs(bl_local))

    deg_subs = {
        D_RW: (F_V / M_V**2) * D_RQ,
        Y_RW: (F_V / M_V**2) * Y_RQ,
        T_RW_Y: (F_V / M_V**2) * T_RQ_Y,
    }
    H_R_h2_deg = sp.expand(H_R_h2_split.subs(deg_subs))

    # Extract excited-P contribution separately in H_R_h2_deg to audit the (1 + 2 delta_A - delta_BL) factor
    H_R_h2_deg_P_only = sp.factor(
        sp.expand(H_R_h2_deg.coeff(Y_RQ) * Y_RQ + (H_R_h2_deg.coeff(T_RQ_Y).subs({kappa_13_V: 0, kappa_1_VV: 0})) * T_RQ_Y)
    )

    # Hypothesis 3: M_P -> oo (i.e. 1/(M_P^2 - m_X^2) -> 0), delta_BL = 0, OZI = 0
    h3_subs = {delta_BL: 0, kappa_13_V: 0, kappa_1_VV: 0, d_m0: 0}
    H_R_h2_vec_only_split = sp.expand(
        sp.limit(H_R_h2_split.subs({kappa_13_V: 0, kappa_1_VV: 0, d_m0: 0}), M_P, sp.oo)
    )
    H_R_h3_split = sp.expand(H_R_h2_vec_only_split.subs(delta_BL, 0))
    H_R_h3_deg = sp.expand(H_R_h3_split.subs(deg_subs))

    # Also compute the vector-only LMD limit (kappa_3_PV = 0 <=> delta_BL = -1, M_P -> oo, OZI = 0)
    H_R_lmd_deg = sp.expand(H_R_h2_vec_only_split.subs(deg_subs).subs(delta_BL, -1))

    # Separate r^2 coefficient (contact piece) from r^2-independent piece (pole numerator)
    H_R_h2_split_lin = sp.expand(H_R_h2_split.coeff(r_sq, 1))
    H_R_h2_split_const = sp.expand(H_R_h2_split.subs(r_sq, 0))
    H_R_h2_deg_lin = sp.factor(H_R_h2_deg.coeff(r_sq, 1))
    H_R_h2_deg_const = sp.expand(H_R_h2_deg.subs(r_sq, 0))

    return {
        "symbols": {
            "D_RQ": D_RQ, "D_RW": D_RW, "Y_RQ": Y_RQ, "Y_RW": Y_RW,
            "T_RQ_Y": T_RQ_Y, "T_RW_Y": T_RW_Y, "C4_R": C4_R, "is_meson": is_meson,
        },
        "H_R_h2_before_bl": H_R_h2_before_bl,
        "H_R_h2_split": H_R_h2_split,
        "H_R_h2_vec_only_split": H_R_h2_vec_only_split,
        "H_R_h2_deg": H_R_h2_deg,
        "H_R_h2_deg_P_only": H_R_h2_deg_P_only,
        "H_R_h3_split": H_R_h3_split,
        "H_R_h3_deg": H_R_h3_deg,
        "H_R_lmd_deg": H_R_lmd_deg,
        "H_R_h2_split_lin": H_R_h2_split_lin,
        "H_R_h2_split_const": H_R_h2_split_const,
        "H_R_h2_deg_lin": H_R_h2_deg_lin,
        "H_R_h2_deg_const": H_R_h2_deg_const,
    }


def evaluate_H_R_matrix(
    T_R: sp.Matrix,
    W_mat: sp.Matrix,
    U_mat: sp.Matrix,
    Y_mat: sp.Matrix,
    source_mass: sp.Expr,
    virt_sq: sp.Expr,
    hypothesis: int = 2,
    outgoing_gen: sp.Matrix | None = None,
) -> sp.Expr:
    """Evaluate H_R(X; r^2) for concrete 3x3 flavor matrices under Hypothesis 2 or 3."""
    abstract = derive_radiative_vertex_abstract()
    syms = abstract["symbols"]
    D_RQ_val = sp.trace(anticommutator(T_R, CHARGE_MATRIX) * U_mat) / 2
    D_RW_val = sp.trace(anticommutator(T_R, W_mat) * U_mat) / 2
    Y_RQ_val = sp.trace(anticommutator(T_R, CHARGE_MATRIX) * Y_mat) / 2
    Y_RW_val = sp.trace(anticommutator(T_R, W_mat) * Y_mat) / 2
    T_RQ_Y_val = sp.trace(T_R * CHARGE_MATRIX) * sp.trace(Y_mat)
    T_RW_Y_val = sp.trace(T_R * W_mat) * sp.trace(Y_mat)
    if outgoing_gen is not None:
        C4_val = sp.trace(T_R * commutator(commutator(outgoing_gen, CHARGE_MATRIX), CHI_0_MATRIX))
        meson_flag = sp.Integer(1)
    else:
        C4_val = sp.Integer(0)
        meson_flag = sp.Integer(0)

    if hypothesis == 2:
        expr = abstract["H_R_h2_split"]
    elif hypothesis == 3:
        expr = abstract["H_R_h3_split"]
    elif hypothesis == 20:
        expr = abstract["H_R_h2_vec_only_split"]
    else:
        raise ValueError(f"Unsupported hypothesis selector: {hypothesis}")
    return sp.expand(
        expr.subs(
            {
                syms["D_RQ"]: D_RQ_val,
                syms["D_RW"]: D_RW_val,
                syms["Y_RQ"]: Y_RQ_val,
                syms["Y_RW"]: Y_RW_val,
                syms["T_RQ_Y"]: T_RQ_Y_val,
                syms["T_RW_Y"]: T_RW_Y_val,
                syms["C4_R"]: C4_val,
                syms["is_meson"]: meson_flag,
                m_X: source_mass,
                r_sq: virt_sq,
            }
        )
    )


# ---------------------------------------------------------------------------
# Section 4: Full amplitude, partial-fraction contact/pole split, and WZW comparison
# ---------------------------------------------------------------------------

def build_channel_amplitude(
    gen_1_out: sp.Matrix,
    gen_2_out: sp.Matrix,
    cA_mat: sp.Matrix,
    cP_mat: sp.Matrix,
    mass_1: sp.Expr = m_1,
    mass_2: sp.Expr = m_2,
    hypothesis: int = 2,
    degenerate_vectors: bool = False,
    angle: sp.Expr = theta_V,
) -> dict[str, object]:
    """Assemble full A_{gamma P_i P_j}, its contact piece, and its strict pole terms.

    Uses the first-principles derived prefactor signs (+s, +t, -u) and
    partial-fractions every r^2 / (r^2 - M_R^2) = 1 + M_R^2 / (r^2 - M_R^2).
    """
    W_mat = real_photon_conversion_matrix(angle=angle, degenerate=degenerate_vectors)
    nonet = vector_nonet_basis(angle=angle)

    U_a = 2 * cA_mat / f_a
    Y_a = -2 * anticommutator(cP_mat, CHI_0_MATRIX) / f_a
    U_1 = -gen_1_out / f_pi
    Y_1 = anticommutator(gen_1_out, CHI_0_MATRIX) / f_pi
    U_2 = -gen_2_out / f_pi
    Y_2 = anticommutator(gen_2_out, CHI_0_MATRIX) / f_pi

    comm_12 = commutator(gen_1_out, gen_2_out)
    comm_1A = commutator(gen_1_out, cA_mat)
    comm_2A = commutator(gen_2_out, cA_mat)

    s_nums: dict[sp.Expr, sp.Expr] = {}
    t_nums: dict[sp.Expr, sp.Expr] = {}
    u_nums: dict[sp.Expr, sp.Expr] = {}
    s_poles: dict[sp.Expr, sp.Expr] = {}
    t_poles: dict[sp.Expr, sp.Expr] = {}
    u_poles: dict[sp.Expr, sp.Expr] = {}
    contact_total = sp.Integer(0)

    def normalize_trig(expr: sp.Expr) -> sp.Expr:
        return sp.expand(sp.expand(expr).subs(sp.cos(angle) ** 2, 1 - sp.sin(angle) ** 2))

    for _, T_R, mass_R_split in nonet:
        mass_R = M_V if degenerate_vectors else mass_R_split

        # s-channel: + G_V H_R(a; s) Tr(T_R [l1^dag, l2^dag]) / (sqrt(2) f_pi^2 (s - M_R^2))
        tr_s = normalize_trig(sp.trace(T_R * comm_12))
        if tr_s != 0:
            H_s = evaluate_H_R_matrix(T_R, W_mat, U_a, Y_a, m_a, s_inv, hypothesis=hypothesis, outgoing_gen=None)
            num_s = normalize_trig((G_V / (sp.sqrt(2) * f_pi**2)) * tr_s * H_s)
            s_nums[mass_R] = normalize_trig(s_nums.get(mass_R, sp.Integer(0)) + num_s)

        # t-channel: + sqrt(2) G_V H_R(P_2; t) Tr(T_R [l1^dag, c_q^A]) / (f_pi f_a (t - M_R^2))
        tr_t = normalize_trig(sp.trace(T_R * comm_1A))
        if tr_t != 0:
            H_t = evaluate_H_R_matrix(
                T_R, W_mat, U_2, Y_2, mass_2, t_inv, hypothesis=hypothesis, outgoing_gen=gen_2_out
            )
            num_t = normalize_trig((sp.sqrt(2) * G_V / (f_pi * f_a)) * tr_t * H_t)
            t_nums[mass_R] = normalize_trig(t_nums.get(mass_R, sp.Integer(0)) + num_t)

        # u-channel: - sqrt(2) G_V H_R(P_1; u) Tr(T_R [l2^dag, c_q^A]) / (f_pi f_a (u - M_R^2))
        tr_u = normalize_trig(sp.trace(T_R * comm_2A))
        if tr_u != 0:
            H_u = evaluate_H_R_matrix(
                T_R, W_mat, U_1, Y_1, mass_1, u_inv, hypothesis=hypothesis, outgoing_gen=gen_1_out
            )
            num_u = normalize_trig((-sp.sqrt(2) * G_V / (f_pi * f_a)) * tr_u * H_u)
            u_nums[mass_R] = normalize_trig(u_nums.get(mass_R, sp.Integer(0)) + num_u)

    full_s = sp.Integer(0)
    for mass_R, num_s in s_nums.items():
        if num_s == 0:
            continue
        contact_total += normalize_trig(num_s.coeff(s_inv, 1))
        res_s = normalize_trig(num_s.subs(s_inv, mass_R**2))
        if res_s != 0:
            s_poles[mass_R] = res_s
        full_s += num_s / (s_inv - mass_R**2)

    full_t = sp.Integer(0)
    for mass_R, num_t in t_nums.items():
        if num_t == 0:
            continue
        contact_total += normalize_trig(num_t.coeff(t_inv, 1))
        res_t = normalize_trig(num_t.subs(t_inv, mass_R**2))
        if res_t != 0:
            t_poles[mass_R] = res_t
        full_t += num_t / (t_inv - mass_R**2)

    full_u = sp.Integer(0)
    for mass_R, num_u in u_nums.items():
        if num_u == 0:
            continue
        contact_total += normalize_trig(num_u.coeff(u_inv, 1))
        res_u = normalize_trig(num_u.subs(u_inv, mass_R**2))
        if res_u != 0:
            u_poles[mass_R] = res_u
        full_u += num_u / (u_inv - mass_R**2)

    contact_total = normalize_trig(contact_total)

    poles_expr = (
        sum(res / (s_inv - m_pole**2) for m_pole, res in s_poles.items())
        + sum(res / (t_inv - m_pole**2) for m_pole, res in t_poles.items())
        + sum(res / (u_inv - m_pole**2) for m_pole, res in u_poles.items())
    )
    full_expr = full_s + full_t + full_u

    # WZW contact amplitude (orientation = -1, S = -widehat{c}_q^A)
    wzw_trace = antisymmetric_wzw_trace(CHARGE_MATRIX, cA_mat, gen_1_out, gen_2_out)
    A_wzw = sp.expand(-(N_C * e_charge / (12 * sp.pi**2 * f_a * f_pi**2)) * wzw_trace)

    return {
        "full": full_expr,
        "full_s": full_s,
        "full_t": full_t,
        "full_u": full_u,
        "s_nums": {k: v for k, v in s_nums.items() if v != 0},
        "t_nums": {k: v for k, v in t_nums.items() if v != 0},
        "u_nums": {k: v for k, v in u_nums.items() if v != 0},
        "contact": contact_total,
        "s_poles": s_poles,
        "t_poles": t_poles,
        "u_poles": u_poles,
        "poles_sum": poles_expr,
        "wzw_trace": wzw_trace,
        "A_wzw": A_wzw,
    }


def prove_universal_contact_wzw_identity() -> dict[str, sp.Expr]:
    """Prove tr({Q,A}[B,C]) - tr({Q,C}[B,A]) + tr({Q,B}[C,A]) = 2 F(Q; A, B, C) for general 3x3 matrices."""
    Q_sym, A_sym, B_sym, C_sym = sp.symbols("Q A B C", commutative=False)
    lhs = sp.expand(
        (Q_sym * A_sym + A_sym * Q_sym) * (B_sym * C_sym - C_sym * B_sym)
        - (Q_sym * C_sym + C_sym * Q_sym) * (B_sym * A_sym - A_sym * B_sym)
        + (Q_sym * B_sym + B_sym * Q_sym) * (C_sym * A_sym - A_sym * C_sym)
    )
    rhs = sp.expand(
        2
        * sum(
            Permutation(order).signature()
            * sp.Mul(Q_sym, *[(A_sym, B_sym, C_sym)[i] for i in order])
            for order in permutations(range(3))
        )
    )

    def cyclic_canonical(expr: sp.Expr) -> sp.Expr:
        """Canonicalize cyclic products inside a trace (SymPy Trace does not equate cyclic words)."""
        collected: dict[tuple[sp.Symbol, ...], sp.Expr] = {}
        for term in sp.Add.make_args(sp.expand(expr)):
            comm_factors, nc_factors = term.args_cnc()
            word: list[sp.Symbol] = []
            for factor in nc_factors:
                if isinstance(factor, sp.Pow) and factor.exp.is_Integer:
                    word.extend([factor.base] * int(factor.exp))
                else:
                    word.append(factor)
            rep = min(
                (tuple(word[i:] + word[:i]) for i in range(len(word))),
                key=lambda w: tuple(str(x) for x in w),
            )
            collected[rep] = collected.get(rep, sp.Integer(0)) + sp.Mul(*comm_factors)
        return sp.Add(*(sp.simplify(coeff) * sp.Mul(*word) for word, coeff in collected.items() if sp.simplify(coeff) != 0))

    diff_cyclic = cyclic_canonical(lhs - rhs)

    # Compute exact A_contact / A_wzw ratio at M_rho = M_omega = M_phi = M_V
    abstract = derive_radiative_vertex_abstract()
    alpha_1 = sp.simplify(abstract["H_R_h2_deg_lin"] / abstract["symbols"]["D_RQ"])
    # A_contact = (G_V * alpha_1 / (sqrt(2) f_pi^2 f_a)) * (2 * F(Q; c_q^A, l1^dag, l2^dag))
    contact_coeff_F = sp.simplify(2 * G_V * alpha_1 / (sp.sqrt(2) * f_pi**2 * f_a))
    wzw_coeff_F = -N_C * e_charge / (12 * sp.pi**2 * f_a * f_pi**2)
    ratio_contact_to_wzw = sp.factor(sp.simplify(contact_coeff_F / wzw_coeff_F))
    ratio_h3 = sp.simplify(ratio_contact_to_wzw.subs(delta_BL, 0))

    return {
        "cyclic_trace_difference": diff_cyclic,
        "alpha_1_deg": alpha_1,
        "contact_coeff_of_F": contact_coeff_F,
        "wzw_coeff_of_F": wzw_coeff_F,
        "A_contact_over_A_wzw_h2": ratio_contact_to_wzw,
        "A_contact_over_A_wzw_h3": ratio_h3,
    }


# ---------------------------------------------------------------------------
# Section 5: Automated unit tests
# ---------------------------------------------------------------------------

class PhotonPPHypotheses23Tests(unittest.TestCase):
    """Comprehensive verification suite for Hypotheses 2 and 3."""

    def test_1_singly_virtual_tff_exact_crosscheck(self):
        """Contracting H_R(a; s) into the singly virtual TFF reproduces derive_alp_kampf_tff_mapping.py identically."""
        cA_diag = sp.diag(cA_u, cA_d, cA_s)
        cP_diag = sp.diag(cP_u, cP_d, cP_s)
        U_a = 2 * cA_diag / f_a
        Y_a = -2 * anticommutator(cP_diag, CHI_0_MATRIX) / f_a

        # Map our symbols onto derive_alp_kampf_tff_mapping.py's direct assembly
        to_kampf = {
            f_pi: kampf_tff.F,
            f_a: kampf_tff.f_a,
            F_V: kampf_tff.F_V,
            M_V: kampf_tff.M_V,
            M_P: kampf_tff.M_P,
            N_C: kampf_tff.N_C,
            d_m: kampf_tff.d_m,
            d_m0: kampf_tff.d_m0,
            delta_BL: kampf_tff.delta_BL,
            delta_A: kampf_tff.delta_A,
            kappa_13_V: kampf_tff.kappa_13_V,
            kappa_1_VV: kampf_tff.kappa_1_VV,
            M_rho: kampf_tff.M_rho,
            M_omega: kampf_tff.M_omega,
            M_phi: kampf_tff.M_phi,
            theta_V: kampf_tff.theta_V,
            m_a: kampf_tff.m_a,
            s_inv: kampf_tff.s1,
        }

        c_gamma_hat_sym = kampf_tff.c_gamma_hat
        bl_kampf = kampf_tff.kampf_canonical_bl_and_piprime()

        for degenerate in (True, False):
            # Build Kampf singly virtual TFF F(s, 0) from derive_alp_kampf_tff_mapping.py
            vec_dict = kampf_tff.neutral_vector_basis(kampf_tff.theta_V)
            vec_gens = [vec_dict["rho"], vec_dict["omega"], vec_dict["phi"]]
            vec_masses = (
                [kampf_tff.M_V, kampf_tff.M_V, kampf_tff.M_V]
                if degenerate
                else [kampf_tff.M_rho, kampf_tff.M_omega, kampf_tff.M_phi]
            )
            vec_residues = [sp.cancel(kampf_tff.F_V * sp.trace(T * CHARGE_MATRIX)) for T in vec_gens]
            U_k = U_a.subs(to_kampf)
            Y_k = Y_a.subs(to_kampf)
            P_k = (kampf_tff.d_m * Y_k + (kampf_tff.d_m0 / 3) * sp.trace(Y_k) * sp.eye(3)) / (
                kampf_tff.M_P**2 - kampf_tff.m_a**2
            )
            # Verify exact identity directly by comparing the partial-fraction constant and every pole residue
            # (exact symbolic algebra in milliseconds, avoiding slow generic trigsimp/together).
            pf_kampf = kampf_tff.partial_fraction_decomposition(
                U_mat=U_k,
                Y_mat=Y_k,
                vector_gens=vec_gens,
                vector_masses=vec_masses,
                vector_residues=vec_residues,
                P_mat=P_k,
                c_gamma_hat_expr=c_gamma_hat_sym,
                apply_eq35=True,
                use_u3_eom=True,
            )
            # Substitute bl_kampf and evaluate at s2 = 0:
            # F_kampf(s1, 0) = [C_UV + sum_i A_i W_i(0)] + sum_i [A_i + sum_j B_{ij} W_j(0)] W_i(s1)
            W0_k = [res / mass**2 for res, mass in zip(vec_residues, vec_masses)]
            const_kampf = sp.expand(
                (pf_kampf["C_UV"] + sum(pf_kampf["A_single"][i] * W0_k[i] for i in range(3))).subs(bl_kampf)
            )
            pole_kampf: dict[sp.Expr, sp.Expr] = {}
            for i in range(3):
                m_i = vec_masses[i]
                res_i = sp.expand(
                    (
                        vec_residues[i]
                        * (
                            pf_kampf["A_single"][i]
                            + sum(pf_kampf["B_double"][i][j] * W0_k[j] for j in range(3))
                        )
                    ).subs(bl_kampf)
                )
                pole_kampf[m_i] = sp.expand(pole_kampf.get(m_i, sp.Integer(0)) + res_i)

            # Build the exact same partial-fraction constant and pole residues from our H_R^{(2)}(a; s):
            W_mat = real_photon_conversion_matrix(angle=theta_V, degenerate=degenerate)
            neutral_vecs = vector_nonet_basis(angle=theta_V)[:3]
            couplings_loc = kampf_eq35_in_local_symbols()["bl"]
            P_a_loc = (d_m * Y_a + (d_m0 / 3) * sp.trace(Y_a) * sp.eye(3)) / (M_P**2 - m_a**2)

            const_ours = c_gamma_hat_sym / (4 * sp.pi**2 * kampf_tff.f_a)
            pole_ours: dict[sp.Expr, sp.Expr] = {}
            s_indep_leg2 = sp.Integer(0)
            for _, T_R, mass_split in neutral_vecs:
                mass_R = M_V if degenerate else mass_split
                m_k = mass_R.subs(to_kampf)
                R_R = F_V * sp.trace(T_R * CHARGE_MATRIX)
                H_R_val = evaluate_H_R_matrix(T_R, W_mat, U_a, Y_a, m_a, s_inv, hypothesis=2)
                # -(sqrt(2)/e) * R_R * (H_lin * s + H_0) / (M_R^2 - s)
                # = +(sqrt(2)/e) * R_R * H_lin  - (sqrt(2)/e) * R_R * (H_lin * M_R^2 + H_0) / (M_R^2 - s)
                H_lin = sp.expand(H_R_val.coeff(s_inv, 1))
                H_at_pole = sp.expand(H_R_val.subs(s_inv, mass_R**2))
                const_ours += ((sp.sqrt(2) / e_charge) * R_R * H_lin).subs(to_kampf)
                res_ours_i = (-(sp.sqrt(2) / e_charge) * R_R * H_at_pole).subs(to_kampf)
                pole_ours[m_k] = sp.expand(pole_ours.get(m_k, sp.Integer(0)) + res_ours_i)
                s_indep_leg2 += (R_R / mass_R**2) * (
                    -16 * sp.sqrt(2) * couplings_loc[kappa_3_PV] * sp.trace(T_R * CHARGE_MATRIX * P_a_loc)
                    - 8 * sp.sqrt(2) * kappa_13_V * sp.trace(T_R * CHARGE_MATRIX) * sp.trace(Y_a)
                )

            D_P = sp.Dummy("D_P", positive=True)
            c_th, s_th = sp.symbols("_c_th _s_th")

            def norm_trig_k(expr: sp.Expr) -> sp.Expr:
                # Replace (M_P^2 - m_a^2) -> D_P and reduce trig polynomials modulo cos^2 + sin^2 = 1.
                reduced = sp.expand(
                    expr.subs(kampf_tff.M_P**2, D_P + kampf_tff.m_a**2).subs(
                        {sp.cos(kampf_tff.theta_V): c_th, sp.sin(kampf_tff.theta_V): s_th}
                    )
                )
                if reduced == 0:
                    return sp.Integer(0)
                num, _ = sp.fraction(sp.together(reduced))
                return sp.expand(sp.rem(sp.expand(num), c_th**2 + s_th**2 - 1, c_th))

            self.assertEqual(norm_trig_k(const_ours + s_indep_leg2.subs(to_kampf) - const_kampf), 0)
            self.assertEqual(set(pole_ours.keys()), set(pole_kampf.keys()))
            for m_k in pole_ours:
                self.assertEqual(norm_trig_k(pole_ours[m_k] - pole_kampf[m_k]), 0)

            # In Hypothesis 3 (M_P -> oo, delta_BL = 0, OZI = 0), s_indep_leg2 vanishes identically!
            h3_l_subs = {delta_BL: 0, kappa_13_V: 0, kappa_1_VV: 0, d_m0: 0}
            s_indep_h3 = sp.expand(s_indep_leg2.subs(h3_l_subs).xreplace({1 / (M_P**2 - m_a**2): 0}))
            self.assertEqual(s_indep_h3, 0)

            pf_kampf_h3 = kampf_tff.partial_fraction_decomposition(
                U_mat=U_k,
                Y_mat=Y_k,
                vector_gens=vec_gens,
                vector_masses=vec_masses,
                vector_residues=vec_residues,
                P_mat=sp.zeros(3, 3),
                c_gamma_hat_expr=c_gamma_hat_sym,
                apply_eq35=True,
                use_u3_eom=True,
            )
            h3_k_subs = {kampf_tff.delta_BL: 0, kampf_tff.kappa_13_V: 0, kampf_tff.kappa_1_VV: 0, kampf_tff.d_m0: 0}
            const_kampf_h3 = sp.expand(
                (pf_kampf_h3["C_UV"] + sum(pf_kampf_h3["A_single"][i] * W0_k[i] for i in range(3)))
                .subs(bl_kampf)
                .subs(h3_k_subs)
            )
            pole_kampf_h3: dict[sp.Expr, sp.Expr] = {}
            for i in range(3):
                m_i = vec_masses[i]
                res_i = sp.expand(
                    (
                        vec_residues[i]
                        * (
                            pf_kampf_h3["A_single"][i]
                            + sum(pf_kampf_h3["B_double"][i][j] * W0_k[j] for j in range(3))
                        )
                    )
                    .subs(bl_kampf)
                    .subs(h3_k_subs)
                )
                pole_kampf_h3[m_i] = sp.expand(pole_kampf_h3.get(m_i, sp.Integer(0)) + res_i)

            const_ours_h3 = c_gamma_hat_sym / (4 * sp.pi**2 * kampf_tff.f_a)
            pole_ours_h3: dict[sp.Expr, sp.Expr] = {}
            for _, T_R, mass_split in neutral_vecs:
                mass_R = M_V if degenerate else mass_split
                m_k = mass_R.subs(to_kampf)
                R_R = F_V * sp.trace(T_R * CHARGE_MATRIX)
                H_R_h3 = evaluate_H_R_matrix(T_R, W_mat, U_a, Y_a, m_a, s_inv, hypothesis=3)
                const_ours_h3 += ((sp.sqrt(2) / e_charge) * R_R * sp.expand(H_R_h3.coeff(s_inv, 1))).subs(to_kampf)
                res_ours_i = (-(sp.sqrt(2) / e_charge) * R_R * sp.expand(H_R_h3.subs(s_inv, mass_R**2))).subs(to_kampf)
                pole_ours_h3[m_k] = sp.expand(pole_ours_h3.get(m_k, sp.Integer(0)) + res_ours_i)

            def norm_trig_h3(expr: sp.Expr) -> sp.Expr:
                reduced = sp.expand(
                    expr.subs({sp.cos(kampf_tff.theta_V): c_th, sp.sin(kampf_tff.theta_V): s_th})
                )
                if reduced == 0:
                    return sp.Integer(0)
                num, _ = sp.fraction(sp.together(reduced))
                return sp.expand(sp.rem(sp.expand(num), c_th**2 + s_th**2 - 1, c_th))

            self.assertEqual(norm_trig_h3(const_ours_h3 - const_kampf_h3), 0)
            for m_k in pole_ours_h3:
                self.assertEqual(norm_trig_h3(pole_ours_h3[m_k] - pole_kampf_h3[m_k]), 0)

    def test_2_legacy_vector_only_agreement_and_s_channel_sign_audit(self):
        """Verify exact H_R and t,u-channel agreement with derive_alp_photon_two_pseudoscalar.py and flag s-channel sign."""
        legacy = legacy_photon_pp.derive()
        c_leg = legacy["coefficients"][:7]
        d_leg = legacy["coefficients"][7:]

        # U(3)-EOM Hypothesis 2 (M_P -> oo, OZI = 0) mapping to legacy (c_i, d_i):
        # c1 - c2 + c5 = c1 + c2 - c5 = c3 = 0, c5 - c6 = -N_C M_V / (64 sqrt(2) pi^2 F_V)
        # d3 = N_C M_V^2 / (64 pi^2 F_V^2) + f_pi^2 delta_BL / (8 F_V^2),
        # d1 = N_C M_V^2 / (64 pi^2 F_V^2) - f_pi^2 (1 - delta_BL) / (8 F_V^2), d2 = 0.
        leg_subs = {
            c_leg[0]: 0,
            c_leg[1]: 0,
            c_leg[2]: 0,
            c_leg[3]: c_4,
            c_leg[4]: 0,
            c_leg[5]: N_C * M_V / (64 * sp.sqrt(2) * sp.pi**2 * F_V),
            c_leg[6]: 0,
            d_leg[0]: N_C * M_V**2 / (64 * sp.pi**2 * F_V**2) - f_pi**2 * (1 - delta_BL) / (8 * F_V**2),
            d_leg[1]: 0,
            d_leg[2]: N_C * M_V**2 / (64 * sp.pi**2 * F_V**2) + f_pi**2 * delta_BL / (8 * F_V**2),
            d_leg[3]: 0,
            legacy["electric_charge"]: e_charge,
            legacy["decay_constant"]: f_pi,
            legacy["alp_scale"]: f_a,
            legacy["even_coupling"]: G_V,
            legacy["normalization_mass"]: M_V,
            legacy["internal_mass"]: M_R,
            legacy["alp_mass"]: m_a,
            legacy["first_mass"]: m_1,
            legacy["second_mass"]: m_2,
            legacy["pair_squared"]: s_inv,
            legacy["first_squared"]: t_inv,
            legacy["second_squared"]: u_inv,
        }

        # Test on K+ K- for one neutral vector (rho0) and one charged vector (Kstar_ch_1),
        # exercising s, t, u AND charged c_4 AND split vector masses!
        gens = outgoing_pseudoscalar_generators()
        l1_out, l2_out = gens["K+"], gens["K-"]
        cA_diag = sp.diag(cA_u, cA_d, cA_s)
        cP_diag = sp.diag(cP_u, cP_d, cP_s)
        W_mat = real_photon_conversion_matrix(angle=0, degenerate=False)
        U_a = 2 * cA_diag / f_a
        Y_a = -2 * anticommutator(cP_diag, CHI_0_MATRIX) / f_a
        U_1, Y_1 = -l1_out / f_pi, anticommutator(l1_out, CHI_0_MATRIX) / f_pi
        U_2, Y_2 = -l2_out / f_pi, anticommutator(l2_out, CHI_0_MATRIX) / f_pi

        nonet_dict = {name: T_R for name, T_R, _ in vector_nonet_basis(angle=0)}
        for T_R in (nonet_dict["rho0"], nonet_dict["omega"], nonet_dict["phi"], nonet_dict["Kstar_ch_1"]):
            mat_subs = {
                **leg_subs,
                legacy["internal_vector"]: T_R,
                legacy["photon_response"]: W_mat,
                legacy["charge"]: CHARGE_MATRIX,
                legacy["first_generator"]: l1_out.H,
                legacy["second_generator"]: l2_out.H,
                legacy["axial"]: cA_diag,
                legacy["pseudoscalar"]: cP_diag,
                legacy["mass"]: CHI_0_MATRIX,
            }
            # Pre-evaluate every Trace in legacy expressions once for this T_R
            all_leg_exprs = [legacy["radiative_pieces"][i][0] for i in range(3)] + list(legacy["exchanges"])
            trace_vals = {
                tr: sp.expand(tr.subs(mat_subs).doit())
                for expr in all_leg_exprs
                for tr in expr.atoms(sp.Trace)
            }
            fast_subs = {**trace_vals, **leg_subs}

            # 1. Exact agreement on ALL THREE radiative numerators H_R(a; s), H_R(P_2; t), H_R(P_1; u)
            for idx, (U_src, Y_src, m_src, r2_src, out_gen) in enumerate(
                [
                    (U_a, Y_a, m_a, s_inv, None),
                    (U_2, Y_2, m_2, t_inv, l2_out),
                    (U_1, Y_1, m_1, u_inv, l1_out),
                ]
            ):
                H_leg = sp.expand(legacy["radiative_pieces"][idx][0].xreplace(trace_vals).subs(leg_subs))
                H_ours_lim = evaluate_H_R_matrix(
                    T_R, W_mat, U_src, Y_src, m_src, r2_src, hypothesis=20, outgoing_gen=out_gen
                )
                self.assertEqual(sp.expand(H_ours_lim - H_leg), 0)

            # 2. Exact agreement on t- and u-channel amplitudes; exact opposite sign on s-channel!
            ex_leg_s = legacy["exchanges"][0].xreplace(trace_vals).subs(leg_subs)
            ex_leg_t = legacy["exchanges"][1].xreplace(trace_vals).subs(leg_subs)
            ex_leg_u = legacy["exchanges"][2].xreplace(trace_vals).subs(leg_subs)

            H_s_lim = evaluate_H_R_matrix(T_R, W_mat, U_a, Y_a, m_a, s_inv, hypothesis=20)
            H_t_lim = evaluate_H_R_matrix(T_R, W_mat, U_2, Y_2, m_2, t_inv, hypothesis=20, outgoing_gen=l2_out)
            H_u_lim = evaluate_H_R_matrix(T_R, W_mat, U_1, Y_1, m_1, u_inv, hypothesis=20, outgoing_gen=l1_out)
            ex_ours_s = +(G_V / (sp.sqrt(2) * f_pi**2)) * sp.trace(T_R * commutator(l1_out, l2_out)) * H_s_lim / (s_inv - M_R**2)
            ex_ours_t = +(sp.sqrt(2) * G_V / (f_pi * f_a)) * sp.trace(T_R * commutator(l1_out, cA_diag)) * H_t_lim / (t_inv - M_R**2)
            ex_ours_u = -(sp.sqrt(2) * G_V / (f_pi * f_a)) * sp.trace(T_R * commutator(l2_out, cA_diag)) * H_u_lim / (u_inv - M_R**2)

            self.assertEqual(sp.expand((ex_ours_t - ex_leg_t) * (t_inv - M_R**2)), 0)
            self.assertEqual(sp.expand((ex_ours_u - ex_leg_u) * (u_inv - M_R**2)), 0)
            self.assertEqual(sp.expand((ex_ours_s + ex_leg_s) * (s_inv - M_R**2)), 0)

        # 3. Verify first-principles derivation checks (6x6 tensor propagators & pion EM form factor)
        fp = derive_first_principles_three_channel_signs()
        for ok in fp["propagator_checks"].values():
            self.assertTrue(ok)
        self.assertEqual(sp.simplify(fp["pion_em_form_factor"].subs(G_V, f_pi**2 / F_V) - M_rho**2 / (M_rho**2 - s_inv)), 0)
        self.assertEqual(sp.simplify(fp["prefactor_s"] - G_V / (sp.sqrt(2) * f_pi**2)), 0)
        self.assertEqual(sp.simplify(fp["prefactor_t"] - sp.sqrt(2) * G_V / (f_pi * f_a)), 0)
        self.assertEqual(sp.simplify(fp["prefactor_u"] + sp.sqrt(2) * G_V / (f_pi * f_a)), 0)

    def test_3_bose_and_crossing_symmetry(self):
        """Verify A_{gamma P_i P_j}(s, t, u) = -A_{gamma P_j P_i}(s, u, t) across charged, kaon, and FV channels."""
        gens = outgoing_pseudoscalar_generators()
        cA_gen = sp.Matrix([[cA_u, 0, 0], [0, cA_d, cA_ds], [0, cA_sd, cA_s]])
        cP_gen = sp.Matrix([[cP_u, 0, 0], [0, cP_d, cP_ds], [0, cP_sd, cP_s]])

        for p1_name, p2_name in [("pi+", "pi-"), ("K+", "K-"), ("K0", "K0bar"), ("K+", "pi-"), ("K0", "pi0")]:
            amp_12 = build_channel_amplitude(
                gens[p1_name], gens[p2_name], cA_gen, cP_gen, mass_1=m_1, mass_2=m_2, hypothesis=2, angle=0
            )
            amp_21 = build_channel_amplitude(
                gens[p2_name], gens[p1_name], cA_gen, cP_gen, mass_1=m_2, mass_2=m_1, hypothesis=2, angle=0
            )
            # Check exact antisymmetry channel-by-channel (s -> -s, t <-> -u)
            self.assertEqual(set(amp_12["s_nums"].keys()), set(amp_21["s_nums"].keys()))
            for m_p in amp_12["s_nums"]:
                self.assertEqual(sp.expand(amp_12["s_nums"][m_p] + amp_21["s_nums"][m_p]), 0)
            self.assertEqual(set(amp_12["t_nums"].keys()), set(amp_21["u_nums"].keys()))
            for m_p in amp_12["t_nums"]:
                self.assertEqual(
                    sp.expand(amp_12["t_nums"][m_p] + amp_21["u_nums"][m_p].xreplace({u_inv: t_inv})), 0
                )
            self.assertEqual(set(amp_12["u_nums"].keys()), set(amp_21["t_nums"].keys()))
            for m_p in amp_12["u_nums"]:
                self.assertEqual(
                    sp.expand(amp_12["u_nums"][m_p] + amp_21["t_nums"][m_p].xreplace({t_inv: u_inv})), 0
                )

    def test_4_vanishing_neutral_non_kaon_and_ks_ks_kl_kl_channels(self):
        """All neutral non-kaon pairs and K_S K_S, K_L K_L vanish identically for diagonal c_q^A."""
        gens = outgoing_pseudoscalar_generators()
        cA_diag = sp.diag(cA_u, cA_d, cA_s)
        cP_diag = sp.diag(cP_u, cP_d, cP_s)

        neutral_names = ["pi0", "eta", "etap"]
        for i, n1 in enumerate(neutral_names):
            for n2 in neutral_names[i:]:
                amp = build_channel_amplitude(
                    gens[n1], gens[n2], cA_diag, cP_diag, hypothesis=2, degenerate_vectors=False
                )
                self.assertEqual(amp["full"], 0)
                self.assertEqual(amp["A_wzw"], 0)

        # Coherent K_S, K_L projections with arbitrary complex p*, q* (including CP violation eps_K)
        p_star, q_star = sp.symbols("p^* q^*")
        m_K0 = sp.Symbol("m_{K^0}", positive=True)
        res_00b = build_channel_amplitude(
            gens["K0"], gens["K0bar"], cA_diag, cP_diag, mass_1=m_K0, mass_2=m_K0, hypothesis=2, angle=0
        )
        res_0b0 = build_channel_amplitude(
            gens["K0bar"], gens["K0"], cA_diag, cP_diag, mass_1=m_K0, mass_2=m_K0, hypothesis=2, angle=0
        )
        res_00 = build_channel_amplitude(
            gens["K0"], gens["K0"], cA_diag, cP_diag, mass_1=m_K0, mass_2=m_K0, hypothesis=2, angle=0
        )
        res_0b0b = build_channel_amplitude(
            gens["K0bar"], gens["K0bar"], cA_diag, cP_diag, mass_1=m_K0, mass_2=m_K0, hypothesis=2, angle=0
        )
        self.assertEqual(res_00["full"], 0)
        self.assertEqual(res_0b0b["full"], 0)
        # Verify exact K0bar K0 == -K0 K0bar at fixed (s, t, u) (for equal m_{K^0} and M_{K^{*0}})
        for ch_key in ("s_nums", "t_nums", "u_nums"):
            self.assertEqual(set(res_00b[ch_key].keys()), set(res_0b0[ch_key].keys()))
            for m_p in res_00b[ch_key]:
                self.assertEqual(sp.expand(res_00b[ch_key][m_p] + res_0b0[ch_key][m_p]), 0)
        # Hence K_S K_S and K_L K_L vanish identically, while K_L K_S = 2 p^* q^* A(K0, K0bar)
        A_00b_sym = sp.Symbol(r"\mathcal{A}_{0\bar{0}}")
        A_0b0_sym = -A_00b_sym
        self.assertEqual(sp.expand(p_star * q_star * (A_00b_sym + A_0b0_sym)), 0)
        self.assertEqual(sp.expand(-p_star * q_star * (A_00b_sym + A_0b0_sym)), 0)
        self.assertEqual(sp.expand(p_star * q_star * (A_00b_sym - A_0b0_sym) - 2 * p_star * q_star * A_00b_sym), 0)

    def test_5_excited_P_non_cancellation_in_H_R_vs_cancellation_in_F_00(self):
        """Verify excited-P terms in H_R(X; r^2) at M_i = M_V combine into (1 + 2 delta_A - delta_BL), NOT (delta_A - delta_BL)."""
        abstract = derive_radiative_vertex_abstract()
        syms = abstract["symbols"]
        H_P_deg = abstract["H_R_h2_deg_P_only"]

        # Extract the exact (delta_A, delta_BL) dependence in H_R(X; r^2) at M_i = M_V, OZI = 0
        expected_H_P = (
            -sp.sqrt(2) * f_pi**2 * e_charge * (1 + 2 * delta_A - delta_BL)
            / (4 * F_V * (M_P**2 - m_X**2))
            * (syms["Y_RQ"] + (d_m0 / (3 * d_m)) * syms["T_RQ_Y"])
        )
        self.assertEqual(sp.simplify(H_P_deg - expected_H_P), 0)

        # Does NOT vanish at delta_A = delta_BL!
        self.assertNotEqual(sp.simplify(H_P_deg.subs(delta_A, delta_BL)), 0)
        # Vanishes only when 1 + 2 delta_A - delta_BL = 0 (i.e. delta_A = (delta_BL - 1)/2)
        self.assertEqual(sp.simplify(H_P_deg.subs(delta_A, (delta_BL - 1) / 2)), 0)

        # In contrast, adding the second photon's O_3^{PV} insertion in F_{a gamma gamma}(0, 0)
        # flips (1 + 2 delta_A - delta_BL) -> 2 (delta_A - delta_BL), which DOES cancel at delta_A = delta_BL!
        bl_loc = kampf_eq35_in_local_symbols()["bl"]
        from_HR_in_F00 = sp.simplify(-(sp.sqrt(2) / e_charge) * (F_V / M_V**2) * H_P_deg.subs(d_m0, 0))
        second_O3PV_in_F00 = sp.simplify(
            (F_V / M_V**2) * (-16 * sp.sqrt(2) * bl_loc[kappa_3_PV]) * (d_m * syms["Y_RQ"] / (M_P**2 - m_X**2))
        )
        net_F00_P = sp.factor(sp.simplify(from_HR_in_F00 + second_O3PV_in_F00))
        self.assertEqual(
            sp.simplify(net_F00_P - f_pi**2 * (delta_A - delta_BL) * syms["Y_RQ"] / (M_V**2 * (M_P**2 - m_X**2))),
            0,
        )
        self.assertEqual(sp.simplify(net_F00_P.subs(delta_A, delta_BL)), 0)

    def test_6_partial_fraction_and_universal_wzw_contact_identity(self):
        """Verify contact + strict poles = full amplitude and A_contact = -(3 G_V/F_V)(1 + 4 pi^2 f_pi^2 delta_BL/(N_C M_V^2)) A_WZW."""
        ident = prove_universal_contact_wzw_identity()
        self.assertEqual(ident["cyclic_trace_difference"], 0)
        expected_ratio = -3 * G_V / F_V * (1 + 4 * sp.pi**2 * f_pi**2 * delta_BL / (N_C * M_V**2))
        self.assertEqual(sp.simplify(ident["A_contact_over_A_wzw_h2"] - expected_ratio), 0)
        self.assertEqual(sp.simplify(ident["A_contact_over_A_wzw_h3"] + 3 * G_V / F_V), 0)

        gens = outgoing_pseudoscalar_generators()
        cA_gen = sp.Matrix([[cA_u, 0, 0], [0, cA_d, cA_ds], [0, cA_sd, cA_s]])
        cP_gen = sp.Matrix([[cP_u, 0, 0], [0, cP_d, cP_ds], [0, cP_sd, cP_s]])

        for p1_name, p2_name in [("pi+", "pi-"), ("K+", "K-"), ("K0", "K0bar"), ("K+", "pi-"), ("K0", "pi0"), ("K0", "eta8")]:
            for deg in (True, False):
                amp = build_channel_amplitude(
                    gens[p1_name], gens[p2_name], cA_gen, cP_gen, hypothesis=2, degenerate_vectors=deg, angle=0
                )
                # Verify contact + strict poles == full by checking each denominator's polynomial numerator
                # and checking that sum of linear parts equals contact.
                lin_sum = sp.Integer(0)
                for inv, nums, poles in (
                    (s_inv, amp["s_nums"], amp["s_poles"]),
                    (t_inv, amp["t_nums"], amp["t_poles"]),
                    (u_inv, amp["u_nums"], amp["u_poles"]),
                ):
                    for m_p, num in nums.items():
                        lin = sp.expand(num.coeff(inv, 1))
                        res = poles.get(m_p, sp.Integer(0))
                        self.assertEqual(sp.expand(num - (lin * (inv - m_p**2) + res)), 0)
                        lin_sum += lin
                self.assertEqual(sp.expand(lin_sum - amp["contact"]), 0)
                if deg:
                    self.assertEqual(sp.expand(amp["contact"] - expected_ratio * amp["A_wzw"]), 0)

    def test_7_gamma_3pi_crossing_and_eta_rho_enhancement_benchmarks(self):
        """Chiral-limit pi0 -> gamma pi+ pi- is s,t,u-symmetric and eta8 -> gamma pi+ pi- has +3 (G_V/F_V) s/(M_V^2 - s)."""
        gens = outgoing_pseudoscalar_generators()
        chiral_subs = {m_a: 0, m_1: 0, m_2: 0, chi_u: 0, chi_d: 0, chi_s: 0}

        # Map physical pi0 and eta8 onto ALP via 2 widehat{c}_q^A / f_a = -lambda_P / f_pi
        cA_pi0 = -(f_a / (2 * f_pi)) * gens["pi0"]
        amp_pi0 = build_channel_amplitude(
            gens["pi+"], gens["pi-"], cA_pi0, sp.zeros(3, 3), hypothesis=3, degenerate_vectors=True
        )
        A_wzw_pi0 = sp.simplify(amp_pi0["A_wzw"])
        A_res_pi0 = sp.simplify(amp_pi0["full"].subs(chiral_subs))
        expected_pi0 = A_wzw_pi0 * (G_V / F_V) * (
            s_inv / (M_V**2 - s_inv) + t_inv / (M_V**2 - t_inv) + u_inv / (M_V**2 - u_inv)
        )
        self.assertEqual(sp.simplify(A_wzw_pi0 + N_C * e_charge / (12 * sp.pi**2 * f_pi**3)), 0)
        self.assertEqual(sp.simplify(A_res_pi0 - expected_pi0), 0)

        cA_eta8 = -(f_a / (2 * f_pi)) * gens["eta8"]
        amp_eta8 = build_channel_amplitude(
            gens["pi+"], gens["pi-"], cA_eta8, sp.zeros(3, 3), hypothesis=3, degenerate_vectors=True
        )
        A_wzw_eta8 = sp.simplify(amp_eta8["A_wzw"])
        A_res_eta8 = sp.simplify(amp_eta8["full"].subs(chiral_subs))
        expected_eta8 = A_wzw_eta8 * (3 * G_V / F_V) * (s_inv / (M_V**2 - s_inv))
        self.assertEqual(sp.simplify(A_res_eta8 - expected_eta8), 0)


# ---------------------------------------------------------------------------
# Section 6: Deterministic printout of the full symbolic derivation
# ---------------------------------------------------------------------------

def run_derivation() -> None:
    print(
        "Natural units (GeV), metric (+,-,-,-), canonical epsilon^{0123} = +1 "
        "(epsilon_{0123} = -1). M = epsilon_{mu nu rho sigma} eps_gamma^mu p_1^nu p_2^rho k^sigma A_{gamma P_i P_j}, "
        "s = (p_1 + p_2)^2, t = (k + p_2)^2, u = (k + p_1)^2, k^2 = 0, p_a = k + p_1 + p_2.\n"
        "Alda:2026nrd conventions: tr(lambda_i lambda_j) = 2 delta_{ij}, tr(T_R T_{R'}) = delta_{RR'}, "
        "widehat{c}_q^A = -M_a^{-1}(C), widehat{c}_q^P = -c_q^{AP} + widehat{c}_q^A, chi_0 = 2 B_0 m_q.\n"
    )

    # 1. First-principles three-channel signs and pion EM form factor check
    fp = derive_first_principles_three_channel_signs()
    show("Pion electromagnetic form factor F_V^pi(s) from L_even(V)", fp["pion_em_form_factor"])
    show(
        "First-principles three-channel prefactors (s, t, u) multiplying H_R(X; r^2) Tr(T_R [...])/(r^2 - M_R^2)",
        sp.Tuple(fp["prefactor_s"], fp["prefactor_t"], fp["prefactor_u"]),
    )

    # 2. Real-photon conversion matrix W_gamma(0)
    W_ideal = real_photon_conversion_matrix(angle=0, degenerate=False)
    W_deg = real_photon_conversion_matrix(angle=0, degenerate=True)
    show("Real-photon vector conversion matrix W_gamma(0) (ideal mixing theta_V = 0, split masses)", W_ideal)
    show("Real-photon vector conversion matrix W_gamma(0) (degenerate M_rho = M_omega = M_phi = M_V)", W_deg)

    # 3. Abstract radiative odd vertex H_R(X; r^2)
    abstract = derive_radiative_vertex_abstract()
    syms = abstract["symbols"]
    show("Hypothesis 2: H_R(X; r^2) (general split M_rho, M_omega, M_phi)", sp.collect(
        abstract["H_R_h2_split"],
        [syms["D_RQ"], syms["D_RW"], syms["Y_RQ"], syms["Y_RW"], syms["T_RQ_Y"], syms["T_RW_Y"], syms["C4_R"]],
    ))
    show("Hypothesis 2: H_R(X; r^2) (degenerate M_rho = M_omega = M_phi = M_V)", sp.collect(
        abstract["H_R_h2_deg"],
        [syms["D_RQ"], syms["Y_RQ"], syms["T_RQ_Y"], syms["C4_R"]],
    ))
    show(
        "Hypothesis 2 excited-P(1300) term in H_R(X; r^2) at M_i = M_V, OZI = 0 (proportional to 1 + 2 delta_A - delta_BL)",
        abstract["H_R_h2_deg_P_only"],
    )
    show("Hypothesis 3 (M_P -> oo, delta_BL = 0, OZI = 0): H_R(X; r^2) (split M_i)", sp.collect(
        abstract["H_R_h3_split"], [syms["D_RQ"], syms["D_RW"], syms["C4_R"]]
    ))
    show("Hypothesis 3 (M_P -> oo, delta_BL = 0, OZI = 0): H_R(X; r^2) (degenerate M_i = M_V)", sp.collect(
        abstract["H_R_h3_deg"], [syms["D_RQ"], syms["C4_R"]]
    ))
    show("Vector-only LMD limit (M_P -> oo, delta_BL = -1, OZI = 0): H_R(X; r^2) (degenerate M_i = M_V)", sp.collect(
        abstract["H_R_lmd_deg"], [syms["D_RQ"], syms["C4_R"]]
    ))

    # 4. Universal contact identity vs A_WZW
    ident = prove_universal_contact_wzw_identity()
    show("Universal contact-to-WZW ratio A_contact / A_WZW at M_i = M_V (Hypothesis 2)", ident["A_contact_over_A_wzw_h2"])
    show("Universal contact-to-WZW ratio A_contact / A_WZW at M_i = M_V (Hypothesis 3)", ident["A_contact_over_A_wzw_h3"])

    # 5. Explicit channel-by-channel decompositions (Hypothesis 2 & 3, degenerate and split)
    gens = outgoing_pseudoscalar_generators()
    cA_diag = sp.diag(cA_u, cA_d, cA_s)
    cP_diag = sp.diag(cP_u, cP_d, cP_s)
    cA_fv = sp.Matrix([[cA_u, 0, 0], [0, cA_d, cA_ds], [0, cA_sd, cA_s]])
    cP_fv = sp.Matrix([[cP_u, 0, 0], [0, cP_d, cP_ds], [0, cP_sd, cP_s]])

    print("=== Flavour-conserving diagonal-ALP channels (theta_V = 0) ===\n")
    for label, p1_name, p2_name, m1_s, m2_s in [
        ("pi+ pi-", "pi+", "pi-", sp.Symbol(r"m_{\pi^\pm}", positive=True), sp.Symbol(r"m_{\pi^\pm}", positive=True)),
        ("K+ K-", "K+", "K-", sp.Symbol(r"m_{K^\pm}", positive=True), sp.Symbol(r"m_{K^\pm}", positive=True)),
        ("K0 K0bar", "K0", "K0bar", sp.Symbol(r"m_{K^0}", positive=True), sp.Symbol(r"m_{K^0}", positive=True)),
    ]:
        for hyp in (2, 3):
            for deg in (True, False):
                tag = f"{label} [Hyp {hyp}, {'deg M_V' if deg else 'split M_i'}]"
                amp = build_channel_amplitude(
                    gens[p1_name], gens[p2_name], cA_diag, cP_diag,
                    mass_1=m1_s, mass_2=m2_s, hypothesis=hyp, degenerate_vectors=deg, angle=0,
                )
                if hyp == 3 or deg:
                    show(f"{tag} — A_WZW", amp["A_wzw"])
                    show(f"{tag} — local contact A_contact", sp.factor(amp["contact"]))
                    for m_pole, res in amp["s_poles"].items():
                        show(f"{tag} — s-channel pole residue at M = {m_pole}", sp.factor(res))
                    for m_pole, res in amp["t_poles"].items():
                        show(f"{tag} — t-channel pole residue at M = {m_pole}", sp.factor(res))
                    for m_pole, res in amp["u_poles"].items():
                        show(f"{tag} — u-channel pole residue at M = {m_pole}", sp.factor(res))

    print("=== Flavour-violating channels (Hypothesis 3, degenerate M_V, theta_V = 0) ===\n")
    for label, p1_name, p2_name in [("K+ pi-", "K+", "pi-"), ("K0 pi0", "K0", "pi0"), ("K0 eta8", "K0", "eta8"), ("K0 eta0", "K0", "eta0")]:
        amp = build_channel_amplitude(
            gens[p1_name], gens[p2_name], cA_fv, cP_fv,
            mass_1=m_1, mass_2=m_2, hypothesis=3, degenerate_vectors=True, angle=0,
        )
        show(f"{label} [Hyp 3, deg M_V] — A_WZW", amp["A_wzw"])
        show(f"{label} [Hyp 3, deg M_V] — local contact A_contact", sp.factor(amp["contact"]))
        for m_pole, res in amp["s_poles"].items():
            show(f"{label} [Hyp 3, deg M_V] — s-channel pole residue", sp.factor(res))
        for m_pole, res in amp["t_poles"].items():
            show(f"{label} [Hyp 3, deg M_V] — t-channel pole residue", sp.factor(res))
        for m_pole, res in amp["u_poles"].items():
            show(f"{label} [Hyp 3, deg M_V] — u-channel pole residue", sp.factor(res))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test", action="store_true", help="Run the automated unit test suite.")
    args, remaining = parser.parse_known_args()
    if args.test:
        unittest.main(argv=[__file__, *remaining])
    else:
        run_derivation()


if __name__ == "__main__":
    main()
