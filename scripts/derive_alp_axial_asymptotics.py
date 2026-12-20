"""Derive LO U(3) ChPT ALP axial-current matrix elements and high-energy TFF asymptotics.

Run:
    .venv/bin/python scripts/derive_alp_axial_asymptotics.py
    .venv/bin/python scripts/derive_alp_axial_asymptotics.py --test

Conventions and units:
- Natural units (hbar = c = 1); masses and decay constants in GeV; TFF in GeV^-1;
  asymptotic coefficient barF_asym^a in GeV.
- Metric g_{mu nu} = diag(+1, -1, -1, -1), epsilon^{0123} = +1 (epsilon_{0123} = -1),
  gamma_5 = i gamma^0 gamma^1 gamma^2 gamma^3.
- Alda:2026nrd chiral parametrization:
  u = exp(i Phi / (2 f_pi)), Phi = sum_P lambda_P P, tr(lambda_i lambda_j) = 2 delta_{ij},
  with f_pi ~ 92.3 MeV (Messerli:2025rnv / ParticleDataGroup:2024cfk) or 93 MeV (Alda:2026nrd),
  related to the PDG charged-pion convention by F_pi^{PDG} = sqrt(2) f_pi ~ 130.4 MeV,
  and to RChT generators by Phi_R = Phi / sqrt(2), T_P = lambda_P / sqrt(2).
- No-mixing basis of Alda:2026nrd:
  S = M_a^{-1}(C), hat_c_q^A = -S, U_a = -2 S / f_a, Y_a = 2 {c_q^{AP} + S, chi} / f_a.
- Unnormalized TFF convention of Messerli:2025rnv and alp-doubly-virtual-tff.md:
  i M = i e^2 R F_{a gamma* gamma*}(s_1, s_2), R = epsilon_{mu nu rho sigma} eps_1^mu eps_2^nu q_1^rho q_2^sigma,
  with F_{pi^0 gamma gamma} = +1 / (4 pi^2 f_pi) > 0 and
  lim_{Q^2 -> inf} Q^2 F_{a gamma* gamma*}(-Q^2, -Q^2) = +barF_asym^a / 3.
"""

from functools import lru_cache
import math
import sys
import unittest

import numpy as np
from scipy import integrate
import sympy as sp


def show(label, expression):
    """Print an expression using SymPy's standard LaTeX renderer."""
    print(f"{label}:\n{sp.latex(expression)}\n")


def u3_diagonal_generators():
    """Return the normalized diagonal U(3) generators tr(lambda^a lambda^b) = 2 delta^{ab}."""
    lambda_3 = sp.diag(1, -1, 0)
    lambda_8 = sp.diag(1, 1, -2) / sp.sqrt(3)
    lambda_0 = sp.sqrt(sp.Rational(2, 3)) * sp.eye(3)
    return lambda_3, lambda_8, lambda_0


@lru_cache(maxsize=1)
def derive_lo_chpt_axial_matrix_elements():
    """Derive vacuum-to-meson and vacuum-to-ALP axial-current matrix elements from LO U(3) ChPT."""
    f_pi, f_a = sp.symbols("f_pi f_a", positive=True)
    p_sigma = sp.Symbol("p_sigma", real=True)
    d_a = sp.Symbol(r"\partial_{\sigma}a")

    # General 3x3 Hermitian meson derivative matrix dPhi (diagonal neutral + charged pi^+/- slot)
    d_phi_u, d_phi_d, d_phi_s = sp.symbols(
        r"\partial_{\sigma}\Phi_{uu} \partial_{\sigma}\Phi_{dd} \partial_{\sigma}\Phi_{ss}"
    )
    d_pi_plus, d_pi_minus = sp.symbols(r"\partial_{\sigma}\pi^+ \partial_{\sigma}\pi^-")
    # In Alda:2026nrd normalization tr(lambda_{pi^+} lambda_{pi^-}) = 2, Phi_{12} = sqrt(2) pi^+
    d_phi = sp.Matrix(
        [
            [d_phi_u, sp.sqrt(2) * d_pi_plus, 0],
            [sp.sqrt(2) * d_pi_minus, d_phi_d, 0],
            [0, 0, d_phi_s],
        ]
    )

    # External axial probe matrix a_ext_sigma (diagonal entries + charged du entry)
    a_ext_u = sp.Symbol(r"a_{\mathrm{ext},u}")
    a_ext_d = sp.Symbol(r"a_{\mathrm{ext},d}")
    a_ext_s = sp.Symbol(r"a_{\mathrm{ext},s}")
    a_ext_du = sp.Symbol(r"a_{\mathrm{ext},du}")
    a_ext_ud = sp.Symbol(r"a_{\mathrm{ext},ud}")
    a_ext = sp.Matrix(
        [
            [a_ext_u, a_ext_ud, 0],
            [a_ext_du, a_ext_d, 0],
            [0, 0, a_ext_s],
        ]
    )

    # Diagonal no-mixing axial coupling hat_c_q^A = -S and general basis c_q^A
    s_u, s_d, s_s = sp.symbols("S_{uu} S_{dd} S_{ss}", real=True)
    s_mat = sp.diag(s_u, s_d, s_s)
    hat_cA_u = sp.Symbol(r"\widehat{c}_{q,u}^A", real=True)
    hat_cA_d = sp.Symbol(r"\widehat{c}_{q,d}^A", real=True)
    hat_cA_s = sp.Symbol(r"\widehat{c}_{q,s}^A", real=True)
    hat_cA = sp.diag(hat_cA_u, hat_cA_d, hat_cA_s)
    u_a_u = sp.Symbol(r"U_{a,uu}", real=True)
    u_a_d = sp.Symbol(r"U_{a,dd}", real=True)
    u_a_s = sp.Symbol(r"U_{a,ss}", real=True)
    u_a_mat = sp.diag(u_a_u, u_a_d, u_a_s)

    cA_u = sp.Symbol(r"c_{q,u}^A", real=True)
    cA_d = sp.Symbol(r"c_{q,d}^A", real=True)
    cA_s = sp.Symbol(r"c_{q,s}^A", real=True)
    cA_mat = sp.diag(cA_u, cA_d, cA_s)

    # CCWZ construction with u = exp(i eps Phi / (2 f_pi)) expanded to linear order in eps.
    # External chiral sources: r_sigma = a_ext + (d_sigma a / f_a)(c_V + c_A),
    # l_sigma = -a_ext + (d_sigma a / f_a)(c_V - c_A). Set v_ext = 0 and retain linear order.
    eps = sp.Symbol("eps")
    r_sigma = eps * (a_ext + (d_a / f_a) * hat_cA)
    l_sigma = eps * (-a_ext - (d_a / f_a) * hat_cA)
    phi_sym = sp.Matrix(
        [
            [sp.Symbol("Phi_uu"), sp.sqrt(2) * sp.Symbol("pi_p"), 0],
            [sp.sqrt(2) * sp.Symbol("pi_m"), sp.Symbol("Phi_dd"), 0],
            [0, 0, sp.Symbol("Phi_ss")],
        ]
    )
    u_field = sp.eye(3) + sp.I * eps * phi_sym / (2 * f_pi)
    u_dag = sp.eye(3) - sp.I * eps * phi_sym / (2 * f_pi)
    du_field = sp.I * eps * d_phi / (2 * f_pi)
    du_dag = -sp.I * eps * d_phi / (2 * f_pi)

    # u_sigma = i [ u^dag (d_sigma u - i r_sigma u) - u (d_sigma u^dag - i l_sigma u^dag) ]
    u_sigma_raw = sp.I * (
        u_dag * (du_field - sp.I * r_sigma * u_field)
        - u_field * (du_dag - sp.I * l_sigma * u_dag)
    )
    u_sigma_linear = u_sigma_raw.applyfunc(lambda entry: sp.expand(entry).coeff(eps, 1))

    # LO U(3) ChPT kinetic term: L_2^{kin} = (f_pi^2 / 4) tr(u_sigma u^sigma).
    # Note: chi_+ and X_TC carry no external axial vector source a_ext_sigma; Lambda_1 = 0 at LO.
    # For functional differentiation with respect to a_ext, keep upper and lower indices distinct
    # by writing (f_pi^2 / 4) tr(u_sigma * u_sigma) and halving only when differentiating a quadratic
    # form — equivalently, extract the term linear in a_ext from (f_pi^2 / 4) tr(u_sigma^2).
    lagrangian_kin = sp.expand((f_pi**2 / 4) * sp.trace(u_sigma_linear * u_sigma_linear))

    # Extract quark axial currents J_{A,f}^sigma = d L_2 / d(a_ext)_{ff} at a_ext = 0
    zero_probe = {a_ext_u: 0, a_ext_d: 0, a_ext_s: 0, a_ext_du: 0, a_ext_ud: 0}
    j_u = sp.simplify(sp.diff(lagrangian_kin, a_ext_u).subs(zero_probe))
    j_d = sp.simplify(sp.diff(lagrangian_kin, a_ext_d).subs(zero_probe))
    j_s = sp.simplify(sp.diff(lagrangian_kin, a_ext_s).subs(zero_probe))
    # Charged axial current bar(d) gamma^sigma gamma_5 u couples to (a_ext)_{21} = a_ext_du
    j_du = sp.simplify(sp.diff(lagrangian_kin, a_ext_du).subs(zero_probe))

    # Incoming one-particle plane wave: <0| phi(x) |phi(p)> = exp(-i p.x) => <0| d_sigma phi(0) |phi(p)> = -i p_sigma.
    # 1. Neutral pion pi^0 in isospin limit: lambda_{pi^0} = diag(1, -1, 0), <0|d_sigma a|pi^0> = 0.
    pi0_sub = {
        d_phi_u: -sp.I * p_sigma,
        d_phi_d: +sp.I * p_sigma,
        d_phi_s: 0,
        d_a: 0,
    }
    me_u_pi0 = sp.simplify(j_u.subs(pi0_sub))
    me_d_pi0 = sp.simplify(j_d.subs(pi0_sub))
    me_isovector_diff_pi0 = sp.simplify(me_u_pi0 - me_d_pi0)
    me_a3_pi0 = sp.simplify((me_u_pi0 - me_d_pi0) / 2)

    # 2. Charged pion pi^+: <0| d_sigma pi^+(0) |pi^+(p)> = -i p_sigma.
    me_du_piplus = sp.simplify(j_du.subs({d_pi_plus: -sp.I * p_sigma, d_pi_minus: 0, d_a: 0}))

    # 3. Physical ALP |a(p)> in the no-mixing basis (<0| Phi |a(p)> = 0, hat_c_q^A = -S, U_a = -2 S / f_a).
    alp_nomix_sub = {d_phi_u: 0, d_phi_d: 0, d_phi_s: 0, d_a: -sp.I * p_sigma}
    me_alp_hat_cA = sp.Matrix(
        [sp.simplify(j.subs(alp_nomix_sub)) for j in (j_u, j_d, j_s)]
    )
    hat_to_S = {hat_cA_u: -s_u, hat_cA_d: -s_d, hat_cA_s: -s_s}
    me_alp_S = me_alp_hat_cA.subs(hat_to_S).applyfunc(sp.simplify)
    S_to_Ua = {s_u: -f_a * u_a_u / 2, s_d: -f_a * u_a_d / 2, s_s: -f_a * u_a_s / 2}
    me_alp_Ua = me_alp_S.subs(S_to_Ua).applyfunc(sp.simplify)

    # 4. Basis-independence check: in an arbitrary basis with coupling c_q^A and LSZ overlap
    #    sum_i w_i^{(a)} lambda_i = (2 f_pi / f_a) (c_q^A + S), substitute into J_{A,f}^sigma.
    j_arbitrary = [
        sp.simplify(j.subs({hat_cA_u: cA_u, hat_cA_d: cA_d, hat_cA_s: cA_s}))
        for j in (j_u, j_d, j_s)
    ]
    arbitrary_basis_sub = {
        d_phi_u: -sp.I * p_sigma * (2 * f_pi / f_a) * (cA_u + s_u),
        d_phi_d: -sp.I * p_sigma * (2 * f_pi / f_a) * (cA_d + s_d),
        d_phi_s: -sp.I * p_sigma * (2 * f_pi / f_a) * (cA_s + s_s),
        d_a: -sp.I * p_sigma,
    }
    me_alp_arbitrary_basis = sp.Matrix(
        [sp.simplify(j.subs(arbitrary_basis_sub)) for j in j_arbitrary]
    )

    return {
        "f_pi": f_pi,
        "f_a": f_a,
        "p_sigma": p_sigma,
        "s_mat": s_mat,
        "hat_cA": hat_cA,
        "u_a_mat": u_a_mat,
        "cA_mat": cA_mat,
        "u_sigma_linear": u_sigma_linear,
        "j_u": j_u,
        "j_d": j_d,
        "j_s": j_s,
        "j_du": j_du,
        "me_u_pi0": me_u_pi0,
        "me_d_pi0": me_d_pi0,
        "me_isovector_diff_pi0": me_isovector_diff_pi0,
        "me_a3_pi0": me_a3_pi0,
        "me_du_piplus": me_du_piplus,
        "me_alp_hat_cA": me_alp_hat_cA,
        "me_alp_S": me_alp_S,
        "me_alp_Ua": me_alp_Ua,
        "me_alp_arbitrary_basis": me_alp_arbitrary_basis,
    }


@lru_cache(maxsize=1)
def derive_asymptotic_coefficient_and_decomposition():
    """Substitute the ALP axial matrix element into the OPE formula and decompose by U(3) flavor."""
    chpt = derive_lo_chpt_axial_matrix_elements()
    f_pi = chpt["f_pi"]
    f_a = chpt["f_a"]
    p_sigma = chpt["p_sigma"]
    s_mat = chpt["s_mat"]
    hat_cA = chpt["hat_cA"]
    u_a_mat = chpt["u_a_mat"]
    me_alp_S = chpt["me_alp_S"]

    m_a = sp.Symbol("m_a", positive=True)
    Q2 = sp.Symbol("Q^2", positive=True)
    E_0 = sp.Symbol(r"E_0(\mu;\mu_0)", positive=True)

    charges = sp.diag(sp.Rational(2, 3), -sp.Rational(1, 3), -sp.Rational(1, 3))
    charge_sq = charges * charges

    # Boxed scalar OPE formula from memory/alp/lepton-pair/alp-hard-current-ope.md:
    #   F_{a gamma* gamma*} superset (2 i / ((q^2 + i0) m_a^2)) sum_f Q_f^2 p^sigma <0| bar(q)_f gamma_sigma gamma_5 q_f |a(p)>
    # With symmetric spacelike virtualities s_1 = s_2 = -Q^2, q = (q_1 - q_2)/2 has q^2 = -Q^2 - m_a^2 / 4,
    # and p^sigma p_sigma = m_a^2.
    q_squared_sym = -Q2 - m_a**2 / 4
    # Replace p_sigma -> m_a^2 / p_sigma inside p^sigma * me_alp_S (since me_alp_S is proportional to p_sigma)
    p_dot_me = [sp.simplify((me / p_sigma) * m_a**2) for me in me_alp_S]
    f_ope_sym = sp.simplify(
        2 * sp.I / (q_squared_sym * m_a**2)
        * sum(charge_sq[idx, idx] * p_dot_me[idx] for idx in range(3))
    )
    leading_q2_coeff = sp.simplify(sp.limit(Q2 * f_ope_sym, Q2, sp.oo))

    # Matching Messerli:2025rnv Eq. (4.1): lim_{Q^2 -> oo} Q^2 F(-Q^2, -Q^2) = barF_asym^a / 3
    bar_f_asym_bare = sp.simplify(3 * leading_q2_coeff)
    bar_f_asym_trace_S = sp.simplify(12 * f_pi**2 / f_a * sp.trace(charge_sq * s_mat))
    bar_f_asym_trace_hat_cA = sp.simplify(-12 * f_pi**2 / f_a * sp.trace(charge_sq * hat_cA))
    bar_f_asym_trace_Ua = sp.simplify(-6 * f_pi**2 * sp.trace(charge_sq * u_a_mat))

    # U(3) orthogonal basis decomposition: lambda^3 (isovector), lambda^8 (octet), lambda^0 (singlet)
    lambda_3, lambda_8, lambda_0 = u3_diagonal_generators()
    c_q2_3 = sp.simplify(sp.trace(charge_sq * lambda_3) / 2)
    c_q2_8 = sp.simplify(sp.trace(charge_sq * lambda_8) / 2)
    c_q2_0 = sp.simplify(sp.trace(charge_sq * lambda_0) / 2)

    # Axial decay-constant projections <0| bar(q) (lambda^a / 2) gamma_sigma gamma_5 q |a(p)> = i F_a^a p_sigma
    f_a_3 = sp.simplify(f_pi**2 / f_a * sp.trace(lambda_3 * s_mat))
    f_a_8 = sp.simplify(f_pi**2 / f_a * sp.trace(lambda_8 * s_mat))
    f_a_0 = sp.simplify(f_pi**2 / f_a * sp.trace(lambda_0 * s_mat))

    bar_f_asym_isovector = sp.simplify(2 * f_a_3)
    bar_f_asym_octet = sp.simplify(2 / sp.sqrt(3) * f_a_8)
    bar_f_asym_singlet_bare = sp.simplify(4 * sp.sqrt(2) / sp.sqrt(3) * f_a_0)
    bar_f_asym_singlet_rg = sp.simplify(E_0 * bar_f_asym_singlet_bare)

    # Source-linear heavy-quark slot for nonzero c_c, c_b (zero at O(alpha_s^0) when c_c = c_b = 0)
    f_a_c, f_a_b = sp.symbols("F_a^c F_a^b", real=True)
    q_c, q_b = sp.Rational(2, 3), -sp.Rational(1, 3)
    delta_bar_f_heavy = sp.simplify(6 * q_c**2 * f_a_c + 6 * q_b**2 * f_a_b)

    bar_f_asym_full = sp.simplify(
        bar_f_asym_isovector + bar_f_asym_octet + bar_f_asym_singlet_rg + delta_bar_f_heavy
    )

    # Pole-residue verification via S = (1/2) sum_P [tr(C lambda_P) / (m_P^2 - m_a^2)] lambda_P.
    # For a single neutral meson pole P with mixing angle w_P^{(a)} = (f_pi / f_a) tr(C lambda_P) / (m_P^2 - m_a^2),
    # lim_{m_a -> m_P} (m_P^2 - m_a^2) S = (1/2) tr(C lambda_P) lambda_P = (1/2) (f_a / f_pi) [(m_P^2 - m_a^2) w_P^{(a)}] lambda_P.
    c_u, c_d, c_s = sp.symbols("C_{uu} C_{dd} C_{ss}", real=True)
    c_mat = sp.diag(c_u, c_d, c_s)
    m_pi0 = sp.Symbol("m_{\\pi^0}", positive=True)

    # Isospin-limit pi^0 pole residue
    s_pi0_pole = (sp.trace(c_mat * lambda_3) / (2 * (m_pi0**2 - m_a**2))) * lambda_3
    w_pi0_pole = (f_pi / f_a) * sp.trace(c_mat * lambda_3) / (m_pi0**2 - m_a**2)
    bar_f_pi0_pole = bar_f_asym_full.subs(
        {
            s_mat[0, 0]: s_pi0_pole[0, 0],
            s_mat[1, 1]: s_pi0_pole[1, 1],
            s_mat[2, 2]: s_pi0_pole[2, 2],
            f_a_c: 0,
            f_a_b: 0,
        }
    )
    pi0_pole_residue = sp.simplify(sp.limit((m_pi0**2 - m_a**2) * bar_f_pi0_pole, m_a, m_pi0))
    pi0_normalized_residue = sp.simplify(
        pi0_pole_residue / sp.limit((m_pi0**2 - m_a**2) * w_pi0_pole, m_a, m_pi0)
    )

    # General eta / eta' pole residue with symbolic octet-singlet mixing
    # lambda_P = cos(theta_P) lambda_8 + sin(theta_P) lambda_0 (isospin-conserving limit).
    # Denote t_CP = tr(C lambda_P) so SymPy cancels the common source factor directly.
    theta_p = sp.Symbol("theta_P", real=True)
    t_cp = sp.Symbol(r"\operatorname{tr}(C\lambda_P)", real=True)
    lambda_p_mix = sp.cos(theta_p) * lambda_8 + sp.sin(theta_p) * lambda_0
    m_p = sp.Symbol("m_P", positive=True)
    s_p_pole = (t_cp / (2 * (m_p**2 - m_a**2))) * lambda_p_mix
    w_p_pole = (f_pi / f_a) * t_cp / (m_p**2 - m_a**2)
    bar_f_p_pole = bar_f_asym_full.subs(
        {
            s_mat[0, 0]: s_p_pole[0, 0],
            s_mat[1, 1]: s_p_pole[1, 1],
            s_mat[2, 2]: s_p_pole[2, 2],
            f_a_c: 0,
            f_a_b: 0,
        }
    )
    p_normalized_residue = sp.simplify(
        sp.limit((m_p**2 - m_a**2) * bar_f_p_pole, m_a, m_p)
        / sp.limit((m_p**2 - m_a**2) * w_p_pole, m_a, m_p)
    )

    # Check also exact LO mass-matrix diagonalization from Alda:2026nrd neutral-meson-generators.md:
    # B0*m_u = 6568 MeV^2, B0*m_d = 11740 MeV^2, B0*m_s = 235921 MeV^2, m_0^2 = 0.67124 GeV^2
    # In the flavor basis e_1 = diag(sqrt(2),0,0), e_2 = diag(0,sqrt(2),0), e_3 = diag(0,0,sqrt(2))
    # (normalized tr(e_i e_j) = 2 delta_{ij}), the LO U(3) mass-squared matrix is
    # M^2 = diag(2 B0 m_u, 2 B0 m_d, 2 B0 m_s) + (m_0^2 / 3) * ones(3, 3).
    b0_m = np.array([6568e-6, 11740e-6, 235921e-6], dtype=float)  # GeV^2
    m0_sq = 0.67124  # GeV^2
    mass_sq_matrix = np.diag(2.0 * b0_m) + (m0_sq / 3.0) * np.ones((3, 3), dtype=float)
    eigvals, eigvecs = np.linalg.eigh(mass_sq_matrix)
    # Convert orthonormal eigenvectors v_P (v_P^T v_P = 1) to lambda_P = sqrt(2) diag(v_P),
    # fixing standard phase signs matching Alda:2026nrd (pi^0: +u, eta: +u, eta': +s).
    lambdas_alda_lo = {}
    masses_alda_lo = {}
    for idx, name, sign_idx in [(0, "pi0", 0), (1, "eta", 0), (2, "etap", 2)]:
        vec = eigvecs[:, idx].copy()
        if vec[sign_idx] < 0:
            vec = -vec
        lambdas_alda_lo[name] = math.sqrt(2.0) * vec
        masses_alda_lo[name] = math.sqrt(eigvals[idx])

    return {
        "m_a": m_a,
        "Q2": Q2,
        "E_0": E_0,
        "charges": charges,
        "charge_sq": charge_sq,
        "f_ope_sym": f_ope_sym,
        "leading_q2_coeff": leading_q2_coeff,
        "bar_f_asym_bare": bar_f_asym_bare,
        "bar_f_asym_trace_S": bar_f_asym_trace_S,
        "bar_f_asym_trace_hat_cA": bar_f_asym_trace_hat_cA,
        "bar_f_asym_trace_Ua": bar_f_asym_trace_Ua,
        "lambda_3": lambda_3,
        "lambda_8": lambda_8,
        "lambda_0": lambda_0,
        "c_q2_3": c_q2_3,
        "c_q2_8": c_q2_8,
        "c_q2_0": c_q2_0,
        "f_a_3": f_a_3,
        "f_a_8": f_a_8,
        "f_a_0": f_a_0,
        "f_a_c": f_a_c,
        "f_a_b": f_a_b,
        "delta_bar_f_heavy": delta_bar_f_heavy,
        "bar_f_asym_isovector": bar_f_asym_isovector,
        "bar_f_asym_octet": bar_f_asym_octet,
        "bar_f_asym_singlet_bare": bar_f_asym_singlet_bare,
        "bar_f_asym_singlet_rg": bar_f_asym_singlet_rg,
        "bar_f_asym_full": bar_f_asym_full,
        "pi0_pole_residue": pi0_pole_residue,
        "pi0_normalized_residue": pi0_normalized_residue,
        "theta_p": theta_p,
        "p_normalized_residue": p_normalized_residue,
        "lambdas_alda_lo": lambdas_alda_lo,
        "masses_alda_lo": masses_alda_lo,
    }


@lru_cache(maxsize=1)
def derive_singlet_rg_evolution():
    """Derive 2-loop (and 3-loop reference) QCD singlet axial-current RG evolution and thresholds."""
    C_A, C_F, N_f = sp.symbols("C_A C_F N_f", positive=True)
    a_s = sp.Symbol("a_s", positive=True)  # a_s = alpha_s / pi
    a_0, a_1 = sp.symbols("a_s0 a_s1", positive=True)
    a_mu0, a_mc, a_mb, a_mu = sp.symbols("a_s_mu0 a_s_mc a_s_mb a_s_mu", positive=True)

    # Bali:2021qem Sec. 4.1.2 conventions (a_s = alpha_s / pi):
    #   beta(a_s) = mu^2 d a_s / d mu^2 = -beta_0 a_s^2 - beta_1 a_s^3 - ...
    #   gamma_A^s(a_s) = mu^2 d ln Z_A^s / d mu^2 = -gamma_{A0}^s a_s - gamma_{A1}^s a_s^2 - gamma_{A2}^s a_s^3 - ...
    # Note: Bali:2021qem's printed beta_1 has a sign typo (-5/2 C_F); exact QCD beta_1 has +(10/3 C_A + 2 C_F) N_f
    # (102 - 38/3 N_f for C_A=3, C_F=4/3), which Bali:2021qem's RunDec numerics use.
    beta_0 = sp.Rational(1, 4) * (sp.Rational(11, 3) * C_A - sp.Rational(2, 3) * N_f)
    beta_1 = sp.Rational(1, 16) * (
        sp.Rational(34, 3) * C_A**2 - (sp.Rational(10, 3) * C_A + 2 * C_F) * N_f
    )
    gamma_A0 = sp.Integer(0)
    gamma_A1 = sp.Rational(3, 8) * C_F * N_f
    gamma_A2 = sp.Rational(1, 64) * (
        (sp.Rational(142, 3) * C_F * C_A - 18 * C_F**2) * N_f
        - sp.Rational(4, 3) * C_F * N_f**2
    )

    qcd_color = {C_A: 3, C_F: sp.Rational(4, 3)}
    beta_0_qcd = sp.simplify(beta_0.subs(qcd_color))
    beta_1_qcd = sp.simplify(beta_1.subs(qcd_color))
    gamma_A1_qcd = sp.simplify(gamma_A1.subs(qcd_color))
    gamma_A2_qcd = sp.simplify(gamma_A2.subs(qcd_color))

    # Integrate gamma_A^s(a_s) / beta(a_s) expanded in powers of a_s:
    # Leading nontrivial (2-loop gamma_A1 / 1-loop beta_0) gives O(a_s^0) integrand;
    # next order (3-loop gamma_A2 and 2-loop beta_1) gives O(a_s^1) integrand.
    ratio_series = sp.series(
        (-gamma_A1 * a_s**2 - gamma_A2 * a_s**3) / (-beta_0 * a_s**2 - beta_1 * a_s**3),
        a_s,
        0,
        2,
    ).removeO()
    rg_exponent_2loop = sp.simplify(
        sp.integrate(sp.simplify(gamma_A1 / beta_0), (a_s, a_0, a_1))
    )
    rg_exponent_3loop = sp.simplify(sp.integrate(ratio_series, (a_s, a_0, a_1)))

    r1_nf = sp.simplify((gamma_A1 / beta_0).subs(qcd_color))
    r2_nf = sp.simplify(
        (sp.Rational(1, 2) * (gamma_A2 / gamma_A1 - beta_1 / beta_0)).subs(qcd_color)
    )
    r1_values = {nf: sp.simplify(r1_nf.subs(N_f, nf)) for nf in (3, 4, 5)}
    r2_values = {nf: sp.simplify(r2_nf.subs(N_f, nf)) for nf in (3, 4, 5)}

    # 2-loop N_f = 3 -> 4 -> 5 threshold-matched RG evolution factor with continuous matching at m_c, m_b:
    # E_{0,2loop}^{thr}(mu; mu_0) = E^{(5)}(mu, m_b) E^{(4)}(m_b, m_c) E^{(3)}(m_c, mu_0)
    e0_2loop_thr_finite = sp.exp(
        r1_values[3] * (a_mc - a_mu0)
        + r1_values[4] * (a_mb - a_mc)
        + r1_values[5] * (a_mu - a_mb)
    )
    e0_2loop_thr_inf = sp.simplify(e0_2loop_thr_finite.subs(a_mu, 0))

    # 3-loop reference threshold-matched factor
    def _exp_3loop(nf, a_hi, a_lo):
        return r1_values[nf] * ((a_hi - a_lo) + r2_values[nf] * (a_hi**2 - a_lo**2))

    e0_3loop_thr_inf = sp.exp(
        sp.simplify(
            _exp_3loop(3, a_mc, a_mu0)
            + _exp_3loop(4, a_mb, a_mc)
            + _exp_3loop(5, 0, a_mb)
        )
    )

    return {
        "C_A": C_A,
        "C_F": C_F,
        "N_f": N_f,
        "a_s": a_s,
        "a_0": a_0,
        "a_1": a_1,
        "a_mu0": a_mu0,
        "a_mc": a_mc,
        "a_mb": a_mb,
        "a_mu": a_mu,
        "beta_0": beta_0,
        "beta_1": beta_1,
        "gamma_A0": gamma_A0,
        "gamma_A1": gamma_A1,
        "gamma_A2": gamma_A2,
        "beta_0_qcd": beta_0_qcd,
        "beta_1_qcd": beta_1_qcd,
        "gamma_A1_qcd": gamma_A1_qcd,
        "gamma_A2_qcd": gamma_A2_qcd,
        "rg_exponent_2loop": rg_exponent_2loop,
        "rg_exponent_3loop": rg_exponent_3loop,
        "r1_nf": r1_nf,
        "r2_nf": r2_nf,
        "r1_values": r1_values,
        "r2_values": r2_values,
        "e0_2loop_thr_finite": e0_2loop_thr_finite,
        "e0_2loop_thr_inf": e0_2loop_thr_inf,
        "e0_3loop_thr_inf": e0_3loop_thr_inf,
    }


def run_as_2loop(mu_end, mu_start, a_s_start, nf):
    """Integrate the 2-loop QCD beta function mu^2 da_s/dmu^2 = -beta_0 a_s^2 - beta_1 a_s^3."""
    if abs(mu_end - mu_start) < 1e-15:
        return float(a_s_start)
    beta_0 = (33.0 - 2.0 * nf) / 12.0
    beta_1 = (153.0 - 19.0 * nf) / 24.0
    t_end = math.log((mu_end / mu_start) ** 2)
    sol = integrate.solve_ivp(
        lambda _t, y: [-beta_0 * y[0] ** 2 - beta_1 * y[0] ** 3],
        (0.0, t_end),
        [float(a_s_start)],
        rtol=1e-12,
        atol=1e-14,
    )
    if not sol.success:
        raise RuntimeError(f"2-loop alpha_s integration failed: {sol.message}")
    return float(sol.y[0, -1])


def eval_singlet_rg_factor_numeric(
    mu_final,
    mu_0,
    alpha_s_mz=0.1180,
    m_z=91.1876,
    m_b=4.18,
    m_c=1.27,
    order=2,
    max_nf=5,
):
    """Evaluate E_0(mu_final; mu_0) with N_f = 3 -> 4 -> 5 thresholds (mu_final = math.inf allowed).

    Starts from alpha_s^{(5)}(M_Z) and runs down continuously across m_b and m_c to establish
    a_s(m_b), a_s(m_c), and a_s^{(3)}(mu_0). For mu_0 > m_c in N_f=3 (as in Bali:2021qem lattice
    inputs at 2 GeV), the N_f=3 segment runs from mu_0 down to m_c before matching to N_f=4.
    """
    a_mz = alpha_s_mz / math.pi
    a_mb = run_as_2loop(m_b, m_z, a_mz, nf=5)
    a_mc = run_as_2loop(m_c, m_b, a_mb, nf=4)
    a_mu0 = run_as_2loop(mu_0, m_c, a_mc, nf=3)

    r1 = {nf: 6.0 * nf / (33.0 - 2.0 * nf) for nf in (3, 4, 5)}
    r2 = {
        nf: 0.5
        * (
            (177.0 - 2.0 * nf) / 36.0
            - (153.0 - 19.0 * nf) / (2.0 * (33.0 - 2.0 * nf))
        )
        for nf in (3, 4, 5)
    }

    def seg(nf, a_hi, a_lo):
        if order == 2:
            return r1[nf] * (a_hi - a_lo)
        if order == 3:
            return r1[nf] * ((a_hi - a_lo) + r2[nf] * (a_hi**2 - a_lo**2))
        raise ValueError("order must be 2 or 3")

    if math.isinf(mu_final):
        if max_nf == 3:
            exponent = seg(3, 0.0, a_mu0)
        elif max_nf == 4:
            exponent = seg(3, a_mc, a_mu0) + seg(4, 0.0, a_mc)
        elif max_nf == 5:
            exponent = seg(3, a_mc, a_mu0) + seg(4, a_mb, a_mc) + seg(5, 0.0, a_mb)
        else:
            raise ValueError("max_nf must be 3, 4, or 5")
    else:
        if mu_final <= m_c or max_nf == 3:
            a_end = run_as_2loop(mu_final, m_c, a_mc, nf=3)
            exponent = seg(3, a_end, a_mu0)
        elif mu_final <= m_b or max_nf == 4:
            a_end = run_as_2loop(mu_final, m_c, a_mc, nf=4)
            exponent = seg(3, a_mc, a_mu0) + seg(4, a_end, a_mc)
        else:
            a_end = run_as_2loop(mu_final, m_b, a_mb, nf=5)
            exponent = seg(3, a_mc, a_mu0) + seg(4, a_mb, a_mc) + seg(5, a_end, a_mb)

    return math.exp(exponent), {
        "a_mu0": a_mu0,
        "a_mc": a_mc,
        "a_mb": a_mb,
        "alpha_s_mu0": a_mu0 * math.pi,
    }


@lru_cache(maxsize=1)
def derive_massive_asymptotic_tff_properties():
    """Symbolically verify Messerli:2025rnv Eq. (4.7) massive asymptotic TFF properties (a)-(e)."""
    v, s_m, m_a, Q2, x = sp.symbols("v s_m m_a Q^2 x", positive=True)
    s1, s2 = sp.symbols("s_1 s_2", real=True)
    s = sp.Symbol("s", real=True)
    w = sp.Symbol("w", real=True)
    u = sp.Symbol("u", positive=True)
    t = sp.Symbol("t", positive=True)
    bar_f = sp.Symbol(r"\bar{F}_{\mathrm{asym}}^a", real=True)

    # Messerli:2025rnv Eq. (4.7):
    #   F_a^{asym}(s_1, s_2) = -(barF_asym^a / m_a^4) int_{2 s_m}^oo dv [ K(v, s_1, s_2) + K(v, s_2, s_1) ]
    #   f_a^{asym}(v, s) = ((v - 2 s)^2 - m_a^2 v) / sqrt((v - 2 s)^2 - 2 m_a^2 v + m_a^4) + 2 s - v.
    def f_asym_factor(vv, ss, ma):
        radicand = (vv - 2 * ss) ** 2 - 2 * ma**2 * vv + ma**4
        return ((vv - 2 * ss) ** 2 - ma**2 * vv) / sp.sqrt(radicand) + 2 * ss - vv

    def asym_integrand_unit(vv, ss1, ss2, ma):
        term1 = (
            ss2
            / (vv - ss1)
            * (1 / (vv - ss1 - ss2) - 1 / (ss1 - ss2))
            * f_asym_factor(vv, ss1, ma)
        )
        term2 = (
            ss1
            / (vv - ss2)
            * (1 / (vv - ss1 - ss2) - 1 / (ss2 - ss1))
            * f_asym_factor(vv, ss2, ma)
        )
        return -(term1 + term2) / ma**4

    f_factor_expr = f_asym_factor(v, s, m_a)
    integrand_expr = asym_integrand_unit(v, s1, s2, m_a)

    # (a) Massless limit m_a -> 0:
    # Expand f_asym_factor in m_a assuming A = v - 2 s > 0 (holds for all s < s_m, v >= 2 s_m).
    A_pos = sp.Symbol("A", positive=True)
    f_factor_A = f_factor_expr.subs(s, (v - A_pos) / 2)
    f_factor_ma_series = sp.series(f_factor_A, m_a, 0, 5).removeO().subs(A_pos, v - 2 * s)
    f_factor_ma_leading = sp.factor(sp.simplify(f_factor_ma_series))

    integrand_massless_v = sp.factor(
        sp.simplify(
            -(
                s2
                / (v - s1)
                * (1 / (v - s1 - s2) - 1 / (s1 - s2))
                * (f_factor_ma_leading.subs(s, s1) / m_a**4)
                + s1
                / (v - s2)
                * (1 / (v - s1 - s2) - 1 / (s2 - s1))
                * (f_factor_ma_leading.subs(s, s2) / m_a**4)
            )
        )
    )
    # Change variable v = 2 x, dv = 2 dx -> Messerli:2025rnv Eq. (4.5)
    integrand_massless_x = sp.factor(sp.simplify(2 * integrand_massless_v.subs(v, 2 * x)))

    # (b) Exact vanishing at s_1 = 0 or s_2 = 0 (for v > m_a^2) and exact O(s_1 s_2) Taylor expansion.
    # Let delta = v - m_a^2 > 0 (since v >= 2 s_m > m_a^2).
    delta = sp.Symbol("delta", positive=True)
    f_at_zero = sp.simplify(f_factor_expr.subs({s: 0, v: m_a**2 + delta}))
    # Expand f_asym_factor(v, s) to O(s^2) around s = 0 with v = m_a^2 + delta > m_a^2
    f_small_s_series = (
        sp.series(f_factor_expr.subs(v, m_a**2 + delta), s, 0, 3)
        .removeO()
        .subs(delta, v - m_a**2)
    )
    f_small_s_c1 = sp.factor(sp.simplify(sp.expand(f_small_s_series).coeff(s, 1)))
    f_small_s_c2 = sp.factor(sp.simplify(sp.expand(f_small_s_series).coeff(s, 2)))

    # Substitute the O(s^2) expansion into integrand_expr and extract the exact O(s_1 s_2) coefficient.
    # Because of 1/(s_1 - s_2), substitute s_1 = lam * u_1, s_2 = lam * u_2 and expand in lam to O(lam^2).
    lam = sp.Symbol("lam")
    u1, u2 = sp.symbols("u_1 u_2", real=True)
    integrand_small = (
        -(
            (lam * u2)
            / (v - lam * u1)
            * (1 / (v - lam * (u1 + u2)) - 1 / (lam * (u1 - u2)))
            * (f_small_s_c1 * (lam * u1) + f_small_s_c2 * (lam * u1) ** 2)
            + (lam * u1)
            / (v - lam * u2)
            * (1 / (v - lam * (u1 + u2)) - 1 / (lam * (u2 - u1)))
            * (f_small_s_c1 * (lam * u2) + f_small_s_c2 * (lam * u2) ** 2)
        )
        / m_a**4
    )
    integrand_lam_series = sp.series(integrand_small, lam, 0, 3).removeO()
    integrand_lam0 = sp.simplify(sp.expand(integrand_lam_series).coeff(lam, 0))
    integrand_lam1 = sp.simplify(sp.expand(integrand_lam_series).coeff(lam, 1))
    integrand_lam2 = sp.factor(sp.simplify(sp.expand(integrand_lam_series).coeff(lam, 2)))
    # Coefficient of u_1 u_2 in lam^2 term (and check u_1^2, u_2^2 coefficients vanish!)
    c11_integrand_v = sp.factor(sp.simplify(integrand_lam2.coeff(u1 * u2)))
    c20_integrand_v = sp.simplify(sp.expand(integrand_lam2).coeff(u1, 2))
    c02_integrand_v = sp.simplify(sp.expand(integrand_lam2).coeff(u2, 2))

    # Integrate c11_integrand_v analytically from v = 2 s_m to oo (with 2 s_m > m_a^2)
    # Use shifted variable y = v - m_a^2 > 0, lower limit y_0 = 2 s_m - m_a^2 > 0.
    y = sp.Symbol("y", positive=True)
    y_0 = sp.Symbol("y_0", positive=True)
    c11_antideriv = sp.integrate(sp.apart(c11_integrand_v.subs(v, y + m_a**2), y), y)
    c11_integral_y0 = sp.simplify(sp.limit(c11_antideriv, y, sp.oo) - c11_antideriv.subs(y, y_0))
    c11_raw = sp.simplify(c11_integral_y0.subs(y_0, 2 * s_m - m_a**2))
    c11_massless_limit = sp.simplify(sp.limit(c11_raw, m_a, 0))
    c11_exact = sp.together(sp.logcombine(c11_raw, force=True))

    # (c) Symmetric limit s_1 = s_2 = s (removable singularity check) and deep-Euclidean s = -Q^2.
    # In asym_integrand_unit:
    #   term1 + term2 = [ h(s1, s2) - h(s2, s1) ] / (s1 - s2), where
    #   h(s1, s2) = -s2 * (v - 2 s1) / ((v - s1) * (v - s1 - s2)) * f(v, s1),
    # because (1/(v-s1-s2) - 1/(s1-s2)) = -(v - 2 s1) / ((v - s1 - s2) (s1 - s2)).
    # Therefore lim_{s2 -> s1 = s} [h(s1, s2) - h(s2, s1)] / (s1 - s2) = (d/ds1 - d/ds2) h(s1, s2)|_{s1=s2=s}.
    h_sym = -s2 * (v - 2 * s1) / ((v - s1) * (v - s1 - s2)) * f_asym_factor(v, s1, m_a)
    # Verify algebraic identity: integrand_expr == -(h(s1,s2) - h(s2,s1)) / (m_a^4 (s1 - s2))
    h_identity_diff = sp.simplify(
        integrand_expr + (h_sym - h_sym.subs({s1: s2, s2: s1}, simultaneous=True)) / (m_a**4 * (s1 - s2))
    )
    integrand_equal_s = -(sp.diff(h_sym, s1) - sp.diff(h_sym, s2)).subs({s1: s, s2: s}) / m_a**4

    # Deep-Euclidean rescaling v = t / eps_q, s_i = -alpha_i / eps_q (eps_q = 1 / Q^2 -> 0^+).
    # First expand f_asym_factor(t / eps_q, -alpha / eps_q, m_a) in eps_q -> 0^+ via SymPy series
    # (uniform in t >= 2 s_m eps_q since t + 2 alpha >= 2 alpha > 0).
    eps_q = sp.Symbol("eps_q", positive=True)
    alpha_1, alpha_2, alpha_gen = sp.symbols("alpha_1 alpha_2 alpha", positive=True)
    rad_scaled = (t + 2 * alpha_gen) ** 2 - 2 * m_a**2 * t * eps_q + m_a**4 * eps_q**2
    f_rescaled_exact = (
        ((t + 2 * alpha_gen) ** 2 - m_a**2 * t * eps_q) / sp.sqrt(rad_scaled)
        - (t + 2 * alpha_gen)
    ) / eps_q
    f_rescaled_leading = sp.factor(sp.series(f_rescaled_exact, eps_q, 0, 2).removeO())

    # (c) Symmetric deep-Euclidean limit s_1 = s_2 = -Q^2 (alpha_1 = alpha_2 = 1):
    # Apply (d/d alpha_1 - d/d alpha_2) to h_sym rescaled with f_rescaled_leading, divide by m_a^4 eps_q.
    h_rescaled_leading = (
        alpha_2 * (t + 2 * alpha_1) / ((t + alpha_1) * (t + alpha_1 + alpha_2))
        * f_rescaled_leading.subs(alpha_gen, alpha_1)
    )
    sym_q2_limit_integrand = sp.factor(
        sp.simplify(
            (sp.diff(h_rescaled_leading, alpha_1) - sp.diff(h_rescaled_leading, alpha_2))
            .subs({alpha_1: 1, alpha_2: 1})
            / (m_a**4 * eps_q)
        )
    )
    sym_q2_limit_value = sp.simplify(sp.integrate(sym_q2_limit_integrand, (t, 0, sp.oo)))

    # (d) Unequal fixed-w deep-Euclidean limit:
    #     s_1 = -Q^2 (1 + w) / 2, s_2 = -Q^2 (1 - w) / 2, w in (-1, 1) fixed, Q^2 -> oo.
    unequal_q2_limit_integrand = sp.factor(
        sp.simplify(
            -(
                (-alpha_2)
                / (t + alpha_1)
                * (1 / (t + alpha_1 + alpha_2) - 1 / (alpha_2 - alpha_1))
                * f_rescaled_leading.subs(alpha_gen, alpha_1)
                + (-alpha_1)
                / (t + alpha_2)
                * (1 / (t + alpha_1 + alpha_2) - 1 / (alpha_1 - alpha_2))
                * f_rescaled_leading.subs(alpha_gen, alpha_2)
            )
            / (m_a**4 * eps_q)
        )
    )
    # Evaluate integral over t in (0, oo) via SymPy antiderivative of partial fractions
    unequal_antideriv = sp.integrate(sp.apart(unequal_q2_limit_integrand, t), t)
    unequal_q2_limit_alpha = sp.simplify(
        sp.limit(unequal_antideriv, t, sp.oo) - unequal_antideriv.subs(t, 0)
    )
    unequal_q2_limit_w = sp.collect(
        sp.expand(
            unequal_q2_limit_alpha.subs({alpha_1: (1 + w) / 2, alpha_2: (1 - w) / 2})
        ),
        w,
    )

    # Brodsky-Lepage leading-twist convolution with phi(u) = 6 u (1 - u):
    #   Q^2 F_BL(-Q^2 (1+w)/2, -Q^2 (1-w)/2) / barF_asym^a
    #   = (1/3) int_0^1 du 6 u (1 - u) / (u alpha_1 + (1 - u) alpha_2)
    bl_integrand_alpha = sp.Rational(1, 3) * (6 * u * (1 - u)) / (u * alpha_1 + (1 - u) * alpha_2)
    bl_antideriv = sp.integrate(bl_integrand_alpha, u)
    bl_value_alpha = sp.simplify(bl_antideriv.subs(u, 1) - bl_antideriv.subs(u, 0))
    bl_value_w = sp.collect(
        sp.expand(
            bl_value_alpha.subs({alpha_1: (1 + w) / 2, alpha_2: (1 - w) / 2})
        ),
        w,
    )
    bl_match_diff = sp.simplify(unequal_q2_limit_alpha - bl_value_alpha)

    # Check w -> 0 (gives 2/3 because s_1 = s_2 = -Q^2/2, so (Q^2/2) F = 1/3 barF) and w -> 1^- (gives 1)
    bl_w0_limit = sp.simplify(sp.limit(unequal_q2_limit_w, w, 0))
    bl_w1_limit = sp.simplify(sp.limit(unequal_q2_limit_w, w, 1, dir="-"))

    # Singly-virtual exact evaluation of Eq. (4.7) at s_2 = 0 (first) for finite s_m > 0:
    integrand_singly_virtual = sp.simplify(
        integrand_expr.subs({s2: 0, v: m_a**2 + delta})
    )

    # Unsubtracted massive light-cone formula Messerli:2025rnv Eq. (4.6) at s_1 = -Q^2, s_2 = 0:
    #   Q^2 F_LC(-Q^2, 0) / barF_asym^a = (1/3) int_0^1 du 6 u (1 - u) / (u + u (1 - u) m_a^2 / Q^2)
    #   Limit Q^2 -> oo gives (1/3) int_0^1 du 6 (1 - u) = 1.
    lc_singly_integrand = sp.Rational(1, 3) * 6 * u * (1 - u) / (u + u * (1 - u) * m_a**2 / Q2)
    lc_singly_q2_limit = sp.simplify(sp.integrate(sp.limit(lc_singly_integrand, Q2, sp.oo), (u, 0, 1)))

    # (e) Exact Bose symmetry and analyticity threshold below s_m
    bose_diff = sp.simplify(
        integrand_expr.subs({s1: s2, s2: s1}, simultaneous=True) - integrand_expr
    )
    radicand_expr = (v - 2 * s) ** 2 - 2 * m_a**2 * v + m_a**4
    branch_roots = sp.solve(sp.Eq(radicand_expr, 0), s)
    s_minus_v = sp.simplify((v - m_a * sp.sqrt(2 * v - m_a**2)) / 2)
    s_plus_v = sp.simplify((v + m_a * sp.sqrt(2 * v - m_a**2)) / 2)
    radicand_factored_diff = sp.simplify(
        radicand_expr - 4 * (s_plus_v - s) * (s_minus_v - s)
    )
    ds_minus_dv = sp.simplify(sp.diff(s_minus_v, v))
    s_thr_sm = sp.simplify(s_minus_v.subs(v, 2 * s_m))
    s_thr_massless = sp.simplify(s_thr_sm.subs(m_a, 0))

    return {
        "v": v,
        "s_m": s_m,
        "m_a": m_a,
        "Q2": Q2,
        "x": x,
        "s1": s1,
        "s2": s2,
        "s": s,
        "w": w,
        "t": t,
        "bar_f": bar_f,
        "f_factor_expr": f_factor_expr,
        "integrand_expr": integrand_expr,
        "f_factor_ma_leading": f_factor_ma_leading,
        "integrand_massless_v": integrand_massless_v,
        "integrand_massless_x": integrand_massless_x,
        "f_at_zero": f_at_zero,
        "f_small_s_c1": f_small_s_c1,
        "f_small_s_c2": f_small_s_c2,
        "integrand_lam0": integrand_lam0,
        "integrand_lam1": integrand_lam1,
        "c11_integrand_v": c11_integrand_v,
        "c20_integrand_v": c20_integrand_v,
        "c02_integrand_v": c02_integrand_v,
        "c11_exact": c11_exact,
        "c11_massless_limit": c11_massless_limit,
        "h_identity_diff": h_identity_diff,
        "integrand_equal_s": integrand_equal_s,
        "sym_q2_limit_integrand": sym_q2_limit_integrand,
        "sym_q2_limit_value": sym_q2_limit_value,
        "alpha_1": alpha_1,
        "alpha_2": alpha_2,
        "unequal_q2_limit_integrand": unequal_q2_limit_integrand,
        "unequal_q2_limit_alpha": unequal_q2_limit_alpha,
        "unequal_q2_limit_w": unequal_q2_limit_w,
        "bl_value_w": bl_value_w,
        "bl_match_diff": bl_match_diff,
        "bl_w0_limit": bl_w0_limit,
        "bl_w1_limit": bl_w1_limit,
        "integrand_singly_virtual": integrand_singly_virtual,
        "lc_singly_q2_limit": lc_singly_q2_limit,
        "bose_diff": bose_diff,
        "branch_roots": branch_roots,
        "s_minus_v": s_minus_v,
        "s_plus_v": s_plus_v,
        "radicand_factored_diff": radicand_factored_diff,
        "ds_minus_dv": ds_minus_dv,
        "s_thr_sm": s_thr_sm,
        "s_thr_massless": s_thr_massless,
    }


def eval_f_asym_massive_numeric(s1_val, s2_val, s_m_val, m_a_val, bar_f_val=1.0):
    """Numerically evaluate Messerli:2025rnv Eq. (4.7) for real s1, s2 below threshold."""
    if m_a_val == 0.0:
        val, _ = integrate.quad(
            lambda xx: s1_val * s2_val / ((xx - s1_val) ** 2 * (xx - s2_val) ** 2),
            s_m_val,
            np.inf,
            epsabs=1e-13,
            epsrel=1e-11,
        )
        return bar_f_val * val

    ma2 = m_a_val**2
    ma4 = ma2**2

    def f_k(vv, ss):
        a = vv - 2.0 * ss
        rad = a * a - 2.0 * ma2 * vv + ma4
        # Numerically stable form avoiding catastrophic cancellation at large v:
        # ((a^2 - ma2*v) - a*sqrt(rad)) / sqrt(rad) = (ma4*(v^2 - a^2) / ... )
        # Exact rationalization:
        # (a^2 - ma2*v)^2 - a^2*(a^2 - 2*ma2*v + ma4) = ma4*(v^2 - a^2) = 4*ma4*s*(v - s)
        num = 4.0 * ma4 * ss * (vv - ss)
        den = math.sqrt(rad) * ((a * a - ma2 * vv) + a * math.sqrt(rad))
        return num / den

    def df_ds(vv, ss):
        # Exact derivative of f_k(v, s) with respect to s for the removable s1 == s2 diagonal
        a = vv - 2.0 * ss
        rad = a * a - 2.0 * ma2 * vv + ma4
        sr = math.sqrt(rad)
        # Rationalize to maintain full precision at large v:
        # d/ds [ ((a^2 - ma2*v)/sr) - a ] = 2 * [ 1 - 2 a / sr + 2 a (a^2 - ma2*v) / sr^3 ]
        # Simplify numerator over sr^3:
        #   sr^3 - 2 a rad + 2 a (a^2 - ma2 v) = sr^3 + 2 a (ma2 v - ma4)
        # Multiply by (sr^3 - 2 a (ma2 v - ma4))? Wait: notice the leading O(a^3) cancels:
        # Let u = 2 a (ma2 v - ma4) / sr^3; wait: sr^3 - 2 a rad + 2 a (a^2 - ma2 v)
        # = sr^3 - 2 a (a^2 - 2 ma2 v + ma4) + 2 a (a^2 - ma2 v) = sr^3 + 2 a ma2 (v - ma2).
        # Wait: check sign!
        # d/ds(a^2 - ma2 v) = -4 a.
        # d/ds(rad^{-1/2}) = (-1/2) rad^{-3/2} (-4 a) = +2 a rad^{-3/2}.
        # So d/ds[(a^2 - ma2 v)/sr] = [-4 a rad + 2 a (a^2 - ma2 v)] / sr^3
        # = [-2 a^3 + 6 a ma2 v - 4 a ma4] / sr^3.
        # Adding d/ds(-a) = +2 gives [2 sr^3 - 2 a^3 + 6 a ma2 v - 4 a ma4] / sr^3.
        # Rewrite 2(sr^3 - a^3) + 2 a ma2 (3 v - 2 ma2) stably using sr - a = (-2 ma2 v + ma4)/(sr + a):
        sr_minus_a = (-2.0 * ma2 * vv + ma4) / (sr + a)
        sr3_minus_a3 = sr_minus_a * (rad + sr * a + a * a)
        return (2.0 * sr3_minus_a3 + 2.0 * a * ma2 * (3.0 * vv - 2.0 * ma2)) / (rad * sr)

    if abs(s1_val - s2_val) < 1e-10 * max(1.0, abs(s1_val), abs(s2_val)):
        ss = 0.5 * (s1_val + s2_val)

        def integrand_diag(vv):
            fk = f_k(vv, ss)
            dfk = df_ds(vv, ss)
            # From -(d/ds1 - d/ds2) h(s1, s2)|_{s1=s2=s} / ma^4
            # with h(s1, s2) = -s2 (v - 2 s1) / ((v - s1)(v - s1 - s2)) * f(v, s1):
            # (d/ds1 - d/ds2) [ -s2 (v - 2 s1)/(v - s1) * f(v, s1) ] / (v - 2 s)
            # Note (d/ds1 - d/ds2)(v - s1 - s2) = 0!
            # So it equals (1 / (v - 2 s)) * { [ s (v - 2 s)/(v - s) * f(v, s) ]' + ... }:
            # Let p(s) = (v - 2 s) / (v - s), p'(s) = -v / (v - s)^2.
            # d/ds1(-s2 p(s1) f(s1)) - d/ds2(-s2 p(s1) f(s1)) at s1=s2=s
            # = -s (p'(s) f(s) + p(s) f'(s)) + p(s) f(s)
            # Multiply by -1 / ((v - 2 s) ma^4):
            p = (vv - 2.0 * ss) / (vv - ss)
            dp = -vv / (vv - ss) ** 2
            val = (ss * (dp * fk + p * dfk) - p * fk) / ((vv - 2.0 * ss) * ma4)
            return val

        res, _ = integrate.quad(integrand_diag, 2.0 * s_m_val, np.inf, epsabs=1e-13, epsrel=1e-11)
        return bar_f_val * res

    def integrand_gen(vv):
        t1 = (
            s2_val
            / (vv - s1_val)
            * (1.0 / (vv - s1_val - s2_val) - 1.0 / (s1_val - s2_val))
            * f_k(vv, s1_val)
        )
        t2 = (
            s1_val
            / (vv - s2_val)
            * (1.0 / (vv - s1_val - s2_val) - 1.0 / (s2_val - s1_val))
            * f_k(vv, s2_val)
        )
        return -(t1 + t2) / ma4

    res, _ = integrate.quad(integrand_gen, 2.0 * s_m_val, np.inf, epsabs=1e-13, epsrel=1e-11)
    return bar_f_val * res


class AlpAxialAsymptoticsTests(unittest.TestCase):
    """Unit tests verifying LO ChPT axial matrix elements, RG evolution, and Messerli:2025rnv Eq. (4.7)."""

    @classmethod
    def setUpClass(cls):
        cls.chpt = derive_lo_chpt_axial_matrix_elements()
        cls.asym = derive_asymptotic_coefficient_and_decomposition()
        cls.rg = derive_singlet_rg_evolution()
        cls.tff = derive_massive_asymptotic_tff_properties()

    def test_pion_decay_constant_and_alp_axial_matrix_element(self):
        chpt = self.chpt
        f_pi, f_a, p_sigma = chpt["f_pi"], chpt["f_a"], chpt["p_sigma"]
        # Standard neutral and charged pion decay constant checks (f_pi ~ 92.3 MeV, F_pi^{PDG} = sqrt(2) f_pi)
        self.assertEqual(sp.simplify(chpt["me_u_pi0"] - sp.I * f_pi * p_sigma), 0)
        self.assertEqual(sp.simplify(chpt["me_d_pi0"] + sp.I * f_pi * p_sigma), 0)
        self.assertEqual(sp.simplify(chpt["me_isovector_diff_pi0"] - 2 * sp.I * f_pi * p_sigma), 0)
        self.assertEqual(sp.simplify(chpt["me_a3_pi0"] - sp.I * f_pi * p_sigma), 0)
        self.assertEqual(sp.simplify(chpt["me_du_piplus"] - sp.I * sp.sqrt(2) * f_pi * p_sigma), 0)
        # ALP matrix elements in hat_c_q^A, S, U_a, and basis independence
        for idx in range(3):
            self.assertEqual(
                sp.simplify(
                    chpt["me_alp_hat_cA"][idx]
                    + 2 * sp.I * f_pi**2 / f_a * chpt["hat_cA"][idx, idx] * p_sigma
                ),
                0,
            )
            self.assertEqual(
                sp.simplify(
                    chpt["me_alp_S"][idx]
                    - 2 * sp.I * f_pi**2 / f_a * chpt["s_mat"][idx, idx] * p_sigma
                ),
                0,
            )
            self.assertEqual(
                sp.simplify(
                    chpt["me_alp_Ua"][idx]
                    + sp.I * f_pi**2 * chpt["u_a_mat"][idx, idx] * p_sigma
                ),
                0,
            )
            self.assertEqual(
                sp.simplify(chpt["me_alp_arbitrary_basis"][idx] - chpt["me_alp_S"][idx]),
                0,
            )

    def test_ope_substitution_u3_decomposition_and_pole_residues(self):
        chpt = self.chpt
        asym = self.asym
        f_pi = chpt["f_pi"]
        # OPE formula gives barF_asym^{a,(0)} = 12 (f_pi^2 / f_a) tr(Q^2 S)
        self.assertEqual(sp.simplify(asym["bar_f_asym_bare"] - asym["bar_f_asym_trace_S"]), 0)
        # U(3) decomposition sum reproduces bare barF_asym at E_0 = 1 and F_a^{c,b} = 0
        sum_bare = sp.simplify(
            asym["bar_f_asym_isovector"]
            + asym["bar_f_asym_octet"]
            + asym["bar_f_asym_singlet_bare"]
        )
        self.assertEqual(sp.simplify(sum_bare - asym["bar_f_asym_bare"]), 0)
        # Exact isospin-limit pi^0 pole residue equals +2 f_pi (independent of E_0!)
        self.assertEqual(sp.simplify(asym["pi0_normalized_residue"] - 2 * f_pi), 0)
        # Octet-singlet meson pole residue matches Bali:2021qem Eq. (5.80):
        #   barF_asym^P = (2 / sqrt(3)) [ F_P^8 + 2 sqrt(2) E_0 F_P^0 ]
        theta_p = asym["theta_p"]
        expected_p = (2 / sp.sqrt(3)) * (
            f_pi * sp.cos(theta_p) + 2 * sp.sqrt(2) * asym["E_0"] * f_pi * sp.sin(theta_p)
        )
        self.assertEqual(sp.simplify(asym["p_normalized_residue"] - expected_p), 0)
        # Numerical Alda:2026nrd physical generator check for pi^0, eta, eta'
        lambdas = asym["lambdas_alda_lo"]
        # Compare diagonalized eigenvectors against Alda:2026nrd neutral-meson-generators.md (rounded 5-digit values)
        self.assertAlmostEqual(lambdas["pi0"][0], 1.01707, places=4)
        self.assertAlmostEqual(lambdas["pi0"][1], -0.98257, places=4)
        self.assertAlmostEqual(lambdas["eta"][0], 0.79999, places=4)
        self.assertAlmostEqual(lambdas["etap"][2], 1.15812, places=4)
        # Verify positive sign and reasonable magnitude on pi^0, eta, eta' poles
        q2_diag = np.array([4.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0])
        f_pi_num = 0.09232  # GeV
        bar_f_pi0_lo = 6.0 * f_pi_num * float(np.dot(q2_diag, lambdas["pi0"]))
        self.assertAlmostEqual(bar_f_pi0_lo, 2.0 * f_pi_num, delta=0.005)
        bar_f_eta_lo = 6.0 * f_pi_num * float(np.dot(q2_diag, lambdas["eta"]))
        bar_f_etap_lo = 6.0 * f_pi_num * float(np.dot(q2_diag, lambdas["etap"]))
        self.assertGreater(bar_f_eta_lo, 0.15)
        self.assertLess(bar_f_eta_lo, 0.25)
        self.assertGreater(bar_f_etap_lo, 0.20)
        self.assertLess(bar_f_etap_lo, 0.30)

    def test_singlet_rg_evolution_and_bali_benchmark(self):
        rg = self.rg
        # Exact rational ratios r1^{(Nf)} = gamma_{A1}^s / beta_0 = 6 Nf / (33 - 2 Nf)
        self.assertEqual(rg["r1_values"][3], sp.Rational(2, 3))
        self.assertEqual(rg["r1_values"][4], sp.Rational(24, 25))
        self.assertEqual(rg["r1_values"][5], sp.Rational(30, 23))
        # Exact QCD beta_1 = (153 - 19 Nf) / 24
        self.assertEqual(sp.simplify(rg["beta_1_qcd"] - (153 - 19 * rg["N_f"]) / 24), 0)
        # Exact gamma_{A2}^s = Nf (177 - 2 Nf) / 72
        self.assertEqual(sp.simplify(rg["gamma_A2_qcd"] - rg["N_f"] * (177 - 2 * rg["N_f"]) / 72), 0)
        # Check threshold suppression: r1^{(5)} > r1^{(4)} > r1^{(3)} > 0
        self.assertGreater(rg["r1_values"][5], rg["r1_values"][4])
        self.assertGreater(rg["r1_values"][4], rg["r1_values"][3])
        # Numerical check against Bali:2021qem Eq. (5.80) using their lattice inputs:
        # F^8 = 115.0 MeV, theta_8 = -25.8 deg, F^0(2 GeV, Nf=3) = 100.1 MeV, theta_0 = -8.1 deg,
        # matched at mu_c = 1.51 GeV to Nf=4 and run to mu = oo.
        e0_bali_3loop, _ = eval_singlet_rg_factor_numeric(
            math.inf, 2.0, alpha_s_mz=0.1180, m_c=1.51, order=3, max_nf=4
        )
        f8 = 115.0
        th8 = math.radians(-25.8)
        f0_inf = 100.1 * e0_bali_3loop
        th0 = math.radians(-8.1)
        eta_asym_pred = (2.0 / math.sqrt(3.0)) * (
            f8 * math.cos(th8) + 2.0 * math.sqrt(2.0) * (-f0_inf * math.sin(th0))
        )
        etap_asym_pred = (2.0 / math.sqrt(3.0)) * (
            f8 * math.sin(th8) + 2.0 * math.sqrt(2.0) * (f0_inf * math.cos(th0))
        )
        # Bali:2021qem reports 160.5(10.0) MeV for eta and 230.5(10.1) MeV for eta'
        self.assertAlmostEqual(eta_asym_pred, 160.5, delta=3.0)
        self.assertAlmostEqual(etap_asym_pred, 230.5, delta=4.0)
        # Also verify 2-loop Nf=3->4->5 factor is strictly < 1 for mu_0 = 1.0 GeV -> mu = oo
        e0_2loop_nf5, _ = eval_singlet_rg_factor_numeric(math.inf, 1.0, order=2, max_nf=5)
        self.assertGreater(e0_2loop_nf5, 0.75)
        self.assertLess(e0_2loop_nf5, 0.95)

    def test_massive_asymptotic_tff_symbolic_properties(self):
        tff = self.tff
        s1, s2, x, s_m, m_a = tff["s1"], tff["s2"], tff["x"], tff["s_m"], tff["m_a"]
        # (a) Massless reduction to Messerli:2025rnv Eq. (4.5)
        expected_massless_x = s1 * s2 / ((x - s1) ** 2 * (x - s2) ** 2)
        self.assertEqual(sp.simplify(tff["integrand_massless_x"] - expected_massless_x), 0)
        # (b) Exact vanishing at s = 0, zero O(lam^0), O(lam^1), O(s1^2), O(s2^2), exact O(s1 s2)
        self.assertEqual(tff["f_at_zero"], 0)
        self.assertEqual(tff["integrand_lam0"], 0)
        self.assertEqual(tff["integrand_lam1"], 0)
        self.assertEqual(tff["c20_integrand_v"], 0)
        self.assertEqual(tff["c02_integrand_v"], 0)
        self.assertEqual(sp.simplify(tff["c11_massless_limit"] - 1 / (3 * s_m**3)), 0)
        self.assertEqual(tff["integrand_singly_virtual"], 0)
        # (c) Removable diagonal singularity and symmetric deep-Euclidean limit = 1/3
        self.assertEqual(tff["h_identity_diff"], 0)
        self.assertEqual(sp.simplify(tff["sym_q2_limit_value"] - sp.Rational(1, 3)), 0)
        # (d) Unequal fixed-w deep-Euclidean limit reproduces Brodsky-Lepage phi(u) = 6 u (1 - u)
        self.assertEqual(tff["bl_match_diff"], 0)
        self.assertEqual(sp.simplify(tff["bl_w0_limit"] - sp.Rational(2, 3)), 0)
        self.assertEqual(sp.simplify(tff["bl_w1_limit"] - 1), 0)
        self.assertEqual(sp.simplify(tff["lc_singly_q2_limit"] - 1), 0)
        # (e) Exact Bose symmetry and radicand factorization / threshold
        self.assertEqual(tff["bose_diff"], 0)
        self.assertEqual(tff["radicand_factored_diff"], 0)
        self.assertEqual(sp.simplify(tff["s_thr_massless"] - s_m), 0)

    def test_massive_asymptotic_tff_numerical_crosschecks(self):
        tff = self.tff
        s_m_val = 1.4
        m_a_val = 0.75
        # 1. Small virtualities match exact symbolic c11_exact * s1 * s2
        c11_func = sp.lambdify((tff["s_m"], tff["m_a"]), tff["c11_exact"], "math")
        c11_num = c11_func(s_m_val, m_a_val)
        s1_small, s2_small = -1e-4, -2e-4
        val_small = eval_f_asym_massive_numeric(s1_small, s2_small, s_m_val, m_a_val)
        self.assertAlmostEqual(val_small / (s1_small * s2_small), c11_num, places=3)
        # 2. Massless limit convergence as m_a -> 0
        val_massless = eval_f_asym_massive_numeric(-1.5, -3.0, s_m_val, 0.0)
        val_tiny_ma = eval_f_asym_massive_numeric(-1.5, -3.0, s_m_val, 1e-3)
        self.assertAlmostEqual(val_tiny_ma, val_massless, places=6)
        # 3. Bose symmetry numerically
        v12 = eval_f_asym_massive_numeric(-0.8, -2.7, s_m_val, m_a_val)
        v21 = eval_f_asym_massive_numeric(-2.7, -0.8, s_m_val, m_a_val)
        self.assertAlmostEqual(v12, v21, places=12)
        # 4. Symmetric deep-Euclidean limit -> 1/3
        q2_big = 1e5
        sym_big = q2_big * eval_f_asym_massive_numeric(-q2_big, -q2_big, s_m_val, m_a_val)
        self.assertAlmostEqual(sym_big, 1.0 / 3.0, places=3)
        # 5. Unequal fixed-w deep-Euclidean limit matches Brodsky-Lepage formula
        bl_func = sp.lambdify(tff["w"], tff["bl_value_w"], "math")
        for w_val in (0.25, 0.6, -0.45):
            s1_big = -q2_big * (1.0 + w_val) / 2.0
            s2_big = -q2_big * (1.0 - w_val) / 2.0
            asym_big = q2_big * eval_f_asym_massive_numeric(s1_big, s2_big, s_m_val, m_a_val)
            self.assertAlmostEqual(asym_big, bl_func(w_val), places=3)
        # 6. Singly-virtual exact zero at s2 = 0
        self.assertEqual(eval_f_asym_massive_numeric(-5.0, 0.0, s_m_val, m_a_val), 0.0)


def main():
    print("=== 1. LO U(3) ChPT axial-current matrix elements (Alda:2026nrd conventions) ===\n")
    chpt = derive_lo_chpt_axial_matrix_elements()
    show("Linearized CCWZ vielbein u_sigma (with external axial source a_ext)", chpt["u_sigma_linear"])
    show("Quark axial current J_{A,u}^sigma = dL_2 / d(a_ext)_{uu}", chpt["j_u"])
    show("Quark axial current J_{A,d}^sigma = dL_2 / d(a_ext)_{dd}", chpt["j_d"])
    show("Quark axial current J_{A,s}^sigma = dL_2 / d(a_ext)_{ss}", chpt["j_s"])
    show("Charged axial current J_{A,du}^sigma = dL_2 / d(a_ext)_{du}", chpt["j_du"])
    show("Pion check <0| bar(u) gamma_sigma gamma_5 u - bar(d) gamma_sigma gamma_5 d |pi^0(p)>", chpt["me_isovector_diff_pi0"])
    show("Pion check <0| bar(q) (lambda^3 / 2) gamma_sigma gamma_5 q |pi^0(p)>", chpt["me_a3_pi0"])
    show("Charged pion check <0| bar(d) gamma_sigma gamma_5 u |pi^+(p)>", chpt["me_du_piplus"])
    show("ALP axial matrix elements <0| bar(q)_f gamma_sigma gamma_5 q_f |a(p)> in hat_c_q^A", chpt["me_alp_hat_cA"])
    show("ALP axial matrix elements in S = M_a^{-1}(C)", chpt["me_alp_S"])
    show("ALP axial matrix elements in U_a = -2 S / f_a", chpt["me_alp_Ua"])
    show("Basis-independent check (general c_q^A + LSZ meson overlap)", chpt["me_alp_arbitrary_basis"])

    print("=== 2. OPE substitution, barF_asym^a(m_a; mu), U(3) split, and pole residues ===\n")
    asym = derive_asymptotic_coefficient_and_decomposition()
    show("Symmetric OPE scalar F_{a gamma* gamma*}(-Q^2, -Q^2)", asym["f_ope_sym"])
    show("Leading lim_{Q^2 -> oo} Q^2 F_{a gamma* gamma*}(-Q^2, -Q^2)", asym["leading_q2_coeff"])
    show("Bare asymptotic coefficient barF_asym^{a,(0)}(m_a) in S", asym["bar_f_asym_trace_S"])
    show("Bare asymptotic coefficient barF_asym^{a,(0)}(m_a) in hat_c_q^A", asym["bar_f_asym_trace_hat_cA"])
    show("Bare asymptotic coefficient barF_asym^{a,(0)}(m_a) in U_a", asym["bar_f_asym_trace_Ua"])
    show("Isovector (I=1) component barF_asym^{a,(I=1)}", asym["bar_f_asym_isovector"])
    show("Octet (8) component barF_asym^{a,(8)}", asym["bar_f_asym_octet"])
    show("Flavor-singlet (0) RG-evolved component barF_asym^{a,(0)}(mu)", asym["bar_f_asym_singlet_rg"])
    show("Heavy-quark source-linear slot Delta barF_asym^{a,heavy} (0 at O(alpha_s^0) for c_{c,b}=0)", asym["delta_bar_f_heavy"])
    show("Full RG-evolved asymptotic coefficient barF_asym^a(m_a; mu)", asym["bar_f_asym_full"])
    show("Normalized pi^0 pole residue lim_{m_a -> m_{pi^0}} barF_asym^a / w_{pi^0}^{(a)}", asym["pi0_normalized_residue"])
    show("Normalized octet-singlet pole residue (matching Bali:2021qem Eq. (5.80))", asym["p_normalized_residue"])

    print("=== 3. 2-loop QCD singlet RG evolution with N_f = 3 -> 4 -> 5 thresholds ===\n")
    rg = derive_singlet_rg_evolution()
    show("QCD beta_0 (in a_s = alpha_s / pi)", rg["beta_0_qcd"])
    show("QCD beta_1 (exact, in a_s = alpha_s / pi)", rg["beta_1_qcd"])
    show("Singlet axial anomalous dimension gamma_{A1}^s (2-loop)", rg["gamma_A1_qcd"])
    show("Singlet axial anomalous dimension gamma_{A2}^s (3-loop reference)", rg["gamma_A2_qcd"])
    show("2-loop RG exponent ratio r_1^{(N_f)} = gamma_{A1}^s / beta_0", rg["r1_nf"])
    print(f"r_1 values: N_f=3 -> {rg['r1_values'][3]}, N_f=4 -> {rg['r1_values'][4]}, N_f=5 -> {rg['r1_values'][5]}\n")
    show("2-loop N_f = 3 -> 4 -> 5 threshold-matched E_0(mu; mu_0)", rg["e0_2loop_thr_finite"])
    show("2-loop N_f = 3 -> 4 -> 5 limit E_0(oo; mu_0)", rg["e0_2loop_thr_inf"])

    # Numerical benchmarks for RG factor and LO pole residues
    e0_2l_1gev, info_1 = eval_singlet_rg_factor_numeric(math.inf, 1.0, order=2, max_nf=5)
    e0_2l_2gev, info_2 = eval_singlet_rg_factor_numeric(math.inf, 2.0, order=2, max_nf=5)
    e0_bali_3l, _ = eval_singlet_rg_factor_numeric(math.inf, 2.0, m_c=1.51, order=3, max_nf=4)
    print(
        f"Numerical singlet RG factors (alpha_s(M_Z)=0.1180, m_c=1.27 GeV, m_b=4.18 GeV):\n"
        f"  E_0^{{2-loop, Nf=3->4->5}}(oo; 1.0 GeV) = {e0_2l_1gev:.5f} (alpha_s(1.0 GeV)={info_1['alpha_s_mu0']:.4f})\n"
        f"  E_0^{{2-loop, Nf=3->4->5}}(oo; 2.0 GeV) = {e0_2l_2gev:.5f} (alpha_s(2.0 GeV)={info_2['alpha_s_mu0']:.4f})\n"
        f"  Bali:2021qem check E_0^{{3-loop, Nf=3->4, mc=1.51}}(oo; 2.0 GeV) = {e0_bali_3l:.5f}\n"
    )

    # LO pole-residue numbers with Alda:2026nrd diagonalized neutral generators
    q2_diag = np.array([4.0 / 9.0, 1.0 / 9.0, 1.0 / 9.0])
    lam3_vec = np.array([1.0, -1.0, 0.0])
    lam8_vec = np.array([1.0, 1.0, -2.0]) / math.sqrt(3.0)
    lam0_vec = np.array([1.0, 1.0, 1.0]) * math.sqrt(2.0 / 3.0)
    f_pi_num = 0.09232
    print("LO Alda:2026nrd pole-residue benchmarks (f_pi = 92.32 MeV):")
    for name in ("pi0", "eta", "etap"):
        lv = asym["lambdas_alda_lo"][name]
        f3 = 0.5 * f_pi_num * float(np.dot(lam3_vec, lv))
        f8 = 0.5 * f_pi_num * float(np.dot(lam8_vec, lv))
        f0 = 0.5 * f_pi_num * float(np.dot(lam0_vec, lv))
        bare = 2.0 * f3 + (2.0 / math.sqrt(3.0)) * f8 + (4.0 * math.sqrt(2.0) / math.sqrt(3.0)) * f0
        rg_1gev = 2.0 * f3 + (2.0 / math.sqrt(3.0)) * f8 + (4.0 * math.sqrt(2.0) / math.sqrt(3.0)) * e0_2l_1gev * f0
        rg_2gev = 2.0 * f3 + (2.0 / math.sqrt(3.0)) * f8 + (4.0 * math.sqrt(2.0) / math.sqrt(3.0)) * e0_2l_2gev * f0
        print(
            f"  {name:4s} (m_LO={asym['masses_alda_lo'][name]*1e3:6.2f} MeV): "
            f"F^3={f3*1e3:+6.2f}, F^8={f8*1e3:+6.2f}, F^0={f0*1e3:+6.2f} MeV | "
            f"barF_asym: bare={bare*1e3:6.2f}, RG(1->oo)={rg_1gev*1e3:6.2f}, RG(2->oo)={rg_2gev*1e3:6.2f} MeV"
        )
    print()

    print("=== 4. Symbolic verification of Messerli:2025rnv Eq. (4.7) massive asymptotic TFF ===\n")
    tff = derive_massive_asymptotic_tff_properties()
    show("(a) Leading small-m_a expansion of f_a^{asym}(v, s)", tff["f_factor_ma_leading"])
    show("(a) Massless integrand in v", tff["integrand_massless_v"])
    show("(a) Massless integrand in x = v/2 (Messerli:2025rnv Eq. (4.5))", tff["integrand_massless_x"])
    show("(b) f_a^{asym}(v, 0) for v > m_a^2", tff["f_at_zero"])
    show("(b) Exact O(s_1 s_2) integrand density in v", tff["c11_integrand_v"])
    show("(b) Exact integrated O(s_1 s_2) Taylor coefficient c_{11}(s_m, m_a) / barF_asym^a", tff["c11_exact"])
    show("(b) Massless limit lim_{m_a -> 0} c_{11}(s_m, m_a) / barF_asym^a", tff["c11_massless_limit"])
    show("(c) Symmetric deep-Euclidean rescaled integrand in t = v / Q^2", tff["sym_q2_limit_integrand"])
    show("(c) Symmetric deep-Euclidean limit lim_{Q^2 -> oo} Q^2 F_a^{asym}(-Q^2, -Q^2) / barF_asym^a", tff["sym_q2_limit_value"])
    show("(d) Unequal fixed-w deep-Euclidean rescaled integrand in t = v / Q^2", tff["unequal_q2_limit_integrand"])
    show("(d) Unequal fixed-w deep-Euclidean limit Q^2 F_a^{asym}(-Q^2(1+w)/2, -Q^2(1-w)/2) / barF_asym^a", tff["unequal_q2_limit_w"])
    show("(d) Brodsky-Lepage convolution with phi(u) = 6 u (1 - u)", tff["bl_value_w"])
    show("(d) Difference (Eq. (4.7) fixed-w limit - Brodsky-Lepage)", tff["bl_match_diff"])
    show("(d) Exact singly-virtual integrand of Eq. (4.7) at s_2 = 0", tff["integrand_singly_virtual"])
    show("(d) Unsubtracted massive light-cone Eq. (4.6) singly-virtual Q^2 -> oo limit", tff["lc_singly_q2_limit"])
    show("(e) Bose symmetry difference I(v; s_2, s_1) - I(v; s_1, s_2)", tff["bose_diff"])
    show("(e) Lower branch point s_-(v) of square-root radicand", tff["s_minus_v"])
    show("(e) Derivative d s_-(v) / d v (positive for v > m_a^2)", tff["ds_minus_dv"])
    show("(e) Exact shifted analyticity threshold s_{thr}(s_m, m_a) = s_-(2 s_m)", tff["s_thr_sm"])


if __name__ == "__main__":
    if "--test" in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        main()
