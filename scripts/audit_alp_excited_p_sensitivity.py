"""Quantitative audit of excited pseudoscalar P(1300) mass, width, and decoupling sensitivity.

Invocation:
    .venv/bin/python scripts/audit_alp_excited_p_sensitivity.py
    .venv/bin/python scripts/audit_alp_excited_p_sensitivity.py --test -v

Inputs and provenance:
    - scripts/alp_doubly_virtual_tff_library.py (U(3) source solver, Kampf:2011ty mapping,
      dispersive vector propagators, Messerli:2025rnv Eq. (4.7) asymptotic TFF)
    - scripts/alp_lepton_pair_loop.py (unnormalized Passarino-Veltman two-photon loop engine)
    - memory/alp/lepton-pair/alp-doubly-virtual-tff-physics-summary.md
    - memory/alp/lepton-pair/alp-kampf-tff-mapping.md
    - memory/alp/lepton-pair/alp-gluophilic-lepton-pair-loop.md
    - ParticleDataGroup:2024cfk for pi(1300), eta(1295), eta(1475) masses and widths
    - Knecht:2001qf for the two-vector-multiplet LMD+V comparison form

Conventions and units:
    - Natural units (hbar = c = 1); energies, masses, widths, and decay constants in GeV;
      squared virtualities s_1, s_2 in GeV^2; F_{a gamma* gamma*} and M_{red,l} in GeV^-1.
    - Metric g_{mu nu} = diag(+1, -1, -1, -1); canonical Levi-Civita epsilon^{0123} = +1
      (epsilon_{0123} = -1) matching Alda:2026nrd, Bauer:2020jbp, and Messerli:2025rnv.
    - Complex excited-pseudoscalar tree propagator:
          P_a(m_a^2) = sum_{k=1}^3 [d_m tr(T_{P_k} Y_a) + (d_{m0}/3) tr(T_{P_k}) tr(Y_a)]
                                   / (M_{P_k}^2 - m_a^2 - i M_{P_k} Gamma_{P_k}) * T_{P_k},
      propagated strictly linearly (with full complex phase) into A_i, B_{ij}, F(s_1, s_2),
      and the unnormalized dilepton loop amplitude M_{red,l}.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import math
import os
import sys
import unittest

import numpy as np
import sympy as sp

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

import alp_doubly_virtual_tff_library as tff
import alp_lepton_pair_loop as loop


# ---------------------------------------------------------------------------
# Excited pseudoscalar flavor / SU(3) bases and PDG parameters
# ---------------------------------------------------------------------------

FLAVOR_EXCITED_P_GENERATORS: tuple[np.ndarray, np.ndarray, np.ndarray] = (
    np.array([1.0, -1.0, 0.0], dtype=float) / math.sqrt(2.0),  # pi(1300)
    np.array([1.0, 1.0, 0.0], dtype=float) / math.sqrt(2.0),   # eta(1295) ~ (uu + dd)/sqrt(2)
    np.array([0.0, 0.0, 1.0], dtype=float),                    # eta(1475) ~ ss
)

SU3_EXCITED_P_GENERATORS: tuple[np.ndarray, np.ndarray, np.ndarray] = (
    tff.EXCITED_P_GENERATORS[0],  # pi(1300)
    tff.EXCITED_P_GENERATORS[1],  # eta_8'
    tff.EXCITED_P_GENERATORS[2],  # eta_0'
)

# ParticleDataGroup:2024cfk central masses and total widths (GeV)
M_PI_1300_CENTRAL = 1.300
M_ETA_1295_PDG = 1.294
GAMMA_ETA_1295_PDG = 0.055
M_ETA_1475_PDG = 1.476
GAMMA_ETA_1475_PDG = 0.090

BENCHMARK_MASSES_GEV: tuple[float, ...] = (0.05, 0.25, 0.40, 0.65, 0.85, 1.00)
GLUOPHILIC_F_A_GEV = 1000.0  # 1 TeV


@dataclass(frozen=True)
class ExcitedPConfig:
    """Masses, widths (GeV), and flavor basis of the three neutral excited pseudoscalars."""

    masses: tuple[float, float, float] = (1.30, 1.30, 1.30)
    widths: tuple[float, float, float] = (0.0, 0.0, 0.0)
    basis: str = "flavor"  # 'flavor' or 'su3'

    def generators(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if self.basis == "flavor":
            return FLAVOR_EXCITED_P_GENERATORS
        if self.basis == "su3":
            return SU3_EXCITED_P_GENERATORS
        raise ValueError(f"Unsupported excited-P basis {self.basis!r}; expected 'flavor' or 'su3'")


@dataclass(frozen=True)
class ComplexSpectralSpec:
    """Complex-valued spectral decomposition supporting finite excited-P widths and LMD+V forms."""

    m_a: float
    c_uv: complex
    f_00: complex
    a_single: dict[str, complex]
    b_double: dict[tuple[str, str], complex]
    channels: dict[str, tff.PropagatorSpectralRep]
    double_terms: tuple[tuple[str, str, complex], ...]  # (ch1, ch2, coeff_phat)
    single_terms: tuple[tuple[str, complex], ...]       # (ch, coeff_phat)
    bar_f_asym_phys: float
    bar_f_asym_eff: complex
    s_m: float
    matching: str
    kampf_variant: str


@dataclass(frozen=True)
class ComplexLoopResult:
    """Unnormalized a -> l+ l- loop amplitude and decay width for general complex TFF weights."""

    m_a: float
    lepton: str
    m_l: float
    sigma_l: float
    f_00: complex
    m_red: complex
    m_red_double: complex
    m_red_single: complex
    m_red_asym: complex
    a_red: complex | None
    gamma_ll_GeV: float
    gamma_gg_GeV: float


# ---------------------------------------------------------------------------
# 1. Complex excited-P coefficients, TFF evaluation, and linear loop contraction
# ---------------------------------------------------------------------------

def compute_complex_kampf_u3_coefficients(
    sources: tff.ALPSourceSolution,
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    config: tff.TFFModelConfig = tff.TFFModelConfig(),
    excited_p: ExcitedPConfig = ExcitedPConfig(),
) -> tuple[complex, dict[str, complex], dict[tuple[str, str], complex], dict[str, float]]:
    """Compute U(3)-EOM Kampf:2011ty coefficients with complex channel-split P propagators.

    When excited_p.masses contains math.inf for any channel k, that excited-P pole is
    eliminated cleanly (1 / (M_{P_k}^2 - m_a^2 - i M_{P_k} Gamma_{P_k}) -> 0).
    """
    k3_pv, k_vvp, _delta_bl, _delta_a = tff.resolve_kampf_couplings(params, config)

    vec_gens = tff.neutral_vector_generators(params.theta_v)
    vec_names = ("rho", "omega", "phi")
    vec_masses = {"rho": params.m_rho, "omega": params.m_omega, "phi": params.m_phi}
    vec_residues = {
        name: params.f_v * float(np.sum(vec_gens[name] * tff.CHARGE_DIAG)) for name in vec_names
    }

    tr_y = float(np.sum(sources.y_a_diag))
    p_a_diag = np.zeros(3, dtype=complex)
    for gen_p, m_pk, gamma_pk in zip(excited_p.generators(), excited_p.masses, excited_p.widths):
        if math.isinf(m_pk):
            continue
        denom = complex(m_pk * m_pk - sources.m_a * sources.m_a, -m_pk * gamma_pk)
        if abs(denom) < 1e-12:
            raise ValueError(
                f"ALP mass m_a={sources.m_a} GeV coincides with narrow excited-P mass {m_pk} GeV"
            )
        num_k = (
            params.d_m * float(np.sum(gen_p * sources.y_a_diag))
            + (config.d_m0 / 3.0) * float(np.sum(gen_p)) * tr_y
        )
        p_a_diag += (num_k / denom) * gen_p

    c_uv = complex(sources.c_gamma_uv / (4.0 * math.pi**2 * sources.f_a))

    f_sq = params.f_pi**2
    f_v = params.f_v
    m_v2 = params.m_v_ref**2
    nc_over_8pi2 = params.n_c / (8.0 * math.pi**2)

    a_single: dict[str, complex] = {}
    for name in vec_names:
        t_i = vec_gens[name]
        m_i2 = vec_masses[name] ** 2
        tr_ti_q = float(np.sum(t_i * tff.CHARGE_DIAG))
        tr_ti_q_u = float(np.sum(t_i * tff.CHARGE_DIAG * sources.u_a_diag))
        tr_ti_q_p = complex(np.sum(t_i * tff.CHARGE_DIAG * p_a_diag))

        a_single[name] = (
            tr_ti_q_u
            * (nc_over_8pi2 * (m_v2 - m_i2) / f_v - f_sq / f_v + 32.0 * math.sqrt(2.0) * params.d_m * k3_pv)
            - 16.0 * math.sqrt(2.0) * k3_pv * tr_ti_q_p
            - 8.0 * math.sqrt(2.0) * config.kappa_13_v * tr_ti_q * tr_y
        )

    b_double: dict[tuple[str, str], complex] = {}
    b_mass_factor = (
        f_sq / (f_v**2)
        - 32.0 * math.sqrt(2.0) * params.d_m * k3_pv / f_v
        - nc_over_8pi2 * m_v2 / (f_v**2)
    )
    for name_i in vec_names:
        t_i = vec_gens[name_i]
        m_i2 = vec_masses[name_i] ** 2
        for name_j in vec_names:
            t_j = vec_gens[name_j]
            m_j2 = vec_masses[name_j] ** 2
            tr_ti_tj = 1.0 if name_i == name_j else 0.0
            tr_ti_tj_u = float(np.sum(t_i * t_j * sources.u_a_diag))
            tr_ti_tj_p = complex(np.sum(t_i * t_j * p_a_diag))

            b_double[(name_i, name_j)] = (
                tr_ti_tj_u * (f_sq * sources.m_a**2 / (f_v**2) + (m_i2 + m_j2) * b_mass_factor)
                + 16.0 * k_vvp * tr_ti_tj_p
                + 16.0 * config.kappa_1_vv * tr_ti_tj * tr_y
            )

    return c_uv, a_single, b_double, vec_residues


def build_complex_spectral_spec(
    sources: tff.ALPSourceSolution,
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    config: tff.TFFModelConfig = tff.TFFModelConfig(),
    excited_p: ExcitedPConfig = ExcitedPConfig(),
) -> ComplexSpectralSpec:
    """Build ComplexSpectralSpec for arbitrary complex excited-P propagators."""
    tff.validate_asymptotic_guard(config.s_m, sources.m_a, enforce=config.enforce_analyticity_guard)
    c_uv, a_single, b_double, vec_residues = compute_complex_kampf_u3_coefficients(
        sources=sources, params=params, config=config, excited_p=excited_p
    )

    channels: dict[str, tff.PropagatorSpectralRep] = {
        "rho": tff.build_vector_channel_rep(
            "rho", vec_residues["rho"], config.rho_mode == "narrow", params, config
        ),
        "omega": tff.build_vector_channel_rep(
            "omega", vec_residues["omega"], config.isoscalar_mode == "narrow", params, config
        ),
        "phi": tff.build_vector_channel_rep(
            "phi", vec_residues["phi"], config.isoscalar_mode == "narrow", params, config
        ),
    }

    vec_names = ("rho", "omega", "phi")
    double_terms: list[tuple[str, str, complex]] = []
    single_terms: list[tuple[str, complex]] = []

    for name_i in vec_names:
        wi0 = channels[name_i].w_zero
        for name_j in vec_names:
            wj0 = channels[name_j].w_zero
            double_terms.append((name_i, name_j, b_double[(name_i, name_j)] * wi0 * wj0))

    bar_f_phys, *_ = tff.compute_bar_f_asym(sources=sources, params=params, config=config)

    if config.matching == "A":
        channels["V_prime"] = tff.build_vector_channel_rep("V_prime", 1.0, True, params, config)
        for name_i in vec_names:
            ai = a_single[name_i]
            wi0 = channels[name_i].w_zero
            double_terms.append((name_i, "V_prime", ai * wi0))
            double_terms.append(("V_prime", name_i, ai * wi0))
        bar_f_eff = complex(bar_f_phys) if config.include_asymptotic else 0.0j
    elif config.matching == "B":
        sum_reff_a = 0.0j
        for name_i in vec_names:
            ai = a_single[name_i]
            wi0 = channels[name_i].w_zero
            single_terms.append((name_i, ai * wi0))
            sum_reff_a += channels[name_i].r_eff * ai
        bar_f_eff = (complex(bar_f_phys) - 6.0 * sum_reff_a) if config.include_asymptotic else 0.0j
    else:
        raise ValueError(f"Unsupported matching={config.matching!r}")

    f_00 = (
        c_uv
        + sum(coeff for _, _, coeff in double_terms)
        + 2.0 * sum(coeff for _, coeff in single_terms)
    )

    return ComplexSpectralSpec(
        m_a=sources.m_a,
        c_uv=c_uv,
        f_00=f_00,
        a_single=a_single,
        b_double=b_double,
        channels=channels,
        double_terms=tuple(double_terms),
        single_terms=tuple(single_terms),
        bar_f_asym_phys=bar_f_phys,
        bar_f_asym_eff=bar_f_eff,
        s_m=config.s_m,
        matching=config.matching,
        kampf_variant=config.kampf_variant,
    )


def _narrow_pole_rep(name: str, mass: float) -> tff.PropagatorSpectralRep:
    """Create a unit-normalized narrow pole PropagatorSpectralRep P_hat(s) = M^2 / (M^2 - s)."""
    return tff.PropagatorSpectralRep(
        name=name,
        is_narrow=True,
        mass=mass,
        residue=1.0,
        w_zero=1.0,
        r_eff=mass * mass,
        p_disp_zero=1.0 / (mass * mass),
        sum_rule_raw=1.0,
        s_thr=mass * mass,
        x_grid=np.array([mass * mass], dtype=float),
        quad_weights=np.array([1.0], dtype=float),
        im_p_over_pi=np.array([1.0], dtype=float),
        k_disp_weights=np.array([1.0], dtype=float),
    )


def verify_lmdv_partial_fraction_sympy() -> dict[str, sp.Expr | str]:
    """Verify exact partial-fraction identity for the two-vector-multiplet LMD+V OPE piece.

    Checks that
        Delta F^{LMD+V,OPE}(s_1, s_2)
          = (barF_asym / 6) * [-s_1 s_2 (s_1 + s_2) - h_2^{KN} s_1 s_2]
            / [(M_1^2 - s_1)(M_2^2 - s_1)(M_1^2 - s_2)(M_2^2 - s_2)]
    decomposes identically into narrow P_hat_1(s) = M_1^2/(M_1^2 - s) and
    P_hat_2(s) = M_2^2/(M_2^2 - s) single- and double-propagator terms, vanishes at (0, 0)
    and (s_1, 0), and matches +barF_asym / (3 Q^2) as s_1 = s_2 = -Q^2 -> -oo.
    """
    s1, s2, q2 = sp.symbols("s_1 s_2 Q^2", positive=True)
    m1_sq, m2_sq = sp.symbols("M_1^2 M_2^2", positive=True)
    bar_f, h2_kn = sp.symbols("barF_asym h_2", real=True)

    p1_1 = m1_sq / (m1_sq - s1)
    p2_1 = m2_sq / (m2_sq - s1)
    p1_2 = m1_sq / (m1_sq - s2)
    p2_2 = m2_sq / (m2_sq - s2)
    diff_m = m2_sq - m1_sq

    rhs_exact = (bar_f / 6) * (-s1 * s2 * (s1 + s2) - h2_kn * s1 * s2) / (
        (m1_sq - s1) * (m2_sq - s1) * (m1_sq - s2) * (m2_sq - s2)
    )

    pref = bar_f / 6
    single_part = -(pref / diff_m) * ((p1_1 + p1_2) - (p2_1 + p2_2))
    c_11 = pref * (-2 * m1_sq - h2_kn) / (diff_m**2)
    c_12 = pref * (m1_sq + m2_sq + h2_kn) / (diff_m**2)
    c_22 = pref * (-2 * m2_sq - h2_kn) / (diff_m**2)
    double_part = c_11 * p1_1 * p1_2 + c_12 * (p1_1 * p2_2 + p2_1 * p1_2) + c_22 * p2_1 * p2_2

    reconstructed = single_part + double_part
    pf_diff = sp.simplify(rhs_exact - reconstructed)
    at_origin = sp.simplify(reconstructed.subs({s1: 0, s2: 0}))
    singly_virtual = sp.simplify(reconstructed.subs({s2: 0}))
    sym_ope_limit = sp.limit(q2 * reconstructed.subs({s1: -q2, s2: -q2}), q2, sp.oo)

    return {
        "pf_diff": pf_diff,
        "at_origin": at_origin,
        "singly_virtual": singly_virtual,
        "sym_ope_limit": sym_ope_limit,
        "c_11": c_11,
        "c_12": c_12,
        "c_22": c_22,
        "latex": sp.latex(rhs_exact),
    }


def build_vmd_plus_lmdv_ope_spec(
    sources: tff.ALPSourceSolution,
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    config: tff.TFFModelConfig = tff.TFFModelConfig(),
    h2_kn: float = 0.0,
    m1_lmdv: float | None = None,
    m2_lmdv: float | None = None,
) -> ComplexSpectralSpec:
    """Build no-P VMD + two-vector-multiplet LMD+V OPE decomposition (Knecht:2001qf).

    Eliminates P(1300) completely (M_P -> oo at BL) and replaces Messerli:2025rnv Eq. (4.7)
    by the exact partial-fractioned LMD+V OPE piece on (M_1, M_2) = (M_rho, M_{V'}):
        Delta F^{LMD+V,OPE}(s_1, s_2)
          = (barF_asym^a / 6) * [-s_1 s_2 (s_1 + s_2) - h_2^{KN} s_1 s_2]
            / [(M_1^2 - s_1)(M_2^2 - s_1)(M_1^2 - s_2)(M_2^2 - s_2)],
    which vanishes identically at (0, 0) and (s_1, 0) while matching +barF_asym^a / (3 Q^2)
    at s_1 = s_2 = -Q^2 -> -oo.
    """
    no_p = ExcitedPConfig(masses=(math.inf, math.inf, math.inf), widths=(0.0, 0.0, 0.0))
    cfg_no_asym = replace(config, kampf_variant="BL", matching="A", include_asymptotic=False)
    base = build_complex_spectral_spec(sources=sources, params=params, config=cfg_no_asym, excited_p=no_p)

    m1 = params.m_rho if m1_lmdv is None else float(m1_lmdv)
    m2 = params.m_v_prime if m2_lmdv is None else float(m2_lmdv)
    m1_sq = m1 * m1
    m2_sq = m2 * m2
    diff_m = m2_sq - m1_sq
    if abs(diff_m) < 1e-12:
        raise ValueError("LMD+V requires distinct vector-multiplet masses M_1 != M_2")

    channels = dict(base.channels)
    channels["LMDV_1"] = _narrow_pole_rep("LMDV_1", m1)
    channels["LMDV_2"] = _narrow_pole_rep("LMDV_2", m2)

    pref = base.bar_f_asym_phys / 6.0
    double_terms = list(base.double_terms)
    single_terms = list(base.single_terms)

    # Single-propagator pieces: -(pref / diff_m) * [(P_hat_1(s1)+P_hat_1(s2)) - (P_hat_2(s1)+P_hat_2(s2))]
    single_terms.append(("LMDV_1", complex(-pref / diff_m)))
    single_terms.append(("LMDV_2", complex(+pref / diff_m)))

    # Double-propagator pieces
    c_11 = complex(pref * (-2.0 * m1_sq - h2_kn) / (diff_m * diff_m))
    c_12 = complex(pref * (m1_sq + m2_sq + h2_kn) / (diff_m * diff_m))
    c_22 = complex(pref * (-2.0 * m2_sq - h2_kn) / (diff_m * diff_m))
    double_terms.append(("LMDV_1", "LMDV_1", c_11))
    double_terms.append(("LMDV_1", "LMDV_2", c_12))
    double_terms.append(("LMDV_2", "LMDV_1", c_12))
    double_terms.append(("LMDV_2", "LMDV_2", c_22))

    # F(0, 0) is strictly unchanged because Delta F^{LMD+V,OPE}(0, 0) == 0
    f_00 = (
        base.c_uv
        + sum(coeff for _, _, coeff in double_terms)
        + 2.0 * sum(coeff for _, coeff in single_terms)
    )

    return ComplexSpectralSpec(
        m_a=base.m_a,
        c_uv=base.c_uv,
        f_00=f_00,
        a_single=base.a_single,
        b_double=base.b_double,
        channels=channels,
        double_terms=tuple(double_terms),
        single_terms=tuple(single_terms),
        bar_f_asym_phys=base.bar_f_asym_phys,
        bar_f_asym_eff=0.0j,
        s_m=base.s_m,
        matching="LMD+V",
        kampf_variant=f"VMD+LMDV(h2={h2_kn:g})",
    )


def evaluate_complex_tff(
    spec: ComplexSpectralSpec,
    s1: complex | float,
    s2: complex | float,
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    config: tff.TFFModelConfig = tff.TFFModelConfig(),
) -> complex:
    """Evaluate F_{a gamma* gamma*}(s_1, s_2) in GeV^-1 from a ComplexSpectralSpec."""
    phat_1 = {
        name: tff.eval_channel_phat(rep, s1, params=params, config=config)
        for name, rep in spec.channels.items()
    }
    phat_2 = {
        name: tff.eval_channel_phat(rep, s2, params=params, config=config)
        for name, rep in spec.channels.items()
    }

    total = complex(spec.c_uv)
    for ch1, ch2, coeff in spec.double_terms:
        total += coeff * phat_1[ch1] * phat_2[ch2]
    for ch, coeff in spec.single_terms:
        total += coeff * (phat_1[ch] + phat_2[ch])

    if abs(spec.bar_f_asym_eff) > 0.0:
        asym_unit = tff.eval_asymptotic_tff(
            s1=s1,
            s2=s2,
            bar_f_asym=1.0,
            s_m=spec.s_m,
            m_a=spec.m_a,
            n_quad=config.n_quad_asym,
            enforce_guard=config.enforce_analyticity_guard,
        )
        total += spec.bar_f_asym_eff * asym_unit

    return total


def evaluate_complex_loop(
    spec: ComplexSpectralSpec,
    lepton: str | float,
    loop_config: loop.LoopEvalConfig = loop.LoopEvalConfig(),
    backend: loop.PassarinoVeltmanBackend = loop.DEFAULT_PV_BACKEND,
    pair_cache: dict[tuple[str, str], complex] | None = None,
    single_cache: dict[str, complex] | None = None,
    one_d_cache: dict[str, tuple[list[float], list[complex]]] | None = None,
) -> ComplexLoopResult:
    """Linearly propagate complex TFF coefficients through the Passarino-Veltman two-photon loop.

    Reuses precomputed double-channel <K_l^{disp}> and single-channel <K_l^{single}> tables
    across all excited-P mass/width/variant scans at fixed (m_a, lepton, vector-grid).
    """
    if abs(spec.c_uv) > 1e-14:
        raise ValueError(f"Nonzero UV constant residual C_UV = {spec.c_uv}")

    lepton_label, m_l = loop._resolve_lepton_mass(lepton)
    m_a = spec.m_a
    if m_a <= 2.0 * m_l:
        raise ValueError(f"m_a={m_a} GeV is below dilepton threshold 2 m_l={2.0*m_l} GeV")

    q2 = m_a * m_a
    ml2 = m_l * m_l
    sigma_l = math.sqrt(1.0 - 4.0 * ml2 / q2)

    local_pairs = pair_cache if pair_cache is not None else {}
    local_singles = single_cache if single_cache is not None else {}
    local_1d = one_d_cache if one_d_cache is not None else {}

    # Compute L(0, 0) lazily only if a pair integral is not yet cached
    l00: complex | None = None

    m_red_double = 0.0j
    for ch1, ch2, coeff in spec.double_terms:
        if coeff == 0.0:
            continue
        key = (ch1, ch2) if ch1 <= ch2 else (ch2, ch1)
        if key not in local_pairs:
            if l00 is None:
                if isinstance(backend, loop.AnalyticPVBackend):
                    with loop.mp.workdps(backend.dps):
                        q2m, mlm = loop.mp.mpf(q2), loop.mp.mpf(m_l)
                        l00 = complex(
                            (q2m / 2)
                            * loop._c0_mp_core(mlm**2, mlm**2, q2m, loop.mp.mpf("0"), mlm**2, loop.mp.mpf("0"))
                        )
                else:
                    l00 = (0.5 * q2) * backend.c0(ml2, ml2, q2, 0.0, ml2, 0.0)
            if ch1 not in local_1d:
                local_1d[ch1] = loop._precompute_channel_1d(q2, m_l, spec.channels[ch1], backend)
            if ch2 not in local_1d:
                local_1d[ch2] = loop._precompute_channel_1d(q2, m_l, spec.channels[ch2], backend)
            b0_1, lx0_1 = local_1d[ch1]
            b0_2, lx0_2 = local_1d[ch2]
            local_pairs[key] = loop._contract_double_channel_pair(
                q2, m_l, spec.channels[ch1], spec.channels[ch2], b0_1, lx0_1, b0_2, lx0_2, l00, backend
            )
        m_red_double += coeff * local_pairs[key]

    m_red_single = 0.0j
    for ch, coeff in spec.single_terms:
        if coeff == 0.0:
            continue
        if ch not in local_singles:
            rep = spec.channels[ch]
            val = 0.0j
            for x_raw, w_raw in zip(rep.x_grid, rep.k_disp_weights):
                val += float(w_raw) * loop.eval_k_single(q2, m_l, float(x_raw), backend=backend)
            local_singles[ch] = val
        m_red_single += 2.0 * coeff * local_singles[ch]

    if abs(spec.bar_f_asym_eff) > 0.0:
        asym_unit = loop.eval_asymptotic_loop_unit(
            m_a=m_a,
            m_l=m_l,
            s_m=spec.s_m,
            v_max=loop_config.asym_v_max,
            handoff_ratio=loop_config.asym_handoff_ratio,
            n_v=loop_config.asym_n_v,
            n_t=loop_config.asym_n_t,
            n_u=loop_config.asym_n_u,
            backend=backend,
        )
        m_red_asym = spec.bar_f_asym_eff * asym_unit
    else:
        m_red_asym = 0.0j

    m_red = m_red_double + m_red_single + m_red_asym
    g_l_tff = 2.0 * (loop.ALPHA_QED**2) * m_l * m_red
    gamma_ll = (m_a * sigma_l / (8.0 * math.pi)) * (abs(g_l_tff) ** 2)
    gamma_gg = (math.pi * (loop.ALPHA_QED**2) * (m_a**3) / 4.0) * (abs(spec.f_00) ** 2)
    a_red = (m_red / spec.f_00) if abs(spec.f_00) > loop_config.f00_zero_tol else None

    return ComplexLoopResult(
        m_a=m_a,
        lepton=lepton_label,
        m_l=m_l,
        sigma_l=sigma_l,
        f_00=spec.f_00,
        m_red=m_red,
        m_red_double=m_red_double,
        m_red_single=m_red_single,
        m_red_asym=m_red_asym,
        a_red=a_red,
        gamma_ll_GeV=gamma_ll,
        gamma_gg_GeV=gamma_gg,
    )


# ---------------------------------------------------------------------------
# 2. Structured audit drivers
# ---------------------------------------------------------------------------

def _baseline_compact_config(
    m_a: float,
    kampf_variant: str = "BL",
    loop_config: loop.LoopEvalConfig = loop.LoopEvalConfig(),
) -> tff.TFFModelConfig:
    base = replace(loop.default_gluophilic_tff_config(m_a), kampf_variant=kampf_variant)
    return loop._with_compact_quadrature(base, loop_config)


def _rel_pct_complex(val: complex, ref: complex) -> float:
    """Signed relative change in |val| vs |ref| (in %) or magnitude shift when complex."""
    if abs(ref) == 0.0:
        return 0.0
    return 100.0 * (abs(val) - abs(ref)) / abs(ref)


def _rel_pct_real(val: float, ref: float) -> float:
    if ref == 0.0:
        return 0.0
    return 100.0 * (val - ref) / ref


def _max_rel_mag_pct(vals: list[complex], ref: complex) -> float:
    if abs(ref) == 0.0:
        return 0.0
    return max(100.0 * abs(v - ref) / abs(ref) for v in vals)


def run_full_audit(
    masses: tuple[float, ...] = BENCHMARK_MASSES_GEV,
    f_a: float = GLUOPHILIC_F_A_GEV,
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    loop_config: loop.LoopEvalConfig = loop.LoopEvalConfig(),
    backend: loop.PassarinoVeltmanBackend = loop.DEFAULT_PV_BACKEND,
) -> dict[str, object]:
    """Execute all four sensitivity audits sharing PV pair caches per (m_a, lepton)."""
    couplings = tff.gluophilic_couplings(c_g=1.0, f_a=f_a)
    virt_points = ((0.0, 0.0), (-1.0, -1.0), (-4.0, -4.0))

    degenerate_mp_rows: dict[str, list[dict[str, object]]] = {"BL": [], "BL_fit": []}
    channel_split_rows: list[dict[str, object]] = []
    no_p_comparison_rows: list[dict[str, object]] = []

    for m_a in masses:
        sources = tff.solve_nomixing_u3_sources(m_a=m_a, couplings=couplings, params=params)
        cfg_bl = _baseline_compact_config(m_a, "BL", loop_config)
        cfg_blfit = _baseline_compact_config(m_a, "BL_fit", loop_config)

        # Shared PV caches for this m_a (channels rho, omega, phi, V_prime, LMDV_1, LMDV_2 are identical across P scans)
        pair_caches: dict[str, dict[tuple[str, str], complex]] = {"e": {}, "mu": {}}
        single_caches: dict[str, dict[str, complex]] = {"e": {}, "mu": {}}
        one_d_caches: dict[str, dict[str, tuple[list[float], list[complex]]]] = {"e": {}, "mu": {}}

        def eval_point(spec: ComplexSpectralSpec, cfg_eval: tff.TFFModelConfig) -> dict[str, object]:
            tff_vals = {
                pt: evaluate_complex_tff(spec, pt[0], pt[1], params=params, config=cfg_eval)
                for pt in virt_points
            }
            res_e = evaluate_complex_loop(
                spec,
                "e",
                loop_config=loop_config,
                backend=backend,
                pair_cache=pair_caches["e"],
                single_cache=single_caches["e"],
                one_d_cache=one_d_caches["e"],
            )
            res_mu: ComplexLoopResult | None = None
            if m_a > 2.0 * loop.MUON_MASS_GEV:
                res_mu = evaluate_complex_loop(
                    spec,
                    "mu",
                    loop_config=loop_config,
                    backend=backend,
                    pair_cache=pair_caches["mu"],
                    single_cache=single_caches["mu"],
                    one_d_cache=one_d_caches["mu"],
                )
            return {"tff": tff_vals, "e": res_e, "mu": res_mu}

        # --- Part 1: Degenerate M_P in {1.20, 1.30, 1.40} GeV for BL and BL_fit ---
        bl_ref_out: dict[str, object] | None = None
        for variant, cfg_v in (("BL", cfg_bl), ("BL_fit", cfg_blfit)):
            by_mp: dict[float, dict[str, object]] = {}
            for m_p in (1.20, 1.30, 1.40):
                ep = ExcitedPConfig(masses=(m_p, m_p, m_p), widths=(0.0, 0.0, 0.0), basis="flavor")
                spec = build_complex_spectral_spec(sources, params=params, config=cfg_v, excited_p=ep)
                by_mp[m_p] = eval_point(spec, cfg_v)
            if variant == "BL":
                bl_ref_out = by_mp[1.30]
            degenerate_mp_rows[variant].append({"m_a": m_a, "by_mp": by_mp})

        assert bl_ref_out is not None

        # --- Part 2: Channel-split (pi(1300) vs eta(1295) vs eta(1475)) and finite widths ---
        # Flavor basis reference: pi(1300) at (1.30, 0.0), eta(1295) at (1.294, 0.055), eta(1475) at (1.476, 0.090)
        ep_flav_ref = ExcitedPConfig(
            masses=(M_PI_1300_CENTRAL, M_ETA_1295_PDG, M_ETA_1475_PDG),
            widths=(0.0, GAMMA_ETA_1295_PDG, GAMMA_ETA_1475_PDG),
            basis="flavor",
        )
        out_flav_ref = eval_point(
            build_complex_spectral_spec(sources, params=params, config=cfg_bl, excited_p=ep_flav_ref),
            cfg_bl,
        )

        # Vary ONLY pi(1300) mass [1.20, 1.40] and width {0, 0.2, 0.4, 0.6} in flavor basis
        pi1300_mass_flav: dict[float, dict[str, object]] = {}
        for m_pi_p in (1.20, 1.30, 1.40):
            ep = ExcitedPConfig(
                masses=(m_pi_p, M_ETA_1295_PDG, M_ETA_1475_PDG),
                widths=(0.0, GAMMA_ETA_1295_PDG, GAMMA_ETA_1475_PDG),
                basis="flavor",
            )
            pi1300_mass_flav[m_pi_p] = eval_point(
                build_complex_spectral_spec(sources, params=params, config=cfg_bl, excited_p=ep),
                cfg_bl,
            )

        pi1300_width_flav: dict[float, dict[str, object]] = {}
        for g_pi_p in (0.0, 0.2, 0.4, 0.6):
            ep = ExcitedPConfig(
                masses=(M_PI_1300_CENTRAL, M_ETA_1295_PDG, M_ETA_1475_PDG),
                widths=(g_pi_p, GAMMA_ETA_1295_PDG, GAMMA_ETA_1475_PDG),
                basis="flavor",
            )
            pi1300_width_flav[g_pi_p] = eval_point(
                build_complex_spectral_spec(sources, params=params, config=cfg_bl, excited_p=ep),
                cfg_bl,
            )

        # Also check SU(3) octet/singlet basis (both octet=1295/singlet=1475 and swapped)
        ep_su3_8_1295 = ExcitedPConfig(
            masses=(M_PI_1300_CENTRAL, M_ETA_1295_PDG, M_ETA_1475_PDG),
            widths=(0.4, GAMMA_ETA_1295_PDG, GAMMA_ETA_1475_PDG),
            basis="su3",
        )
        ep_su3_8_1475 = ExcitedPConfig(
            masses=(M_PI_1300_CENTRAL, M_ETA_1475_PDG, M_ETA_1295_PDG),
            widths=(0.4, GAMMA_ETA_1475_PDG, GAMMA_ETA_1295_PDG),
            basis="su3",
        )
        ep_su3_ref = ExcitedPConfig(
            masses=(M_PI_1300_CENTRAL, M_ETA_1295_PDG, M_ETA_1475_PDG),
            widths=(0.0, GAMMA_ETA_1295_PDG, GAMMA_ETA_1475_PDG),
            basis="su3",
        )
        out_su3_ref = eval_point(
            build_complex_spectral_spec(sources, params=params, config=cfg_bl, excited_p=ep_su3_ref),
            cfg_bl,
        )
        out_su3_8_1295 = eval_point(
            build_complex_spectral_spec(sources, params=params, config=cfg_bl, excited_p=ep_su3_8_1295),
            cfg_bl,
        )
        out_su3_8_1475 = eval_point(
            build_complex_spectral_spec(sources, params=params, config=cfg_bl, excited_p=ep_su3_8_1475),
            cfg_bl,
        )

        # Worst-case degenerate width Gamma_P in {0, 0.2, 0.4, 0.6} across all 3 channels (BL and BL_fit)
        deg_width_bl: dict[float, dict[str, object]] = {}
        deg_width_blfit: dict[float, dict[str, object]] = {}
        for g_all in (0.0, 0.2, 0.4, 0.6):
            ep = ExcitedPConfig(masses=(1.30, 1.30, 1.30), widths=(g_all, g_all, g_all), basis="flavor")
            deg_width_bl[g_all] = eval_point(
                build_complex_spectral_spec(sources, params=params, config=cfg_bl, excited_p=ep),
                cfg_bl,
            )
            deg_width_blfit[g_all] = eval_point(
                build_complex_spectral_spec(sources, params=params, config=cfg_blfit, excited_p=ep),
                cfg_blfit,
            )

        # Diagnostics on tr(T_{P_k} Y_a) channel weights
        tr_tp_y = tuple(float(np.sum(gen * sources.y_a_diag)) for gen in FLAVOR_EXCITED_P_GENERATORS)

        channel_split_rows.append(
            {
                "m_a": m_a,
                "tr_tp_y": tr_tp_y,
                "bl_deg_ref": bl_ref_out,
                "flav_ref": out_flav_ref,
                "pi1300_mass_flav": pi1300_mass_flav,
                "pi1300_width_flav": pi1300_width_flav,
                "su3_ref": out_su3_ref,
                "su3_8_1295_g04": out_su3_8_1295,
                "su3_8_1475_g04": out_su3_8_1475,
                "deg_width_bl": deg_width_bl,
                "deg_width_blfit": deg_width_blfit,
            }
        )

        # --- Part 3: No excited P (M_P -> oo) + 2-vector-multiplet LMD+V comparison ---
        ep_inf = ExcitedPConfig(masses=(math.inf, math.inf, math.inf), widths=(0.0, 0.0, 0.0))
        out_no_p_bl = eval_point(
            build_complex_spectral_spec(sources, params=params, config=cfg_bl, excited_p=ep_inf),
            cfg_bl,
        )
        out_no_p_blfit = eval_point(
            build_complex_spectral_spec(sources, params=params, config=cfg_blfit, excited_p=ep_inf),
            cfg_blfit,
        )
        cfg_lmd = _baseline_compact_config(m_a, "LMD", loop_config)
        out_lmd = eval_point(
            build_complex_spectral_spec(sources, params=params, config=cfg_lmd, excited_p=ep_inf),
            cfg_lmd,
        )
        spec_lmdv_0 = build_vmd_plus_lmdv_ope_spec(sources, params=params, config=cfg_bl, h2_kn=0.0)
        spec_lmdv_m10 = build_vmd_plus_lmdv_ope_spec(sources, params=params, config=cfg_bl, h2_kn=-10.0)
        out_lmdv_0 = eval_point(spec_lmdv_0, cfg_bl)
        out_lmdv_m10 = eval_point(spec_lmdv_m10, cfg_bl)

        no_p_comparison_rows.append(
            {
                "m_a": m_a,
                "bl_130": bl_ref_out,
                "no_p_bl": out_no_p_bl,
                "no_p_blfit": out_no_p_blfit,
                "lmd": out_lmd,
                "vmd_lmdv_h2_0": out_lmdv_0,
                "vmd_lmdv_h2_m10": out_lmdv_m10,
            }
        )

    # --- Part 4: Neutral-meson pole-residue benchmarks (pi^0, eta, eta') vs Messerli:2025rnv Table 2 ---
    pole_modes = (("pi0", "e"), ("eta", "e"), ("eta", "mu"), ("etap", "e"), ("etap", "mu"))
    pole_rows: list[dict[str, object]] = []
    pole_pair_cache: dict[tuple[str, str], dict[tuple[str, str], complex]] = {}
    pole_single_cache: dict[tuple[str, str], dict[str, complex]] = {}
    pole_1d_cache: dict[tuple[str, str], dict[str, tuple[list[float], list[complex]]]] = {}

    for meson, lep in pole_modes:
        m_p_meson, prof = tff.meson_pole_source_profile(meson, params=params)
        cfg_pole = loop._with_compact_quadrature(
            tff.TFFModelConfig(
                kampf_variant="BL",
                matching="A",
                rho_mode="dispersive",
                isoscalar_mode="narrow",
                s_m=1.5,
            ),
            loop_config,
        )
        key_ml = (meson, lep)
        pole_pair_cache[key_ml] = {}
        pole_single_cache[key_ml] = {}
        pole_1d_cache[key_ml] = {}

        def eval_pole_variant(spec_p: ComplexSpectralSpec) -> dict[str, object]:
            tffs = {
                pt: evaluate_complex_tff(spec_p, pt[0], pt[1], params=params, config=cfg_pole)
                for pt in virt_points
            }
            lres = evaluate_complex_loop(
                spec_p,
                lep,
                loop_config=loop_config,
                backend=backend,
                pair_cache=pole_pair_cache[key_ml],
                single_cache=pole_single_cache[key_ml],
                one_d_cache=pole_1d_cache[key_ml],
            )
            return {"tff": tffs, "loop": lres}

        variants_p: dict[str, dict[str, object]] = {}
        for label, ep_cfg in (
            ("BL_1.30", ExcitedPConfig((1.30, 1.30, 1.30), (0.0, 0.0, 0.0), "flavor")),
            ("BL_1.20", ExcitedPConfig((1.20, 1.20, 1.20), (0.0, 0.0, 0.0), "flavor")),
            ("BL_1.40", ExcitedPConfig((1.40, 1.40, 1.40), (0.0, 0.0, 0.0), "flavor")),
            (
                "BL_phys_split",
                ExcitedPConfig(
                    (M_PI_1300_CENTRAL, M_ETA_1295_PDG, M_ETA_1475_PDG),
                    (0.40, GAMMA_ETA_1295_PDG, GAMMA_ETA_1475_PDG),
                    "flavor",
                ),
            ),
            ("BL_deg_G0.6", ExcitedPConfig((1.30, 1.30, 1.30), (0.60, 0.60, 0.60), "flavor")),
            ("NoP_BL", ExcitedPConfig((math.inf, math.inf, math.inf), (0.0, 0.0, 0.0), "flavor")),
        ):
            variants_p[label] = eval_pole_variant(
                build_complex_spectral_spec(prof, params=params, config=cfg_pole, excited_p=ep_cfg)
            )
        variants_p["VMD_LMDV_0"] = eval_pole_variant(
            build_vmd_plus_lmdv_ope_spec(prof, params=params, config=cfg_pole, h2_kn=0.0)
        )
        variants_p["VMD_LMDV_m10"] = eval_pole_variant(
            build_vmd_plus_lmdv_ope_spec(prof, params=params, config=cfg_pole, h2_kn=-10.0)
        )
        pole_rows.append({"meson": meson, "lepton": lep, "m_p": m_p_meson, "variants": variants_p})

    return {
        "degenerate_mp": degenerate_mp_rows,
        "channel_split": channel_split_rows,
        "no_p_comparison": no_p_comparison_rows,
        "pole_rows": pole_rows,
    }


# ---------------------------------------------------------------------------
# 3. Deterministic formatted report
# ---------------------------------------------------------------------------

def print_audit_report(audit: dict[str, object]) -> None:
    """Print full quantitative tables for all four audit sections."""
    print("=== Excited Pseudoscalar P(1300) Sensitivity & Decoupling Audit ===")
    print("Purely gluophilic ALP: c_G = 1, c_q^{AP} = c_gamma = 0 at mu_had, f_a = 1 TeV.")
    print("Baseline: Kampf:2011ty BL (delta_BL = delta_A = 0), Prescription A (M_{V'} = 1.45 GeV),")
    print("          dispersive rho, narrow/dressed omega & phi (threshold 0.75 GeV), s_m = 1.5 GeV^2.\n")

    # 1. Degenerate M_P in {1.20, 1.30, 1.40} GeV
    deg = audit["degenerate_mp"]
    assert isinstance(deg, dict)
    for variant in ("BL", "BL_fit"):
        print(f"--- 1. Degenerate M_P variation (1.20, 1.30, 1.40 GeV) | kampf_variant = '{variant}' ---")
        print(
            f"{'m_a':>5s} | {'dF(0,0)%':>9s} {'dF(-1,-1)%':>11s} {'dF(-4,-4)%':>11s} | "
            f"{'dG_ee(1.2)%':>11s} {'dG_ee(1.4)%':>11s} | {'dG_mm(1.2)%':>11s} {'dG_mm(1.4)%':>11s}"
        )
        for row in deg[variant]:
            m_a = float(row["m_a"])
            by_mp = row["by_mp"]
            ref = by_mp[1.30]
            lo = by_mp[1.20]
            hi = by_mp[1.40]
            df00 = max(abs(_rel_pct_complex(lo["tff"][(0.0, 0.0)], ref["tff"][(0.0, 0.0)])),
                       abs(_rel_pct_complex(hi["tff"][(0.0, 0.0)], ref["tff"][(0.0, 0.0)])))
            df11 = max(abs(_rel_pct_complex(lo["tff"][(-1.0, -1.0)], ref["tff"][(-1.0, -1.0)])),
                       abs(_rel_pct_complex(hi["tff"][(-1.0, -1.0)], ref["tff"][(-1.0, -1.0)])))
            df44 = max(abs(_rel_pct_complex(lo["tff"][(-4.0, -4.0)], ref["tff"][(-4.0, -4.0)])),
                       abs(_rel_pct_complex(hi["tff"][(-4.0, -4.0)], ref["tff"][(-4.0, -4.0)])))
            dge_lo = _rel_pct_real(lo["e"].gamma_ll_GeV, ref["e"].gamma_ll_GeV)
            dge_hi = _rel_pct_real(hi["e"].gamma_ll_GeV, ref["e"].gamma_ll_GeV)
            if ref["mu"] is not None:
                dgm_lo = f"{_rel_pct_real(lo['mu'].gamma_ll_GeV, ref['mu'].gamma_ll_GeV):+11.4f}"
                dgm_hi = f"{_rel_pct_real(hi['mu'].gamma_ll_GeV, ref['mu'].gamma_ll_GeV):+11.4f}"
            else:
                dgm_lo = f"{'---':>11s}"
                dgm_hi = f"{'---':>11s}"
            print(
                f"{m_a:5.2f} | {df00:9.4f} {df11:11.4f} {df44:11.4f} | "
                f"{dge_lo:+11.4f} {dge_hi:+11.4f} | {dgm_lo} {dgm_hi}"
            )
        print()

    # 2. Channel-split (isolated pi(1300) vs eta(1295)/eta(1475) and finite widths)
    cs_rows = audit["channel_split"]
    assert isinstance(cs_rows, list)
    print("--- 2a. Isolated pi(1300) sensitivity (holding eta(1295)=1.294/0.055, eta(1475)=1.476/0.090 GeV; BL, flavor basis) ---")
    print(
        f"{'m_a':>5s} | {'|tr(T_pi Y)/tr(T_s Y)|':>22s} | "
        f"{'max dG_ee(M_pi)%':>16s} {'max dG_ee(G_pi)%':>16s} | "
        f"{'max dG_mm(M_pi)%':>16s} {'max dG_mm(G_pi)%':>16s} | {'max d|F(-1,-1)|%':>16s}"
    )
    for row in cs_rows:
        m_a = float(row["m_a"])
        tr_pi, _tr_n, tr_s = row["tr_tp_y"]
        ratio_iso = abs(tr_pi / tr_s) if abs(tr_s) > 0 else 0.0
        fref = row["flav_ref"]
        dge_m = max(
            abs(_rel_pct_real(row["pi1300_mass_flav"][mp_v]["e"].gamma_ll_GeV, fref["e"].gamma_ll_GeV))
            for mp_v in (1.20, 1.40)
        )
        dge_g = max(
            abs(_rel_pct_real(row["pi1300_width_flav"][gp_v]["e"].gamma_ll_GeV, fref["e"].gamma_ll_GeV))
            for gp_v in (0.2, 0.4, 0.6)
        )
        if fref["mu"] is not None:
            dgm_m_str = f"{max(abs(_rel_pct_real(row['pi1300_mass_flav'][mp_v]['mu'].gamma_ll_GeV, fref['mu'].gamma_ll_GeV)) for mp_v in (1.20, 1.40)):16.6f}"
            dgm_g_str = f"{max(abs(_rel_pct_real(row['pi1300_width_flav'][gp_v]['mu'].gamma_ll_GeV, fref['mu'].gamma_ll_GeV)) for gp_v in (0.2, 0.4, 0.6)):16.6f}"
        else:
            dgm_m_str = f"{'---':>16s}"
            dgm_g_str = f"{'---':>16s}"
        df11_pi = max(
            _max_rel_mag_pct(
                [row["pi1300_mass_flav"][mp_v]["tff"][(-1.0, -1.0)] for mp_v in (1.20, 1.40)],
                fref["tff"][(-1.0, -1.0)],
            ),
            _max_rel_mag_pct(
                [row["pi1300_width_flav"][gp_v]["tff"][(-1.0, -1.0)] for gp_v in (0.2, 0.4, 0.6)],
                fref["tff"][(-1.0, -1.0)],
            ),
        )
        print(
            f"{m_a:5.2f} | {ratio_iso:22.4e} | "
            f"{dge_m:16.6f} {dge_g:16.6f} | {dgm_m_str} {dgm_g_str} | {df11_pi:16.6f}"
        )
    print()

    print("--- 2b. Physical-split (flavor vs SU(3) basis, Gamma_pi=0.4) & degenerate width Gamma_P in {0.2, 0.4, 0.6} GeV ---")
    print(
        f"{'m_a':>5s} | {'FlavSplit e%':>12s} {'FlavSplit m%':>12s} {'SU3(8=1295) e%':>14s} {'SU3(8=1475) e%':>14s}"
    )
    for row in cs_rows:
        m_a = float(row["m_a"])
        bref = row["bl_deg_ref"]
        flav_04 = row["pi1300_width_flav"][0.4]
        df_e = _rel_pct_real(flav_04["e"].gamma_ll_GeV, bref["e"].gamma_ll_GeV)
        df_m = (
            f"{_rel_pct_real(flav_04['mu'].gamma_ll_GeV, bref['mu'].gamma_ll_GeV):+12.4f}"
            if bref["mu"] is not None
            else f"{'---':>12s}"
        )
        ds1_e = _rel_pct_real(row["su3_8_1295_g04"]["e"].gamma_ll_GeV, bref["e"].gamma_ll_GeV)
        ds2_e = _rel_pct_real(row["su3_8_1475_g04"]["e"].gamma_ll_GeV, bref["e"].gamma_ll_GeV)
        print(f"{m_a:5.2f} | {df_e:+12.4f} {df_m} {ds1_e:+14.4f} {ds2_e:+14.4f}")

    print("\n  Worst-case degenerate width Gamma_P in {0.2, 0.4, 0.6} GeV across all 3 channels (BL; vs Gamma_P = 0):")
    print(
        f"  {'m_a':>5s} | {'e(0.2)%':>9s} {'e(0.4)%':>9s} {'e(0.6)%':>9s} | "
        f"{'m(0.2)%':>9s} {'m(0.4)%':>9s} {'m(0.6)%':>9s} | {'d|F11|(0.6)%':>12s} {'BLfit e(0.6)%':>13s}"
    )
    for row in cs_rows:
        m_a = float(row["m_a"])
        bref = row["bl_deg_ref"]
        dw = row["deg_width_bl"]
        dwf = row["deg_width_blfit"]
        e_vals = [_rel_pct_real(dw[g]["e"].gamma_ll_GeV, bref["e"].gamma_ll_GeV) for g in (0.2, 0.4, 0.6)]
        if bref["mu"] is not None:
            m_strs = [f"{_rel_pct_real(dw[g]['mu'].gamma_ll_GeV, bref['mu'].gamma_ll_GeV):+9.4f}" for g in (0.2, 0.4, 0.6)]
        else:
            m_strs = [f"{'---':>9s}"] * 3
        df11_g06 = _max_rel_mag_pct([dw[0.6]["tff"][(-1.0, -1.0)]], bref["tff"][(-1.0, -1.0)])
        blfit_e06 = _rel_pct_real(dwf[0.6]["e"].gamma_ll_GeV, dwf[0.0]["e"].gamma_ll_GeV)
        print(
            f"  {m_a:5.2f} | {e_vals[0]:+9.4f} {e_vals[1]:+9.4f} {e_vals[2]:+9.4f} | "
            f"{m_strs[0]} {m_strs[1]} {m_strs[2]} | {df11_g06:12.4f} {blfit_e06:+13.4f}"
        )
    print()

    # 3. Comparison with NO excited P (M_P -> oo) and 2-vector-multiplet LMD+V
    nop_rows = audit["no_p_comparison"]
    assert isinstance(nop_rows, list)
    print("--- 3. Removing P(1300) (M_P -> oo) & 2-vector-multiplet LMD+V vs Baseline BL (M_P = 1.30 GeV) ---")
    print("  (a) Shifts on TFF F(0,0), F(-1,-1), F(-4,-4) [%] for M_P -> oo (BL) and VMD+LMDV(h2=0 / -10):")
    print(
        f"  {'m_a':>5s} | {'NoP dF00%':>10s} {'NoP dF11%':>10s} {'NoP dF44%':>10s} | "
        f"{'LMDV0 dF11%':>11s} {'LMDV0 dF44%':>11s} | {'LMDV-10 dF11%':>13s} {'LMDV-10 dF44%':>13s}"
    )
    for row in nop_rows:
        m_a = float(row["m_a"])
        r0 = row["bl_130"]["tff"]
        rn = row["no_p_bl"]["tff"]
        rl0 = row["vmd_lmdv_h2_0"]["tff"]
        rlm = row["vmd_lmdv_h2_m10"]["tff"]
        print(
            f"  {m_a:5.2f} | "
            f"{_rel_pct_complex(rn[(0.0,0.0)], r0[(0.0,0.0)]):+10.4f} "
            f"{_rel_pct_complex(rn[(-1.0,-1.0)], r0[(-1.0,-1.0)]):+10.4f} "
            f"{_rel_pct_complex(rn[(-4.0,-4.0)], r0[(-4.0,-4.0)]):+10.4f} | "
            f"{_rel_pct_complex(rl0[(-1.0,-1.0)], r0[(-1.0,-1.0)]):+11.4f} "
            f"{_rel_pct_complex(rl0[(-4.0,-4.0)], r0[(-4.0,-4.0)]):+11.4f} | "
            f"{_rel_pct_complex(rlm[(-1.0,-1.0)], r0[(-1.0,-1.0)]):+13.4f} "
            f"{_rel_pct_complex(rlm[(-4.0,-4.0)], r0[(-4.0,-4.0)]):+13.4f}"
        )

    print("\n  (b) Shifts on Gamma(a -> e+e-) and Gamma(a -> mu+mu-) [%] vs Baseline BL (M_P = 1.30 GeV):")
    print(
        f"  {'m_a':>5s} | {'NoP(BL) e%':>10s} {'NoP(BL) m%':>10s} | "
        f"{'LMDV(0) e%':>10s} {'LMDV(0) m%':>10s} | "
        f"{'LMDV(-10) e%':>12s} {'LMDV(-10) m%':>12s} | {'LMD e%':>9s} {'LMD m%':>9s}"
    )
    for row in nop_rows:
        m_a = float(row["m_a"])
        r0 = row["bl_130"]
        ge0 = r0["e"].gamma_ll_GeV
        gm0 = r0["mu"].gamma_ll_GeV if r0["mu"] is not None else None
        def fmt_m(key: str, width: int) -> str:
            if gm0 is None:
                return f"{'---':>{width}s}"
            return f"{_rel_pct_real(row[key]['mu'].gamma_ll_GeV, gm0):+{width}.4f}"

        print(
            f"  {m_a:5.2f} | "
            f"{_rel_pct_real(row['no_p_bl']['e'].gamma_ll_GeV, ge0):+10.4f} {fmt_m('no_p_bl', 10)} | "
            f"{_rel_pct_real(row['vmd_lmdv_h2_0']['e'].gamma_ll_GeV, ge0):+10.4f} {fmt_m('vmd_lmdv_h2_0', 10)} | "
            f"{_rel_pct_real(row['vmd_lmdv_h2_m10']['e'].gamma_ll_GeV, ge0):+12.4f} {fmt_m('vmd_lmdv_h2_m10', 12)} | "
            f"{_rel_pct_real(row['lmd']['e'].gamma_ll_GeV, ge0):+9.3f} {fmt_m('lmd', 9)}"
        )
    print()

    # 4. Neutral-meson pole-residue comparison vs Messerli:2025rnv Table 2
    pole_rows = audit["pole_rows"]
    assert isinstance(pole_rows, list)
    pole_refs = {
        ("pi0", "e"): "+10.11(10) - 17.52j",
        ("eta", "e"): "+31.25(15) - 21.84j*",
        ("eta", "mu"): "-1.21(10) - 5.45j*",
        ("etap", "e"): "+46.76(24) - 18.87j",
        ("etap", "mu"): "+3.11(13) - 5.63j",
    }
    print("--- 4. Neutral-meson pole-residue reduced amplitudes A_l vs Messerli:2025rnv Table 2 ---")
    print(
        f"{'Mode':12s} | {'BL(1.30)':>19s} | {'BL(1.20..1.40) dRe':>18s} | {'BL(G=0.6)':>19s} | "
        f"{'NoP (M_P->oo)':>19s} | {'VMD+LMDV(0)':>19s} | {'Messerli:2025rnv':>20s}"
    )
    for prow in pole_rows:
        meson = str(prow["meson"])
        lep = str(prow["lepton"])
        vs = prow["variants"]
        a_130 = vs["BL_1.30"]["loop"].a_red
        a_120 = vs["BL_1.20"]["loop"].a_red
        a_140 = vs["BL_1.40"]["loop"].a_red
        a_g06 = vs["BL_deg_G0.6"]["loop"].a_red
        a_nop = vs["NoP_BL"]["loop"].a_red
        a_lv0 = vs["VMD_LMDV_0"]["loop"].a_red
        dre_mp = max(abs(a_120.real - a_130.real), abs(a_140.real - a_130.real))
        print(
            f"{meson + '->' + lep + lep:12s} | "
            f"{a_130.real:+8.4f}{a_130.imag:+9.4f}j | "
            f"{dre_mp:18.5f} | "
            f"{a_g06.real:+8.4f}{a_g06.imag:+9.4f}j | "
            f"{a_nop.real:+8.4f}{a_nop.imag:+9.4f}j | "
            f"{a_lv0.real:+8.4f}{a_lv0.imag:+9.4f}j | "
            f"{pole_refs[(meson, lep)]:>20s}"
        )

    print("\n  Pole-residue F_P(0,0) and F_P(-1,-1) [GeV^-1] (BL 1.30 vs NoP M_P->oo vs VMD+LMDV(0)):")
    seen_mesons: set[str] = set()
    for prow in pole_rows:
        meson = str(prow["meson"])
        if meson in seen_mesons:
            continue
        seen_mesons.add(meson)
        vs = prow["variants"]
        f00_130 = vs["BL_1.30"]["tff"][(0.0, 0.0)].real
        f00_nop = vs["NoP_BL"]["tff"][(0.0, 0.0)].real
        f11_130 = vs["BL_1.30"]["tff"][(-1.0, -1.0)].real
        f11_nop = vs["NoP_BL"]["tff"][(-1.0, -1.0)].real
        f11_lv0 = vs["VMD_LMDV_0"]["tff"][(-1.0, -1.0)].real
        print(
            f"  {meson:5s}: F(0,0) = {f00_130:.5f} (BL1.30) vs {f00_nop:.5f} (NoP, {_rel_pct_real(f00_nop, f00_130):+.3f}%) | "
            f"F(-1,-1) = {f11_130:.5f} (BL1.30) vs {f11_nop:.5f} (NoP, {_rel_pct_real(f11_nop, f11_130):+.3f}%) "
            f"vs {f11_lv0:.5f} (LMDV0, {_rel_pct_real(f11_lv0, f11_130):+.3f}%)"
        )


# ---------------------------------------------------------------------------
# 4. Fast deterministic unit test suite (--test -v)
# ---------------------------------------------------------------------------

class TestExcitedPseudoscalarSensitivity(unittest.TestCase):
    """Fast unit tests (< 15 s) validating complex P propagation, limits, and LMD+V identities."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.params = tff.ALPTFFParameters()
        cls.backend = loop.DEFAULT_PV_BACKEND
        cls.loop_cfg = loop.LoopEvalConfig()
        cls.couplings = tff.gluophilic_couplings(c_g=1.0, f_a=GLUOPHILIC_F_A_GEV)

    def test_exact_agreement_with_library_at_zero_width(self) -> None:
        for m_a, lep, variant in ((0.40, "mu", "BL"), (0.85, "e", "BL_fit")):
            cfg = _baseline_compact_config(m_a, variant, self.loop_cfg)
            sources = tff.solve_nomixing_u3_sources(m_a, self.couplings, self.params)
            ref_decomp = tff.spectral_decomposition_from_sources(sources, self.params, cfg)
            ref_loop = loop.evaluate_loop_from_decomposition(ref_decomp, lep, self.loop_cfg, self.backend)

            ep = ExcitedPConfig(masses=(1.30, 1.30, 1.30), widths=(0.0, 0.0, 0.0), basis="su3")
            spec = build_complex_spectral_spec(sources, self.params, cfg, ep)
            test_loop = evaluate_complex_loop(spec, lep, self.loop_cfg, self.backend)

            for s1, s2 in ((0.0, 0.0), (-1.0, -1.0), (-4.0, -4.0)):
                f_ref = tff.evaluate_tff_from_decomposition(ref_decomp, s1, s2, self.params, cfg)
                f_tst = evaluate_complex_tff(spec, s1, s2, self.params, cfg)
                self.assertAlmostEqual(f_tst.real, f_ref.real, delta=1e-14 * max(1.0, abs(f_ref)))
                self.assertAlmostEqual(f_tst.imag, f_ref.imag, delta=1e-14 * max(1.0, abs(f_ref)))

            self.assertAlmostEqual(test_loop.m_red.real, ref_loop.m_red.real, delta=1e-14 * abs(ref_loop.m_red))
            self.assertAlmostEqual(test_loop.m_red.imag, ref_loop.m_red.imag, delta=1e-14 * abs(ref_loop.m_red))
            self.assertAlmostEqual(test_loop.gamma_ll_GeV, ref_loop.gamma_ll_GeV, delta=1e-14 * ref_loop.gamma_ll_GeV)

    def test_basis_orthonormality_and_degenerate_basis_invariance(self) -> None:
        for basis_gens in (FLAVOR_EXCITED_P_GENERATORS, SU3_EXCITED_P_GENERATORS):
            gram = np.array([[float(np.sum(a * b)) for b in basis_gens] for a in basis_gens])
            np.testing.assert_allclose(gram, np.eye(3), atol=1e-15)
            completeness = sum(np.outer(g, g) for g in basis_gens)
            np.testing.assert_allclose(completeness, np.eye(3), atol=1e-15)

        sources = tff.solve_nomixing_u3_sources(0.85, self.couplings, self.params)
        cfg = _baseline_compact_config(0.85, "BL_fit", self.loop_cfg)
        ep_flav = ExcitedPConfig(masses=(1.30, 1.30, 1.30), widths=(0.45, 0.45, 0.45), basis="flavor")
        ep_su3 = ExcitedPConfig(masses=(1.30, 1.30, 1.30), widths=(0.45, 0.45, 0.45), basis="su3")

        spec_flav = build_complex_spectral_spec(sources, self.params, cfg, ep_flav)
        spec_su3 = build_complex_spectral_spec(sources, self.params, cfg, ep_su3)
        self.assertLess(abs(spec_flav.f_00 - spec_su3.f_00), 1e-15 * abs(spec_flav.f_00))
        f_flav = evaluate_complex_tff(spec_flav, -1.0, -1.0, self.params, cfg)
        f_su3 = evaluate_complex_tff(spec_su3, -1.0, -1.0, self.params, cfg)
        self.assertLess(abs(f_flav - f_su3), 1e-15 * abs(f_flav))

    def test_exact_f00_invariance_at_degenerate_mv_and_bl(self) -> None:
        deg_params = replace(
            self.params,
            m_rho=self.params.m_v_ref,
            m_omega=self.params.m_v_ref,
            m_phi=self.params.m_v_ref,
        )
        sources = tff.solve_nomixing_u3_sources(0.85, self.couplings, deg_params)
        cfg = tff.TFFModelConfig(kampf_variant="BL", matching="A", rho_mode="narrow", isoscalar_mode="narrow")
        f00_inf = build_complex_spectral_spec(
            sources, deg_params, cfg, ExcitedPConfig((math.inf, math.inf, math.inf))
        ).f_00
        for ep in (
            ExcitedPConfig((1.20, 1.20, 1.20), (0.0, 0.0, 0.0)),
            ExcitedPConfig((1.30, 1.30, 1.30), (0.60, 0.60, 0.60)),
            ExcitedPConfig((1.20, 1.294, 1.476), (0.50, 0.055, 0.090)),
        ):
            f00_p = build_complex_spectral_spec(sources, deg_params, cfg, ep).f_00
            self.assertLess(abs(f00_p - f00_inf), 1e-14 * abs(f00_inf))

    def test_complex_width_linear_propagation_and_causality(self) -> None:
        sources = tff.solve_nomixing_u3_sources(0.85, self.couplings, self.params)
        cfg = _baseline_compact_config(0.85, "BL", self.loop_cfg)
        ep_inf = ExcitedPConfig((math.inf, math.inf, math.inf))
        ep_w = ExcitedPConfig((1.30, 1.30, 1.30), (0.60, 0.60, 0.60))

        spec_inf = build_complex_spectral_spec(sources, self.params, cfg, ep_inf)
        spec_w = build_complex_spectral_spec(sources, self.params, cfg, ep_w)

        # Complex P propagator generates a genuine nonzero imaginary part at spacelike (-1, -1)
        f_sp_w = evaluate_complex_tff(spec_w, -1.0, -1.0, self.params, cfg)
        self.assertGreater(abs(f_sp_w.imag), 1e-9)

        # Exact linearity: M_red(P_a) - M_red(M_P->oo) equals pure-P shift with complex phase preserved
        p_cache: dict[tuple[str, str], complex] = {}
        r_inf = evaluate_complex_loop(spec_inf, "mu", self.loop_cfg, self.backend, pair_cache=p_cache)
        r_w = evaluate_complex_loop(spec_w, "mu", self.loop_cfg, self.backend, pair_cache=p_cache)

        # Verify pure complex scaling by multiplying the complex P propagator by i gives i * delta_M_red
        delta_terms = tuple(
            (ch1, ch2, (c_w - c_inf) * 1j)
            for (ch1, ch2, c_w), (_c1, _c2, c_inf) in zip(spec_w.double_terms, spec_inf.double_terms)
        )
        spec_i_delta = replace(spec_inf, double_terms=delta_terms, bar_f_asym_eff=0.0j, f_00=0.0j)
        r_i_delta = evaluate_complex_loop(spec_i_delta, "mu", self.loop_cfg, self.backend, pair_cache=p_cache)
        expected_i_delta = 1j * (r_w.m_red - r_inf.m_red)
        self.assertLess(abs(r_i_delta.m_red - expected_i_delta), 1e-14 * abs(r_w.m_red))

    def test_pi1300_isospin_and_ma2_suppression(self) -> None:
        # 1. Exact U(3) EOM identity: tr(T_{pi(1300)} Y_a) == -2 m_a^2 tr(T_{pi(1300)} U_a)
        t_pi = FLAVOR_EXCITED_P_GENERATORS[0]
        for m_a in (0.05, 0.40, 0.85, 1.00):
            src = tff.solve_nomixing_u3_sources(m_a, self.couplings, self.params)
            lhs = float(np.sum(t_pi * src.y_a_diag))
            rhs = -2.0 * (m_a**2) * float(np.sum(t_pi * src.u_a_diag))
            self.assertAlmostEqual(lhs, rhs, delta=1e-14 * max(1.0, abs(rhs)))

        # 2. Exact vanishing in the isospin limit m_u == m_d
        m_ud = 0.5 * (self.params.b0_m_u + self.params.b0_m_d)
        iso_params = replace(self.params, b0_m_u=m_ud, b0_m_d=m_ud)
        src_iso = tff.solve_nomixing_u3_sources(0.85, self.couplings, iso_params)
        self.assertAlmostEqual(float(np.sum(t_pi * src_iso.y_a_diag)), 0.0, delta=1e-15)

        # 3. With physical m_u != m_d, varying ONLY pi(1300) over M in [1.2, 1.4], Gamma in [0, 0.6]
        #    changes Gamma(a -> mu+ mu-) at m_a = 0.85 GeV by << 0.1%!
        src_85 = tff.solve_nomixing_u3_sources(0.85, self.couplings, self.params)
        cfg_85 = _baseline_compact_config(0.85, "BL", self.loop_cfg)
        p_cache: dict[tuple[str, str], complex] = {}
        r_ref = evaluate_complex_loop(
            build_complex_spectral_spec(
                src_85,
                self.params,
                cfg_85,
                ExcitedPConfig((1.30, M_ETA_1295_PDG, M_ETA_1475_PDG), (0.0, GAMMA_ETA_1295_PDG, GAMMA_ETA_1475_PDG)),
            ),
            "mu",
            self.loop_cfg,
            self.backend,
            pair_cache=p_cache,
        )
        r_var = evaluate_complex_loop(
            build_complex_spectral_spec(
                src_85,
                self.params,
                cfg_85,
                ExcitedPConfig((1.20, M_ETA_1295_PDG, M_ETA_1475_PDG), (0.60, GAMMA_ETA_1295_PDG, GAMMA_ETA_1475_PDG)),
            ),
            "mu",
            self.loop_cfg,
            self.backend,
            pair_cache=p_cache,
        )
        self.assertLess(abs(r_var.gamma_ll_GeV - r_ref.gamma_ll_GeV) / r_ref.gamma_ll_GeV, 1e-3)

    def test_lmdv_ope_partial_fraction_sympy_and_limits(self) -> None:
        sym = verify_lmdv_partial_fraction_sympy()
        self.assertEqual(sym["pf_diff"], 0)
        self.assertEqual(sym["at_origin"], 0)
        self.assertEqual(sym["singly_virtual"], 0)
        self.assertEqual(sp.simplify(sym["sym_ope_limit"] - sp.Symbol("barF_asym", real=True) / 3), 0)

        # Numerical verification on ALP at m_a = 0.40 GeV: F(0,0) unchanged, singly virtual unchanged, exact OPE
        sources = tff.solve_nomixing_u3_sources(0.40, self.couplings, self.params)
        cfg = _baseline_compact_config(0.40, "BL", self.loop_cfg)
        spec_nop_noasym = build_complex_spectral_spec(
            sources, self.params, replace(cfg, include_asymptotic=False), ExcitedPConfig((math.inf, math.inf, math.inf))
        )
        spec_lmdv = build_vmd_plus_lmdv_ope_spec(sources, self.params, cfg, h2_kn=-10.0)

        self.assertLess(abs(spec_lmdv.f_00 - spec_nop_noasym.f_00), 1e-14 * abs(spec_nop_noasym.f_00))
        f_sv_nop = evaluate_complex_tff(spec_nop_noasym, -2.5, 0.0, self.params, cfg)
        f_sv_lmdv = evaluate_complex_tff(spec_lmdv, -2.5, 0.0, self.params, cfg)
        self.assertLess(abs(f_sv_lmdv - f_sv_nop), 1e-14 * abs(f_sv_nop))

        q2_big = 1e4
        f_ope = evaluate_complex_tff(spec_lmdv, -q2_big, -q2_big, self.params, cfg)
        expected_ope = spec_lmdv.bar_f_asym_phys / (3.0 * q2_big)
        self.assertLess(abs(f_ope.real - expected_ope) / abs(expected_ope), 5e-3)

    def test_no_p_limit_continuity_and_messerli_pole_benchmarks(self) -> None:
        # 1. Verify M_P = 1e4 GeV converges smoothly to M_P = oo
        sources = tff.solve_nomixing_u3_sources(0.85, self.couplings, self.params)
        cfg = _baseline_compact_config(0.85, "BL", self.loop_cfg)
        p_cache: dict[tuple[str, str], complex] = {}
        r_big = evaluate_complex_loop(
            build_complex_spectral_spec(sources, self.params, cfg, ExcitedPConfig((1e4, 1e4, 1e4))),
            "mu",
            self.loop_cfg,
            self.backend,
            pair_cache=p_cache,
        )
        r_inf = evaluate_complex_loop(
            build_complex_spectral_spec(sources, self.params, cfg, ExcitedPConfig((math.inf, math.inf, math.inf))),
            "mu",
            self.loop_cfg,
            self.backend,
            pair_cache=p_cache,
        )
        self.assertLess(abs(r_big.gamma_ll_GeV - r_inf.gamma_ll_GeV) / r_inf.gamma_ll_GeV, 1e-6)

        # 2. Verify No-P (M_P -> oo) on pi^0 and eta' poles still matches Messerli:2025rnv Table 2 closely
        cfg_pole = loop._with_compact_quadrature(
            tff.TFFModelConfig(kampf_variant="BL", matching="A", rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.5),
            self.loop_cfg,
        )
        for meson, lep, ref_re, ref_im, tol_re, tol_im in (
            ("pi0", "e", 10.11, -17.52, 0.35, 0.05),
            ("etap", "e", 46.76, -18.865, 1.8, 0.5),
            ("etap", "mu", 3.11, -5.626, 0.6, 0.2),
        ):
            _, prof = tff.meson_pole_source_profile(meson, self.params)
            spec_nop = build_complex_spectral_spec(prof, self.params, cfg_pole, ExcitedPConfig((math.inf, math.inf, math.inf)))
            res_nop = evaluate_complex_loop(spec_nop, lep, self.loop_cfg, self.backend)
            assert res_nop.a_red is not None
            self.assertAlmostEqual(res_nop.a_red.real, ref_re, delta=tol_re, msg=f"{meson}->{lep}{lep} Re")
            self.assertAlmostEqual(res_nop.a_red.imag, ref_im, delta=tol_im, msg=f"{meson}->{lep}{lep} Im")


def main() -> None:
    sym = verify_lmdv_partial_fraction_sympy()
    assert sym["pf_diff"] == 0 and sym["at_origin"] == 0 and sym["singly_virtual"] == 0
    audit = run_full_audit()
    print_audit_report(audit)


if __name__ == "__main__":
    if "--test" in sys.argv:
        argv = [arg for arg in sys.argv if arg != "--test"]
        unittest.main(argv=argv)
    else:
        main()
