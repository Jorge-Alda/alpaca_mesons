"""Deterministic, source-linear doubly virtual ALP transition form factor library.

Invocation:
    .venv/bin/python scripts/alp_doubly_virtual_tff_library.py
    .venv/bin/python scripts/alp_doubly_virtual_tff_library.py --test

Inputs and provenance:
    - memory/alp/lepton-pair/alp-gluophilic-tff-branch-plan.md
    - memory/alp/lepton-pair/alp-kampf-tff-mapping.md
    - scripts/derive_alp_kampf_tff_mapping.py
    - memory/alp/lepton-pair/alp-axial-asymptotic-tff.md
    - scripts/derive_alp_axial_asymptotics.py
    - memory/extracts/Alda:2026nrd/appendix-a-expansion.md
    - memory/extracts/Alda:2026nrd/neutral-meson-generators.md
    - memory/extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md
    - memory/extracts/Hoferichter:2018kwz/pion-tff-dispersive-asymptotic-representation.md
    - memory/extracts/Bali:2021qem/eta-eta-prime-tff-hard-inputs.md

Conventions and units:
    - Natural units (hbar = c = 1); energies, masses, and decay constants in GeV;
      transition form factor F_{a gamma* gamma*} in GeV^-1; asymptotic coefficient
      barF_asym^a in GeV; squared virtualities s_1, s_2 in GeV^2.
    - Metric g_{mu nu} = diag(+1, -1, -1, -1); canonical Levi-Civita orientation
      epsilon^{0123} = +1 (epsilon_{0123} = -1) matching Bauer:2020jbp and Messerli:2025rnv.
    - Unnormalized scalar TFF convention (Messerli:2025rnv Eq. (2.4)):
          i M = i e^2 R F_{a gamma* gamma*}(s_1, s_2),
          R = epsilon_{mu nu rho sigma} eps_1^mu eps_2^nu q_1^rho q_2^sigma,
      with positive on-shell pi^0 anomaly normalization F_{pi^0 gamma gamma}(0, 0) > 0
      and symmetric deep-Euclidean limit
          lim_{Q^2 -> oo} Q^2 F_{a gamma* gamma*}(-Q^2, -Q^2) = +barF_asym^a(m_a; mu) / 3
      for c_gamma(mu_had) = 0.
    - No-mixing U(3) ALP source basis of Alda:2026nrd:
      general diagonal hadronic-scale couplings (c_G, c_q^{AP}, c_gamma), where c_gamma
      is the redefinition-invariant contact photon coupling c_gamma^{inv}
      (equal to c_gamma(mu_had) in the c_q^A = 0 basis, or c_gamma^{deriv} + 2 N_C tr(Q^2 c_q^A)
      in a derivative-quark basis).
    - U(3) chiral-EOM patched Kampf:2011ty odd-parity RChT mapping (alp-kampf-tff-mapping.md):
      single-trace EOM-reduced vector operators O_{14}^V, O_2^{VV} carry
      Y_a^{EOM} = -2 m_a^2 U_a, while excited-pseudoscalar mixing i d_m <P chi_-> and
      optional OZI double-trace operators O_{13}^V, O_1^{VV}, d_{m0} retain physical Y_a.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math
import sys
import unittest
import warnings

import numpy as np
from scipy import integrate


# ---------------------------------------------------------------------------
# Fundamental constants and physical parameters
# ---------------------------------------------------------------------------

CHARGE_DIAG = np.array([2.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0], dtype=float)
CHARGE_SQ_DIAG = CHARGE_DIAG**2
LAMBDA_3_DIAG = np.array([1.0, -1.0, 0.0], dtype=float)
LAMBDA_8_DIAG = np.array([1.0, 1.0, -2.0], dtype=float) / math.sqrt(3.0)
LAMBDA_0_DIAG = np.array([1.0, 1.0, 1.0], dtype=float) * math.sqrt(2.0 / 3.0)

EXCITED_P_GENERATORS = (
    np.array([1.0, -1.0, 0.0], dtype=float) / math.sqrt(2.0),
    np.array([1.0, 1.0, -2.0], dtype=float) / math.sqrt(6.0),
    np.array([1.0, 1.0, 1.0], dtype=float) / math.sqrt(3.0),
)

ELECTRON_MASS_GEV = 0.00051099895  # ParticleDataGroup:2024cfk


@dataclass(frozen=True)
class ALPTFFParameters:
    """Physical constants and hadronic inputs in GeV / GeV^2 (natural units).

    Defaults follow Alda:2026nrd for the U(3) pseudoscalar mass matrix and f_pi,
    Kampf:2011ty Eqs. (55)-(57), (75) for odd-parity resonance couplings,
    Messerli:2025rnv Sec. 3.2 for dispersive vector widths, and
    ParticleDataGroup:2024cfk for hadron masses and alpha_s(M_Z).
    """

    # Alda:2026nrd central U(3) LO mass-matrix fit (GeV^2) and decay constant (GeV)
    b0_m_u: float = 6568e-6
    b0_m_d: float = 11740e-6
    b0_m_s: float = 235921e-6
    m0_sq: float = 0.67124
    f_pi: float = 0.093
    n_c: float = 3.0

    # Light pseudoscalar and kaon masses for vector-meson phase space (ParticleDataGroup:2024cfk)
    m_pi_charged: float = 0.13957039
    m_pi_neutral: float = 0.1349768
    m_k_charged: float = 0.493677
    m_k_neutral: float = 0.497611

    # Neutral vector-meson masses and widths (ParticleDataGroup:2024cfk, Messerli:2025rnv)
    m_rho: float = 0.77526
    gamma_rho: float = 0.1491
    m_omega: float = 0.78266
    gamma_omega_3pi: float = 0.00868 * 0.892
    gamma_omega_pi0gamma: float = 0.00868 * 0.0835
    gamma_omega_total: float = 0.00868
    m_phi: float = 1.019461
    gamma_phi_kpkm: float = 0.00212
    gamma_phi_kskl: float = 0.00143
    gamma_phi_rhopi: float = 0.00063
    gamma_phi_total: float = 0.004249
    theta_v: float = 0.0  # Ideal omega-phi mixing by default

    # Reference vector scale and even-sector RChT couplings (Kampf:2011ty Eq. (55))
    m_v_ref: float = 0.77526
    f_v: float = 0.1463
    d_m: float = 0.026

    # Excited pseudoscalar masses (GeV); degenerate 1.3 GeV by default (Kampf:2011ty)
    m_p_masses: tuple[float, float, float] = (1.3, 1.3, 1.3)

    # Centrifugal barrier scales for dispersive Breit-Wigner widths (GeV)
    p_r_rho: float = 0.77526  # Configurable over [0.4, 1.2] GeV
    p_r_omega: float = 0.78266
    p_r_phi_kaon: float = 0.2024  # Messerli:2025rnv Sec. 3.2
    p_r_phi_rhopi: float = 1.019461

    # Effective higher-vector mass for Prescription A (GeV)
    m_v_prime: float = 1.45

    # QCD singlet RG parameters (ParticleDataGroup:2024cfk, Bali:2021qem)
    alpha_s_mz: float = 0.1180
    m_z: float = 91.1876
    m_b: float = 4.18
    m_c: float = 1.27


@dataclass(frozen=True)
class ALPCouplings:
    """Diagonal hadronic-scale ALP couplings (dimensionless) and decay constant f_a (GeV).

    c_gamma denotes the redefinition-invariant contact photon coupling c_gamma^{inv}
    (= c_gamma(mu_had) in the c_q^A = 0 basis).
    f_a_c and f_a_b (GeV) provide the optional source-linear heavy-quark axial slots
    in barF_asym^a (zero at O(alpha_s^0) when c_c(mu_had) = c_b(mu_had) = 0).
    """

    c_g: float = 1.0
    c_q_ap: tuple[float, float, float] = (0.0, 0.0, 0.0)
    c_gamma: float = 0.0
    f_a: float = 1.0
    f_a_c: float = 0.0
    f_a_b: float = 0.0


@dataclass(frozen=True)
class TFFModelConfig:
    """Configuration controlling odd-sector couplings, dressing, matching, and asymptotics."""

    kampf_variant: str = "BL"  # 'BL', 'BL_fit', or 'LMD'
    matching: str = "A"  # 'A' (V'-softened A_i, primary) or 'B' (unsoftened A_i + shifted barF_asym)
    rho_mode: str = "dispersive"  # 'dispersive' (primary) or 'narrow'
    isoscalar_mode: str = "narrow"  # 'narrow' or 'dressed'
    omega_include_pi0gamma: bool = False  # Dominant 3pi threshold 9 M_pi^2 by default

    # Optional explicit overrides for Kampf:2011ty parameters (None -> variant defaults)
    delta_bl: float | None = None
    delta_a: float | None = None
    kappa_vvp_canon: float | None = None

    # Optional OZI / 1/N_C-suppressed double-trace parameters (large-N_C baseline: 0)
    kappa_13_v: float = 0.0
    kappa_1_vv: float = 0.0
    d_m0: float = 0.0

    # Asymptotic matching and 2-loop singlet RG settings
    s_m: float = 1.5  # GeV^2 (must satisfy s_m > 1.25 m_a^2 when guard enabled)
    mu_0: float = 1.0  # GeV initial hadronic scale for 2-loop singlet RG
    mu_rg_final: float = math.inf  # Final RG scale (oo for asymptotic limit)
    use_singlet_rg: bool = True
    include_asymptotic: bool = True
    enforce_analyticity_guard: bool = True

    # ALP-meson pole degeneracy guard
    pole_guard_half_width: float = 0.005  # GeV
    pole_guard_mode: str = "warn"  # 'warn', 'raise', or 'ignore'

    # Quadrature orders (deterministic Gauss-Legendre)
    n_quad_rho: int = 128
    n_quad_omega: int = 128
    n_quad_phi_panel: int = 48
    n_quad_asym: int = 64


@dataclass(frozen=True)
class ALPSourceSolution:
    """Solved diagonal no-mixing U(3) ALP sources (Alda:2026nrd)."""

    m_a: float
    f_a: float
    s_diag: np.ndarray  # S = M_a^{-1}(C), dimensionless
    u_a_diag: np.ndarray  # U_a = -2 S / f_a, GeV^-1
    y_a_diag: np.ndarray  # Y_a = 2 {c_q^{AP} + S, chi} / f_a, GeV
    z_a: float  # Z_a = -(2 m_0^2 / (3 f_a)) (c_G + tr(S)), GeV
    c_gamma_hat: float  # widehat{c}_gamma = c_gamma + 2 N_C tr(Q^2 S), dimensionless
    c_gamma_uv: float  # c_gamma (redefinition-invariant contact piece), dimensionless
    f_a_c: float = 0.0
    f_a_b: float = 0.0


@dataclass(frozen=True)
class NeutralMesonSpectrum:
    """Exact diagonalization of the LO U(3) neutral-meson mass-squared matrix."""

    masses: dict[str, float]  # {'pi0': ..., 'eta': ..., 'etap': ...} in GeV
    t_vectors: dict[str, np.ndarray]  # Orthonormal T_P (tr(T_P^2) = 1)
    lambda_vectors: dict[str, np.ndarray]  # Alda:2026nrd lambda_P = sqrt(2) T_P (tr(lambda_P^2) = 2)


@dataclass(frozen=True)
class PropagatorSpectralRep:
    """Uniform spectral representation of a vector-meson propagator W_i(s) = w_zero * P_hat_i(s).

    For narrow poles:
        x_grid = [M_i^2], quad_weights = [1.0], im_p_over_pi = [1.0], k_disp_weights = [1.0].
    For dispersively improved Breit-Wigner propagators:
        sum(quad_weights * im_p_over_pi) == 1 (unit spectral sum rule),
        sum(k_disp_weights) == 1,
        P_hat_i(s) = P_i^{disp}(s) / P_i^{disp}(0) = sum_k k_disp_weights[k] * x_grid[k] / (x_grid[k] - s).
    """

    name: str
    is_narrow: bool
    mass: float
    residue: float
    w_zero: float
    r_eff: float
    p_disp_zero: float
    sum_rule_raw: float
    s_thr: float
    x_grid: np.ndarray
    quad_weights: np.ndarray
    im_p_over_pi: np.ndarray
    k_disp_weights: np.ndarray


@dataclass(frozen=True)
class DoublePropagatorTerm:
    """Double-propagator term coeff_W * W_i(s_1) W_j(s_2) = coeff_Phat * P_hat_i(s_1) P_hat_j(s_2)."""

    channel_1: str
    channel_2: str
    coeff_w: float
    coeff_phat: float


@dataclass(frozen=True)
class SinglePropagatorTerm:
    """Single-propagator term coeff_W * [W_i(s_1) + W_i(s_2)] = coeff_Phat * [P_hat_i(s_1) + P_hat_i(s_2)]."""

    channel: str
    coeff_w: float
    coeff_phat: float


@dataclass(frozen=True)
class AsymptoticSpec:
    """Asymptotic OPE parameters for Messerli:2025rnv Eq. (4.7) and loop Eqs. (4.11)-(4.13)."""

    bar_f_asym_phys: float  # Physical RG-evolved barF_asym^a(m_a; mu) in GeV
    bar_f_asym_eff: float  # Effective weight entering Eq. (4.7) (shifted in Prescription B)
    bar_f_asym_isovector: float
    bar_f_asym_octet: float
    bar_f_asym_singlet: float
    bar_f_asym_heavy: float
    e0_singlet: float
    s_m: float
    m_a: float
    s_thr_asym: float  # Shifted analyticity threshold s_m - (m_a/2) sqrt(4 s_m - m_a^2)


@dataclass(frozen=True)
class SpectralDecomposition:
    """Complete spectral export of F_{a gamma* gamma*}(s_1, s_2) for downstream PV loop evaluation."""

    m_a: float
    c_uv: float
    f_00: float
    a_single: dict[str, float]
    b_double: dict[tuple[str, str], float]
    channels: dict[str, PropagatorSpectralRep]
    double_terms: tuple[DoublePropagatorTerm, ...]
    single_terms: tuple[SinglePropagatorTerm, ...]
    asymptotic: AsymptoticSpec
    sources: ALPSourceSolution
    matching: str
    kampf_variant: str


# ---------------------------------------------------------------------------
# 1. Neutral-meson spectrum and no-mixing U(3) ALP source solver (Alda:2026nrd)
# ---------------------------------------------------------------------------

@lru_cache(maxsize=32)
def diagonalize_neutral_meson_mass_matrix(params: ALPTFFParameters) -> NeutralMesonSpectrum:
    """Diagonalize M_meson^2 = diag(2 B_0 m_q) + (m_0^2 / 3) 1 1^T with Alda:2026nrd phases."""
    chi_diag = np.array(
        [2.0 * params.b0_m_u, 2.0 * params.b0_m_d, 2.0 * params.b0_m_s], dtype=float
    )
    mass_sq_mat = np.diag(chi_diag) + (params.m0_sq / 3.0) * np.ones((3, 3), dtype=float)
    eigvals, eigvecs = np.linalg.eigh(mass_sq_mat)

    names = ("pi0", "eta", "etap")
    phase_indices = (0, 0, 2)  # pi^0: +u, eta: +u, eta': +s
    masses: dict[str, float] = {}
    t_vectors: dict[str, np.ndarray] = {}
    lambda_vectors: dict[str, np.ndarray] = {}

    for idx, (name, phase_idx) in enumerate(zip(names, phase_indices)):
        vec = eigvecs[:, idx].copy()
        if vec[phase_idx] < 0.0:
            vec = -vec
        masses[name] = math.sqrt(float(eigvals[idx]))
        t_vectors[name] = vec
        lambda_vectors[name] = math.sqrt(2.0) * vec

    return NeutralMesonSpectrum(
        masses=masses, t_vectors=t_vectors, lambda_vectors=lambda_vectors
    )


def _check_pole_degeneracy(
    m_a: float,
    spectrum: NeutralMesonSpectrum,
    guard_half_width: float,
    guard_mode: str,
) -> None:
    """Guard against exact ALP-meson degeneracy and configurable narrow pole neighborhoods."""
    if m_a <= 0.0:
        raise ValueError(f"ALP mass m_a must be strictly positive; received {m_a}")
    for name, m_p in spectrum.masses.items():
        if abs(m_p**2 - m_a**2) < 1e-12:
            raise ValueError(
                f"Exact ALP-meson degeneracy at m_a = {m_a:.6f} GeV (m_{name} = {m_p:.6f} GeV); "
                "use extract_meson_pole_residue() instead."
            )
        dist = abs(m_a - m_p)
        if guard_half_width > 0.0 and dist < guard_half_width:
            msg = (
                f"m_a = {m_a:.6f} GeV lies within {dist*1e3:.2f} MeV of the {name} pole "
                f"(m_{name} = {m_p:.6f} GeV; guard half-width = {guard_half_width*1e3:.2f} MeV). "
                "LO no-mixing linear perturbation theory breaks down inside this window."
            )
            if guard_mode == "raise":
                raise ValueError(msg)
            if guard_mode == "warn":
                warnings.warn(msg, UserWarning, stacklevel=3)
            elif guard_mode != "ignore":
                raise ValueError(f"Unknown pole_guard_mode={guard_mode!r}")


def solve_nomixing_u3_sources(
    m_a: float,
    couplings: ALPCouplings,
    params: ALPTFFParameters = ALPTFFParameters(),
    pole_guard_half_width: float = 0.005,
    pole_guard_mode: str = "warn",
) -> ALPSourceSolution:
    """Solve Alda:2026nrd's no-mixing U(3) linear system for general diagonal couplings.

    Solves (diag(chi) + (m_0^2 / 3) 1 1^T - m_a^2 I) S = C with
        C = -(1/2) {chi, c_q^{AP}} - (m_0^2 / 3) c_G 1,
    returning (S, U_a, Y_a, Z_a, widehat{c}_gamma) satisfying the exact LO U(3) EOM
        Y_a + 2 m_a^2 U_a - 2 Z_a 1 = 0.
    """
    spectrum = diagonalize_neutral_meson_mass_matrix(params)
    _check_pole_degeneracy(m_a, spectrum, pole_guard_half_width, pole_guard_mode)

    chi_diag = np.array(
        [2.0 * params.b0_m_u, 2.0 * params.b0_m_d, 2.0 * params.b0_m_s], dtype=float
    )
    c_q_ap = np.asarray(couplings.c_q_ap, dtype=float)
    if c_q_ap.shape != (3,):
        raise ValueError("c_q_ap must be a 3-element diagonal coupling tuple (u, d, s)")

    m_operator = (
        np.diag(chi_diag - m_a**2)
        + (params.m0_sq / 3.0) * np.ones((3, 3), dtype=float)
    )
    c_rhs = -(chi_diag * c_q_ap) - (params.m0_sq / 3.0) * couplings.c_g * np.ones(3, dtype=float)
    s_diag = np.linalg.solve(m_operator, c_rhs)

    inv_fa = 1.0 / couplings.f_a
    u_a_diag = -2.0 * inv_fa * s_diag
    y_a_diag = 4.0 * inv_fa * chi_diag * (c_q_ap + s_diag)
    z_a = -(2.0 * params.m0_sq / (3.0 * couplings.f_a)) * (couplings.c_g + float(np.sum(s_diag)))
    c_gamma_hat = couplings.c_gamma + 2.0 * params.n_c * float(np.dot(CHARGE_SQ_DIAG, s_diag))

    return ALPSourceSolution(
        m_a=float(m_a),
        f_a=float(couplings.f_a),
        s_diag=s_diag,
        u_a_diag=u_a_diag,
        y_a_diag=y_a_diag,
        z_a=float(z_a),
        c_gamma_hat=float(c_gamma_hat),
        c_gamma_uv=float(couplings.c_gamma),
        f_a_c=float(couplings.f_a_c),
        f_a_b=float(couplings.f_a_b),
    )


def gluophilic_couplings(c_g: float = 1.0, f_a: float = 1.0) -> ALPCouplings:
    """Convenience constructor for a purely gluophilic ALP at mu_had (c_q^{AP} = c_gamma = 0)."""
    return ALPCouplings(c_g=c_g, c_q_ap=(0.0, 0.0, 0.0), c_gamma=0.0, f_a=f_a)


def solve_gluophilic_sources(
    m_a: float,
    c_g: float = 1.0,
    f_a: float = 1.0,
    params: ALPTFFParameters = ALPTFFParameters(),
    pole_guard_half_width: float = 0.005,
    pole_guard_mode: str = "warn",
) -> ALPSourceSolution:
    """Convenience wrapper solving the no-mixing U(3) sources for a purely gluophilic ALP."""
    return solve_nomixing_u3_sources(
        m_a=m_a,
        couplings=gluophilic_couplings(c_g=c_g, f_a=f_a),
        params=params,
        pole_guard_half_width=pole_guard_half_width,
        pole_guard_mode=pole_guard_mode,
    )


def meson_pole_source_profile(
    meson: str,
    params: ALPTFFParameters = ALPTFFParameters(),
) -> tuple[float, ALPSourceSolution]:
    """Build the normalized on-shell neutral-meson source profile for P in {'pi0', 'eta', 'etap'}.

    For any ALP couplings with mixing overlap w_P^{(a)} ~ Res(w_P^{(a)}) / (m_P^2 - m_a^2),
    evaluating the source-linear TFF on this profile yields the exact physical meson TFF
        F_{P gamma* gamma*}(s_1, s_2) = lim_{m_a -> m_P} F_{a gamma* gamma*}(s_1, s_2) / w_P^{(a)}.
    """
    spectrum = diagonalize_neutral_meson_mass_matrix(params)
    if meson not in spectrum.masses:
        raise ValueError(f"meson must be one of {tuple(spectrum.masses)}; received {meson!r}")

    m_p = spectrum.masses[meson]
    t_p = spectrum.t_vectors[meson]
    chi_diag = np.array(
        [2.0 * params.b0_m_u, 2.0 * params.b0_m_d, 2.0 * params.b0_m_s], dtype=float
    )

    # Normalized to unit meson overlap (f_a = 1 GeV dummy reference scale cancels identically)
    f_a_ref = 1.0
    s_p = (f_a_ref / (math.sqrt(2.0) * params.f_pi)) * t_p
    u_p = -(math.sqrt(2.0) / params.f_pi) * t_p
    y_p = (2.0 * math.sqrt(2.0) / params.f_pi) * (t_p * chi_diag)
    z_p = -(math.sqrt(2.0) * params.m0_sq / (3.0 * params.f_pi)) * float(np.sum(t_p))
    c_gamma_hat_p = 2.0 * params.n_c * float(np.dot(CHARGE_SQ_DIAG, s_p))

    profile = ALPSourceSolution(
        m_a=m_p,
        f_a=f_a_ref,
        s_diag=s_p,
        u_a_diag=u_p,
        y_a_diag=y_p,
        z_a=float(z_p),
        c_gamma_hat=float(c_gamma_hat_p),
        c_gamma_uv=0.0,
        f_a_c=0.0,
        f_a_b=0.0,
    )
    return m_p, profile


def meson_mixing_residue(
    meson: str,
    couplings: ALPCouplings,
    params: ALPTFFParameters = ALPTFFParameters(),
) -> float:
    """Compute lim_{m_a -> m_P} (m_P^2 - m_a^2) w_P^{(a)}(m_a) = (f_pi / f_a) tr(C lambda_P)."""
    spectrum = diagonalize_neutral_meson_mass_matrix(params)
    if meson not in spectrum.lambda_vectors:
        raise ValueError(f"meson must be one of {tuple(spectrum.lambda_vectors)}; received {meson!r}")
    chi_diag = np.array(
        [2.0 * params.b0_m_u, 2.0 * params.b0_m_d, 2.0 * params.b0_m_s], dtype=float
    )
    c_q_ap = np.asarray(couplings.c_q_ap, dtype=float)
    c_rhs = -(chi_diag * c_q_ap) - (params.m0_sq / 3.0) * couplings.c_g * np.ones(3, dtype=float)
    return float((params.f_pi / couplings.f_a) * np.dot(c_rhs, spectrum.lambda_vectors[meson]))


# ---------------------------------------------------------------------------
# 2. Dispersively improved Breit-Wigner propagators (Messerli:2025rnv Sec. 3.2)
# ---------------------------------------------------------------------------

def _kallen(a: np.ndarray | float, b: float, c: float) -> np.ndarray | float:
    return a * a + b * b + c * c - 2.0 * (a * b + a * c + b * c)


def _gamma_rho_width(x: np.ndarray, params: ALPTFFParameters) -> np.ndarray:
    """Energy-dependent P-wave rho -> pi+ pi- width with L=1 Blatt-Weisskopf barrier B_1.

    Gamma_rho(x) = Gamma_rho * (M_rho^2 / x) * (q(x) / q(M_rho^2))^3 * B_1(q(x), p_R),
    B_1(q, p_R) = [1 + (q(M_rho^2) / p_R)^2] / [1 + (q(x) / p_R)^2],
    so sqrt(x) Gamma_rho(x) -> const and Im P_rho(x) ~ x^{-2} at large x.
    """
    s_thr = 4.0 * params.m_pi_charged**2
    x_arr = np.asarray(x, dtype=float)
    out = np.zeros_like(x_arr)
    mask = x_arr > s_thr
    if not np.any(mask):
        return out
    xm = x_arr[mask]
    q0 = 0.5 * math.sqrt(params.m_rho**2 - s_thr)
    qx = 0.5 * np.sqrt(xm - s_thr)
    b1 = (1.0 + (q0 / params.p_r_rho) ** 2) / (1.0 + (qx / params.p_r_rho) ** 2)
    out[mask] = params.gamma_rho * (params.m_rho**2 / xm) * (qx / q0) ** 3 * b1
    return out


def _gamma_omega_width(
    x: np.ndarray,
    params: ALPTFFParameters,
    include_pi0gamma: bool = False,
) -> np.ndarray:
    """Energy-dependent omega width above the physical 3pi threshold s_thr = 9 M_pi^2.

    Uses a smooth P-wave 3pi phase-space threshold (1 - s_thr / x)^4 normalized to
    Gamma_{omega -> 3pi}(M_omega^2) (or Gamma_omega^{tot} when pi^0 gamma is omitted)
    with barrier damping so sqrt(x) Gamma_omega(x) -> const (Im P_omega ~ x^{-2}).
    Optionally includes the subdominant P-wave pi^0 gamma channel above M_{pi^0}^2.
    """
    s_thr_3pi = 9.0 * params.m_pi_charged**2
    x_arr = np.asarray(x, dtype=float)
    out = np.zeros_like(x_arr)

    m_om2 = params.m_omega**2
    r0 = (m_om2 - s_thr_3pi) / m_om2
    g_3pi_norm = params.gamma_omega_3pi if include_pi0gamma else params.gamma_omega_total

    mask3 = x_arr > s_thr_3pi
    if np.any(mask3):
        xm = x_arr[mask3]
        rx = (xm - s_thr_3pi) / xm
        bf = (1.0 + (m_om2 - s_thr_3pi) / (2.0 * params.p_r_omega**2)) / (
            1.0 + (xm - s_thr_3pi) / (2.0 * params.p_r_omega**2)
        )
        out[mask3] += g_3pi_norm * (rx / r0) ** 4 * (params.m_omega / np.sqrt(xm)) * bf

    if include_pi0gamma:
        s_thr_pg = params.m_pi_neutral**2
        mask_pg = x_arr > s_thr_pg
        if np.any(mask_pg):
            xm = x_arr[mask_pg]
            q0_pg = (m_om2 - s_thr_pg) / (2.0 * params.m_omega)
            qx_pg = (xm - s_thr_pg) / (2.0 * np.sqrt(xm))
            bf_pg = (
                (1.0 + (q0_pg / params.p_r_omega) ** 2)
                / (1.0 + (qx_pg / params.p_r_omega) ** 2)
            ) ** 2
            out[mask_pg] += params.gamma_omega_pi0gamma * (qx_pg / q0_pg) ** 3 * bf_pg

    return out


def _gamma_phi_width(x: np.ndarray, params: ALPTFFParameters) -> np.ndarray:
    """Energy-dependent phi width (Messerli:2025rnv Sec. 3.2: K+ K-, K_S K_L, rho pi).

    Retains Messerli:2025rnv's K+ K-, K_S K_L partial widths and centrifugal scale
    p_R = 202.4 MeV, and damps the rho pi channel with a squared L=1 Blatt-Weisskopf
    barrier (scale p_r_phi_rhopi) so sqrt(x) Gamma_phi(x) -> const and no unphysical
    high-mass bump arises at x ~ 50-100 GeV^2.
    """
    x_arr = np.asarray(x, dtype=float)
    out = np.zeros_like(x_arr)
    m_phi2 = params.m_phi**2
    p_r_k2 = params.p_r_phi_kaon**2

    for m_k, g_kk in (
        (params.m_k_charged, params.gamma_phi_kpkm),
        (params.m_k_neutral, params.gamma_phi_kskl),
    ):
        s_thr_k = 4.0 * m_k**2
        mask_k = x_arr > s_thr_k
        if np.any(mask_k):
            xm = x_arr[mask_k]
            ps_ratio = ((xm - s_thr_k) ** 1.5 / xm) / ((m_phi2 - s_thr_k) ** 1.5 / m_phi2)
            bf_k = (m_phi2 - s_thr_k + 4.0 * p_r_k2) / (xm - s_thr_k + 4.0 * p_r_k2)
            out[mask_k] += g_kk * ps_ratio * bf_k

    s_thr_rp = (params.m_rho + params.m_pi_charged) ** 2
    mask_rp = x_arr > s_thr_rp
    if np.any(mask_rp):
        xm = x_arr[mask_rp]
        q0_rp = 0.5 * math.sqrt(float(_kallen(m_phi2, params.m_rho**2, params.m_pi_charged**2)) / m_phi2)
        qx_rp = 0.5 * np.sqrt(np.maximum(_kallen(xm, params.m_rho**2, params.m_pi_charged**2), 0.0) / xm)
        bf_rp = (
            (1.0 + (q0_rp / params.p_r_phi_rhopi) ** 2)
            / (1.0 + (qx_rp / params.p_r_phi_rhopi) ** 2)
        ) ** 2
        out[mask_rp] += params.gamma_phi_rhopi * (qx_rp / q0_rp) ** 3 * bf_rp

    return out


def _raw_im_bw(x: np.ndarray, mass: float, gamma_x: np.ndarray) -> np.ndarray:
    """Raw Breit-Wigner imaginary part Im [1 / (M_V^2 - x - i sqrt(x) Gamma_V(x))]."""
    sqrt_x = np.sqrt(np.maximum(x, 0.0))
    return (sqrt_x * gamma_x) / ((mass**2 - x) ** 2 + x * gamma_x**2)


def _sqrt_mapped_panel_quadrature(
    x_left: float,
    x_right: float,
    n_points: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre nodes/weights on [x_left, x_right] mapped via x = x_left + (x_right - x_left) t^2.

    Eliminates half-integer (x - x_left)^{k/2} square-root threshold cusps cleanly.
    """
    t_gl, w_gl = np.polynomial.legendre.leggauss(n_points)
    t = 0.5 * (t_gl + 1.0)
    dt = 0.5 * w_gl
    span = x_right - x_left
    x = x_left + span * (t * t)
    wx = dt * (2.0 * span * t)
    return x, wx


def _tan_mapped_finite_panel(
    x_left: float,
    x_right: float,
    mass: float,
    width_scale: float,
    n_points: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre nodes/weights on finite [x_left, x_right] via x = M_V^2 + M_V Gamma tan(theta)."""
    m2 = mass**2
    mg = mass * width_scale
    th_a = math.atan((x_left - m2) / mg)
    th_b = math.atan((x_right - m2) / mg)
    t_gl, w_gl = np.polynomial.legendre.leggauss(n_points)
    half = 0.5 * (th_b - th_a)
    mid = 0.5 * (th_b + th_a)
    th = half * t_gl + mid
    cos_th = np.cos(th)
    return m2 + mg * np.tan(th), (half * w_gl) * (mg / (cos_th * cos_th))


def _tan_mapped_panel_quadrature(
    panel_edges_x: tuple[float, ...],
    mass: float,
    width_scale: float,
    n_per_panel: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Build piecewise Gauss-Legendre nodes and weights via x = M_V^2 + M_V Gamma tan(theta).

    panel_edges_x must be strictly increasing finite thresholds; the final panel extends to +oo.
    """
    m2 = mass**2
    mg = mass * width_scale
    t_gl, w_gl = np.polynomial.legendre.leggauss(n_per_panel)

    theta_edges = [math.atan((edge - m2) / mg) for edge in panel_edges_x] + [0.5 * math.pi]
    x_parts: list[np.ndarray] = []
    w_parts: list[np.ndarray] = []

    for th_a, th_b in zip(theta_edges[:-1], theta_edges[1:]):
        if th_b <= th_a + 1e-15:
            continue
        half = 0.5 * (th_b - th_a)
        mid = 0.5 * (th_b + th_a)
        th = half * t_gl + mid
        cos_th = np.cos(th)
        x_p = m2 + mg * np.tan(th)
        wx_p = (half * w_gl) * (mg / (cos_th * cos_th))
        x_parts.append(x_p)
        w_parts.append(wx_p)

    return np.concatenate(x_parts), np.concatenate(w_parts)


def _algebraic_tail_quadrature(
    x_left: float,
    scale_l: float,
    n_points: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre nodes/weights on [x_left, oo) via x = x_left + scale_l * (1 + xi) / (1 - xi)."""
    xi, w_xi = np.polynomial.legendre.leggauss(n_points)
    one_minus_xi = 1.0 - xi
    x = x_left + scale_l * (1.0 + xi) / one_minus_xi
    wx = w_xi * (2.0 * scale_l / (one_minus_xi * one_minus_xi))
    return x, wx


@lru_cache(maxsize=64)
def _build_dispersive_spectral_grid(
    channel: str,
    params: ALPTFFParameters,
    omega_include_pi0gamma: bool,
    n_quad_rho: int,
    n_quad_omega: int,
    n_quad_phi_panel: int,
) -> tuple[float, float, float, float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Precompute unit-sum-rule spectral grid for rho, omega, or phi.

    Uses t^2-mapped panels above square-root thresholds, tan(theta)-mapped panels across
    the Breit-Wigner peak M_V^2 +/- 10 M_V Gamma_V, and an O(1 GeV^2) algebraic map on the
    high-energy tail [M_V^2 + 10 M_V Gamma_V, oo) so all three channels reach ~13-15 digit
    quadrature accuracy without losing tail resolution for narrow resonances (omega, phi).

    Returns (mass, s_thr, sum_rule_raw, p_disp_zero, x_grid, quad_weights, im_p_over_pi, k_disp_weights).
    """
    if channel == "rho":
        mass = params.m_rho
        s_thr = 4.0 * params.m_pi_charged**2
        n_half = max(32, n_quad_rho // 2)
        x_lo, w_lo = _sqrt_mapped_panel_quadrature(s_thr, mass**2, n_half)
        x_hi, w_hi = _tan_mapped_panel_quadrature((mass**2,), mass, params.gamma_rho, n_half)
        x_grid = np.concatenate([x_lo, x_hi])
        wx = np.concatenate([w_lo, w_hi])
        raw_im = _raw_im_bw(x_grid, mass, _gamma_rho_width(x_grid, params))
    elif channel == "omega":
        mass = params.m_omega
        mg = mass * params.gamma_omega_total
        s_left_peak = mass**2 - 10.0 * mg
        s_right_peak = mass**2 + 10.0 * mg
        n_p = max(24, n_quad_omega // 4)
        panels_x: list[np.ndarray] = []
        panels_w: list[np.ndarray] = []
        s_thr_3pi = 9.0 * params.m_pi_charged**2
        if omega_include_pi0gamma:
            s_thr = params.m_pi_neutral**2
            xa, wa = _sqrt_mapped_panel_quadrature(s_thr, s_thr_3pi, n_p)
            panels_x.append(xa)
            panels_w.append(wa)
        else:
            s_thr = s_thr_3pi
        xb, wb = _tan_mapped_finite_panel(s_thr_3pi, s_left_peak, mass, params.gamma_omega_total, n_p)
        xc, wc = _tan_mapped_finite_panel(s_left_peak, mass**2, mass, params.gamma_omega_total, n_p)
        xd, wd = _tan_mapped_finite_panel(mass**2, s_right_peak, mass, params.gamma_omega_total, n_p)
        xe, we = _algebraic_tail_quadrature(s_right_peak, 1.0, n_p)
        panels_x.extend([xb, xc, xd, xe])
        panels_w.extend([wb, wc, wd, we])
        x_grid = np.concatenate(panels_x)
        wx = np.concatenate(panels_w)
        raw_im = _raw_im_bw(
            x_grid, mass, _gamma_omega_width(x_grid, params, include_pi0gamma=omega_include_pi0gamma)
        )
    elif channel == "phi":
        mass = params.m_phi
        mg = mass * params.gamma_phi_total
        s_thr_rp = (params.m_rho + params.m_pi_charged) ** 2
        s_thr_kp = 4.0 * params.m_k_charged**2
        s_thr_k0 = 4.0 * params.m_k_neutral**2
        s_thr = s_thr_rp
        s_mid = 0.5 * (s_thr_k0 + mass**2)
        s_right_peak = mass**2 + 10.0 * mg
        x1, w1 = _sqrt_mapped_panel_quadrature(s_thr_rp, s_thr_kp, n_quad_phi_panel)
        x2, w2 = _sqrt_mapped_panel_quadrature(s_thr_kp, s_thr_k0, n_quad_phi_panel)
        x3, w3 = _sqrt_mapped_panel_quadrature(s_thr_k0, s_mid, n_quad_phi_panel)
        x4, w4 = _tan_mapped_finite_panel(s_mid, mass**2, mass, params.gamma_phi_total, n_quad_phi_panel)
        x5, w5 = _tan_mapped_finite_panel(mass**2, s_right_peak, mass, params.gamma_phi_total, n_quad_phi_panel)
        x6, w6 = _algebraic_tail_quadrature(s_right_peak, 1.0, n_quad_phi_panel)
        x_grid = np.concatenate([x1, x2, x3, x4, x5, x6])
        wx = np.concatenate([w1, w2, w3, w4, w5, w6])
        raw_im = _raw_im_bw(x_grid, mass, _gamma_phi_width(x_grid, params))
    else:
        raise ValueError(f"Unsupported dispersive channel {channel!r}")

    sum_rule_raw = float(np.sum(wx * raw_im) / math.pi)
    im_p_over_pi = raw_im / (math.pi * sum_rule_raw)  # Normalized: int im_p_over_pi dx == 1
    p_disp_zero = float(np.sum(wx * im_p_over_pi / x_grid))
    k_disp_weights = (wx * im_p_over_pi) / (x_grid * p_disp_zero)
    return mass, s_thr, sum_rule_raw, p_disp_zero, x_grid, wx, im_p_over_pi, k_disp_weights


def _eval_sigma_v(
    channel: str,
    x: np.ndarray | float,
    params: ALPTFFParameters,
    sum_rule_raw: float,
    omega_include_pi0gamma: bool,
) -> np.ndarray:
    """Evaluate normalized spectral density sigma_V(x) = Im P_V^{disp}(x) / pi."""
    x_arr = np.asarray(x, dtype=float)
    if channel == "rho":
        raw_im = _raw_im_bw(x_arr, params.m_rho, _gamma_rho_width(x_arr, params))
    elif channel == "omega":
        raw_im = _raw_im_bw(
            x_arr, params.m_omega, _gamma_omega_width(x_arr, params, include_pi0gamma=omega_include_pi0gamma)
        )
    elif channel == "phi":
        raw_im = _raw_im_bw(x_arr, params.m_phi, _gamma_phi_width(x_arr, params))
    else:
        raise ValueError(f"Unsupported dispersive channel {channel!r}")
    return raw_im / (math.pi * sum_rule_raw)


def eval_dispersive_propagator(
    channel: str,
    s: complex | float,
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> complex:
    """Evaluate the unit-sum-rule dispersive propagator P_V^{disp}(s) for spacelike, timelike (+i0), or complex s.

    Uses direct tan-mapped Gauss-Legendre quadrature away from the cut [s_thr, oo), and
    exact symmetric subtraction + Sokhotski-Plemelj near or on the timelike cut.
    """
    mass, s_thr, sum_rule_raw, _p0, x_grid, wx, im_p_over_pi, _kw = _build_dispersive_spectral_grid(
        channel=channel,
        params=params,
        omega_include_pi0gamma=config.omega_include_pi0gamma,
        n_quad_rho=config.n_quad_rho,
        n_quad_omega=config.n_quad_omega,
        n_quad_phi_panel=config.n_quad_phi_panel,
    )

    s_c = complex(s)
    s_re = s_c.real
    s_im = s_c.imag

    width_scale = {
        "rho": params.gamma_rho,
        "omega": params.gamma_omega_total,
        "phi": params.gamma_phi_total,
    }[channel]

    # Far from the cut [s_thr, oo): precomputed tan-mapped quadrature is exponentially accurate
    if s_re < s_thr - 1e-4 or abs(s_im) > 0.25 * mass * width_scale:
        val = np.sum(wx * im_p_over_pi / (x_grid - s_c))
        return complex(val)

    # Near or on the timelike cut (s_re >= s_thr - 1e-4 and small |s_im|):
    # Use symmetric bracket [a, b] around s_re when s_re > s_thr, with exact principal-value subtraction.
    if s_re <= s_thr:
        # Just below threshold: split near s_thr with fine Gauss-Legendre
        x_hi = max(mass**2 + 2.0 * mass * width_scale, s_thr + 0.5)
        x_nodes, w_nodes = _tan_mapped_panel_quadrature((s_thr, x_hi), mass, width_scale, 64)
        sig = _eval_sigma_v(channel, x_nodes, params, sum_rule_raw, config.omega_include_pi0gamma)
        return complex(np.sum(w_nodes * sig / (x_nodes - s_c)))

    # Collect internal threshold break points to avoid straddling a cusp inside [a, b]
    thresholds = [s_thr]
    if channel == "omega" and config.omega_include_pi0gamma:
        thresholds.append(9.0 * params.m_pi_charged**2)
    elif channel == "phi":
        thresholds.extend([4.0 * params.m_k_charged**2, 4.0 * params.m_k_neutral**2])

    nearest_thr_dist = min(abs(s_re - thr) for thr in thresholds)
    delta = min(0.5 * nearest_thr_dist, 0.25 * mass * width_scale, 0.25 * s_re)
    if delta < 1e-9:
        delta = 1e-9
    a_edge = max(s_thr, s_re - delta)
    b_edge = 2.0 * s_re - a_edge  # Symmetric around s_re: b_edge - s_re == s_re - a_edge

    sigma_sr = float(
        _eval_sigma_v(channel, s_re, params, sum_rule_raw, config.omega_include_pi0gamma)
    )

    # 1. Subtracted integral on [a_edge, b_edge] using even-order GL (avoids x == s_re)
    t_gl, w_gl = np.polynomial.legendre.leggauss(64)
    x_mid = 0.5 * (b_edge - a_edge) * t_gl + 0.5 * (b_edge + a_edge)
    w_mid = 0.5 * (b_edge - a_edge) * w_gl
    sig_mid = _eval_sigma_v(channel, x_mid, params, sum_rule_raw, config.omega_include_pi0gamma)
    int_mid = complex(np.sum(w_mid * (sig_mid - sigma_sr) / (x_mid - s_c)))

    # Analytic integral of sigma_sr / (x - s) over [a_edge, b_edge]
    if s_im == 0.0:
        # Causal upper-half-plane boundary s_re + i 0^+
        log_term = 1j * math.pi * sigma_sr
    else:
        log_term = sigma_sr * (np.log(b_edge - s_c) - np.log(a_edge - s_c))

    # 2. Left complement [s_thr, a_edge] split at any intervening thresholds and peak
    int_left = 0.0j
    if a_edge > s_thr + 1e-14:
        left_edges = sorted(
            {s_thr, a_edge} | {t for t in thresholds + [mass**2] if s_thr < t < a_edge}
        )
        for e0, e1 in zip(left_edges[:-1], left_edges[1:]):
            if e0 in thresholds:
                xl, wl = _sqrt_mapped_panel_quadrature(e0, e1, 48)
            else:
                xl, wl = _tan_mapped_finite_panel(e0, e1, mass, width_scale, 48)
            sig_l = _eval_sigma_v(channel, xl, params, sum_rule_raw, config.omega_include_pi0gamma)
            int_left += complex(np.sum(wl * sig_l / (xl - s_c)))

    # 3. Right complement [b_edge, oo): finite tan-mapped panels up to tail edge + algebraic tail
    s_tail = max(b_edge, mass**2 + 10.0 * mass * width_scale)
    right_edges = sorted(
        {b_edge, s_tail} | {t for t in thresholds + [mass**2] if b_edge + 1e-12 < t < s_tail - 1e-12}
    )
    int_right = 0.0j
    for e0, e1 in zip(right_edges[:-1], right_edges[1:]):
        xr, wr = _tan_mapped_finite_panel(e0, e1, mass, width_scale, 48)
        sig_r = _eval_sigma_v(channel, xr, params, sum_rule_raw, config.omega_include_pi0gamma)
        int_right += complex(np.sum(wr * sig_r / (xr - s_c)))
    xt, wt = _algebraic_tail_quadrature(s_tail, 1.0, 48)
    sig_t = _eval_sigma_v(channel, xt, params, sum_rule_raw, config.omega_include_pi0gamma)
    int_right += complex(np.sum(wt * sig_t / (xt - s_c)))

    return int_left + int_mid + log_term + int_right


def build_vector_channel_rep(
    channel: str,
    residue: float,
    is_narrow: bool,
    params: ALPTFFParameters,
    config: TFFModelConfig,
) -> PropagatorSpectralRep:
    """Construct PropagatorSpectralRep for rho, omega, phi, or effective higher vector V'."""
    if channel == "V_prime":
        mass = params.m_v_prime
        return PropagatorSpectralRep(
            name="V_prime",
            is_narrow=True,
            mass=mass,
            residue=1.0,
            w_zero=1.0,
            r_eff=mass**2,
            p_disp_zero=1.0 / (mass**2),
            sum_rule_raw=1.0,
            s_thr=mass**2,
            x_grid=np.array([mass**2], dtype=float),
            quad_weights=np.array([1.0], dtype=float),
            im_p_over_pi=np.array([1.0], dtype=float),
            k_disp_weights=np.array([1.0], dtype=float),
        )

    mass_map = {"rho": params.m_rho, "omega": params.m_omega, "phi": params.m_phi}
    mass = mass_map[channel]
    w_zero = residue / (mass**2)

    if is_narrow:
        return PropagatorSpectralRep(
            name=channel,
            is_narrow=True,
            mass=mass,
            residue=residue,
            w_zero=w_zero,
            r_eff=residue,
            p_disp_zero=1.0 / (mass**2),
            sum_rule_raw=1.0,
            s_thr=mass**2,
            x_grid=np.array([mass**2], dtype=float),
            quad_weights=np.array([1.0], dtype=float),
            im_p_over_pi=np.array([1.0], dtype=float),
            k_disp_weights=np.array([1.0], dtype=float),
        )

    _m, s_thr, sum_rule_raw, p0, x_grid, wx, im_p_over_pi, k_disp_w = _build_dispersive_spectral_grid(
        channel=channel,
        params=params,
        omega_include_pi0gamma=config.omega_include_pi0gamma,
        n_quad_rho=config.n_quad_rho,
        n_quad_omega=config.n_quad_omega,
        n_quad_phi_panel=config.n_quad_phi_panel,
    )
    # lim_{s -> -oo} (-s) W_V^{disp}(s) = (R_V / M_V^2) / P_V^{disp}(0)
    r_eff = w_zero / p0
    return PropagatorSpectralRep(
        name=channel,
        is_narrow=False,
        mass=mass,
        residue=residue,
        w_zero=w_zero,
        r_eff=r_eff,
        p_disp_zero=p0,
        sum_rule_raw=sum_rule_raw,
        s_thr=s_thr,
        x_grid=x_grid,
        quad_weights=wx,
        im_p_over_pi=im_p_over_pi,
        k_disp_weights=k_disp_w,
    )


def eval_channel_phat(
    rep: PropagatorSpectralRep,
    s: complex | float,
    params: ALPTFFParameters,
    config: TFFModelConfig,
) -> complex:
    """Evaluate normalized propagator factor P_hat_i(s) (with P_hat_i(0) == 1)."""
    if rep.is_narrow:
        return complex((rep.mass**2) / (rep.mass**2 - complex(s)))
    p_s = eval_dispersive_propagator(rep.name, s, params=params, config=config)
    return p_s / rep.p_disp_zero


# ---------------------------------------------------------------------------
# 3. 2-loop QCD singlet RG and asymptotic coefficient barF_asym^a (WP2)
# ---------------------------------------------------------------------------

def _run_as_2loop(mu_end: float, mu_start: float, a_s_start: float, nf: int) -> float:
    """Integrate mu^2 da_s / d mu^2 = -beta_0 a_s^2 - beta_1 a_s^3 (a_s = alpha_s / pi)."""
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


@lru_cache(maxsize=64)
def singlet_rg_factor_2loop(
    mu_final: float,
    mu_0: float,
    alpha_s_mz: float = 0.1180,
    m_z: float = 91.1876,
    m_b: float = 4.18,
    m_c: float = 1.27,
) -> float:
    """Evaluate 2-loop QCD singlet axial-current RG factor E_0(mu_final; mu_0) with N_f = 3 -> 4 -> 5.

    Matches Bali:2021qem Sec. 4.1.2 and alp-axial-asymptotic-tff.md:
        r_1^{(Nf)} = 6 N_f / (33 - 2 N_f) = (2/3, 24/25, 30/23) for N_f = (3, 4, 5).
    """
    a_mz = alpha_s_mz / math.pi
    a_mb = _run_as_2loop(m_b, m_z, a_mz, nf=5)
    a_mc = _run_as_2loop(m_c, m_b, a_mb, nf=4)
    a_mu0 = _run_as_2loop(mu_0, m_c, a_mc, nf=3)

    r1 = {3: 2.0 / 3.0, 4: 24.0 / 25.0, 5: 30.0 / 23.0}
    if math.isinf(mu_final):
        exponent = r1[3] * (a_mc - a_mu0) + r1[4] * (a_mb - a_mc) + r1[5] * (0.0 - a_mb)
    elif mu_final <= m_c:
        a_end = _run_as_2loop(mu_final, m_c, a_mc, nf=3)
        exponent = r1[3] * (a_end - a_mu0)
    elif mu_final <= m_b:
        a_end = _run_as_2loop(mu_final, m_c, a_mc, nf=4)
        exponent = r1[3] * (a_mc - a_mu0) + r1[4] * (a_end - a_mc)
    else:
        a_end = _run_as_2loop(mu_final, m_b, a_mb, nf=5)
        exponent = r1[3] * (a_mc - a_mu0) + r1[4] * (a_mb - a_mc) + r1[5] * (a_end - a_mb)
    return math.exp(exponent)


def compute_bar_f_asym(
    sources: ALPSourceSolution,
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> tuple[float, float, float, float, float, float]:
    """Compute source-linear barF_asym^a(m_a; mu) in GeV and its U(3) + heavy-quark split.

    Returns (bar_f_total, bar_f_I1, bar_f_8, bar_f_0, bar_f_heavy, e0_singlet).
    """
    e0 = (
        singlet_rg_factor_2loop(
            mu_final=config.mu_rg_final,
            mu_0=config.mu_0,
            alpha_s_mz=params.alpha_s_mz,
            m_z=params.m_z,
            m_b=params.m_b,
            m_c=params.m_c,
        )
        if config.use_singlet_rg
        else 1.0
    )

    pref = (params.f_pi**2) / sources.f_a
    f_a_3 = pref * float(np.dot(LAMBDA_3_DIAG, sources.s_diag))
    f_a_8 = pref * float(np.dot(LAMBDA_8_DIAG, sources.s_diag))
    f_a_0 = pref * float(np.dot(LAMBDA_0_DIAG, sources.s_diag))

    bar_f_i1 = 2.0 * f_a_3
    bar_f_8 = (2.0 / math.sqrt(3.0)) * f_a_8
    bar_f_0 = (4.0 * math.sqrt(2.0) / math.sqrt(3.0)) * e0 * f_a_0
    bar_f_heavy = (8.0 / 3.0) * sources.f_a_c + (2.0 / 3.0) * sources.f_a_b
    bar_f_total = bar_f_i1 + bar_f_8 + bar_f_0 + bar_f_heavy
    return bar_f_total, bar_f_i1, bar_f_8, bar_f_0, bar_f_heavy, e0


# ---------------------------------------------------------------------------
# 4. Massive asymptotic spectral TFF (Messerli:2025rnv Eq. (4.7))
# ---------------------------------------------------------------------------

def asymptotic_threshold(s_m: float, m_a: float) -> float:
    """Shifted lower branch point s_thr(s_m, m_a) = s_m - (m_a / 2) sqrt(4 s_m - m_a^2)."""
    if 4.0 * s_m <= m_a**2:
        raise ValueError(f"Invalid asymptotic matching scale: 4 s_m = {4.0*s_m} <= m_a^2 = {m_a**2}")
    return s_m - 0.5 * m_a * math.sqrt(4.0 * s_m - m_a**2)


def validate_asymptotic_guard(s_m: float, m_a: float, enforce: bool = True) -> float:
    """Assert Messerli:2025rnv Eq. (4.11) reality guard s_m > 1.25 m_a^2 (4 s_thr > m_a^2)."""
    if enforce and s_m <= 1.25 * m_a**2:
        raise ValueError(
            f"Asymptotic analyticity guard violated: s_m = {s_m:.4f} GeV^2 <= 1.25 m_a^2 = "
            f"{1.25 * m_a**2:.4f} GeV^2 (m_a = {m_a:.4f} GeV). "
            "Require s_m > 1.25 m_a^2 so 4 s_thr(s_m, m_a) > m_a^2."
        )
    return asymptotic_threshold(s_m, m_a)


@lru_cache(maxsize=16)
def _gl_nodes_weights(n: int) -> tuple[np.ndarray, np.ndarray]:
    return np.polynomial.legendre.leggauss(n)


def eval_asymptotic_tff(
    s1: complex | float,
    s2: complex | float,
    bar_f_asym: float,
    s_m: float,
    m_a: float,
    n_quad: int = 64,
    enforce_guard: bool = True,
) -> complex:
    """Evaluate Messerli:2025rnv Eq. (4.7) massive asymptotic TFF for real or complex (s_1, s_2).

    Uses the cancellation-free rationalized form g_a(v, s) = f_a^{asym}(v, s) / m_a^4
    (smooth down to m_a = 0, matching Eq. (4.5)), exact holomorphic factorization
    sqrt(rad) = 2 sqrt(s_+(v) - s) sqrt(s_-(v) - s) on C \\ [s_thr(s_m, m_a), oo),
    exact analytic derivative for the removable s_1 = s_2 diagonal, and scale-adapted
    Gauss-Legendre quadrature over v in [2 s_m, oo).
    """
    validate_asymptotic_guard(s_m, m_a, enforce=enforce_guard)
    if bar_f_asym == 0.0:
        return 0.0j

    s1_c = complex(s1)
    s2_c = complex(s2)
    if s1_c == 0.0 or s2_c == 0.0:
        return 0.0j

    # Scale-adapted algebraic map v = 2 s_m + L * (1 + xi) / (1 - xi), xi in (-1, 1)
    xi, w_xi = _gl_nodes_weights(n_quad)
    v_min = 2.0 * s_m
    scale_l = max(v_min, abs(s1_c) + abs(s2_c))
    one_minus_xi = 1.0 - xi
    v = v_min + scale_l * (1.0 + xi) / one_minus_xi
    dv = w_xi * (2.0 * scale_l / (one_minus_xi * one_minus_xi))

    if m_a == 0.0:
        # Exact massless limit Messerli:2025rnv Eq. (4.5) with x = v / 2
        x = 0.5 * v
        dx = 0.5 * dv
        val = np.sum(dx * (s1_c * s2_c) / (((x - s1_c) ** 2) * ((x - s2_c) ** 2)))
        return complex(bar_f_asym * val)

    ma2 = m_a * m_a
    # Exact holomorphic square root across C \ [s_thr(s_m, m_a), oo):
    # (v - 2 s)^2 - 2 m_a^2 v + m_a^4 = 4 (s_+(v) - s)(s_-(v) - s)
    half_shift = 0.5 * m_a * np.sqrt(2.0 * v - ma2)
    s_plus = 0.5 * v + half_shift
    s_minus = 0.5 * v - half_shift

    def g_and_dg(s_val: complex) -> tuple[np.ndarray, np.ndarray]:
        a = v - 2.0 * s_val
        sr = 2.0 * np.sqrt(s_plus - s_val) * np.sqrt(s_minus - s_val)
        denom_d = (a * a - ma2 * v) + a * sr
        sr_d = sr * denom_d
        g_val = (4.0 * s_val * (v - s_val)) / sr_d
        # Exact derivative d/ds [sr * denom_d] = -(2 a / sr) * denom_d - 2 (a + sr)^2
        d_sr_d = -(2.0 * a / sr) * denom_d - 2.0 * (a + sr) ** 2
        dg_val = (4.0 * a - g_val * d_sr_d) / sr_d
        return g_val, dg_val

    scale_s = max(1.0, abs(s1_c), abs(s2_c))
    if abs(s1_c - s2_c) < 1e-6 * scale_s:
        # Symmetric diagonal: error vs exact s1 != s2 is O((s1 - s2)^2) < 1e-12
        s_mid = 0.5 * (s1_c + s2_c)
        g_mid, dg_mid = g_and_dg(s_mid)
        p_fac = (v - 2.0 * s_mid) / (v - s_mid)
        dp_fac = -v / ((v - s_mid) ** 2)
        integrand = (s_mid * (dp_fac * g_mid + p_fac * dg_mid) - p_fac * g_mid) / (v - 2.0 * s_mid)
        return complex(bar_f_asym * np.sum(dv * integrand))

    g1, _ = g_and_dg(s1_c)
    g2, _ = g_and_dg(s2_c)
    denom_sum = v - s1_c - s2_c
    diff_s = s1_c - s2_c
    term1 = (s2_c / (v - s1_c)) * (1.0 / denom_sum - 1.0 / diff_s) * g1
    term2 = (s1_c / (v - s2_c)) * (1.0 / denom_sum + 1.0 / diff_s) * g2
    return complex(-bar_f_asym * np.sum(dv * (term1 + term2)))


# ---------------------------------------------------------------------------
# 5. Low-energy Kampf:2011ty U(3)-EOM coefficients and full spectral assembly
# ---------------------------------------------------------------------------

def neutral_vector_generators(theta_v: float) -> dict[str, np.ndarray]:
    """Orthonormal diagonal neutral vector generators {T_rho, T_omega, T_phi}."""
    t_rho = np.array([1.0, -1.0, 0.0], dtype=float) / math.sqrt(2.0)
    t_omega_i = np.array([1.0, 1.0, 0.0], dtype=float) / math.sqrt(2.0)
    t_phi_i = np.array([0.0, 0.0, 1.0], dtype=float)
    c_th = math.cos(theta_v)
    s_th = math.sin(theta_v)
    t_omega = c_th * t_omega_i - s_th * t_phi_i
    t_phi = s_th * t_omega_i + c_th * t_phi_i
    return {"rho": t_rho, "omega": t_omega, "phi": t_phi}


def resolve_kampf_couplings(
    params: ALPTFFParameters,
    config: TFFModelConfig,
) -> tuple[float, float, float, float]:
    """Resolve canonical (kappa_3^{PV}, kappa^{VVP}, delta_BL, delta_A) for the selected variant."""
    f_sq = params.f_pi**2
    m_v2 = params.m_v_ref**2
    k3_pv_bl_unit = f_sq / (32.0 * math.sqrt(2.0) * params.d_m * params.f_v)
    k_vvp_unit = f_sq * m_v2 / (16.0 * params.d_m * params.f_v**2)

    if config.kampf_variant == "BL":
        delta_bl = 0.0 if config.delta_bl is None else config.delta_bl
        if config.kappa_vvp_canon is not None:
            k_vvp = config.kappa_vvp_canon
            delta_a = k_vvp / k_vvp_unit - 1.0
        else:
            delta_a = 0.0 if config.delta_a is None else config.delta_a
            k_vvp = k_vvp_unit * (1.0 + delta_a)
        k3_pv = k3_pv_bl_unit * (1.0 + delta_bl)
    elif config.kampf_variant == "BL_fit":
        delta_bl = -0.055 if config.delta_bl is None else config.delta_bl
        if config.delta_a is not None:
            delta_a = config.delta_a
            k_vvp = k_vvp_unit * (1.0 + delta_a)
        else:
            k_vvp = 0.57 if config.kappa_vvp_canon is None else config.kappa_vvp_canon
            delta_a = k_vvp / k_vvp_unit - 1.0
        k3_pv = k3_pv_bl_unit * (1.0 + delta_bl)
    elif config.kampf_variant == "LMD":
        k3_pv = 0.0
        k_vvp = 0.0
        delta_bl = -1.0
        delta_a = -1.0
    else:
        raise ValueError(
            f"kampf_variant must be 'BL', 'BL_fit', or 'LMD'; received {config.kampf_variant!r}"
        )

    return k3_pv, k_vvp, delta_bl, delta_a


def compute_kampf_u3_coefficients(
    sources: ALPSourceSolution,
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> tuple[float, dict[str, float], dict[tuple[str, str], float], dict[str, float]]:
    """Compute exact U(3)-EOM partial-fraction coefficients (C_UV, A_i^{U(3)}, B_{ij}^{U(3)}, R_i).

    Implements alp-kampf-tff-mapping.md Section 4 with universal residues R_i = F_V tr(T_i Q),
    arbitrary split vector masses (M_rho, M_omega, M_phi), degenerate or split excited-P masses
    (M_{P_1}, M_{P_2}, M_{P_3}), and optional OZI double-trace couplings (kappa_{13}^V, kappa_1^{VV}, d_{m0}).
    """
    k3_pv, k_vvp, _delta_bl, _delta_a = resolve_kampf_couplings(params, config)

    vec_gens = neutral_vector_generators(params.theta_v)
    vec_names = ("rho", "omega", "phi")
    vec_masses = {"rho": params.m_rho, "omega": params.m_omega, "phi": params.m_phi}
    vec_residues = {
        name: params.f_v * float(np.dot(vec_gens[name], CHARGE_DIAG)) for name in vec_names
    }

    # Tree-level excited pseudoscalar matrix P_a(m_a^2)
    tr_y = float(np.sum(sources.y_a_diag))
    p_a_diag = np.zeros(3, dtype=float)
    for gen_p, m_pk in zip(EXCITED_P_GENERATORS, params.m_p_masses):
        denom = m_pk**2 - sources.m_a**2
        if abs(denom) < 1e-12:
            raise ValueError(f"ALP mass m_a = {sources.m_a} GeV coincides with excited P mass {m_pk} GeV")
        coeff_k = (
            params.d_m * float(np.dot(gen_p, sources.y_a_diag))
            + (config.d_m0 / 3.0) * float(np.sum(gen_p)) * tr_y
        ) / denom
        p_a_diag += coeff_k * gen_p

    # Exact UV constant residual C_UV = c_gamma / (4 pi^2 f_a) (0 identically for c_gamma = 0)
    c_uv = sources.c_gamma_uv / (4.0 * math.pi**2 * sources.f_a)

    f_sq = params.f_pi**2
    f_v = params.f_v
    m_v2 = params.m_v_ref**2
    nc_over_8pi2 = params.n_c / (8.0 * math.pi**2)

    a_single: dict[str, float] = {}
    for name in vec_names:
        t_i = vec_gens[name]
        m_i2 = vec_masses[name] ** 2
        tr_ti_q = float(np.dot(t_i, CHARGE_DIAG))
        tr_ti_q_u = float(np.dot(t_i * CHARGE_DIAG, sources.u_a_diag))
        tr_ti_q_p = float(np.dot(t_i * CHARGE_DIAG, p_a_diag))

        a_single[name] = (
            tr_ti_q_u
            * (nc_over_8pi2 * (m_v2 - m_i2) / f_v - f_sq / f_v + 32.0 * math.sqrt(2.0) * params.d_m * k3_pv)
            - 16.0 * math.sqrt(2.0) * k3_pv * tr_ti_q_p
            - 8.0 * math.sqrt(2.0) * config.kappa_13_v * tr_ti_q * tr_y
        )

    b_double: dict[tuple[str, str], float] = {}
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
            tr_ti_tj_u = float(np.dot(t_i * t_j, sources.u_a_diag))
            tr_ti_tj_p = float(np.dot(t_i * t_j, p_a_diag))

            b_double[(name_i, name_j)] = (
                tr_ti_tj_u * (f_sq * sources.m_a**2 / (f_v**2) + (m_i2 + m_j2) * b_mass_factor)
                + 16.0 * k_vvp * tr_ti_tj_p
                + 16.0 * config.kappa_1_vv * tr_ti_tj * tr_y
            )

    return c_uv, a_single, b_double, vec_residues


def spectral_decomposition_from_sources(
    sources: ALPSourceSolution,
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> SpectralDecomposition:
    """Export the exact spectral decomposition of F_{a gamma* gamma*} from solved ALP sources."""
    if config.matching not in ("A", "B"):
        raise ValueError(f"matching must be 'A' or 'B'; received {config.matching!r}")
    if config.rho_mode not in ("dispersive", "narrow"):
        raise ValueError(f"rho_mode must be 'dispersive' or 'narrow'; received {config.rho_mode!r}")
    if config.isoscalar_mode not in ("narrow", "dressed"):
        raise ValueError(
            f"isoscalar_mode must be 'narrow' or 'dressed'; received {config.isoscalar_mode!r}"
        )

    s_thr_asym = validate_asymptotic_guard(
        config.s_m, sources.m_a, enforce=config.enforce_analyticity_guard
    )
    c_uv, a_single, b_double, vec_residues = compute_kampf_u3_coefficients(
        sources=sources, params=params, config=config
    )

    channels: dict[str, PropagatorSpectralRep] = {
        "rho": build_vector_channel_rep(
            "rho", vec_residues["rho"], config.rho_mode == "narrow", params, config
        ),
        "omega": build_vector_channel_rep(
            "omega", vec_residues["omega"], config.isoscalar_mode == "narrow", params, config
        ),
        "phi": build_vector_channel_rep(
            "phi", vec_residues["phi"], config.isoscalar_mode == "narrow", params, config
        ),
    }

    vec_names = ("rho", "omega", "phi")
    double_terms: list[DoublePropagatorTerm] = []
    single_terms: list[SinglePropagatorTerm] = []

    for name_i in vec_names:
        wi0 = channels[name_i].w_zero
        for name_j in vec_names:
            wj0 = channels[name_j].w_zero
            bij = b_double[(name_i, name_j)]
            double_terms.append(
                DoublePropagatorTerm(
                    channel_1=name_i,
                    channel_2=name_j,
                    coeff_w=bij,
                    coeff_phat=bij * wi0 * wj0,
                )
            )

    bar_f_phys, bar_f_i1, bar_f_8, bar_f_0, bar_f_heavy, e0 = compute_bar_f_asym(
        sources=sources, params=params, config=config
    )

    if config.matching == "A":
        # Prescription A: soften A_i [W_i(s_1) + W_i(s_2)] -> A_i [W_i(s_1) P_hat_{V'}(s_2) + P_hat_{V'}(s_1) W_i(s_2)]
        channels["V_prime"] = build_vector_channel_rep("V_prime", 1.0, True, params, config)
        for name_i in vec_names:
            ai = a_single[name_i]
            wi0 = channels[name_i].w_zero
            double_terms.append(
                DoublePropagatorTerm(
                    channel_1=name_i,
                    channel_2="V_prime",
                    coeff_w=ai,
                    coeff_phat=ai * wi0,
                )
            )
            double_terms.append(
                DoublePropagatorTerm(
                    channel_1="V_prime",
                    channel_2=name_i,
                    coeff_w=ai,
                    coeff_phat=ai * wi0,
                )
            )
        bar_f_eff = bar_f_phys if config.include_asymptotic else 0.0
    else:
        # Prescription B: keep single-propagator terms unsoftened and shift asymptotic weight
        # using exact large-Q^2 asymptotic factor R_i^{eff} = R_i / (M_i^2 P_i^{disp}(0))
        sum_reff_a = 0.0
        for name_i in vec_names:
            ai = a_single[name_i]
            wi0 = channels[name_i].w_zero
            single_terms.append(
                SinglePropagatorTerm(
                    channel=name_i,
                    coeff_w=ai,
                    coeff_phat=ai * wi0,
                )
            )
            sum_reff_a += channels[name_i].r_eff * ai
        bar_f_eff = (bar_f_phys - 6.0 * sum_reff_a) if config.include_asymptotic else 0.0

    # Exact F(0, 0) = C_UV + sum(double_terms coeff_phat) + 2 sum(single_terms coeff_phat)
    f_00 = (
        c_uv
        + sum(term.coeff_phat for term in double_terms)
        + 2.0 * sum(term.coeff_phat for term in single_terms)
    )

    asym_spec = AsymptoticSpec(
        bar_f_asym_phys=bar_f_phys,
        bar_f_asym_eff=bar_f_eff,
        bar_f_asym_isovector=bar_f_i1,
        bar_f_asym_octet=bar_f_8,
        bar_f_asym_singlet=bar_f_0,
        bar_f_asym_heavy=bar_f_heavy,
        e0_singlet=e0,
        s_m=config.s_m,
        m_a=sources.m_a,
        s_thr_asym=s_thr_asym,
    )

    return SpectralDecomposition(
        m_a=sources.m_a,
        c_uv=c_uv,
        f_00=f_00,
        a_single=a_single,
        b_double=b_double,
        channels=channels,
        double_terms=tuple(double_terms),
        single_terms=tuple(single_terms),
        asymptotic=asym_spec,
        sources=sources,
        matching=config.matching,
        kampf_variant=config.kampf_variant,
    )


def spectral_decomposition(
    m_a: float,
    couplings: ALPCouplings = ALPCouplings(),
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> SpectralDecomposition:
    """Solve Alda:2026nrd no-mixing U(3) sources and export the full TFF spectral decomposition."""
    sources = solve_nomixing_u3_sources(
        m_a=m_a,
        couplings=couplings,
        params=params,
        pole_guard_half_width=config.pole_guard_half_width,
        pole_guard_mode=config.pole_guard_mode,
    )
    return spectral_decomposition_from_sources(sources=sources, params=params, config=config)


def evaluate_tff_from_decomposition(
    decomp: SpectralDecomposition,
    s1: complex | float,
    s2: complex | float,
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> complex:
    """Evaluate F_{a gamma* gamma*}(s_1, s_2) in GeV^-1 from a SpectralDecomposition."""
    phat_1 = {
        name: eval_channel_phat(rep, s1, params=params, config=config)
        for name, rep in decomp.channels.items()
    }
    phat_2 = {
        name: eval_channel_phat(rep, s2, params=params, config=config)
        for name, rep in decomp.channels.items()
    }

    total = complex(decomp.c_uv)
    for dterm in decomp.double_terms:
        total += dterm.coeff_phat * phat_1[dterm.channel_1] * phat_2[dterm.channel_2]
    for sterm in decomp.single_terms:
        total += sterm.coeff_phat * (phat_1[sterm.channel] + phat_2[sterm.channel])

    if config.include_asymptotic and decomp.asymptotic.bar_f_asym_eff != 0.0:
        total += eval_asymptotic_tff(
            s1=s1,
            s2=s2,
            bar_f_asym=decomp.asymptotic.bar_f_asym_eff,
            s_m=decomp.asymptotic.s_m,
            m_a=decomp.asymptotic.m_a,
            n_quad=config.n_quad_asym,
            enforce_guard=config.enforce_analyticity_guard,
        )

    return total


def evaluate_tff(
    s1: complex | float,
    s2: complex | float,
    m_a: float,
    couplings: ALPCouplings = ALPCouplings(),
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> complex:
    """Evaluate the source-linear doubly virtual ALP TFF F_{a gamma* gamma*}(s_1, s_2) in GeV^-1."""
    decomp = spectral_decomposition(m_a=m_a, couplings=couplings, params=params, config=config)
    return evaluate_tff_from_decomposition(decomp, s1=s1, s2=s2, params=params, config=config)


def evaluate_gluophilic_tff(
    s1: complex | float,
    s2: complex | float,
    m_a: float,
    c_g: float = 1.0,
    f_a: float = 1.0,
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> complex:
    """Convenience evaluator for a purely gluophilic ALP (c_q^{AP} = c_gamma = 0 at mu_had)."""
    return evaluate_tff(
        s1=s1,
        s2=s2,
        m_a=m_a,
        couplings=gluophilic_couplings(c_g=c_g, f_a=f_a),
        params=params,
        config=config,
    )


def extract_meson_pole_residue(
    meson: str,
    s1: complex | float,
    s2: complex | float,
    couplings: ALPCouplings = ALPCouplings(),
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
) -> dict[str, complex | float]:
    """Extract lim_{m_a -> m_P} (m_P^2 - m_a^2) F_{a gamma* gamma*}(s_1, s_2) and F_{P gamma* gamma*}.

    Returns a dictionary containing:
        - 'mass_GeV': LO meson mass m_P (GeV)
        - 'mixing_residue': lim_{m_a -> m_P} (m_P^2 - m_a^2) w_P^{(a)} (GeV^2)
        - 'f_meson': physical on-shell meson TFF F_{P gamma* gamma*}(s_1, s_2) (GeV^-1)
        - 'f_pole_residue': raw ALP pole residue mixing_residue * f_meson (GeV)
        - 'bar_f_asym_meson': physical barF_asym^P(mu) (GeV)
    """
    m_p, profile = meson_pole_source_profile(meson, params=params)
    decomp = spectral_decomposition_from_sources(sources=profile, params=params, config=config)
    f_meson = evaluate_tff_from_decomposition(decomp, s1=s1, s2=s2, params=params, config=config)
    mix_res = meson_mixing_residue(meson, couplings=couplings, params=params)
    return {
        "mass_GeV": m_p,
        "mixing_residue": mix_res,
        "f_meson": f_meson,
        "f_pole_residue": mix_res * f_meson,
        "bar_f_asym_meson": decomp.asymptotic.bar_f_asym_phys,
    }


def bound_ozi_couplings_from_eta_etap(
    params: ALPTFFParameters = ALPTFFParameters(),
    config: TFFModelConfig = TFFModelConfig(),
    f_eta_exp: float = 0.2736,
    f_eta_err: float = 0.0048,
    f_etap_exp: float = 0.3437,
    f_etap_err: float = 0.0055,
) -> dict[str, float]:
    """Quantify individual and simultaneous bounds on OZI couplings (kappa_{13}^V, kappa_1^{VV}).

    At (0, 0), both double-trace OZI couplings enter proportional to tr(Y_P):
        Delta F_P(0, 0) = tr(Y_P) * [ s_{13} * kappa_{13}^V + s_1 * kappa_1^{VV} ],
    with s_{13} = -16 sqrt(2) F_V sum_i [tr(T_i Q)]^2 / M_i^2 and
    s_1 = +16 F_V^2 sum_i [tr(T_i Q)]^2 / M_i^4.
    Because tr(Y_eta) < 0 while tr(Y_{eta'}) > 0, comparing against Messerli:2025rnv Eq. (3.2)
    places tight quantitative bounds on |kappa_{13}^V| and |kappa_1^{VV}|.
    """
    vec_gens = neutral_vector_generators(params.theta_v)
    vec_masses = {"rho": params.m_rho, "omega": params.m_omega, "phi": params.m_phi}
    sum_tq2_m2 = sum((float(np.dot(vec_gens[n], CHARGE_DIAG)) ** 2) / (vec_masses[n] ** 2) for n in vec_masses)
    sum_tq2_m4 = sum((float(np.dot(vec_gens[n], CHARGE_DIAG)) ** 2) / (vec_masses[n] ** 4) for n in vec_masses)

    s_13 = -16.0 * math.sqrt(2.0) * params.f_v * sum_tq2_m2
    s_1 = 16.0 * (params.f_v**2) * sum_tq2_m4

    _, prof_eta = meson_pole_source_profile("eta", params=params)
    _, prof_etap = meson_pole_source_profile("etap", params=params)
    tr_y_eta = float(np.sum(prof_eta.y_a_diag))
    tr_y_etap = float(np.sum(prof_etap.y_a_diag))

    base_eta = extract_meson_pole_residue("eta", 0.0, 0.0, params=params, config=config)["f_meson"].real
    base_etap = extract_meson_pole_residue("etap", 0.0, 0.0, params=params, config=config)["f_meson"].real

    # Residual discrepancies Delta F_P = F_exp - F_LO
    d_eta = f_eta_exp - base_eta
    d_etap = f_etap_exp - base_etap

    # 2-sigma allowed envelope on c_ozi = s_13 * kappa_13_V + s_1 * kappa_1_VV
    # from eta alone and from eta' alone, plus weighted least-squares fit of c_ozi
    c_ozi_from_eta = d_eta / tr_y_eta
    c_ozi_from_etap = d_etap / tr_y_etap
    c_ozi_eta_2sig_bound = (abs(d_eta) + 2.0 * f_eta_err) / abs(tr_y_eta)
    c_ozi_etap_2sig_bound = (abs(d_etap) + 2.0 * f_etap_err) / abs(tr_y_etap)

    w_eta = (tr_y_eta / f_eta_err) ** 2
    w_etap = (tr_y_etap / f_etap_err) ** 2
    c_ozi_fit = (d_eta * tr_y_eta / (f_eta_err**2) + d_etap * tr_y_etap / (f_etap_err**2)) / (w_eta + w_etap)

    # Conservative envelope covering both eta and eta' 2-sigma ranges:
    c_ozi_envelope = max(c_ozi_eta_2sig_bound, c_ozi_etap_2sig_bound)

    return {
        "base_f_eta_00": base_eta,
        "base_f_etap_00": base_etap,
        "tr_y_eta": tr_y_eta,
        "tr_y_etap": tr_y_etap,
        "s_13_GeV_inv": s_13,
        "s_1_GeV_inv2": s_1,
        "c_ozi_from_eta": c_ozi_from_eta,
        "c_ozi_from_etap": c_ozi_from_etap,
        "c_ozi_fit": c_ozi_fit,
        "c_ozi_envelope": c_ozi_envelope,
        "kappa_13_v_bound_eta_2sig": c_ozi_eta_2sig_bound / abs(s_13),
        "kappa_13_v_bound_etap_2sig": c_ozi_etap_2sig_bound / abs(s_13),
        "kappa_13_v_bound_envelope": c_ozi_envelope / abs(s_13),
        "kappa_1_vv_bound_eta_2sig": c_ozi_eta_2sig_bound / abs(s_1),
        "kappa_1_vv_bound_etap_2sig": c_ozi_etap_2sig_bound / abs(s_1),
        "kappa_1_vv_bound_envelope": c_ozi_envelope / abs(s_1),
    }


# ---------------------------------------------------------------------------
# 6. Unit test suite (--test)
# ---------------------------------------------------------------------------

class TestALPDoublyVirtualTFFLibrary(unittest.TestCase):
    """Comprehensive deterministic validation suite for the doubly virtual ALP TFF library."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.params = ALPTFFParameters()
        cls.cfg_a = TFFModelConfig(
            kampf_variant="BL",
            matching="A",
            rho_mode="dispersive",
            isoscalar_mode="narrow",
            s_m=1.5,
        )
        cls.cfg_b = TFFModelConfig(
            kampf_variant="BL",
            matching="B",
            rho_mode="dispersive",
            isoscalar_mode="narrow",
            s_m=1.5,
        )

    def test_dispersive_spectral_sum_rules_and_dispersion_consistency(self) -> None:
        cfg_dressed = TFFModelConfig(
            rho_mode="dispersive", isoscalar_mode="dressed", omega_include_pi0gamma=False
        )
        for ch in ("rho", "omega", "phi"):
            rep = build_vector_channel_rep(ch, 1.0, False, self.params, cfg_dressed)
            # Normalized spectral sum rule == 1 to < 1e-10 (far tighter than 1e-5 requirement)
            sum_rule_norm = float(np.sum(rep.quad_weights * rep.im_p_over_pi))
            self.assertAlmostEqual(sum_rule_norm, 1.0, places=10)
            # Zero-virtuality k_disp_weights sum == 1
            self.assertAlmostEqual(float(np.sum(rep.k_disp_weights)), 1.0, places=10)
            # Check raw sum rule is physically near 1 (O(1-7%))
            self.assertGreater(rep.sum_rule_raw, 0.90)
            self.assertLess(rep.sum_rule_raw, 1.15)

            # Dispersion-relation consistency at spacelike s < 0 against independent scipy.integrate.quad
            for s_sp in (-0.5, -2.5):
                p_val = eval_dispersive_propagator(ch, s_sp, self.params, cfg_dressed)
                self.assertAlmostEqual(p_val.imag, 0.0, places=12)
                # Direct Cauchy integral via quad on mapped variable x = s_thr + u / (1 - u)
                def _integrand(u: float) -> float:
                    x_val = rep.s_thr + u / (1.0 - u)
                    sig = float(
                        _eval_sigma_v(ch, x_val, self.params, rep.sum_rule_raw, False)
                    )
                    return sig / ((x_val - s_sp) * (1.0 - u) ** 2)

                u_peak = (rep.mass**2 - rep.s_thr) / (1.0 + rep.mass**2 - rep.s_thr)
                pts = [u_peak]
                if ch == "phi":
                    for thr_k in (4.0 * self.params.m_k_charged**2, 4.0 * self.params.m_k_neutral**2):
                        pts.append((thr_k - rep.s_thr) / (1.0 + thr_k - rep.s_thr))
                quad_val, _ = integrate.quad(_integrand, 0.0, 1.0, points=sorted(pts), epsrel=1e-9, limit=200)
                self.assertAlmostEqual(p_val.real, quad_val, delta=1e-6 * abs(quad_val))

            # Check Sokhotski-Plemelj imaginary part on timelike cut s = M_V^2 + i 0^+
            p_peak = eval_dispersive_propagator(ch, rep.mass**2, self.params, cfg_dressed)
            expected_im = math.pi * float(
                _eval_sigma_v(ch, rep.mass**2, self.params, rep.sum_rule_raw, False)
            )
            self.assertAlmostEqual(p_peak.imag, expected_im, delta=1e-9 * expected_im)
            # Check Schwarz reflection P(s*) == P(s)* at complex s
            s_cmp = complex(0.45, 0.18)
            p_plus = eval_dispersive_propagator(ch, s_cmp, self.params, cfg_dressed)
            p_minus = eval_dispersive_propagator(ch, s_cmp.conjugate(), self.params, cfg_dressed)
            self.assertAlmostEqual(p_plus.real, p_minus.real, places=10)
            self.assertAlmostEqual(p_plus.imag, -p_minus.imag, places=10)

        # Also check rho p_R configurability over [0.4, 1.2] GeV
        for p_r_val in (0.4, 0.77526, 1.2):
            p_mod = ALPTFFParameters(p_r_rho=p_r_val)
            rep_rho = build_vector_channel_rep("rho", 1.0, False, p_mod, self.cfg_a)
            self.assertAlmostEqual(float(np.sum(rep_rho.quad_weights * rep_rho.im_p_over_pi)), 1.0, places=10)

    def test_exact_preservation_of_f_00_across_variants_and_modes(self) -> None:
        m_a = 0.35
        couplings = gluophilic_couplings(c_g=1.0, f_a=1.0)
        f00_ref = evaluate_tff(0.0, 0.0, m_a, couplings, self.params, self.cfg_a)
        self.assertAlmostEqual(f00_ref.imag, 0.0, places=14)

        configs = [
            TFFModelConfig(matching="A", rho_mode="narrow", isoscalar_mode="narrow", s_m=1.5),
            TFFModelConfig(matching="A", rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.2),
            TFFModelConfig(matching="A", rho_mode="dispersive", isoscalar_mode="dressed", s_m=2.0),
            TFFModelConfig(matching="B", rho_mode="narrow", isoscalar_mode="narrow", s_m=1.5),
            TFFModelConfig(matching="B", rho_mode="dispersive", isoscalar_mode="dressed", s_m=1.8),
            TFFModelConfig(matching="A", rho_mode="dispersive", include_asymptotic=False, s_m=1.5),
        ]
        for cfg in configs:
            decomp = spectral_decomposition(m_a, couplings, self.params, cfg)
            val = evaluate_tff_from_decomposition(decomp, 0.0, 0.0, self.params, cfg)
            self.assertAlmostEqual(val.real, f00_ref.real, places=12)
            self.assertAlmostEqual(decomp.f_00, f00_ref.real, places=12)

    def test_exact_bose_symmetry_spacelike_timelike_complex(self) -> None:
        m_a = 0.65
        couplings = ALPCouplings(c_g=1.0, c_q_ap=(0.3, -0.2, 0.5), c_gamma=0.1, f_a=2.0)
        cfg_dressed = TFFModelConfig(matching="A", rho_mode="dispersive", isoscalar_mode="dressed", s_m=1.5)
        test_pairs = [
            (-0.4, -2.7),  # spacelike
            (0.25, -1.8),  # mixed timelike below rho peak / spacelike
            (0.60, 0.30),  # timelike above 2pi cut (causal +i0)
            (complex(-0.7, 0.4), complex(0.55, -0.25)),  # complex virtualities
            (complex(0.2, 0.8), complex(0.2, 0.8)),  # diagonal complex
        ]
        for cfg in (cfg_dressed, self.cfg_b):
            decomp = spectral_decomposition(m_a, couplings, self.params, cfg)
            for s1, s2 in test_pairs:
                f12 = evaluate_tff_from_decomposition(decomp, s1, s2, self.params, cfg)
                f21 = evaluate_tff_from_decomposition(decomp, s2, s1, self.params, cfg)
                self.assertAlmostEqual(f12.real, f21.real, places=11)
                self.assertAlmostEqual(f12.imag, f21.imag, places=11)

    def test_c_uv_zero_deep_euclidean_ope_and_brodsky_lepage_falloff(self) -> None:
        m_a = 0.42
        couplings = gluophilic_couplings(c_g=1.0, f_a=1.0)
        q2_big = 1e5

        for variant in ("BL", "BL_fit", "LMD"):
            for matching in ("A", "B"):
                for rho_mode in ("dispersive", "narrow"):
                    cfg = TFFModelConfig(
                        kampf_variant=variant,
                        matching=matching,
                        rho_mode=rho_mode,
                        isoscalar_mode="narrow",
                        s_m=1.5,
                    )
                    decomp = spectral_decomposition(m_a, couplings, self.params, cfg)
                    # Exact C_UV == 0 for c_gamma == 0
                    self.assertEqual(decomp.c_uv, 0.0)
                    # Symmetric deep-Euclidean limit Q^2 F(-Q^2, -Q^2) -> +(1/3) barF_asym^a(m_a; mu)
                    f_sym = evaluate_tff_from_decomposition(decomp, -q2_big, -q2_big, self.params, cfg)
                    expected = decomp.asymptotic.bar_f_asym_phys / 3.0
                    self.assertAlmostEqual(
                        q2_big * f_sym.real,
                        expected,
                        delta=5e-3 * abs(expected),
                        msg=f"Symmetric OPE mismatch for variant={variant}, matching={matching}, rho={rho_mode}",
                    )
                    # Brodsky-Lepage 1/Q^2 singly-virtual falloff in Prescription A
                    if matching == "A":
                        f_sv_1 = evaluate_tff_from_decomposition(decomp, -1e4, 0.0, self.params, cfg)
                        f_sv_2 = evaluate_tff_from_decomposition(decomp, -1e5, 0.0, self.params, cfg)
                        c1 = 1e4 * f_sv_1.real
                        c2 = 1e5 * f_sv_2.real
                        self.assertAlmostEqual(c1, c2, delta=5e-3 * max(1.0, abs(c2)))

    def test_source_linearity_and_guards(self) -> None:
        m_a = 0.30
        c1 = ALPCouplings(c_g=1.2, c_q_ap=(0.4, -0.3, 0.2), c_gamma=0.5, f_a=1.0, f_a_c=0.02, f_a_b=-0.01)
        c2 = ALPCouplings(c_g=-0.7, c_q_ap=(-0.1, 0.8, -0.5), c_gamma=-0.3, f_a=1.0, f_a_c=-0.01, f_a_b=0.03)
        alpha, beta = 1.7, -0.6
        c_lin = ALPCouplings(
            c_g=alpha * c1.c_g + beta * c2.c_g,
            c_q_ap=tuple(alpha * a + beta * b for a, b in zip(c1.c_q_ap, c2.c_q_ap)),
            c_gamma=alpha * c1.c_gamma + beta * c2.c_gamma,
            f_a=1.0,
            f_a_c=alpha * c1.f_a_c + beta * c2.f_a_c,
            f_a_b=alpha * c1.f_a_b + beta * c2.f_a_b,
        )
        for cfg in (self.cfg_a, self.cfg_b):
            for s1, s2 in ((0.0, 0.0), (-0.8, -2.3), (0.35, -1.2)):
                f1 = evaluate_tff(s1, s2, m_a, c1, self.params, cfg)
                f2 = evaluate_tff(s1, s2, m_a, c2, self.params, cfg)
                fl = evaluate_tff(s1, s2, m_a, c_lin, self.params, cfg)
                self.assertAlmostEqual(fl.real, (alpha * f1 + beta * f2).real, places=11)
                self.assertAlmostEqual(fl.imag, (alpha * f1 + beta * f2).imag, places=11)

        # Runtime analyticity guard: s_m <= 1.25 m_a^2 must raise ValueError
        with self.assertRaises(ValueError):
            evaluate_gluophilic_tff(
                -1.0, -1.0, m_a=1.0, config=TFFModelConfig(s_m=1.25)
            )
        with self.assertRaises(ValueError):
            evaluate_gluophilic_tff(
                -1.0, -1.0, m_a=0.95, config=TFFModelConfig(s_m=1.10)
            )

        # Pole degeneracy guard: raise mode inside narrow window around m_{pi^0}
        spectrum = diagonalize_neutral_meson_mass_matrix(self.params)
        with self.assertRaises(ValueError):
            solve_gluophilic_sources(
                m_a=spectrum.masses["pi0"] + 0.001,
                params=self.params,
                pole_guard_half_width=0.005,
                pole_guard_mode="raise",
            )

        # Verify LO U(3) EOM holds identically for general couplings
        sol = solve_nomixing_u3_sources(m_a, c1, self.params)
        eom_err = np.max(np.abs(sol.y_a_diag + 2.0 * m_a**2 * sol.u_a_diag - 2.0 * sol.z_a))
        self.assertLess(eom_err, 1e-13)

    def test_pole_residue_extractor_matches_numerical_limit(self) -> None:
        couplings = gluophilic_couplings(c_g=1.0, f_a=1.0)
        cfg_n = TFFModelConfig(
            matching="A", rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.5, pole_guard_mode="ignore"
        )
        for meson in ("pi0", "eta", "etap"):
            res = extract_meson_pole_residue(meson, -1.0, -2.5, couplings, self.params, cfg_n)
            m_p = res["mass_GeV"]
            # Two-sided limit (m_P^2 - m_a^2) F(s1, s2; m_a) as m_a -> m_P
            eps = 1e-5
            f_minus = evaluate_tff(-1.0, -2.5, m_p - eps, couplings, self.params, cfg_n)
            f_plus = evaluate_tff(-1.0, -2.5, m_p + eps, couplings, self.params, cfg_n)
            num_res = 0.5 * (
                (m_p**2 - (m_p - eps) ** 2) * f_minus + (m_p**2 - (m_p + eps) ** 2) * f_plus
            )
            self.assertAlmostEqual(
                num_res.real,
                res["f_pole_residue"].real,
                delta=1e-5 * abs(res["f_pole_residue"].real),
            )

    def test_meson_pole_benchmarks_and_ozi_bound(self) -> None:
        # Compare pi^0, eta, eta' pole residues against Hoferichter:2018kwz and Messerli:2025rnv
        # 1. pi^0 benchmark (F_{pi^0 gamma gamma} ~ 0.2744 GeV^-1 in Hoferichter:2018kwz, barF ~ 2 F_pi = 0.1846 GeV)
        pi0_00 = extract_meson_pole_residue("pi0", 0.0, 0.0, params=self.params, config=self.cfg_a)
        self.assertAlmostEqual(pi0_00["f_meson"].real, 0.2744, delta=0.01)
        self.assertAlmostEqual(pi0_00["bar_f_asym_meson"], 2.0 * self.params.f_pi, delta=0.01)

        # Singly-virtual & doubly-virtual Q^2 = 1, 4, 10 GeV^2 positivity and monotonic Q^2 * F approach
        for meson, f00_exp, f00_tol, bar_f_exp, bar_f_tol in (
            ("pi0", 0.2744, 0.015, 0.1846, 0.015),
            ("eta", 0.2736, 0.020, 0.186, 0.025),
            ("etap", 0.3437, 0.085, 0.264, 0.070),
        ):
            r00 = extract_meson_pole_residue(meson, 0.0, 0.0, params=self.params, config=self.cfg_a)
            self.assertAlmostEqual(r00["f_meson"].real, f00_exp, delta=f00_tol)
            self.assertAlmostEqual(r00["bar_f_asym_meson"], bar_f_exp, delta=bar_f_tol)
            for q2 in (1.0, 4.0, 10.0):
                r_sv = extract_meson_pole_residue(meson, -q2, 0.0, params=self.params, config=self.cfg_a)
                r_dv = extract_meson_pole_residue(meson, -q2, -q2, params=self.params, config=self.cfg_a)
                self.assertGreater(r_sv["f_meson"].real, 0.0)
                self.assertGreater(r_dv["f_meson"].real, 0.0)
                self.assertGreater(r_sv["f_meson"].real, r_dv["f_meson"].real)

        # OZI quantitative bound check
        ozi = bound_ozi_couplings_from_eta_etap(params=self.params, config=self.cfg_a)
        self.assertLess(ozi["tr_y_eta"], 0.0)
        self.assertGreater(ozi["tr_y_etap"], 0.0)
        # Verify bounds are O(10^-3 GeV^-1) for kappa_13^V and O(10^-2) for kappa_1^{VV}
        self.assertGreater(ozi["kappa_13_v_bound_envelope"], 1e-4)
        self.assertLess(ozi["kappa_13_v_bound_envelope"], 5e-2)
        self.assertGreater(ozi["kappa_1_vv_bound_envelope"], 1e-3)
        self.assertLess(ozi["kappa_1_vv_bound_envelope"], 5e-1)

        # Verify turning on kappa_13_V at the eta' bound shifts F_{eta'}(0,0) by the exact analytical amount
        k13_test = ozi["c_ozi_from_etap"] / ozi["s_13_GeV_inv"]
        cfg_k13 = TFFModelConfig(
            kampf_variant="BL", matching="A", rho_mode="dispersive", s_m=1.5, kappa_13_v=k13_test
        )
        etap_shifted = extract_meson_pole_residue("etap", 0.0, 0.0, params=self.params, config=cfg_k13)
        self.assertAlmostEqual(etap_shifted["f_meson"].real, 0.3437, places=6)

    def test_spectral_decomposition_grid_reconstruction_consistency(self) -> None:
        # Verify Step 6 consumer API: reconstructing F^{low+eff} directly from exported k_disp_weights
        # matches evaluate_tff_from_decomposition() to machine precision.
        m_a = 0.85
        couplings = gluophilic_couplings(c_g=1.0, f_a=1.0)
        for matching in ("A", "B"):
            cfg = TFFModelConfig(
                kampf_variant="BL",
                matching=matching,
                rho_mode="dispersive",
                isoscalar_mode="dressed",
                include_asymptotic=False,
                s_m=1.5,
            )
            decomp = spectral_decomposition(m_a, couplings, self.params, cfg)
            for s1, s2 in ((-0.7, -3.1), (complex(-0.4, 0.5), complex(0.3, -0.6))):
                phat1 = {
                    name: complex(np.sum(rep.k_disp_weights * rep.x_grid / (rep.x_grid - s1)))
                    for name, rep in decomp.channels.items()
                }
                phat2 = {
                    name: complex(np.sum(rep.k_disp_weights * rep.x_grid / (rep.x_grid - s2)))
                    for name, rep in decomp.channels.items()
                }
                recon = complex(decomp.c_uv)
                for dt in decomp.double_terms:
                    recon += dt.coeff_phat * phat1[dt.channel_1] * phat2[dt.channel_2]
                for st in decomp.single_terms:
                    recon += st.coeff_phat * (phat1[st.channel] + phat2[st.channel])
                direct = evaluate_tff_from_decomposition(decomp, s1, s2, self.params, cfg)
                self.assertAlmostEqual(recon.real, direct.real, places=12)
                self.assertAlmostEqual(recon.imag, direct.imag, places=12)


# ---------------------------------------------------------------------------
# 7. Deterministic benchmark summary printout
# ---------------------------------------------------------------------------

def main() -> None:
    """Print deterministic benchmark summary for dispersive propagators, meson poles, OZI bounds, and gluophilic ALP."""
    params = ALPTFFParameters()
    cfg_a = TFFModelConfig(
        kampf_variant="BL", matching="A", rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.5
    )
    cfg_b = TFFModelConfig(
        kampf_variant="BL", matching="B", rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.5
    )
    cfg_dressed = TFFModelConfig(
        kampf_variant="BL", matching="A", rho_mode="dispersive", isoscalar_mode="dressed", s_m=1.5
    )

    print("=== Doubly Virtual ALP TFF Library Benchmark Summary ===")
    print("Units: masses/f_pi/barF_asym in GeV; Q^2/s_m in GeV^2; F in GeV^-1.")
    print(f"Defaults: f_pi={params.f_pi} GeV, M_V={params.m_v_ref} GeV, M_P={params.m_p_masses[0]} GeV,")
    print(f"          M_V'={params.m_v_prime} GeV, s_m={cfg_a.s_m} GeV^2, mu_0={cfg_a.mu_0} GeV.\n")

    print("--- 1. Dispersive Breit-Wigner propagator diagnostics (Messerli:2025rnv Eqs. (3.10)-(3.15)) ---")
    for ch in ("rho", "omega", "phi"):
        rep = build_vector_channel_rep(ch, 1.0, False, params, cfg_dressed)
        norm_check = float(np.sum(rep.quad_weights * rep.im_p_over_pi))
        print(
            f"  {ch:5s}: s_thr={rep.s_thr:.5f} GeV^2, N_raw={rep.sum_rule_raw:.6f}, "
            f"int(sigma dx)={norm_check:.10f}, M_V^2 P(0)={rep.mass**2 * rep.p_disp_zero:.6f}, "
            f"R_eff/R={rep.r_eff / rep.residue:.6f}"
        )
    print()

    print("--- 2. Neutral-meson pole-residue benchmarks (Prescription A, BL, dispersive rho, narrow omega/phi) ---")
    print(
        f"{'Meson':>5s} {'m_P':>7s} {'F(0,0)':>9s} {'barF_asym':>10s} | "
        f"{'Q2F(-1,0)':>10s} {'Q2F(-4,0)':>10s} {'Q2F(-10,0)':>11s} | "
        f"{'Q2F(-1,-1)':>10s} {'Q2F(-4,-4)':>10s} {'Q2F(-10,-10)':>12s}"
    )
    for meson in ("pi0", "eta", "etap"):
        r00 = extract_meson_pole_residue(meson, 0.0, 0.0, params=params, config=cfg_a)
        sv = [q2 * extract_meson_pole_residue(meson, -q2, 0.0, params=params, config=cfg_a)["f_meson"].real for q2 in (1.0, 4.0, 10.0)]
        dv = [q2 * extract_meson_pole_residue(meson, -q2, -q2, params=params, config=cfg_a)["f_meson"].real for q2 in (1.0, 4.0, 10.0)]
        print(
            f"{meson:>5s} {r00['mass_GeV']:7.4f} {r00['f_meson'].real:9.5f} {r00['bar_f_asym_meson']:10.5f} | "
            f"{sv[0]:10.5f} {sv[1]:10.5f} {sv[2]:11.5f} | "
            f"{dv[0]:10.5f} {dv[1]:10.5f} {dv[2]:12.5f}"
        )
    print("  Literature benchmarks: F_{pi0}(0,0)=0.2744 (Hoferichter:2018kwz), barF^{pi0}=0.1846;")
    print("    F_{eta}(0,0)=0.2736(48), barF^{eta}=0.186(13); F_{etap}(0,0)=0.3437(55), barF^{etap}=0.264(13) (Messerli:2025rnv).\n")

    print("--- 3. Quantitative OZI-coupling bounds from F_{eta,eta'}(0,0) (Messerli:2025rnv Eq. (3.2)) ---")
    ozi = bound_ozi_couplings_from_eta_etap(params=params, config=cfg_a)
    print(f"  LO baseline: F_eta(0,0) = {ozi['base_f_eta_00']:.5f} GeV^-1, F_etap(0,0) = {ozi['base_f_etap_00']:.5f} GeV^-1")
    print(f"  tr(Y_eta) = {ozi['tr_y_eta']:+.5f} GeV, tr(Y_etap) = {ozi['tr_y_etap']:+.5f} GeV")
    print(f"  Sensitivity: s_13 = {ozi['s_13_GeV_inv']:+.5f} GeV^-1, s_1 = {ozi['s_1_GeV_inv2']:+.5f} GeV^-2")
    print(f"  2-sigma eta bound:   |kappa_13^V| <= {ozi['kappa_13_v_bound_eta_2sig']:.5f} GeV^-1, |kappa_1^{{VV}}| <= {ozi['kappa_1_vv_bound_eta_2sig']:.5f}")
    print(f"  2-sigma eta' bound:  |kappa_13^V| <= {ozi['kappa_13_v_bound_etap_2sig']:.5f} GeV^-1, |kappa_1^{{VV}}| <= {ozi['kappa_1_vv_bound_etap_2sig']:.5f}")
    print(f"  Conservative envelope: |kappa_13^V| <= {ozi['kappa_13_v_bound_envelope']:.5f} GeV^-1, |kappa_1^{{VV}}| <= {ozi['kappa_1_vv_bound_envelope']:.5f}\n")

    print("--- 4. Purely gluophilic ALP benchmarks (c_G = 1, c_q^{AP} = c_gamma = 0, f_a = 1 GeV) ---")
    print(
        f"{'m_a':>6s} {'c_gam_hat':>10s} {'F_A(0,0)':>10s} {'barF_asym':>10s} "
        f"{'F_A(-1,-1)':>11s} {'F_B(-1,-1)':>11s} {'F_A(-4,-4)':>11s} {'F_B(-4,-4)':>11s}"
    )
    for m_a in (0.01, 0.05, 0.25, 0.40, 0.65, 0.85, 1.00):
        cfg_a_m = cfg_dressed if m_a >= 0.75 else cfg_a
        cfg_b_m = TFFModelConfig(
            kampf_variant="BL",
            matching="B",
            rho_mode="dispersive",
            isoscalar_mode="dressed" if m_a >= 0.75 else "narrow",
            s_m=1.5,
        )
        da = spectral_decomposition(m_a, gluophilic_couplings(1.0, 1.0), params, cfg_a_m)
        db = spectral_decomposition(m_a, gluophilic_couplings(1.0, 1.0), params, cfg_b_m)
        fa_1 = evaluate_tff_from_decomposition(da, -1.0, -1.0, params, cfg_a_m).real
        fb_1 = evaluate_tff_from_decomposition(db, -1.0, -1.0, params, cfg_b_m).real
        fa_4 = evaluate_tff_from_decomposition(da, -4.0, -4.0, params, cfg_a_m).real
        fb_4 = evaluate_tff_from_decomposition(db, -4.0, -4.0, params, cfg_b_m).real
        print(
            f"{m_a:6.2f} {da.sources.c_gamma_hat:10.4f} {da.f_00:10.5f} {da.asymptotic.bar_f_asym_phys:10.5f} "
            f"{fa_1:11.5f} {fb_1:11.5f} {fa_4:11.5f} {fb_4:11.5f}"
        )


if __name__ == "__main__":
    if "--test" in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        main()
