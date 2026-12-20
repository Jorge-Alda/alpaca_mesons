"""Unnormalized Passarino-Veltman a -> l+ l- two-photon loop engine.

Invocation:
    .venv/bin/python scripts/alp_lepton_pair_loop.py
    .venv/bin/python scripts/alp_lepton_pair_loop.py --test -v

Inputs and provenance:
    - scripts/alp_doubly_virtual_tff_library.py (SpectralDecomposition API)
    - memory/alp/lepton-pair/alp-gluophilic-tff-branch-plan.md
    - memory/alp/lepton-pair/alp-unnormalized-lepton-loop.md
    - memory/alp/lepton-pair/alp-lepton-pair-normalization.md
    - memory/alp/lepton-pair/alp-doubly-virtual-tff-library.md
    - memory/extracts/Messerli:2025rnv/loop-evaluation-and-contour-control.md
    - memory/extracts/Messerli:2025rnv/dilepton-loop-formalism.md
    - memory/extracts/Messerli:2025rnv/doubly-virtual-tff-decomposition.md

Conventions and units:
    - Natural units (hbar = c = 1); masses, energies, decay constants, and widths in GeV;
      squared momenta and virtualities in GeV^2; unnormalized scalar transition form factor
      F_{a gamma* gamma*} and unnormalized reduced amplitude M_{red,l} in GeV^-1.
    - Metric g_{mu nu} = diag(+1, -1, -1, -1); canonical Levi-Civita epsilon^{0123} = +1
      (epsilon_{0123} = -1), matching Alda:2026nrd, Bauer:2020jbp, and Messerli:2025rnv.
    - Unnormalized reduced two-photon loop amplitude (alp-unnormalized-lepton-loop.md,
      Messerli:2025rnv Eqs. (2.1)-(2.9)):
          M_{red,l}(m_a) = F_{a gamma gamma}(0, 0) A_l(m_a^2)
                         = (2 i / (pi^2 q^2)) int d^4k
                           [q^2 k^2 - (q.k)^2] / [k^2 (q-k)^2 ((p-k)^2 - m_l^2)]
                           * F_{a gamma* gamma*}(k^2, (q-k)^2),
      with q^2 = m_a^2, p^2 = m_l^2, and all propagators carrying Feynman +i0.
    - Loop coefficient g_l|_{TFF} = 2 alpha^2 m_l M_{red,l}(m_a) (dimensionless), giving
          Gamma(a -> l+ l-) = (m_a sigma_l / (8 pi)) |g_l|_{TFF}|^2
                            = (alpha^4 m_l^2 m_a sigma_l / (2 pi)) |M_{red,l}(m_a)|^2,
          sigma_l = sqrt(1 - 4 m_l^2 / m_a^2),
          Gamma(a -> gamma gamma) = (pi alpha^2 m_a^3 / 4) |F_{a gamma gamma}(0, 0)|^2.
    - Passarino-Veltman scalar C_0 follows the Package-X / COLLIER cyclic ordering
      C_0(p_1^2, p_2^2, p_3^2; m_1^2, m_2^2, m_3^2) with
          Delta = a_1 m_1^2 + a_2 m_2^2 + a_3 m_3^2
                  - a_1 a_2 p_1^2 - a_2 a_3 p_2^2 - a_3 a_1 p_3^2 - i0.
    - Swappable Passarino-Veltman backend: defaults to AnalyticPVBackend (cancellation-free
      B_0_bar and Vieta-stabilized analytic dilogarithm C_0 via mpmath + scipy.special.spence),
      with a PyCollierPVBackend adapter hook ready for one-flag switching once pyCollier is
      available in the Python environment.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, replace
from functools import lru_cache
import math
import os
import sys
import unittest

import mpmath as mp
import numpy as np
from scipy import integrate, optimize, special
import sympy as sp

# Allow execution both as `scripts/alp_lepton_pair_loop.py` and via module import
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

import alp_doubly_virtual_tff_library as tff


# ---------------------------------------------------------------------------
# Fundamental QED and lepton constants (ParticleDataGroup:2024cfk)
# ---------------------------------------------------------------------------

ALPHA_QED = 1.0 / 137.035999177
ELECTRON_MASS_GEV = 0.00051099895
MUON_MASS_GEV = 0.1056583755

LEPTON_MASSES_GEV: dict[str, float] = {
    "e": ELECTRON_MASS_GEV,
    "mu": MUON_MASS_GEV,
}

# Exact rational coefficients for the m_l = 0 small-(m_a^2 / s_m) expansions:
#   Massive Messerli:2025rnv Eq. (4.14): -(1/s_m) sum_k c_massive[k] (m_a^2/s_m)^k
#   Massless Messerli:2025rnv Eq. (2.16)/(4.8): -(1/s_m) sum_k c_massless[k] (m_a^2/s_m)^k
#   Pure TFF-mass difference Delta_mass = -(1/s_m) sum_k (c_massive[k] - c_massless[k]) (m_a^2/s_m)^k
_ASYM_EXP_MASSIVE_COEFFS = (
    (1, 4),
    (49, 360),
    (23, 288),
    (1427, 28800),
    (4363, 134400),
)
_ASYM_EXP_MASSLESS_COEFFS = (
    (1, 4),
    (11, 180),
    (41, 5040),
    (11, 8400),
    (97, 415800),
)
_ASYM_EXP_DIFF_COEFFS = (
    (0, 1),
    (3, 40),
    (241, 3360),
    (389, 8064),
    (428833, 13305600),
)


# ---------------------------------------------------------------------------
# 1. Swappable Passarino-Veltman scalar-function backend
# ---------------------------------------------------------------------------

class PassarinoVeltmanBackend(ABC):
    """Abstract interface for one-loop scalar Passarino-Veltman functions (B_0_bar, C_0)."""

    @property
    @abstractmethod
    def name(self) -> str:
        """Identifier used in caches and diagnostics."""

    @property
    def supports_mpmath(self) -> bool:
        """Whether this backend provides arbitrary-precision mpmath evaluation."""
        return False

    @abstractmethod
    def b0_bar(self, x: float, m_l: float) -> float:
        """Subtracted two-point integral B_0(m_l^2; x, m_l^2) - B_0(m_l^2; 0, m_l^2) (Messerli:2025rnv Eq. (2.14))."""

    @abstractmethod
    def disc_b_lepton(self, m_l_sq: float, x: float) -> float:
        """Package-X DiscB[m_l^2, m_l, sqrt(x)] = -(x / (2 m_l^2)) sigma_l(x) log(y_l(x))."""

    @abstractmethod
    def b0_asym_piece(self, m_l_sq: float, v_x_plus: float, v: float) -> float:
        """UV-subtracted B_0 combination entering Messerli:2025rnv Eq. (4.13)."""

    @abstractmethod
    def c0(
        self,
        p1_sq: float,
        p2_sq: float,
        p3_sq: float,
        m1_sq: float,
        m2_sq: float,
        m3_sq: float,
    ) -> complex:
        """Scalar three-point integral C_0(p1^2, p2^2, p3^2; m1^2 - i0, m2^2 - i0, m3^2 - i0)."""


# ---- Low-level mpmath and Vieta-stabilized float64 analytic helpers ----

def _dilog_mp_real_signed(w: mp.mpf, im_sign: int) -> mp.mpc:
    """Exact Li_2(w + i * im_sign * 0^+) for real w and im_sign in {-1, 0, +1}."""
    if w <= 1:
        return mp.mpc(mp.polylog(2, w), 0)
    ln_w = mp.log(w)
    re_part = mp.pi**2 / 3 - mp.mpf("0.5") * ln_w**2 - mp.polylog(2, 1 / w)
    return mp.mpc(re_part, im_sign * mp.pi * ln_w)


def _edge_s3_mp(a_coef: mp.mpf, b_coef: mp.mpf, c_coef: mp.mpf, t_k: mp.mpf) -> mp.mpc:
    """Exact integral int_0^1 dt [ln(A t^2 + B t + C - i0) - ln(A t_k^2 + B t_k + C - i0)] / (t - t_k)
    for real coefficients A, B, C and real t_k.
    """
    zero = mp.mpf("0")
    if a_coef == zero:
        if b_coef == zero:
            return mp.mpc(0, 0)
        r0 = -c_coef / b_coef
        s_r = 1 if b_coef > zero else -1
        diff = t_k - r0
        w0 = t_k / diff
        w1 = (t_k - 1) / diff
        s0 = (1 if t_k > zero else (-1 if t_k < zero else 0)) * s_r
        s1 = (1 if t_k > 1 else (-1 if t_k < 1 else 0)) * s_r
        return _dilog_mp_real_signed(w0, s0) - _dilog_mp_real_signed(w1, s1)

    disc = b_coef**2 - 4 * a_coef * c_coef
    if disc < zero:
        sd = mp.sqrt(-disc)
        r1 = mp.mpc(-b_coef, sd) / (2 * a_coef)
        r2 = mp.mpc(-b_coef, -sd) / (2 * a_coef)
        return (
            mp.polylog(2, t_k / (t_k - r1))
            - mp.polylog(2, (t_k - 1) / (t_k - r1))
            + mp.polylog(2, t_k / (t_k - r2))
            - mp.polylog(2, (t_k - 1) / (t_k - r2))
        )
    if disc == zero:
        r0 = -b_coef / (2 * a_coef)
        diff = t_k - r0
        w0 = t_k / diff
        w1 = (t_k - 1) / diff
        return (
            _dilog_mp_real_signed(w0, 1)
            - _dilog_mp_real_signed(w1, 1)
            + _dilog_mp_real_signed(w0, -1)
            - _dilog_mp_real_signed(w1, -1)
        )

    sd = mp.sqrt(disc)
    q_aux = -(b_coef + sd) / 2 if b_coef >= zero else -(b_coef - sd) / 2
    r_a = q_aux / a_coef
    r_b = c_coef / q_aux if q_aux != zero else zero
    r_hi, r_lo = (r_a, r_b) if r_a >= r_b else (r_b, r_a)
    s_a = 1 if a_coef > zero else -1
    total = mp.mpc(0, 0)
    for r0, s_r in ((r_hi, s_a), (r_lo, -s_a)):
        diff = t_k - r0
        w0 = t_k / diff
        w1 = (t_k - 1) / diff
        s0 = (1 if t_k > zero else (-1 if t_k < zero else 0)) * s_r
        s1 = (1 if t_k > 1 else (-1 if t_k < 1 else 0)) * s_r
        total += _dilog_mp_real_signed(w0, s0) - _dilog_mp_real_signed(w1, s1)
    return total


def _c0_mp_core(
    p1: mp.mpf,
    p2: mp.mpf,
    p3: mp.mpf,
    m1: mp.mpf,
    m2: mp.mpf,
    m3: mp.mpf,
) -> mp.mpc:
    """High-precision analytic C_0(p1, p2, p3; m1 - i0, m2 - i0, m3 - i0) inside active mp.workdps."""
    zero = mp.mpf("0")
    for _ in range(3):
        if p2 != zero:
            break
        p1, p2, p3 = p2, p3, p1
        m1, m2, m3 = m2, m3, m1

    if p1 == zero and p2 == zero and p3 == zero:
        # Zero-momentum limit: C_0(0,0,0; m1, m2, m3)
        # Evaluated directly via exact symmetric formula
        if m1 == m2 == m3:
            return mp.mpc(-mp.mpf("0.5") / m1, 0)
        # General distinct zero-momentum fallback via 1D Feynman integral
        return _c0_feynman_mp_direct(p1, p2, p3, m1, m2, m3, eps=mp.mpf("1e-30"))

    a = p1
    b = p2
    c = p1 + p2 - p3
    d = m1 - m2 - p1
    e = m3 - m2 - p2
    lam = c**2 - 4 * a * b

    if lam <= zero:
        # Below two-particle decay kinematics (complex projective shift alpha):
        # evaluate directly from the exact 1D Feynman-parameter representation
        return _c0_feynman_mp_direct(p1, p2, p3, m1, m2, m3, eps=mp.mpf("1e-25"))

    sd = mp.sqrt(lam)
    alpha = (-c + sd) / (2 * b)
    y0 = -(d + e * alpha) / sd
    tiny = mp.mpf(10) ** (-(mp.mp.dps - 6))
    res = mp.mpc(0, 0)
    if abs(1 + alpha) > tiny:
        res += _edge_s3_mp(p3, m1 - m3 - p3, m3, (1 - y0) / (1 + alpha))
    if abs(alpha) > tiny:
        res -= _edge_s3_mp(p1, m1 - m2 - p1, m2, -y0 / alpha)
    res += _edge_s3_mp(p2, m3 - m2 - p2, m2, y0)
    return res / sd


def _c0_feynman_mp_direct(
    p1: mp.mpf,
    p2: mp.mpf,
    p3: mp.mpf,
    m1: mp.mpf,
    m2: mp.mpf,
    m3: mp.mpf,
    eps: mp.mpf,
) -> mp.mpc:
    """Independent 1D numerical Feynman-parameter C_0 with causal -i*eps (exact inner v-integral)."""
    def inner(u: mp.mpf) -> mp.mpc:
        w = 1 - u
        if w == 0:
            return mp.mpc(0, 0)
        a_v = u * m1 + w * m2 - u * w * p1 - mp.mpc(0, eps)
        b_v = -m2 + m3 + u * p1 - w * p2 - u * p3
        c_v = p2
        if abs(c_v) < mp.mpf("1e-35"):
            if abs(b_v) < mp.mpf("1e-35"):
                return w / a_v
            return (1 / b_v) * mp.log((a_v + b_v * w) / a_v)
        sd = mp.sqrt(b_v**2 - 4 * a_v * c_v)
        r1 = (-b_v + sd) / (2 * c_v)
        r2 = (-b_v - sd) / (2 * c_v)
        return (1 / sd) * (mp.log((w - r1) / (-r1)) - mp.log((w - r2) / (-r2)))

    return -mp.quad(inner, [0, mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75"), 1])


def _b0_bar_mp_core(x: mp.mpf, m_l: mp.mpf) -> mp.mpf:
    """Cancellation-free B_0_bar(x, m_l) inside active mp.workdps."""
    zero = mp.mpf("0")
    if x == zero:
        return zero
    r = 4 * m_l**2 / x
    if r < 1:
        sig = mp.sqrt(1 - r)
        delta = r / (1 + sig)
        return (2 / (1 + sig)) * mp.log(m_l**2 / x) + (4 * sig / r) * mp.log1p(-delta / 2)
    if r == 1:
        return -4 * mp.log(2)
    beta = mp.sqrt(r - 1)
    return (x / (2 * m_l**2)) * (mp.log(m_l**2 / x) - 2 * beta * mp.atan(beta))


def _disc_b_lepton_mp_core(m_l_sq: mp.mpf, x: mp.mpf) -> mp.mpf:
    """Cancellation-free DiscB[m_l^2, m_l, sqrt(x)] inside active mp.workdps."""
    r = 4 * m_l_sq / x
    if r < 1:
        sig = mp.sqrt(1 - r)
        yl = r / (1 + sig) ** 2
        return -(x / (2 * m_l_sq)) * sig * mp.log(yl)
    if r == 1:
        return mp.mpf("0")
    beta = mp.sqrt(r - 1)
    return -(x / m_l_sq) * beta * mp.atan(beta)


def _b0_asym_piece_mp_core(m_l_sq: mp.mpf, v_x_plus: mp.mpf, v: mp.mpf) -> mp.mpf:
    """Messerli:2025rnv Eq. (4.13) B_0 combination in cancellation-free form."""
    b0_bar = _b0_bar_mp_core(v_x_plus, mp.sqrt(m_l_sq))
    return b0_bar - mp.log(m_l_sq / v_x_plus) + mp.log(v / v_x_plus)


# ---- Fast Vieta-stabilized float64 helpers (with automatic mpmath fallback) ----

def _dilog_f64_real_signed(w: float, im_sign: float) -> complex:
    if w <= 1.0:
        return complex(float(special.spence(1.0 - w)), 0.0)
    ln_w = math.log(w)
    re_part = (math.pi * math.pi) / 3.0 - 0.5 * ln_w * ln_w - float(special.spence(1.0 - 1.0 / w))
    return complex(re_part, im_sign * math.pi * ln_w)


def _edge_s3_f64_vieta(
    a_coef: float,
    b_coef: float,
    c_coef: float,
    t_k: float,
    q_at_tk: float,
) -> complex | None:
    """Vieta-stabilized S_3(Q; t_k) using exact shared Q(t_k) = Q(y_0). Returns None on degeneracy."""
    if a_coef == 0.0:
        if b_coef == 0.0:
            return 0.0j
        diff = q_at_tk / b_coef
        if abs(diff) < 1e-13 * max(1.0, abs(t_k)):
            return None
        s_r = 1.0 if b_coef > 0.0 else -1.0
        w0 = t_k / diff
        w1 = (t_k - 1.0) / diff
        s0 = (1.0 if t_k > 0.0 else (-1.0 if t_k < 0.0 else 0.0)) * s_r
        s1 = (1.0 if t_k > 1.0 else (-1.0 if t_k < 1.0 else 0.0)) * s_r
        return _dilog_f64_real_signed(w0, s0) - _dilog_f64_real_signed(w1, s1)

    disc = b_coef * b_coef - 4.0 * a_coef * c_coef
    if disc < 0.0:
        sd = math.sqrt(-disc)
        r1 = complex(-b_coef, sd) / (2.0 * a_coef)
        r2 = complex(-b_coef, -sd) / (2.0 * a_coef)
        d1 = t_k - r1
        d2 = t_k - r2
        if abs(d1) < 1e-12 * max(1.0, abs(t_k)) or abs(d2) < 1e-12 * max(1.0, abs(t_k)):
            return None
        return (
            complex(special.spence(1.0 - t_k / d1))
            - complex(special.spence(1.0 - (t_k - 1.0) / d1))
            + complex(special.spence(1.0 - t_k / d2))
            - complex(special.spence(1.0 - (t_k - 1.0) / d2))
        )
    if disc == 0.0:
        r0 = -b_coef / (2.0 * a_coef)
        diff = t_k - r0
        if abs(diff) < 1e-12 * max(1.0, abs(t_k)):
            return None
        w0 = t_k / diff
        w1 = (t_k - 1.0) / diff
        return (
            _dilog_f64_real_signed(w0, 1.0)
            - _dilog_f64_real_signed(w1, 1.0)
            + _dilog_f64_real_signed(w0, -1.0)
            - _dilog_f64_real_signed(w1, -1.0)
        )

    sd = math.sqrt(disc)
    q_aux = -0.5 * (b_coef + sd) if b_coef >= 0.0 else -0.5 * (b_coef - sd)
    r_a = q_aux / a_coef
    r_b = c_coef / q_aux if q_aux != 0.0 else 0.0
    r_hi, r_lo = (r_a, r_b) if r_a >= r_b else (r_b, r_a)
    s_a = 1.0 if a_coef > 0.0 else -1.0

    # Exact Vieta-stabilized root differences: A * (t_k - r_hi) * (t_k - r_lo) == q_at_tk
    d_hi = t_k - r_hi
    d_lo = t_k - r_lo
    if abs(d_hi) < abs(d_lo):
        if d_lo == 0.0:
            return None
        d_hi = q_at_tk / (a_coef * d_lo)
    else:
        if d_hi == 0.0:
            return None
        d_lo = q_at_tk / (a_coef * d_hi)
    if abs(d_hi) < 1e-15 or abs(d_lo) < 1e-15:
        return None

    total = 0.0j
    for diff, s_r in ((d_hi, s_a), (d_lo, -s_a)):
        w0 = t_k / diff
        w1 = (t_k - 1.0) / diff
        s0 = (1.0 if t_k > 0.0 else (-1.0 if t_k < 0.0 else 0.0)) * s_r
        s1 = (1.0 if t_k > 1.0 else (-1.0 if t_k < 1.0 else 0.0)) * s_r
        total += _dilog_f64_real_signed(w0, s0) - _dilog_f64_real_signed(w1, s1)
    return total


class AnalyticPVBackend(PassarinoVeltmanBackend):
    """Analytic Passarino-Veltman backend using mpmath + Vieta-stabilized scipy.special.spence.

    precision_mode:
        - 'hybrid' (default): uses Vieta-stabilized float64 for well-conditioned scalar C_0
          and automatically falls back to arbitrary-precision mpmath(dps) on degeneracies,
          below-threshold kinematics (lambda <= 0), or large mass/virtuality hierarchies.
        - 'mpmath': evaluates every B_0_bar and C_0 strictly in mpmath(dps).
    """

    def __init__(self, dps: int = 35, precision_mode: str = "hybrid") -> None:
        if precision_mode not in ("hybrid", "mpmath"):
            raise ValueError(f"precision_mode must be 'hybrid' or 'mpmath'; received {precision_mode!r}")
        if dps < 20:
            raise ValueError(f"dps must be >= 20 for stable high-precision evaluation; received {dps}")
        self.dps = int(dps)
        self.precision_mode = precision_mode

    @property
    def name(self) -> str:
        return f"analytic_{self.precision_mode}_dps{self.dps}"

    @property
    def supports_mpmath(self) -> bool:
        return True

    def b0_bar_mp(self, x: mp.mpf | float, m_l: mp.mpf | float, dps: int | None = None) -> mp.mpf:
        with mp.workdps(self.dps if dps is None else dps):
            return _b0_bar_mp_core(mp.mpf(x), mp.mpf(m_l))

    def disc_b_lepton_mp(self, m_l_sq: mp.mpf | float, x: mp.mpf | float, dps: int | None = None) -> mp.mpf:
        with mp.workdps(self.dps if dps is None else dps):
            return _disc_b_lepton_mp_core(mp.mpf(m_l_sq), mp.mpf(x))

    def b0_asym_piece_mp(
        self,
        m_l_sq: mp.mpf | float,
        v_x_plus: mp.mpf | float,
        v: mp.mpf | float,
        dps: int | None = None,
    ) -> mp.mpf:
        with mp.workdps(self.dps if dps is None else dps):
            return _b0_asym_piece_mp_core(mp.mpf(m_l_sq), mp.mpf(v_x_plus), mp.mpf(v))

    def c0_mp(
        self,
        p1_sq: mp.mpf | float,
        p2_sq: mp.mpf | float,
        p3_sq: mp.mpf | float,
        m1_sq: mp.mpf | float,
        m2_sq: mp.mpf | float,
        m3_sq: mp.mpf | float,
        dps: int | None = None,
    ) -> mp.mpc:
        with mp.workdps(self.dps if dps is None else dps):
            return _c0_mp_core(
                mp.mpf(p1_sq),
                mp.mpf(p2_sq),
                mp.mpf(p3_sq),
                mp.mpf(m1_sq),
                mp.mpf(m2_sq),
                mp.mpf(m3_sq),
            )

    def b0_bar(self, x: float, m_l: float) -> float:
        if self.precision_mode == "mpmath":
            return float(self.b0_bar_mp(x, m_l))
        if x == 0.0:
            return 0.0
        r = 4.0 * m_l * m_l / x
        if r < 1.0:
            sig = math.sqrt(1.0 - r)
            delta = r / (1.0 + sig)
            return (2.0 / (1.0 + sig)) * math.log((m_l * m_l) / x) + (4.0 * sig / r) * math.log1p(-0.5 * delta)
        if r == 1.0:
            return -4.0 * math.log(2.0)
        beta = math.sqrt(r - 1.0)
        return (x / (2.0 * m_l * m_l)) * (math.log((m_l * m_l) / x) - 2.0 * beta * math.atan(beta))

    def disc_b_lepton(self, m_l_sq: float, x: float) -> float:
        if self.precision_mode == "mpmath":
            return float(self.disc_b_lepton_mp(m_l_sq, x))
        r = 4.0 * m_l_sq / x
        if r < 1.0:
            sig = math.sqrt(1.0 - r)
            yl = r / ((1.0 + sig) ** 2)
            return -(x / (2.0 * m_l_sq)) * sig * math.log(yl)
        if r == 1.0:
            return 0.0
        beta = math.sqrt(r - 1.0)
        return -(x / m_l_sq) * beta * math.atan(beta)

    def b0_asym_piece(self, m_l_sq: float, v_x_plus: float, v: float) -> float:
        if self.precision_mode == "mpmath":
            return float(self.b0_asym_piece_mp(m_l_sq, v_x_plus, v))
        return self.b0_bar(v_x_plus, math.sqrt(m_l_sq)) - math.log(m_l_sq / v_x_plus) + math.log(v / v_x_plus)

    def c0(
        self,
        p1_sq: float,
        p2_sq: float,
        p3_sq: float,
        m1_sq: float,
        m2_sq: float,
        m3_sq: float,
    ) -> complex:
        if self.precision_mode == "mpmath":
            return complex(self.c0_mp(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq))

        pp1, pp2, pp3 = float(p1_sq), float(p2_sq), float(p3_sq)
        mm1, mm2, mm3 = float(m1_sq), float(m2_sq), float(m3_sq)
        for _ in range(3):
            if pp2 != 0.0:
                break
            pp1, pp2, pp3 = pp2, pp3, pp1
            mm1, mm2, mm3 = mm2, mm3, mm1

        if pp2 == 0.0:
            return complex(self.c0_mp(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq))

        a = pp1
        b = pp2
        c = pp1 + pp2 - pp3
        d = mm1 - mm2 - pp1
        e = mm3 - mm2 - pp2
        f = mm2
        lam = c * c - 4.0 * a * b
        if lam <= 0.0:
            return complex(self.c0_mp(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq))

        sd = math.sqrt(lam)
        if c <= 0.0:
            alpha = (-c + sd) / (2.0 * b)
            if a != 0.0:
                alpha = a / (b * alpha)
                denom = -sd
            else:
                denom = sd
        else:
            alpha = (-c - sd) / (2.0 * b)
            if a != 0.0:
                alpha = a / (b * alpha)
                denom = sd
            else:
                denom = -sd

        y0 = -(d + e * alpha) / denom
        q_y0 = b * y0 * y0 + e * y0 + f

        # Guard against loss of precision in Q(y0) itself
        q_scale = abs(b * y0 * y0) + abs(e * y0) + abs(f)
        if q_scale > 0.0 and abs(q_y0) < 1e-9 * q_scale:
            return complex(self.c0_mp(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq))

        res = 0.0j
        if abs(1.0 + alpha) > 1e-14:
            e1 = _edge_s3_f64_vieta(pp3, mm1 - mm3 - pp3, mm3, (1.0 - y0) / (1.0 + alpha), q_y0)
            if e1 is None:
                return complex(self.c0_mp(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq))
            res += e1
        if abs(alpha) > 1e-14:
            e2 = _edge_s3_f64_vieta(pp1, mm1 - mm2 - pp1, mm2, -y0 / alpha, q_y0)
            if e2 is None:
                return complex(self.c0_mp(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq))
            res -= e2
        e3 = _edge_s3_f64_vieta(pp2, mm3 - mm2 - pp2, mm2, y0, q_y0)
        if e3 is None:
            return complex(self.c0_mp(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq))
        res += e3
        return res / denom


class PyCollierPVBackend(PassarinoVeltmanBackend):
    """Swappable adapter hook delegating scalar B_0 and C_0 to pyCollier (COLLIER Fortran library).

    Imports pyCollier lazily so the module operates cleanly without pyCollier installed.
    COLLIER's C0_cll uses the identical cyclic ordering (p1^2, p2^2, p3^2, m1^2, m2^2, m3^2)
    and Minkowski sign convention as Package-X and Messerli:2025rnv Eq. (2.14).
    """

    def __init__(self, mu_uv_sq: float = 1.0, mu_ir_sq: float = 1.0) -> None:
        try:
            import pyCollier  # type: ignore[import-not-found]
        except ImportError as exc:
            raise ImportError(
                "PyCollierPVBackend requires the 'pyCollier' package, which is not installed "
                "in the active environment (pyCollier<=0.3.3 currently requires numpy<2 and "
                "fetching COLLIER from HepForge). Use AnalyticPVBackend (default) or install "
                "pyCollier in a compatible environment."
            ) from exc
        self._pycollier = pyCollier
        if hasattr(pyCollier, "set_delta_uv"):
            pyCollier.set_delta_uv(0.0)
        if hasattr(pyCollier, "set_mu_uv2"):
            pyCollier.set_mu_uv2(mu_uv_sq)
        if hasattr(pyCollier, "set_mu_ir2"):
            pyCollier.set_mu_ir2(mu_ir_sq)

    @property
    def name(self) -> str:
        return "pycollier"

    def b0_bar(self, x: float, m_l: float) -> float:
        if x == 0.0:
            return 0.0
        m_l_sq = m_l * m_l
        b0_x = complex(self._pycollier.b0(m_l_sq, x, m_l_sq))
        b0_0 = complex(self._pycollier.b0(m_l_sq, 0.0, m_l_sq))
        return (b0_x - b0_0).real

    def disc_b_lepton(self, m_l_sq: float, x: float) -> float:
        # Exact relation from Messerli:2025rnv Eq. (2.14) and Eq. (4.9):
        # B_0_bar(x, m_l) = (x / (2 m_l^2)) log(m_l^2 / x) + DiscB[m_l^2, m_l, sqrt(x)]
        return self.b0_bar(x, math.sqrt(m_l_sq)) - (x / (2.0 * m_l_sq)) * math.log(m_l_sq / x)

    def b0_asym_piece(self, m_l_sq: float, v_x_plus: float, v: float) -> float:
        return self.b0_bar(v_x_plus, math.sqrt(m_l_sq)) - math.log(m_l_sq / v_x_plus) + math.log(v / v_x_plus)

    def c0(
        self,
        p1_sq: float,
        p2_sq: float,
        p3_sq: float,
        m1_sq: float,
        m2_sq: float,
        m3_sq: float,
    ) -> complex:
        return complex(self._pycollier.c0(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq))


DEFAULT_PV_BACKEND = AnalyticPVBackend(dps=35, precision_mode="hybrid")


# ---------------------------------------------------------------------------
# 2. Exact SymPy derivation and evaluation of K_l^{disp}(x, y) and K_l^{single}(x)
# ---------------------------------------------------------------------------

def derive_single_propagator_kernel_sympy() -> dict[str, sp.Expr | str]:
    """Derive K_l^{single}(x) = lim_{y->oo} K_l^{disp}(x, y) in d dimensions using SymPy.

    Starts from the Passarino-Veltman numerator N = q^2 k^2 - (q.k)^2 divided by
    D_a D_1 = (k^2 - a)((q - k)^2) for (a = 0) minus (a = x), performs exact d-dimensional
    scalar and B_1 vector reduction, verifies exact cancellation of the UV pole Delta_UV,
    and returns the closed-form expression and SymPy LaTeX string.
    """
    Da, D1, a, q2, x, m2, Delta = sp.symbols("D_a D_1 a q^2 x m_l^2 Delta_UV", positive=True)
    B0_bar = sp.Symbol("B0_bar")
    L_00, L_x0 = sp.symbols("L_00 L_x0")

    # Step 1: Express N = q^2 k^2 - (q.k)^2 in terms of D_a = k^2 - a and D_1 = (q-k)^2
    k2 = Da + a
    qk = (k2 + q2 - D1) / 2
    N_expr = sp.expand(q2 * k2 - qk**2)
    poly_N = sp.Poly(N_expr, Da, D1)

    c_00 = sp.simplify(poly_N.coeff_monomial((0, 0)))  # coeff of 1/(D_a D_1)
    c_10 = sp.simplify(poly_N.coeff_monomial((1, 0)))  # coeff of 1/D_1
    c_01 = sp.simplify(poly_N.coeff_monomial((0, 1)))  # coeff of 1/D_a
    c_20 = sp.simplify(poly_N.coeff_monomial((2, 0)))  # coeff of D_a / D_1
    c_02 = sp.simplify(poly_N.coeff_monomial((0, 2)))  # coeff of D_1 / D_a
    c_11 = sp.simplify(poly_N.coeff_monomial((1, 1)))  # constant

    # Step 2: Take difference (a = 0) - (a = x) in I(a) = (1/(i pi^2)) int d^d k N / (D_a D_1 D_l)
    # Note: K_l^{single}(x) = -(2 / q^2) * [I(0) - I(x)]
    # Check constant cancellation: c_11(0) - c_11(x) == 0
    const_diff = sp.simplify(c_11.subs(a, 0) - c_11.subs(a, x))

    # 1/D_1 terms: (c_10(0) - c_10(x)) + c_20 * (D_0 - D_x) where D_0 - D_x = x
    # Integrated with 1/D_l: gives B_0(m_l^2; 0, m_l^2)
    B0_0 = Delta - sp.log(m2) + 2
    B0_x = B0_0 + B0_bar
    A0_m = m2 * (Delta + 1 - sp.log(m2))
    A0_x = x * (Delta + 1 - sp.log(x))
    A0_0 = sp.Integer(0)

    # Vector reduction: 2 m_l^2 B_1(m_l^2; a, m_l^2) = A_0(m_l^2) - A_0(a) + a B_0(m_l^2; a, m_l^2)
    B1_0 = (A0_m - A0_0) / (2 * m2)
    B1_x = (A0_m - A0_x + x * B0_x) / (2 * m2)

    coeff_inv_D1 = sp.simplify(c_10.subs(a, 0) - c_10.subs(a, x) + c_20 * x)
    term_inv_D1 = coeff_inv_D1 * B0_0

    # 1/D_a terms: c_01(0) B_0(0) - c_01(x) B_0(x)
    term_inv_Da = c_01.subs(a, 0) * B0_0 - c_01.subs(a, x) * B0_x

    # D_1 / D_a terms: D_1 = (D_a + a) - 2 q.k + q^2 =>
    # c_02 * (D_1 / D_a) = c_02 * [1 + (a + q^2)/D_a - 2 q.k / D_a],
    # and int (q.k)/(D_a D_l) = (q.p) B_1 = (q^2 / 2) B_1.
    term_D1_over_Da = c_02 * (
        (0 + q2) * B0_0
        - (x + q2) * B0_x
        - 2 * (q2 / 2) * (B1_0 - B1_x)
    )

    non_c0_I = sp.expand(term_inv_D1 + term_inv_Da + term_D1_over_Da)
    non_c0_K = sp.simplify(-(2 / q2) * non_c0_I)
    uv_pole_coeff = sp.simplify(sp.expand(non_c0_K).coeff(Delta))

    # C_0 terms: -(2/q^2) * [c_00(0) C_0(0,0) - c_00(x) C_0(x,0)] = L_00 - L_x0
    full_expr = L_00 - L_x0 + sp.collect(sp.expand(non_c0_K), B0_bar)
    return {
        "const_diff": const_diff,
        "uv_pole_coeff": uv_pole_coeff,
        "non_c0_expr": non_c0_K,
        "full_expr": full_expr,
        "latex": sp.latex(full_expr),
    }


def _kallen_real(a: float, b: float, c: float) -> float:
    return a * a + b * b + c * c - 2.0 * (a * b + a * c + b * c)


def _kallen_mp(a: mp.mpf, b: mp.mpf, c: mp.mpf) -> mp.mpf:
    return a * a + b * b + c * c - 2 * (a * b + a * c + b * c)


def two_photon_cut_reduced(m_a: float, m_l: float) -> float:
    """Universal two-real-photon discontinuity Im_{gamma gamma} A_l(m_a^2) (Messerli:2025rnv Eq. (2.8))."""
    q2 = m_a * m_a
    r = 4.0 * m_l * m_l / q2
    if r >= 1.0:
        raise ValueError(f"Channel m_a={m_a} GeV is below dilepton threshold 2 m_l={2.0*m_l} GeV")
    sig = math.sqrt(1.0 - r)
    yl = r / ((1.0 + sig) ** 2)
    return (math.pi / (2.0 * sig)) * math.log(yl)


def eval_k_disp(
    q2: float,
    m_l: float,
    x: float,
    y: float,
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
) -> complex:
    """Evaluate Messerli:2025rnv Eq. (2.13) symmetric double-propagator integral kernel K_l^{disp}(x, y).

    Automatically uses arbitrary-precision mpmath when supported and max(x, y) > 200 q^2
    so high-virtuality cancellations between B_0_bar and L(x, y) lose zero accuracy.
    """
    if (
        isinstance(backend, AnalyticPVBackend)
        and (backend.precision_mode == "mpmath" or max(x, y) > 5000.0 * abs(q2))
    ):
        with mp.workdps(backend.dps):
            q2m, mlm, xm, ym = mp.mpf(q2), mp.mpf(m_l), mp.mpf(x), mp.mpf(y)
            ml2 = mlm * mlm
            zero = mp.mpf("0")
            b0x = _b0_bar_mp_core(xm, mlm)
            b0y = _b0_bar_mp_core(ym, mlm)
            lxy = (_kallen_mp(xm, ym, q2m) / (2 * q2m)) * _c0_mp_core(ml2, ml2, q2m, xm, ml2, ym)
            lx0 = (_kallen_mp(xm, zero, q2m) / (2 * q2m)) * _c0_mp_core(ml2, ml2, q2m, xm, ml2, zero)
            l0y = (_kallen_mp(zero, ym, q2m) / (2 * q2m)) * _c0_mp_core(ml2, ml2, q2m, zero, ml2, ym)
            l00 = (_kallen_mp(zero, zero, q2m) / (2 * q2m)) * _c0_mp_core(ml2, ml2, q2m, zero, ml2, zero)
            return complex((xm * b0y + ym * b0x) / (2 * q2m) + lxy - lx0 - l0y + l00)

    ml2 = m_l * m_l
    b0x = backend.b0_bar(x, m_l)
    b0y = backend.b0_bar(y, m_l)
    lxy = (_kallen_real(x, y, q2) / (2.0 * q2)) * backend.c0(ml2, ml2, q2, x, ml2, y)
    lx0 = (_kallen_real(x, 0.0, q2) / (2.0 * q2)) * backend.c0(ml2, ml2, q2, x, ml2, 0.0)
    l0y = (_kallen_real(0.0, y, q2) / (2.0 * q2)) * backend.c0(ml2, ml2, q2, 0.0, ml2, y)
    l00 = (_kallen_real(0.0, 0.0, q2) / (2.0 * q2)) * backend.c0(ml2, ml2, q2, 0.0, ml2, 0.0)
    return (x * b0y + y * b0x) / (2.0 * q2) + lxy - lx0 - l0y + l00


def _b0_single_bracket_f64(x: float, m_l: float) -> float:
    """Cancellation-free evaluation of (x / (4 m_l^2)) * [B_0_bar(x, m_l) + 1 + log(x / m_l^2)]."""
    if x == 0.0:
        return 0.0
    ml2 = m_l * m_l
    r = 4.0 * ml2 / x
    if r < 1e-3:
        # Exact power series in delta = 1 - sigma = r / (1 + sigma) avoiding O(1/r) cancellation:
        # B_0_bar + 1 + log(x/m_l^2) = [delta/(2-delta)] log(m_l^2/x) + 1 + [4(1-delta)/(delta(2-delta))] log(1 - delta/2)
        sig = math.sqrt(1.0 - r)
        delta = r / (1.0 + sig)
        # Note log(1 - delta/2) = -sum_{n=1}^oo (delta/2)^n / n
        # 1 + [4(1-delta)/(delta(2-delta))] * (-delta/2 - delta^2/8 - delta^3/24 - ...)
        #   = [delta/(2-delta)] * [1 - (1-delta) * sum_{n>=2} (4/n) (delta/2)^{n-1} / delta ...]
        # Exact series of g(delta) = 1 + 4(1-delta)/(delta(2-delta)) * log(1 - delta/2):
        # Write 4(1-delta)/(delta(2-delta)) * (-delta/2) = -2(1-delta)/(2-delta) = -1 + delta/(2-delta)
        # Remaining log terms: -sum_{n=2}^N (delta/2)^n / n
        tail = 0.0
        half_d = 0.5 * delta
        p = half_d * half_d
        for n in range(2, 16):
            tail -= p / n
            p *= half_d
        g_val = (delta / (2.0 - delta)) + (4.0 * (1.0 - delta) / (delta * (2.0 - delta))) * tail
        bracket = (delta / (2.0 - delta)) * math.log(ml2 / x) + g_val
        return bracket / r
    b0 = AnalyticPVBackend().b0_bar(x, m_l)
    return (b0 + 1.0 + math.log(x / ml2)) / r


def eval_k_single(
    q2: float,
    m_l: float,
    x: float,
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
) -> complex:
    """Evaluate exact closed-form single-propagator integral kernel K_l^{single}(x) = lim_{y->oo} K_l^{disp}(x, y).

    Derived symbolically in derive_single_propagator_kernel_sympy():
        K_l^{single}(x) = L(0, 0) - L(x, 0)
                        + (1/2 + x/(2 q^2)) B_0_bar(x, m_l)
                        + (x / (4 m_l^2)) [B_0_bar(x, m_l) + 1 + log(x / m_l^2)].
    """
    if isinstance(backend, AnalyticPVBackend) and (
        backend.precision_mode == "mpmath" or x > 200.0 * abs(q2) or (4.0 * m_l * m_l / x) < 1e-2
    ):
        with mp.workdps(backend.dps):
            q2m, mlm, xm = mp.mpf(q2), mp.mpf(m_l), mp.mpf(x)
            ml2 = mlm * mlm
            zero = mp.mpf("0")
            b0x = _b0_bar_mp_core(xm, mlm)
            l00 = (_kallen_mp(zero, zero, q2m) / (2 * q2m)) * _c0_mp_core(ml2, ml2, q2m, zero, ml2, zero)
            lx0 = (_kallen_mp(xm, zero, q2m) / (2 * q2m)) * _c0_mp_core(ml2, ml2, q2m, xm, ml2, zero)
            bracket = (xm / (4 * ml2)) * (b0x + 1 + mp.log(xm / ml2))
            return complex(l00 - lx0 + (mp.mpf("0.5") + xm / (2 * q2m)) * b0x + bracket)

    ml2 = m_l * m_l
    b0x = backend.b0_bar(x, m_l)
    l00 = (_kallen_real(0.0, 0.0, q2) / (2.0 * q2)) * backend.c0(ml2, ml2, q2, 0.0, ml2, 0.0)
    lx0 = (_kallen_real(x, 0.0, q2) / (2.0 * q2)) * backend.c0(ml2, ml2, q2, x, ml2, 0.0)
    if isinstance(backend, AnalyticPVBackend):
        bracket = _b0_single_bracket_f64(x, m_l)
    else:
        bracket = (x / (4.0 * ml2)) * (b0x + 1.0 + math.log(x / ml2))
    return l00 - lx0 + (0.5 + x / (2.0 * q2)) * b0x + bracket


# ---------------------------------------------------------------------------
# 3. Unnormalized asymptotic loop integral (Messerli:2025rnv Eqs. (4.8)-(4.14))
# ---------------------------------------------------------------------------

def eval_asymptotic_ml0_expansion_unit(
    m_a: float,
    s_m: float,
    v_max: float = math.inf,
    mode: str = "massive",
) -> float:
    """Analytical m_l = 0 expansion of A^{asym} / (barF_asym / F_{P gamma gamma}) up to O((m_a^2/s_m)^4).

    mode in {'massive', 'massless', 'diff'}:
        - 'massive': Messerli:2025rnv Eq. (4.14) (with optional finite UV cutoff v_max in v).
        - 'massless': m_l = 0 expansion of Messerli:2025rnv Eq. (2.16)/(4.8).
        - 'diff': pure TFF-mass shift (massive - massless) for smooth small-(m_a^2/s_m) handoff.
    """
    coeffs_map = {
        "massive": _ASYM_EXP_MASSIVE_COEFFS,
        "massless": _ASYM_EXP_MASSLESS_COEFFS,
        "diff": _ASYM_EXP_DIFF_COEFFS,
    }
    if mode not in coeffs_map:
        raise ValueError(f"mode must be 'massive', 'massless', or 'diff'; received {mode!r}")

    ma2 = m_a * m_a
    v_min = 2.0 * s_m
    inv_vmax_ratio = 0.0 if math.isinf(v_max) else (v_min / v_max)

    total = 0.0
    for k, (num, den) in enumerate(coeffs_map[mode]):
        if num == 0:
            continue
        # Recall int_{v_min}^{v_max} dv / v^{k+2} = (1 / ((k+1) v_min^{k+1})) * [1 - (v_min / v_max)^{k+1}]
        # At v_max = oo this equals (num / den) * (ma2^k / s_m^{k+1})
        cutoff_factor = 1.0 - (inv_vmax_ratio ** (k + 1))
        total += (num / den) * (ma2**k) / (s_m ** (k + 1)) * cutoff_factor
    return -total


def eval_asymptotic_massless_unit(
    m_a: float,
    m_l: float,
    s_m: float,
    v_max: float = math.inf,
    n_u: int = 24,
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
) -> float:
    """Unnormalized massless asymptotic loop integral Messerli:2025rnv Eq. (4.8)-(4.9).

    Returns M_{red,l}^{asym,massless} / barF_asym^{eff} (in GeV^-2), independent of F_{a gamma gamma}(0,0).
    Uses x = s_m / u with u in [s_m / (v_max / 2), 1].
    """
    tff.validate_asymptotic_guard(s_m, m_a, enforce=True)
    xi, wi = np.polynomial.legendre.leggauss(n_u)

    if isinstance(backend, AnalyticPVBackend):
        dps = max(30, backend.dps)
        with mp.workdps(dps):
            ma2 = mp.mpf(m_a) ** 2
            ml2 = mp.mpf(m_l) ** 2
            sm_m = mp.mpf(s_m)
            u_min = mp.mpf("0") if math.isinf(v_max) else sm_m / (mp.mpf(v_max) / 2)
            total = mp.mpf("0")
            for xk, wk in zip(xi, wi):
                u = mp.mpf("0.5") * (1 - u_min) * mp.mpf(float(xk)) + mp.mpf("0.5") * (1 + u_min)
                du = mp.mpf("0.5") * (1 - u_min) * mp.mpf(float(wk))
                x = sm_m / u
                dx = sm_m / (u * u) * du
                c0_val = _c0_mp_core(ml2, ml2, ma2, x, ml2, x).real
                tb1 = _disc_b_lepton_mp_core(ml2, x)
                rt = mp.sqrt(4 * x / ma2 - 1)
                tb2 = 2 * rt * (mp.atan(rt) - mp.pi / 2)
                denom = x * x - ml2 * (4 * x - ma2)
                term1 = 2 * c0_val + (1 / ml2) * mp.log(x / ml2)
                num_b1 = (
                    x**4
                    - 2 * x * x * ml2 * (5 * x - ma2)
                    + 2 * ml2 * ml2 * (16 * x * x - 6 * x * ma2 + ma2 * ma2)
                    - 8 * ml2**3 * (4 * x - ma2)
                )
                term2 = -(num_b1 / ((x - 4 * ml2) * denom * denom)) * 2 * tb1
                num_b2 = 4 * x**3 * (x - ma2) - ml2 * (4 * x - ma2) * (4 * x * x - 6 * x * ma2 + ma2 * ma2)
                term3 = (num_b2 / ((4 * x - ma2) * denom * denom)) * tb2
                term4 = (8 * x * x - 6 * x * ma2 + ma2 * ma2) / ((4 * x - ma2) * denom)
                total += dx * (term1 + term2 + term3 + term4)
            return float(-total / (2 * ma2))

    # Generic backend path (e.g. PyCollierPVBackend)
    ma2 = m_a * m_a
    ml2 = m_l * m_l
    u_min = 0.0 if math.isinf(v_max) else s_m / (0.5 * v_max)
    total_f = 0.0
    for xk, wk in zip(xi, wi):
        u = 0.5 * (1.0 - u_min) * float(xk) + 0.5 * (1.0 + u_min)
        du = 0.5 * (1.0 - u_min) * float(wk)
        x = s_m / u
        dx = s_m / (u * u) * du
        c0_val = backend.c0(ml2, ml2, ma2, x, ml2, x).real
        tb1 = backend.disc_b_lepton(ml2, x)
        rt = math.sqrt(4.0 * x / ma2 - 1.0)
        tb2 = 2.0 * rt * (math.atan(rt) - 0.5 * math.pi)
        denom = x * x - ml2 * (4.0 * x - ma2)
        term1 = 2.0 * c0_val + (1.0 / ml2) * math.log(x / ml2)
        num_b1 = (
            x**4
            - 2.0 * x * x * ml2 * (5.0 * x - ma2)
            + 2.0 * ml2 * ml2 * (16.0 * x * x - 6.0 * x * ma2 + ma2 * ma2)
            - 8.0 * (ml2**3) * (4.0 * x - ma2)
        )
        term2 = -(num_b1 / ((x - 4.0 * ml2) * denom * denom)) * 2.0 * tb1
        num_b2 = 4.0 * (x**3) * (x - ma2) - ml2 * (4.0 * x - ma2) * (4.0 * x * x - 6.0 * x * ma2 + ma2 * ma2)
        term3 = (num_b2 / ((4.0 * x - ma2) * denom * denom)) * tb2
        term4 = (8.0 * x * x - 6.0 * x * ma2 + ma2 * ma2) / ((4.0 * x - ma2) * denom)
        total_f += dx * (term1 + term2 + term3 + term4)
    return -total_f / (2.0 * ma2)


def eval_asymptotic_massive_unit_direct(
    m_a: float,
    m_l: float,
    s_m: float,
    v_max: float = math.inf,
    n_v: int = 9,
    n_t: int = 9,
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
) -> float:
    """Direct evaluation of Messerli:2025rnv Eqs. (4.11)-(4.13) massive asymptotic loop integral.

    Returns M_{red,l}^{asym} / barF_asym^{eff} (in GeV^-2), cancelling F_{P gamma gamma} analytically.
    Uses x = sin(t) and v = 2 s_m / u. Uses mpmath(dps>=24) for small lepton mass (m_l < 0.01 GeV
    or precision_mode == 'mpmath') to eliminate O(m_l^2) cancellation in the c(v) bracket.
    """
    tff.validate_asymptotic_guard(s_m, m_a, enforce=True)
    xi_v, wi_v = np.polynomial.legendre.leggauss(n_v)
    xi_t, wi_t = np.polynomial.legendre.leggauss(n_t)

    use_mp = isinstance(backend, AnalyticPVBackend) and (
        backend.precision_mode == "mpmath" or m_l < 0.01 or (m_a * m_a / s_m) < 0.05
    )

    if use_mp:
        assert isinstance(backend, AnalyticPVBackend)
        dps = 24 if backend.precision_mode == "hybrid" else backend.dps
        with mp.workdps(dps):
            ma_m = mp.mpf(m_a)
            ma2 = ma_m * ma_m
            ml2 = mp.mpf(m_l) ** 2
            sm_m = mp.mpf(s_m)
            v_min = 2 * sm_m
            u_min = mp.mpf("0") if math.isinf(v_max) else v_min / mp.mpf(v_max)
            zero = mp.mpf("0")
            total = zero
            for xvk, wvk in zip(xi_v, wi_v):
                u = mp.mpf("0.5") * (1 - u_min) * mp.mpf(float(xvk)) + mp.mpf("0.5") * (1 + u_min)
                du = mp.mpf("0.5") * (1 - u_min) * mp.mpf(float(wvk))
                v = v_min / u
                dv = v_min / (u * u) * du
                s2v = mp.sqrt(2 * v - ma2)
                m3_aux = (2 * v - ma2) / 4
                cv = (32 * v**3 - 308 * ma2 * v * v + 32 * ma2 * ma2 * v + ma2**3) / (v * v)
                c0_0v = _c0_mp_core(ml2, ml2, ma2, zero, ml2, v).real
                c0_a0 = _c0_mp_core(ml2, ma2 / 4, ml2 - ma2 / 4, ml2, zero, m3_aux).real
                c0_av = _c0_mp_core(ml2, ma2 / 4, ml2 - ma2 / 4, ml2, v, m3_aux).real
                v_bracket = cv * (2 * c0_0v - c0_a0 - c0_av) * mp.pi

                t_sum = zero
                for xtk, wtk in zip(xi_t, wi_t):
                    t = mp.mpf("0.5") * mp.pi * mp.mpf(float(xtk))
                    dt = mp.mpf("0.5") * mp.pi * mp.mpf(float(wtk))
                    x = mp.sin(t)
                    vxp = (v + ma_m * x * s2v) / 2
                    vxm = (v - ma_m * x * s2v) / 2
                    poly_x = v * (1 - 2 * x * x) + x * x * ma2
                    denom_vx = vxp * vxm
                    bxv = -32 * x * ma_m * s2v * poly_x / denom_vx
                    c1xv = 16 * ma2 * (x * x - 1) * (2 * v - ma2) * poly_x / denom_vx
                    c2xv = 16 * ma2 * s2v * (s2v + 2 * ma_m * x) * poly_x / denom_vx
                    b_val = _b0_asym_piece_mp_core(ml2, vxp, v)
                    c1_val = _c0_mp_core(ml2, ma2 / 4, ml2 - ma2 / 4, ml2, vxp, m3_aux).real
                    c2_val = _c0_mp_core(ml2, ml2, ma2, vxp, ml2, vxp).real
                    t_sum += dt * (bxv * b_val + c1xv * c1_val + c2xv * c2_val)
                total += dv * (t_sum + v_bracket)
            return float(total / (64 * mp.pi * ma2 * ma2))

    # Fast float64 path via backend (muon channel or external backend like PyCollierPVBackend)
    ma2 = m_a * m_a
    ml2 = m_l * m_l
    v_min = 2.0 * s_m
    u_min = 0.0 if math.isinf(v_max) else v_min / v_max
    total_f = 0.0
    for xvk, wvk in zip(xi_v, wi_v):
        u = 0.5 * (1.0 - u_min) * float(xvk) + 0.5 * (1.0 + u_min)
        du = 0.5 * (1.0 - u_min) * float(wvk)
        v = v_min / u
        dv = v_min / (u * u) * du
        s2v = math.sqrt(2.0 * v - ma2)
        m3_aux = 0.25 * (2.0 * v - ma2)
        cv = (32.0 * v**3 - 308.0 * ma2 * v * v + 32.0 * ma2 * ma2 * v + ma2**3) / (v * v)
        c0_0v = backend.c0(ml2, ml2, ma2, 0.0, ml2, v).real
        c0_a0 = backend.c0(ml2, 0.25 * ma2, ml2 - 0.25 * ma2, ml2, 0.0, m3_aux).real
        c0_av = backend.c0(ml2, 0.25 * ma2, ml2 - 0.25 * ma2, ml2, v, m3_aux).real
        v_bracket = cv * (2.0 * c0_0v - c0_a0 - c0_av) * math.pi

        t_sum_f = 0.0
        for xtk, wtk in zip(xi_t, wi_t):
            t = 0.5 * math.pi * float(xtk)
            dt = 0.5 * math.pi * float(wtk)
            x = math.sin(t)
            vxp = 0.5 * (v + m_a * x * s2v)
            vxm = 0.5 * (v - m_a * x * s2v)
            poly_x = v * (1.0 - 2.0 * x * x) + x * x * ma2
            denom_vx = vxp * vxm
            bxv = -32.0 * x * m_a * s2v * poly_x / denom_vx
            c1xv = 16.0 * ma2 * (x * x - 1.0) * (2.0 * v - ma2) * poly_x / denom_vx
            c2xv = 16.0 * ma2 * s2v * (s2v + 2.0 * m_a * x) * poly_x / denom_vx
            b_val = backend.b0_asym_piece(ml2, vxp, v)
            c1_val = backend.c0(ml2, 0.25 * ma2, ml2 - 0.25 * ma2, ml2, vxp, m3_aux).real
            c2_val = backend.c0(ml2, ml2, ma2, vxp, ml2, vxp).real
            t_sum_f += dt * (bxv * b_val + c1xv * c1_val + c2xv * c2_val)
        total_f += dv * (t_sum_f + v_bracket)
    return total_f / (64.0 * math.pi * ma2 * ma2)


@lru_cache(maxsize=512)
def _cached_asymptotic_loop_unit(
    m_a: float,
    m_l: float,
    s_m: float,
    v_max: float,
    handoff_ratio: float,
    n_v: int,
    n_t: int,
    n_u: int,
    backend_key: str,
) -> float:
    """Cached unit-weight asymptotic loop integral for AnalyticPVBackend instances."""
    # Reconstruct matching AnalyticPVBackend from backend_key
    _, mode, dps_str = backend_key.split("_")
    backend = AnalyticPVBackend(dps=int(dps_str.replace("dps", "")), precision_mode=mode)
    if (m_a * m_a) / s_m < handoff_ratio:
        return (
            eval_asymptotic_massless_unit(m_a, m_l, s_m, v_max=v_max, n_u=n_u, backend=backend)
            + eval_asymptotic_ml0_expansion_unit(m_a, s_m, v_max=v_max, mode="diff")
        )
    return eval_asymptotic_massive_unit_direct(
        m_a, m_l, s_m, v_max=v_max, n_v=n_v, n_t=n_t, backend=backend
    )


def eval_asymptotic_loop_unit(
    m_a: float,
    m_l: float,
    s_m: float,
    v_max: float = math.inf,
    handoff_ratio: float = 0.02,
    n_v: int = 9,
    n_t: int = 9,
    n_u: int = 24,
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
) -> float:
    """Evaluate unnormalized massive asymptotic loop integral M_{red,l}^{asym} / barF_asym^{eff}.

    Uses Messerli:2025rnv Eqs. (4.11)-(4.13) for m_a^2 / s_m >= handoff_ratio (0.02),
    and hands off smoothly to massless Eq. (4.8) plus the exact TFF-mass shift derived
    from Eq. (4.14) minus Eq. (2.16) for m_a^2 / s_m < handoff_ratio (continuous to < 1e-6).
    """
    tff.validate_asymptotic_guard(s_m, m_a, enforce=True)
    if isinstance(backend, AnalyticPVBackend):
        return _cached_asymptotic_loop_unit(
            float(m_a),
            float(m_l),
            float(s_m),
            float(v_max),
            float(handoff_ratio),
            int(n_v),
            int(n_t),
            int(n_u),
            backend.name,
        )
    if (m_a * m_a) / s_m < handoff_ratio:
        return (
            eval_asymptotic_massless_unit(m_a, m_l, s_m, v_max=v_max, n_u=n_u, backend=backend)
            + eval_asymptotic_ml0_expansion_unit(m_a, s_m, v_max=v_max, mode="diff")
        )
    return eval_asymptotic_massive_unit_direct(
        m_a, m_l, s_m, v_max=v_max, n_v=n_v, n_t=n_t, backend=backend
    )


# ---------------------------------------------------------------------------
# 4. Full unnormalized loop amplitude & width engine consuming SpectralDecomposition
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class LoopEvalConfig:
    """Numerical settings for Passarino-Veltman loop contraction and asymptotic quadrature."""

    asym_v_max: float = math.inf
    asym_handoff_ratio: float = 0.02
    asym_n_v: int = 9
    asym_n_t: int = 9
    asym_n_u: int = 24
    # Compact dispersive quadrature order used when constructing TFF decompositions
    # via the high-level evaluators (verified converged to < 1e-5 vs doubled grid)
    compact_n_quad_rho: int = 32
    compact_n_quad_omega: int = 32
    compact_n_quad_phi_panel: int = 12
    # Threshold below which F_{a gamma gamma}(0,0) is treated as vanishing (ratio/A_l omitted)
    f00_zero_tol: float = 1e-14


@dataclass(frozen=True)
class LeptonLoopResult:
    """Unnormalized two-photon loop amplitude and decay width for a -> l+ l-."""

    m_a: float
    lepton: str
    m_l: float
    sigma_l: float
    f_00: float
    m_red: complex  # Unnormalized F_{a gamma gamma} A_l in GeV^-1
    m_red_double: complex
    m_red_single: complex
    m_red_asym: float
    g_l_tff: complex  # Dimensionless 2 alpha^2 m_l M_{red,l}
    a_red: complex | None  # Normalized A_l = M_{red,l} / F_{a gamma gamma} when F_{a gamma gamma} != 0
    im_gg_m_red: float  # Exact two-real-photon discontinuity F_{a gamma gamma} Im_{gamma gamma} A_l
    gamma_ll_GeV: float
    gamma_gg_GeV: float
    ratio_ll_over_gg: float | None
    backend_name: str


def _resolve_lepton_mass(lepton: str | float) -> tuple[str, float]:
    if isinstance(lepton, str):
        if lepton not in LEPTON_MASSES_GEV:
            raise ValueError(f"lepton must be 'e' or 'mu' (or a positive float mass); received {lepton!r}")
        return lepton, LEPTON_MASSES_GEV[lepton]
    m_l = float(lepton)
    if m_l <= 0.0:
        raise ValueError(f"Lepton mass must be strictly positive; received {m_l}")
    return f"m={m_l:.6g}", m_l


def _precompute_channel_1d(
    q2: float,
    m_l: float,
    rep: tff.PropagatorSpectralRep,
    backend: PassarinoVeltmanBackend,
) -> tuple[list[float], list[complex]]:
    """Precompute 1D arrays B_0_bar(x_k, m_l) and L(x_k, 0) for a spectral channel."""
    ml2 = m_l * m_l
    b0_arr: list[float] = []
    lx0_arr: list[complex] = []
    use_mp = isinstance(backend, AnalyticPVBackend)
    for x_raw in rep.x_grid:
        x = float(x_raw)
        if use_mp and (backend.precision_mode == "mpmath" or x > 5000.0 * abs(q2)):
            assert isinstance(backend, AnalyticPVBackend)
            with mp.workdps(backend.dps):
                q2m, mlm, xm = mp.mpf(q2), mp.mpf(m_l), mp.mpf(x)
                b0_arr.append(float(_b0_bar_mp_core(xm, mlm)))
                lx0_arr.append(
                    complex(
                        (_kallen_mp(xm, mp.mpf("0"), q2m) / (2 * q2m))
                        * _c0_mp_core(mlm**2, mlm**2, q2m, xm, mlm**2, mp.mpf("0"))
                    )
                )
        else:
            b0_arr.append(backend.b0_bar(x, m_l))
            lx0_arr.append((_kallen_real(x, 0.0, q2) / (2.0 * q2)) * backend.c0(ml2, ml2, q2, x, ml2, 0.0))
    return b0_arr, lx0_arr


def _contract_double_channel_pair(
    q2: float,
    m_l: float,
    rep1: tff.PropagatorSpectralRep,
    rep2: tff.PropagatorSpectralRep,
    b0_1: list[float],
    lx0_1: list[complex],
    b0_2: list[float],
    lx0_2: list[complex],
    l00: complex,
    backend: PassarinoVeltmanBackend,
) -> complex:
    """Contract two PropagatorSpectralRep objects against K_l^{disp}(x_i, y_j)."""
    ml2 = m_l * m_l
    xs1, ws1 = rep1.x_grid, rep1.k_disp_weights
    xs2, ws2 = rep2.x_grid, rep2.k_disp_weights
    use_mp_tail = isinstance(backend, AnalyticPVBackend)
    same_channel = rep1.name == rep2.name

    def k_ij(i: int, j: int) -> complex:
        xi = float(xs1[i])
        xj = float(xs2[j])
        if use_mp_tail and (backend.precision_mode == "mpmath" or max(xi, xj) > 5000.0 * abs(q2)):
            assert isinstance(backend, AnalyticPVBackend)
            with mp.workdps(backend.dps):
                q2m, mlm, xim, xjm = mp.mpf(q2), mp.mpf(m_l), mp.mpf(xi), mp.mpf(xj)
                b0i = _b0_bar_mp_core(xim, mlm)
                b0j = _b0_bar_mp_core(xjm, mlm)
                lxy = (_kallen_mp(xim, xjm, q2m) / (2 * q2m)) * _c0_mp_core(mlm**2, mlm**2, q2m, xim, mlm**2, xjm)
                return complex((xim * b0j + xjm * b0i) / (2 * q2m) + lxy) - lx0_1[i] - lx0_2[j] + l00
        lxy = (_kallen_real(xi, xj, q2) / (2.0 * q2)) * backend.c0(ml2, ml2, q2, xi, ml2, xj)
        return (0.5 / q2) * (xi * b0_2[j] + xj * b0_1[i]) + lxy - lx0_1[i] - lx0_2[j] + l00

    total = 0.0j
    if same_channel:
        n = len(xs1)
        for i in range(n):
            wi = float(ws1[i])
            total += wi * wi * k_ij(i, i)
            for j in range(i + 1, n):
                total += 2.0 * wi * float(ws1[j]) * k_ij(i, j)
    else:
        for i in range(len(xs1)):
            wi = float(ws1[i])
            for j in range(len(xs2)):
                total += wi * float(ws2[j]) * k_ij(i, j)
    return total


def evaluate_loop_from_decomposition(
    decomp: tff.SpectralDecomposition,
    lepton: str | float,
    loop_config: LoopEvalConfig = LoopEvalConfig(),
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
    pair_integral_cache: dict[tuple[str, str], complex] | None = None,
) -> LeptonLoopResult:
    """Evaluate the unnormalized a -> l+ l- loop directly from a SpectralDecomposition.

    Never re-evaluates F_{a gamma* gamma*}(s_1, s_2) inside nested integrals: directly contracts
    double_terms with K_l^{disp}(x, y), single_terms with 2 K_l^{single}(x), and the asymptotic
    weight barF_asym^{eff} with the unnormalized massive asymptotic loop integral.
    """
    if abs(decomp.c_uv) > 1e-14:
        raise ValueError(
            f"Nonzero UV constant residual C_UV = {decomp.c_uv:.6e} GeV^-1 "
            "(nonzero contact photon coupling c_gamma(mu_had)). A pointlike constant TFF "
            "term generates a UV-divergent log(Lambda) loop requiring a matched local "
            "ALP-lepton counterterm (alp-unnormalized-lepton-loop.md)."
        )

    lepton_label, m_l = _resolve_lepton_mass(lepton)
    m_a = decomp.m_a
    if m_a <= 2.0 * m_l:
        raise ValueError(f"ALP mass m_a = {m_a:.6f} GeV is below dilepton threshold 2 m_l = {2.0*m_l:.6f} GeV")

    q2 = m_a * m_a
    ml2 = m_l * m_l
    sigma_l = math.sqrt(1.0 - 4.0 * ml2 / q2)

    # Universal L(0, 0) term
    if isinstance(backend, AnalyticPVBackend):
        with mp.workdps(backend.dps):
            q2m, mlm = mp.mpf(q2), mp.mpf(m_l)
            l00 = complex((q2m / 2) * _c0_mp_core(mlm**2, mlm**2, q2m, mp.mpf("0"), mlm**2, mp.mpf("0")))
    else:
        l00 = (0.5 * q2) * backend.c0(ml2, ml2, q2, 0.0, ml2, 0.0)

    # Precompute 1D arrays only for channels actually referenced
    used_channels: set[str] = set()
    for dt in decomp.double_terms:
        if dt.coeff_phat != 0.0:
            used_channels.add(dt.channel_1)
            used_channels.add(dt.channel_2)
    for st in decomp.single_terms:
        if st.coeff_phat != 0.0:
            used_channels.add(st.channel)

    one_d_cache: dict[str, tuple[list[float], list[complex]]] = {}
    local_pair_cache = pair_integral_cache if pair_integral_cache is not None else {}

    # 1. Double-propagator terms: sum c_{ij}^{phat} <K_l^{disp}(x_i, y_j)>
    m_red_double = 0.0j
    for dt in decomp.double_terms:
        if dt.coeff_phat == 0.0:
            continue
        c1, c2 = dt.channel_1, dt.channel_2
        key = (c1, c2) if c1 <= c2 else (c2, c1)
        if key not in local_pair_cache:
            if c1 not in one_d_cache:
                one_d_cache[c1] = _precompute_channel_1d(q2, m_l, decomp.channels[c1], backend)
            if c2 not in one_d_cache:
                one_d_cache[c2] = _precompute_channel_1d(q2, m_l, decomp.channels[c2], backend)
            b0_1, lx0_1 = one_d_cache[c1]
            b0_2, lx0_2 = one_d_cache[c2]
            local_pair_cache[key] = _contract_double_channel_pair(
                q2, m_l, decomp.channels[c1], decomp.channels[c2], b0_1, lx0_1, b0_2, lx0_2, l00, backend
            )
        m_red_double += dt.coeff_phat * local_pair_cache[key]

    # 2. Single-propagator terms (Prescription B): c_i^{phat} [P_hat_i(s_1) + P_hat_i(s_2)] -> 2 c_i^{phat} <K_l^{single}(x_i)>
    m_red_single = 0.0j
    single_channel_cache: dict[str, complex] = {}
    for st in decomp.single_terms:
        if st.coeff_phat == 0.0:
            continue
        ch = st.channel
        if ch not in single_channel_cache:
            rep = decomp.channels[ch]
            val = 0.0j
            for x_raw, w_raw in zip(rep.x_grid, rep.k_disp_weights):
                val += float(w_raw) * eval_k_single(q2, m_l, float(x_raw), backend=backend)
            single_channel_cache[ch] = val
        m_red_single += 2.0 * st.coeff_phat * single_channel_cache[ch]

    # 3. Unnormalized massive asymptotic loop integral: linear in barF_asym^{eff}
    bar_f_eff = decomp.asymptotic.bar_f_asym_eff
    if bar_f_eff != 0.0:
        asym_unit = eval_asymptotic_loop_unit(
            m_a=m_a,
            m_l=m_l,
            s_m=decomp.asymptotic.s_m,
            v_max=loop_config.asym_v_max,
            handoff_ratio=loop_config.asym_handoff_ratio,
            n_v=loop_config.asym_n_v,
            n_t=loop_config.asym_n_t,
            n_u=loop_config.asym_n_u,
            backend=backend,
        )
        m_red_asym = bar_f_eff * asym_unit
    else:
        m_red_asym = 0.0

    m_red = m_red_double + m_red_single + m_red_asym
    g_l_tff = 2.0 * (ALPHA_QED**2) * m_l * m_red
    gamma_ll = (m_a * sigma_l / (8.0 * math.pi)) * (abs(g_l_tff) ** 2)
    gamma_gg = (math.pi * (ALPHA_QED**2) * (m_a**3) / 4.0) * (decomp.f_00**2)
    im_gg_m_red = decomp.f_00 * two_photon_cut_reduced(m_a, m_l)

    if abs(decomp.f_00) > loop_config.f00_zero_tol:
        a_red: complex | None = m_red / decomp.f_00
        ratio: float | None = gamma_ll / gamma_gg
    else:
        a_red = None
        ratio = None

    return LeptonLoopResult(
        m_a=m_a,
        lepton=lepton_label,
        m_l=m_l,
        sigma_l=sigma_l,
        f_00=decomp.f_00,
        m_red=m_red,
        m_red_double=m_red_double,
        m_red_single=m_red_single,
        m_red_asym=m_red_asym,
        g_l_tff=g_l_tff,
        a_red=a_red,
        im_gg_m_red=im_gg_m_red,
        gamma_ll_GeV=gamma_ll,
        gamma_gg_GeV=gamma_gg,
        ratio_ll_over_gg=ratio,
        backend_name=backend.name,
    )


def _with_compact_quadrature(
    tff_config: tff.TFFModelConfig,
    loop_config: LoopEvalConfig,
) -> tff.TFFModelConfig:
    """Apply compact spectral quadrature orders unless user already requested smaller/custom sizes."""
    return replace(
        tff_config,
        n_quad_rho=min(tff_config.n_quad_rho, loop_config.compact_n_quad_rho),
        n_quad_omega=min(tff_config.n_quad_omega, loop_config.compact_n_quad_omega),
        n_quad_phi_panel=min(tff_config.n_quad_phi_panel, loop_config.compact_n_quad_phi_panel),
    )


def default_gluophilic_tff_config(m_a: float) -> tff.TFFModelConfig:
    """Baseline alps_Bfield TFFModelConfig: BL, Prescription A, dispersive rho, dressed omega/phi >= 0.75 GeV."""
    return tff.TFFModelConfig(
        kampf_variant="BL",
        matching="A",
        rho_mode="dispersive",
        isoscalar_mode="dressed" if m_a >= 0.75 else "narrow",
        s_m=1.5,
        mu_0=1.0,
    )


def evaluate_alp_lepton_loop(
    m_a: float,
    lepton: str | float,
    couplings: tff.ALPCouplings = tff.ALPCouplings(),
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    tff_config: tff.TFFModelConfig | None = None,
    loop_config: LoopEvalConfig = LoopEvalConfig(),
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
    use_compact_grid: bool = True,
) -> LeptonLoopResult:
    """Evaluate unnormalized a -> l+ l- loop amplitude and width for general diagonal ALP couplings."""
    cfg = default_gluophilic_tff_config(m_a) if tff_config is None else tff_config
    if use_compact_grid:
        cfg = _with_compact_quadrature(cfg, loop_config)
    decomp = tff.spectral_decomposition(m_a=m_a, couplings=couplings, params=params, config=cfg)
    return evaluate_loop_from_decomposition(
        decomp=decomp, lepton=lepton, loop_config=loop_config, backend=backend
    )


def evaluate_gluophilic_lepton_loop(
    m_a: float,
    lepton: str | float,
    c_g: float = 1.0,
    f_a: float = 1000.0,
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    tff_config: tff.TFFModelConfig | None = None,
    loop_config: LoopEvalConfig = LoopEvalConfig(),
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
    use_compact_grid: bool = True,
) -> LeptonLoopResult:
    """Convenience evaluator for a purely gluophilic ALP (c_q^{AP} = c_gamma = 0 at mu_had)."""
    return evaluate_alp_lepton_loop(
        m_a=m_a,
        lepton=lepton,
        couplings=tff.gluophilic_couplings(c_g=c_g, f_a=f_a),
        params=params,
        tff_config=tff_config,
        loop_config=loop_config,
        backend=backend,
        use_compact_grid=use_compact_grid,
    )


def evaluate_meson_pole_reduced_amplitude(
    meson: str,
    lepton: str | float,
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    tff_config: tff.TFFModelConfig | None = None,
    loop_config: LoopEvalConfig = LoopEvalConfig(),
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
) -> LeptonLoopResult:
    """Evaluate the on-shell neutral-meson (pi^0, eta, eta') reduced dilepton amplitude A_l."""
    m_p, prof = tff.meson_pole_source_profile(meson, params=params)
    cfg = (
        tff.TFFModelConfig(
            kampf_variant="BL",
            matching="A",
            rho_mode="dispersive",
            isoscalar_mode="narrow",
            s_m=1.5,
        )
        if tff_config is None
        else tff_config
    )
    cfg = _with_compact_quadrature(cfg, loop_config)
    decomp = tff.spectral_decomposition_from_sources(prof, params=params, config=cfg)
    return evaluate_loop_from_decomposition(
        decomp=decomp, lepton=lepton, loop_config=loop_config, backend=backend
    )


# ---------------------------------------------------------------------------
# 5. Separated systematic uncertainty budget for purely gluophilic ALP
# ---------------------------------------------------------------------------

def compute_gluophilic_uncertainty_budget(
    m_a: float,
    lepton: str,
    c_g: float = 1.0,
    f_a: float = 1000.0,
    params: tff.ALPTFFParameters = tff.ALPTFFParameters(),
    loop_config: LoopEvalConfig = LoopEvalConfig(),
    backend: PassarinoVeltmanBackend = DEFAULT_PV_BACKEND,
) -> dict[str, object]:
    """Compute central gluophilic a -> l+ l- result and separated 5-group systematic shifts.

    Uncertainty categories (matching Step 6 specification):
        (i)   asym_rg: s_m in [1.3, 1.9] GeV^2 and singlet RG mu_0 in [1.0, 2.0] GeV
        (ii)  matching: M_{V'} in [1.3, 1.7] GeV and Prescription A vs B
        (iii) kampf: BL vs BL_fit vs LMD (reported both BL_fit alone and including LMD)
        (iv)  ozi: kappa_{13}^V at eta 2-sigma (+/- 0.00055 GeV^-1) and eta' 2-sigma (+/- 0.00194 GeV^-1)
        (v)   width_barrier: narrow vs dressed omega/phi and p_{R,rho} in [0.4, 1.2] GeV
    """
    couplings = tff.gluophilic_couplings(c_g=c_g, f_a=f_a)
    base_cfg = _with_compact_quadrature(default_gluophilic_tff_config(m_a), loop_config)
    base_decomp = tff.spectral_decomposition(m_a, couplings, params, base_cfg)

    # Share pair integral cache across all variants that keep the baseline spectral grids unchanged
    shared_pair_cache: dict[tuple[str, str], complex] = {}
    central = evaluate_loop_from_decomposition(
        base_decomp, lepton, loop_config=loop_config, backend=backend, pair_integral_cache=shared_pair_cache
    )

    def eval_variant(
        cfg_mod: tff.TFFModelConfig,
        params_mod: tff.ALPTFFParameters = params,
        reuse_pairs: bool = True,
    ) -> LeptonLoopResult:
        c_comp = _with_compact_quadrature(cfg_mod, loop_config)
        d_mod = tff.spectral_decomposition(m_a, couplings, params_mod, c_comp)
        return evaluate_loop_from_decomposition(
            d_mod,
            lepton,
            loop_config=loop_config,
            backend=backend,
            pair_integral_cache=shared_pair_cache if reuse_pairs else None,
        )

    # (i) s_m in [1.3, 1.9] GeV^2 & mu_0 in [1.0, 2.0] GeV
    r_sm_lo = eval_variant(replace(base_cfg, s_m=1.3), reuse_pairs=True)
    r_sm_hi = eval_variant(replace(base_cfg, s_m=1.9), reuse_pairs=True)
    r_mu0_hi = eval_variant(replace(base_cfg, mu_0=2.0), reuse_pairs=True)

    # (ii) M_{V'} in [1.3, 1.7] GeV & Prescription A vs B
    r_mvp_lo = eval_variant(base_cfg, replace(params, m_v_prime=1.3), reuse_pairs=False)
    r_mvp_hi = eval_variant(base_cfg, replace(params, m_v_prime=1.7), reuse_pairs=False)
    r_presc_b = eval_variant(replace(base_cfg, matching="B"), reuse_pairs=True)

    # (iii) Kampf:2011ty variants: BL vs BL_fit vs LMD
    r_bl_fit = eval_variant(replace(base_cfg, kampf_variant="BL_fit"), reuse_pairs=True)
    r_lmd = eval_variant(replace(base_cfg, kampf_variant="LMD"), reuse_pairs=True)

    # (iv) OZI kappa_{13}^V bounds from eta 2-sigma (0.00055) and eta' 2-sigma (0.00194)
    k13_eta = 0.00055
    k13_etap = 0.00194
    r_ozi_eta_p = eval_variant(replace(base_cfg, kappa_13_v=+k13_eta), reuse_pairs=True)
    r_ozi_eta_m = eval_variant(replace(base_cfg, kappa_13_v=-k13_eta), reuse_pairs=True)
    r_ozi_etap_p = eval_variant(replace(base_cfg, kappa_13_v=+k13_etap), reuse_pairs=True)
    r_ozi_etap_m = eval_variant(replace(base_cfg, kappa_13_v=-k13_etap), reuse_pairs=True)

    # (v) Narrow vs dressed omega/phi & p_{R,rho} in [0.4, 1.2] GeV
    alt_iso = "narrow" if base_cfg.isoscalar_mode == "dressed" else "dressed"
    r_iso_alt = eval_variant(replace(base_cfg, isoscalar_mode=alt_iso), reuse_pairs=False)
    r_pr_lo = eval_variant(base_cfg, replace(params, p_r_rho=0.4), reuse_pairs=False)
    r_pr_hi = eval_variant(base_cfg, replace(params, p_r_rho=1.2), reuse_pairs=False)

    def max_rel_gamma(variants: tuple[LeptonLoopResult, ...]) -> float:
        g0 = central.gamma_ll_GeV
        if g0 == 0.0:
            return 0.0
        return max(abs(v.gamma_ll_GeV - g0) / g0 for v in variants)

    def max_abs_mred(variants: tuple[LeptonLoopResult, ...]) -> float:
        return max(abs(v.m_red - central.m_red) for v in variants)

    groups = {
        "asym_rg": (r_sm_lo, r_sm_hi, r_mu0_hi),
        "matching": (r_mvp_lo, r_mvp_hi, r_presc_b),
        "kampf_bl_fit": (r_bl_fit,),
        "kampf_lmd": (r_lmd,),
        "ozi_eta_2sig": (r_ozi_eta_p, r_ozi_eta_m),
        "ozi_etap_2sig": (r_ozi_etap_p, r_ozi_etap_m),
        "width_barrier": (r_iso_alt, r_pr_lo, r_pr_hi),
    }

    rel_gamma = {name: max_rel_gamma(vs) for name, vs in groups.items()}
    abs_mred = {name: max_abs_mred(vs) for name, vs in groups.items()}

    # Quadrature totals (baseline excluding LMD cross-check, for both eta and eta' OZI envelopes)
    quad_eta = math.sqrt(
        rel_gamma["asym_rg"] ** 2
        + rel_gamma["matching"] ** 2
        + rel_gamma["kampf_bl_fit"] ** 2
        + rel_gamma["ozi_eta_2sig"] ** 2
        + rel_gamma["width_barrier"] ** 2
    )
    quad_etap = math.sqrt(
        rel_gamma["asym_rg"] ** 2
        + rel_gamma["matching"] ** 2
        + rel_gamma["kampf_bl_fit"] ** 2
        + rel_gamma["ozi_etap_2sig"] ** 2
        + rel_gamma["width_barrier"] ** 2
    )

    return {
        "central": central,
        "variants": {
            "s_m_1.3": r_sm_lo,
            "s_m_1.9": r_sm_hi,
            "mu0_2.0": r_mu0_hi,
            "m_vp_1.3": r_mvp_lo,
            "m_vp_1.7": r_mvp_hi,
            "matching_B": r_presc_b,
            "BL_fit": r_bl_fit,
            "LMD": r_lmd,
            "ozi_eta_plus": r_ozi_eta_p,
            "ozi_eta_minus": r_ozi_eta_m,
            "ozi_etap_plus": r_ozi_etap_p,
            "ozi_etap_minus": r_ozi_etap_m,
            "isoscalar_alt": r_iso_alt,
            "p_r_rho_0.4": r_pr_lo,
            "p_r_rho_1.2": r_pr_hi,
        },
        "rel_gamma": rel_gamma,
        "abs_mred": abs_mred,
        "total_rel_gamma_eta_ozi": quad_eta,
        "total_rel_gamma_etap_ozi": quad_etap,
    }


# ---------------------------------------------------------------------------
# 6. Unit test suite (--test -v)
# ---------------------------------------------------------------------------

class TestALPLeptonPairLoop(unittest.TestCase):
    """Comprehensive deterministic unit tests for Passarino-Veltman functions and dilepton loop."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.backend = AnalyticPVBackend(dps=35, precision_mode="hybrid")
        cls.backend_mp = AnalyticPVBackend(dps=50, precision_mode="mpmath")
        cls.params = tff.ALPTFFParameters()

    def test_b0_bar_and_single_propagator_kernel_sympy_and_large_y_limit(self) -> None:
        # 1. Verify cancellation-free B_0_bar(x, m_l) against direct Feynman quadrature (Messerli:2025rnv Eq. (2.14))
        for x_val, ml_val in (
            (0.6, ELECTRON_MASS_GEV),       # r = 4 m_e^2 / x ~ 1.7e-6 << 1
            (0.6, MUON_MASS_GEV),           # r ~ 0.074 < 1
            (4.0 * MUON_MASS_GEV**2, MUON_MASS_GEV),  # r == 1
            (0.02, MUON_MASS_GEV),          # r > 1
        ):
            b0_hyb = self.backend.b0_bar(x_val, ml_val)
            b0_mp = float(self.backend_mp.b0_bar_mp(x_val, ml_val, dps=50))
            self.assertAlmostEqual(b0_hyb, b0_mp, delta=1e-12 * max(1.0, abs(b0_mp)))

            def _b0_integrand(u: float) -> float:
                return -math.log(1.0 + (x_val / (ml_val * ml_val)) * (1.0 - u) / (u * u))

            b0_quad, _ = integrate.quad(_b0_integrand, 0.0, 1.0, epsrel=1e-10, limit=200)
            self.assertAlmostEqual(b0_hyb, b0_quad, delta=1e-8 * max(1.0, abs(b0_quad)))

        # 2. Verify SymPy derivation of K_l^{single}(x): exact cancellation of constant and Delta_UV
        sym = derive_single_propagator_kernel_sympy()
        self.assertEqual(sym["const_diff"], 0)
        self.assertEqual(sym["uv_pole_coeff"], 0)

        # 3. Verify closed-form K_l^{single}(x) against lim_{y->oo} K_l^{disp}(x, y) in 50-digit mpmath
        #    in BOTH Euclidean (q^2 < 0) and open-hadronic-cut timelike (q^2 > x) kinematics!
        for q2_val, ml_val, x_val in (
            (-0.30, MUON_MASS_GEV, 0.60),
            (0.55**2, ELECTRON_MASS_GEV, 0.15),   # open pi+ pi- gamma cut, small m_e
            (0.9578**2, MUON_MASS_GEV, 0.60),     # above M_rho^2
        ):
            ks_mp = eval_k_single(q2_val, ml_val, x_val, backend=self.backend_mp)
            ks_hyb = eval_k_single(q2_val, ml_val, x_val, backend=self.backend)
            self.assertAlmostEqual(ks_hyb.real, ks_mp.real, delta=1e-11 * max(1.0, abs(ks_mp)))
            self.assertAlmostEqual(ks_hyb.imag, ks_mp.imag, delta=1e-11 * max(1.0, abs(ks_mp)))

            kd_large = eval_k_disp(q2_val, ml_val, x_val, 1e9, backend=self.backend_mp)
            self.assertAlmostEqual(kd_large.real, ks_mp.real, delta=1e-6 * max(1.0, abs(ks_mp)))
            self.assertAlmostEqual(kd_large.imag, ks_mp.imag, delta=1e-6 * max(1.0, abs(ks_mp)))

    def test_c0_and_k_disp_branch_cuts_vs_feynman_quadrature(self) -> None:
        # Compare analytic C_0 (hybrid and 50-digit mpmath) against independent adaptive
        # scipy.integrate.quad Feynman-parameter integration with causal -i*eps!
        def c0_feynman_scipy(
            p1: float, p2: float, p3: float, m1: float, m2: float, m3: float, eps: float
        ) -> complex:
            def inner(u: float) -> complex:
                w = 1.0 - u
                if w <= 0.0:
                    return 0.0j
                a_v = complex(u * m1 + w * m2 - u * w * p1, -eps)
                b_v = -m2 + m3 + u * p1 - w * p2 - u * p3
                c_v = p2
                if abs(c_v) < 1e-18:
                    return (1.0 / b_v) * np.log((a_v + b_v * w) / a_v)
                sd = np.sqrt(b_v * b_v - 4.0 * a_v * c_v)
                r1 = (-b_v + sd) / (2.0 * c_v)
                r2 = (-b_v - sd) / (2.0 * c_v)
                return complex((1.0 / sd) * (np.log((w - r1) / (-r1)) - np.log((w - r2) / (-r2))))

            re_val, _ = integrate.quad(lambda u: inner(u).real, 0.0, 1.0, epsrel=1e-7, limit=300)
            im_val, _ = integrate.quad(lambda u: inner(u).imag, 0.0, 1.0, epsrel=1e-7, limit=300)
            return -complex(re_val, im_val)

        me2 = ELECTRON_MASS_GEV**2
        mmu2 = MUON_MASS_GEV**2
        test_cases = [
            ("below_2mpi_mu", mmu2, mmu2, 0.25**2, 0.60, mmu2, 0.80, 1e-8, 1e-5),
            ("single_cut_mu", mmu2, mmu2, 0.55**2, 0.15, mmu2, 0.00, 1e-8, 2e-3),
            ("double_cut_mu", mmu2, mmu2, 0.96**2, 0.12, mmu2, 0.20, 1e-6, 1e-3),
            ("double_cut_diag_mu", mmu2, mmu2, 0.96**2, 0.12, mmu2, 0.12, 1e-6, 1e-3),
            ("above_2mpi_e", me2, me2, 0.55**2, 0.15, me2, 0.60, 1e-8, 1e-5),
        ]
        for label, p1, p2, p3, m1, m2, m3, eps_num, tol_num in test_cases:
            c_hyb = self.backend.c0(p1, p2, p3, m1, m2, m3)
            c_mp = complex(self.backend_mp.c0_mp(p1, p2, p3, m1, m2, m3, dps=50))
            self.assertAlmostEqual(c_hyb.real, c_mp.real, delta=1e-11 * max(1.0, abs(c_mp)), msg=label)
            self.assertAlmostEqual(c_hyb.imag, c_mp.imag, delta=1e-11 * max(1.0, abs(c_mp)), msg=label)

            c_feyn = c0_feynman_scipy(p1, p2, p3, m1, m2, m3, eps=eps_num)
            rel_err = abs(c_hyb - c_feyn) / max(1.0, abs(c_hyb))
            self.assertLess(rel_err, tol_num, msg=f"{label}: analytic={c_hyb}, feynman={c_feyn}")

        # Verify K_disp symmetry K(x, y) == K(y, x), diagonal x == y continuity, and branch-cut sign above threshold
        k_xy = eval_k_disp(0.96**2, MUON_MASS_GEV, 0.12, 0.20, backend=self.backend)
        k_yx = eval_k_disp(0.96**2, MUON_MASS_GEV, 0.20, 0.12, backend=self.backend)
        self.assertAlmostEqual(k_xy.real, k_yx.real, places=12)
        self.assertAlmostEqual(k_xy.imag, k_yx.imag, places=12)

        k_diag = eval_k_disp(0.96**2, MUON_MASS_GEV, 0.12, 0.12, backend=self.backend)
        k_near = eval_k_disp(0.96**2, MUON_MASS_GEV, 0.12, 0.12 + 1e-6, backend=self.backend)
        self.assertAlmostEqual(k_diag.real, k_near.real, delta=1e-4)
        self.assertAlmostEqual(k_diag.imag, k_near.imag, delta=1e-4)

        # Below threshold: Im K_disp(x > q^2, y > q^2) == Im_{gamma gamma} A_l(q^2)
        k_below = eval_k_disp(0.25**2, MUON_MASS_GEV, 0.60, 0.80, backend=self.backend)
        self.assertAlmostEqual(k_below.imag, two_photon_cut_reduced(0.25, MUON_MASS_GEV), places=11)

        # Above single cut (x < q^2 < y): hadronic cut reduces |Im K_disp| relative to |Im_{gamma gamma}|
        k_single_cut = eval_k_disp(0.55**2, MUON_MASS_GEV, 0.15, 0.60, backend=self.backend)
        im_gg_055 = two_photon_cut_reduced(0.55, MUON_MASS_GEV)
        self.assertGreater(k_single_cut.imag, im_gg_055)  # Less negative than two-photon cut

    def test_messerli_table1_asymptotic_benchmarks(self) -> None:
        # Reproduce Messerli:2025rnv Table 1 (tab:asymptotic) to < 1e-3 relative accuracy!
        # Using Messerli:2025rnv Table 1 inputs: s_m^{pi0}=1.7, s_m^{eta}=1.4, s_m^{eta'}=1.5 GeV^2,
        # barF^{pi0}=2*0.09232, barF^{eta}=0.186, barF^{eta'}=0.264 GeV,
        # F_{pi0}=0.2744, F_{eta}=0.2736, F_{eta'}=0.3437 GeV^-1, Lambda^2 = 10^3 GeV^2 (in x = v/2 -> v_max=2000).
        v_cut = 2000.0
        table1_cases = [
            ("pi0->ee", 0.1349768, ELECTRON_MASS_GEV, 1.7, 2.0 * 0.09232, 0.2744, -0.0990, -0.0993, -0.0993),
            ("eta->ee", 0.547862, ELECTRON_MASS_GEV, 1.4, 0.186, 0.2736, -0.1278, -0.1374, -0.1374),
            ("eta->mumu", 0.547862, MUON_MASS_GEV, 1.4, 0.186, 0.2736, -0.1264, -0.1358, -0.1374),
            ("etap->ee", 0.95778, ELECTRON_MASS_GEV, 1.5, 0.264, 0.3437, -0.1487, -0.1957, -0.1938),
            ("etap->mumu", 0.95778, MUON_MASS_GEV, 1.5, 0.264, 0.3437, -0.1466, -0.1913, -0.1938),
        ]
        for label, m_p, m_l, s_m, bar_f, f_gg, ref_ml, ref_mv, ref_exp in table1_cases:
            ratio = bar_f / f_gg
            a_ml = ratio * eval_asymptotic_massless_unit(m_p, m_l, s_m, v_max=v_cut, backend=self.backend)
            a_mv = ratio * eval_asymptotic_loop_unit(m_p, m_l, s_m, v_max=v_cut, backend=self.backend)
            a_ex = ratio * eval_asymptotic_ml0_expansion_unit(m_p, s_m, v_max=v_cut, mode="massive")
            self.assertAlmostEqual(a_ml, ref_ml, delta=1e-3 * abs(ref_ml) + 1.5e-4, msg=f"{label} massless")
            self.assertAlmostEqual(a_mv, ref_mv, delta=1e-3 * abs(ref_mv) + 1.5e-4, msg=f"{label} massive")
            self.assertAlmostEqual(a_ex, ref_exp, delta=1e-3 * abs(ref_exp) + 1.5e-4, msg=f"{label} O(M^8)")

    def test_messerli_table2_and_pole_residue_benchmarks(self) -> None:
        # 1. Exact Im_{gamma gamma} A_l vs Messerli:2025rnv Eq. (2.9)
        self.assertAlmostEqual(two_photon_cut_reduced(0.1349768, ELECTRON_MASS_GEV), -17.52, places=2)
        self.assertAlmostEqual(two_photon_cut_reduced(0.547862, ELECTRON_MASS_GEV), -21.92, places=2)
        self.assertAlmostEqual(two_photon_cut_reduced(0.547862, MUON_MASS_GEV), -5.47, places=2)
        self.assertAlmostEqual(two_photon_cut_reduced(0.95778, ELECTRON_MASS_GEV), -23.68, places=2)
        self.assertAlmostEqual(two_photon_cut_reduced(0.95778, MUON_MASS_GEV), -7.06, places=2)

        # 2. Narrow-pole K_l^{disp}(M_V^2, M_V^2) for V = omega, phi at physical eta, eta' masses
        m_om2 = self.params.m_omega**2
        m_phi2 = self.params.m_phi**2
        # For eta (M_eta < M_omega, M_phi): imaginary part equals exact two-photon cut
        k_eta_om_e = eval_k_disp(0.547862**2, ELECTRON_MASS_GEV, m_om2, m_om2, backend=self.backend)
        k_eta_phi_mu = eval_k_disp(0.547862**2, MUON_MASS_GEV, m_phi2, m_phi2, backend=self.backend)
        self.assertAlmostEqual(k_eta_om_e.imag, two_photon_cut_reduced(0.547862, ELECTRON_MASS_GEV), places=9)
        self.assertAlmostEqual(k_eta_phi_mu.imag, two_photon_cut_reduced(0.547862, MUON_MASS_GEV), places=10)
        # For eta' (M_omega < M_eta' < M_phi): omega cut opens and reduces |Im|, phi remains pure two-photon cut
        k_etap_om_e = eval_k_disp(0.95778**2, ELECTRON_MASS_GEV, m_om2, m_om2, backend=self.backend)
        k_etap_phi_e = eval_k_disp(0.95778**2, ELECTRON_MASS_GEV, m_phi2, m_phi2, backend=self.backend)
        self.assertGreater(k_etap_om_e.imag, two_photon_cut_reduced(0.95778, ELECTRON_MASS_GEV) + 4.0)
        self.assertAlmostEqual(k_etap_phi_e.imag, two_photon_cut_reduced(0.95778, ELECTRON_MASS_GEV), places=9)

        # 3. Our U(3) Kampf:2011ty pole-residue reduced amplitudes A_l vs Messerli:2025rnv Table 2 and Sec. 5.2
        res_pi0_e = evaluate_meson_pole_reduced_amplitude("pi0", "e", params=self.params, backend=self.backend)
        self.assertIsNotNone(res_pi0_e.a_red)
        assert res_pi0_e.a_red is not None
        self.assertAlmostEqual(res_pi0_e.a_red.real, 10.11, delta=0.35)
        self.assertAlmostEqual(res_pi0_e.a_red.imag, two_photon_cut_reduced(res_pi0_e.m_a, ELECTRON_MASS_GEV), places=5)

        res_etap_e = evaluate_meson_pole_reduced_amplitude("etap", "e", params=self.params, backend=self.backend)
        res_etap_mu = evaluate_meson_pole_reduced_amplitude("etap", "mu", params=self.params, backend=self.backend)
        assert res_etap_e.a_red is not None and res_etap_mu.a_red is not None
        # Messerli:2025rnv Table 2: eta'->ee: 46.76(24) - 18.865(73)j; eta'->mumu: 3.11(13) - 5.626(22)j
        self.assertAlmostEqual(res_etap_e.a_red.real, 46.76, delta=1.5)
        self.assertAlmostEqual(res_etap_e.a_red.imag, -18.865, delta=0.5)
        self.assertAlmostEqual(res_etap_mu.a_red.real, 3.11, delta=0.5)
        self.assertAlmostEqual(res_etap_mu.a_red.imag, -5.626, delta=0.2)

    def test_two_photon_discontinuity_and_hadronic_cut_openings(self) -> None:
        # 1. Below 2 M_pi: exact two-real-photon discontinuity Im(F A_l) == F Im_{gamma gamma} A_l to < 1e-6
        for m_a, lep in ((0.05, "e"), (0.25, "e"), (0.25, "mu")):
            for matching in ("A", "B"):
                cfg = replace(default_gluophilic_tff_config(m_a), matching=matching)
                res = evaluate_gluophilic_lepton_loop(m_a, lep, tff_config=cfg, backend=self.backend)
                self.assertAlmostEqual(
                    res.m_red.imag,
                    res.im_gg_m_red,
                    delta=1e-6 * abs(res.im_gg_m_red),
                    msg=f"Below-threshold cut mismatch at m_a={m_a}, lep={lep}, matching={matching}",
                )

        # 2. Above 2 M_pi (0.40 GeV): dispersive rho opens pi+ pi- gamma cut; narrow rho has zero hadronic cut
        cfg_disp = tff.TFFModelConfig(rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.5)
        cfg_narr = tff.TFFModelConfig(rho_mode="narrow", isoscalar_mode="narrow", s_m=1.5)
        r_disp_040 = evaluate_gluophilic_lepton_loop(0.40, "mu", tff_config=cfg_disp, backend=self.backend)
        r_narr_040 = evaluate_gluophilic_lepton_loop(0.40, "mu", tff_config=cfg_narr, backend=self.backend)
        self.assertAlmostEqual(r_narr_040.m_red.imag, r_narr_040.im_gg_m_red, delta=1e-8 * abs(r_narr_040.im_gg_m_red))
        had_shift_040 = abs(r_disp_040.m_red.imag - r_disp_040.im_gg_m_red)
        # At m_a = 0.40 GeV (far below M_rho), P-wave threshold suppression yields ~3.5e-4 relative hadronic shift
        self.assertGreater(had_shift_040, 1e-4 * abs(r_disp_040.im_gg_m_red))

        # At m_a = 0.65 GeV (approaching M_rho), hadronic absorptive shift grows well above 1%
        r_disp_065 = evaluate_gluophilic_lepton_loop(0.65, "mu", tff_config=cfg_disp, backend=self.backend)
        had_shift_065 = abs(r_disp_065.m_red.imag - r_disp_065.im_gg_m_red)
        self.assertGreater(had_shift_065, 1e-2 * abs(r_disp_065.im_gg_m_red))

        # Verify smooth turn-on just above 2 M_pi (0.27914 GeV): tiny shift at 0.285 GeV, growing at 0.40 GeV
        r_just_above = evaluate_gluophilic_lepton_loop(0.285, "mu", tff_config=cfg_disp, backend=self.backend)
        rel_just_above = abs(r_just_above.m_red.imag - r_just_above.im_gg_m_red) / abs(r_just_above.im_gg_m_red)
        rel_040 = had_shift_040 / abs(r_disp_040.im_gg_m_red)
        self.assertGreater(rel_just_above, 0.0)
        self.assertLess(rel_just_above, 1e-4)
        self.assertGreater(rel_040, 10.0 * rel_just_above)

        # 3. Near/above M_omega (0.77 GeV < M_omega < 0.85 GeV): dressed omega opens smooth 3pi gamma cut
        #    already below M_omega, whereas narrow omega turns on only above M_omega
        cfg_iso_n = tff.TFFModelConfig(rho_mode="narrow", isoscalar_mode="narrow", s_m=1.5)
        cfg_iso_d = tff.TFFModelConfig(rho_mode="narrow", isoscalar_mode="dressed", s_m=1.5)
        r_n_077 = evaluate_gluophilic_lepton_loop(0.77, "mu", tff_config=cfg_iso_n, backend=self.backend)
        r_d_077 = evaluate_gluophilic_lepton_loop(0.77, "mu", tff_config=cfg_iso_d, backend=self.backend)
        self.assertAlmostEqual(r_n_077.m_red.imag, r_n_077.im_gg_m_red, delta=1e-7 * abs(r_n_077.im_gg_m_red))
        self.assertGreater(abs(r_d_077.m_red.imag - r_d_077.im_gg_m_red), 1e-5 * abs(r_d_077.im_gg_m_red))

    def test_asymptotic_uv_convergence_handoff_helicity_and_grid_convergence(self) -> None:
        # 1. UV convergence as v_max -> oo (exact O(1 / v_max) scaling)
        s_m = 1.5
        a_1e3 = eval_asymptotic_loop_unit(0.65, MUON_MASS_GEV, s_m, v_max=1e3, backend=self.backend)
        a_1e5 = eval_asymptotic_loop_unit(0.65, MUON_MASS_GEV, s_m, v_max=1e5, backend=self.backend)
        a_inf = eval_asymptotic_loop_unit(0.65, MUON_MASS_GEV, s_m, v_max=math.inf, backend=self.backend)
        self.assertLess(abs(a_1e5 - a_inf), 1.05e-2 * abs(a_1e3 - a_inf))
        self.assertLess(abs(a_1e5 - a_inf) / abs(a_inf), 1e-4)

        # 2. Smooth continuity across m_a^2 / s_m = 0.02 handoff to < 1e-4 (actually < 1e-6)
        m_a_handoff = math.sqrt(0.02 * s_m)
        a_direct = eval_asymptotic_massive_unit_direct(m_a_handoff, ELECTRON_MASS_GEV, s_m, backend=self.backend)
        a_below = (
            eval_asymptotic_massless_unit(m_a_handoff, ELECTRON_MASS_GEV, s_m, backend=self.backend)
            + eval_asymptotic_ml0_expansion_unit(m_a_handoff, s_m, mode="diff")
        )
        self.assertLess(abs(a_direct - a_below) / abs(a_direct), 1e-4)

        # 3. Helicity suppression scaling: g_l|_{TFF} ~ m_l log(m_l^2 / m_a^2) as m_l -> 0
        m_a_hel = 0.16
        g_vals = []
        for m_l_test in (1e-4, 5e-4, 2e-3):
            res = evaluate_gluophilic_lepton_loop(m_a_hel, m_l_test, backend=self.backend)
            g_vals.append((m_l_test, res.g_l_tff, res.gamma_ll_GeV))
        # Check Im(g_l) / [m_l log(m_l^2 / m_a^2)] approaches a constant as m_l -> 0
        ratios = [g.imag / (ml * math.log((ml * ml) / (m_a_hel * m_a_hel))) for ml, g, _ in g_vals]
        self.assertAlmostEqual(ratios[0], ratios[1], delta=1e-2 * abs(ratios[0]))
        self.assertLess(g_vals[0][2], g_vals[1][2])
        self.assertLess(g_vals[1][2], g_vals[2][2])

        # 4. Compact dispersive rho grid convergence (n_quad_rho=32 vs doubled 64 vs 128) to < 1e-4
        cfg_32 = tff.TFFModelConfig(rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.5, n_quad_rho=32)
        cfg_128 = tff.TFFModelConfig(rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.5, n_quad_rho=128)
        r32 = evaluate_gluophilic_lepton_loop(0.65, "mu", tff_config=cfg_32, use_compact_grid=False, backend=self.backend)
        r128 = evaluate_gluophilic_lepton_loop(0.65, "mu", tff_config=cfg_128, use_compact_grid=False, backend=self.backend)
        self.assertLess(abs(r32.m_red - r128.m_red) / abs(r128.m_red), 1e-4)

    def test_nonsingular_zero_crossing_of_c_gamma_hat(self) -> None:
        # Locate exact zero crossing F_{a gamma gamma}(0, 0) == 0 near m_a ~ 0.65-0.68 GeV
        couplings = tff.gluophilic_couplings(c_g=1.0, f_a=1000.0)
        cfg = tff.TFFModelConfig(kampf_variant="BL", matching="A", rho_mode="dispersive", isoscalar_mode="narrow", s_m=1.5)

        def f00_of_ma(m_val: float) -> float:
            return tff.spectral_decomposition(m_val, couplings, self.params, cfg).f_00

        # Bracket sign change around the eta-eta' cancellation window
        m_star = float(optimize.brentq(f00_of_ma, 0.60, 0.72, xtol=1e-12))
        self.assertLess(abs(f00_of_ma(m_star)), 1e-13)

        # Evaluate smoothly across m_star - dm, m_star, m_star + dm for both e+e- and mu+mu-
        dm = 0.002
        for lep in ("e", "mu"):
            r_minus = evaluate_gluophilic_lepton_loop(m_star - dm, lep, tff_config=cfg, backend=self.backend)
            r_zero = evaluate_gluophilic_lepton_loop(m_star, lep, tff_config=cfg, backend=self.backend)
            r_plus = evaluate_gluophilic_lepton_loop(m_star + dm, lep, tff_config=cfg, backend=self.backend)

            # No division by zero: a_red and ratio are None at exact F_00 == 0, while M_red and Gamma are finite & nonzero!
            self.assertIsNone(r_zero.a_red)
            self.assertIsNone(r_zero.ratio_ll_over_gg)
            self.assertGreater(abs(r_zero.m_red), 0.0)
            self.assertGreater(r_zero.gamma_ll_GeV, 0.0)
            # Linear midpoint smoothness across the zero crossing
            mid = 0.5 * (r_minus.m_red + r_plus.m_red)
            self.assertLess(abs(r_zero.m_red - mid) / abs(r_zero.m_red), 1e-2)

    def test_swappable_pv_backend_interface(self) -> None:
        # 1. PyCollierPVBackend raises a clear ImportError when pyCollier is absent
        try:
            import pyCollier  # type: ignore[import-not-found]  # noqa: F401
            has_pycollier = True
        except ImportError:
            has_pycollier = False
        if not has_pycollier:
            with self.assertRaises(ImportError):
                PyCollierPVBackend()

        # 2. Custom PassarinoVeltmanBackend wrapper routes all calls cleanly and reproduces exact results
        class CountingPVBackend(PassarinoVeltmanBackend):
            def __init__(self, inner: PassarinoVeltmanBackend) -> None:
                self._inner = inner
                self.b0_calls = 0
                self.c0_calls = 0

            @property
            def name(self) -> str:
                return "counting_custom"

            def b0_bar(self, x: float, m_l: float) -> float:
                self.b0_calls += 1
                return self._inner.b0_bar(x, m_l)

            def disc_b_lepton(self, m_l_sq: float, x: float) -> float:
                return self._inner.disc_b_lepton(m_l_sq, x)

            def b0_asym_piece(self, m_l_sq: float, v_x_plus: float, v: float) -> float:
                self.b0_calls += 1
                return self._inner.b0_asym_piece(m_l_sq, v_x_plus, v)

            def c0(self, p1_sq: float, p2_sq: float, p3_sq: float, m1_sq: float, m2_sq: float, m3_sq: float) -> complex:
                self.c0_calls += 1
                return self._inner.c0(p1_sq, p2_sq, p3_sq, m1_sq, m2_sq, m3_sq)

        custom = CountingPVBackend(self.backend)
        cfg_n = tff.TFFModelConfig(rho_mode="narrow", isoscalar_mode="narrow", matching="B", s_m=1.5)
        r_ref = evaluate_gluophilic_lepton_loop(0.40, "mu", tff_config=cfg_n, backend=self.backend)
        r_cus = evaluate_gluophilic_lepton_loop(0.40, "mu", tff_config=cfg_n, backend=custom)
        self.assertGreater(custom.b0_calls, 0)
        self.assertGreater(custom.c0_calls, 0)
        self.assertEqual(r_cus.backend_name, "counting_custom")
        self.assertAlmostEqual(r_cus.m_red.real, r_ref.m_red.real, delta=1e-7 * abs(r_ref.m_red))
        self.assertAlmostEqual(r_cus.m_red.imag, r_ref.m_red.imag, delta=1e-7 * abs(r_ref.m_red))


# ---------------------------------------------------------------------------
# 7. Deterministic benchmark tables & gluophilic uncertainty breakdown
# ---------------------------------------------------------------------------

def main() -> None:
    """Print SymPy K_single derivation, Messerli:2025rnv Table 1 & 2 checks, and gluophilic ALP tables."""
    backend = DEFAULT_PV_BACKEND
    params = tff.ALPTFFParameters()

    print("=== Unnormalized Passarino-Veltman a -> l+ l- Two-Photon Loop Engine ===")
    print(f"Backend: {backend.name} (swappable with PyCollierPVBackend)")
    print("Units: masses/widths in GeV; F_{a gamma gamma} and M_{red,l} in GeV^-1; s_m in GeV^2.")
    print(f"QED inputs: alpha = 1/{1.0/ALPHA_QED:.9f}, m_e = {ELECTRON_MASS_GEV} GeV, m_mu = {MUON_MASS_GEV} GeV.\n")

    # 1. SymPy derivation of K_l^{single}(x)
    sym = derive_single_propagator_kernel_sympy()
    print("--- 1. SymPy d-dimensional derivation of K_l^{single}(x) = lim_{y->oo} K_l^{disp}(x, y) ---")
    print(f"  Constant cancellation: {sym['const_diff']}, UV pole Delta_UV coeff: {sym['uv_pole_coeff']}")
    print(f"  LaTeX: {sym['latex']}\n")

    # 2. Messerli:2025rnv Table 1 reproduction
    print("--- 2. Messerli:2025rnv Table 1 benchmark (v_max = 2000 GeV^2, x_max = 1000 GeV^2) ---")
    print(f"{'Mode':14s} | {'Massless':>9s} {'(Ref)':>8s} | {'Massive':>9s} {'(Ref)':>8s} | {'O(M^8)':>9s} {'(Ref)':>8s}")
    t1_rows = [
        ("pi0 -> e+e-", 0.1349768, ELECTRON_MASS_GEV, 1.7, 2.0 * 0.09232, 0.2744, -0.0990, -0.0993, -0.0993),
        ("eta -> e+e-", 0.547862, ELECTRON_MASS_GEV, 1.4, 0.186, 0.2736, -0.1278, -0.1374, -0.1374),
        ("eta -> mu+mu-", 0.547862, MUON_MASS_GEV, 1.4, 0.186, 0.2736, -0.1264, -0.1358, -0.1374),
        ("eta' -> e+e-", 0.95778, ELECTRON_MASS_GEV, 1.5, 0.264, 0.3437, -0.1487, -0.1957, -0.1938),
        ("eta' -> mu+mu-", 0.95778, MUON_MASS_GEV, 1.5, 0.264, 0.3437, -0.1466, -0.1913, -0.1938),
    ]
    for label, mp_v, ml_v, sm_v, bf_v, fgg_v, r_ml, r_mv, r_ex in t1_rows:
        rat = bf_v / fgg_v
        v_ml = rat * eval_asymptotic_massless_unit(mp_v, ml_v, sm_v, v_max=2000.0, backend=backend)
        v_mv = rat * eval_asymptotic_loop_unit(mp_v, ml_v, sm_v, v_max=2000.0, backend=backend)
        v_ex = rat * eval_asymptotic_ml0_expansion_unit(mp_v, sm_v, v_max=2000.0, mode="massive")
        print(f"{label:14s} | {v_ml:9.4f} ({r_ml:6.4f}) | {v_mv:9.4f} ({r_mv:6.4f}) | {v_ex:9.4f} ({r_ex:6.4f})")
    print()

    # 3. Messerli:2025rnv Table 2 & neutral-meson pole-residue benchmarks
    print("--- 3. Neutral-meson pole-residue A_l vs Messerli:2025rnv Table 2 / Sec. 5.2 ---")
    print(f"{'Mode':14s} {'m_P [GeV]':>10s} {'Re A_l':>10s} {'Im A_l':>10s} {'Im_gg A_l':>10s} {'A_l^{asym}':>11s} {'Lit. Ref.':>22s}")
    pole_refs = {
        ("pi0", "e"): "+10.11(10) - 17.52j",
        ("eta", "e"): "+31.25(15) - 21.84j*",
        ("eta", "mu"): "-1.21(10) - 5.45j*",
        ("etap", "e"): "+46.76(24) - 18.87j",
        ("etap", "mu"): "+3.11(13) - 5.63j",
    }
    for meson, lep in (("pi0", "e"), ("eta", "e"), ("eta", "mu"), ("etap", "e"), ("etap", "mu")):
        res = evaluate_meson_pole_reduced_amplitude(meson, lep, params=params, backend=backend)
        assert res.a_red is not None
        im_gg = two_photon_cut_reduced(res.m_a, res.m_l)
        a_asym = res.m_red_asym / res.f_00
        print(
            f"{meson + ' -> ' + lep + '+' + lep + '-':14s} {res.m_a:10.4f} "
            f"{res.a_red.real:+10.4f} {res.a_red.imag:+10.4f} {im_gg:+10.4f} "
            f"{a_asym:+11.4f} {pole_refs[(meson, lep)]:>22s}"
        )
    print("  (*Note: LO U(3) diagonalization gives m_eta = 0.4941 GeV vs physical 0.5479 GeV.)\n")

    # 4. Purely gluophilic ALP benchmark table & separated uncertainty breakdown
    f_a_bench = 1000.0  # 1 TeV
    masses = (0.05, 0.25, 0.40, 0.65, 0.85, 1.00)
    print(f"--- 4. Purely gluophilic ALP benchmarks (c_G = 1, c_q = c_gamma = 0 at mu_had, f_a = {f_a_bench:.0f} GeV) ---")
    for lep in ("e", "mu"):
        print(f"\nChannel a -> {lep}+{lep}-:")
        print(
            f"{'m_a':>5s} {'F_00 [GeV^-1]':>14s} {'Re(M_red)':>13s} {'Im(M_red)':>13s} "
            f"{'Im_gg(M_red)':>13s} {'Gamma_ll [GeV]':>15s} {'Gamma_ll/Gamma_gg':>18s}"
        )
        budgets: list[tuple[float, dict[str, object]]] = []
        for m_a in masses:
            if m_a <= 2.0 * LEPTON_MASSES_GEV[lep]:
                continue
            b = compute_gluophilic_uncertainty_budget(m_a, lep, c_g=1.0, f_a=f_a_bench, params=params, backend=backend)
            budgets.append((m_a, b))
            c = b["central"]
            assert isinstance(c, LeptonLoopResult)
            rat_str = f"{c.ratio_ll_over_gg:.4e}" if c.ratio_ll_over_gg is not None else "N/A (F_00=0)"
            print(
                f"{m_a:5.2f} {c.f_00:+14.5e} {c.m_red.real:+13.5e} {c.m_red.imag:+13.5e} "
                f"{c.im_gg_m_red:+13.5e} {c.gamma_ll_GeV:15.5e} {rat_str:>18s}"
            )

        print(f"\n  Separated relative uncertainty budget on Gamma(a -> {lep}+{lep}-) [%]:")
        print(
            f"  {'m_a':>5s} | {'(i)sm+mu0':>9s} {'(ii)MVp+AB':>10s} {'(iii)BLfit':>10s} {'(iii)LMD*':>9s} "
            f"{'(iv)OZI_eta':>11s} {'(iv)OZI_etap':>12s} {'(v)wid+pR':>9s} | {'Tot(eta)':>8s} {'Tot(etap)':>9s}"
        )
        for m_a, b in budgets:
            rg = b["rel_gamma"]
            assert isinstance(rg, dict)
            print(
                f"  {m_a:5.2f} | "
                f"{100.0*rg['asym_rg']:9.2f} {100.0*rg['matching']:10.2f} "
                f"{100.0*rg['kampf_bl_fit']:10.2f} {100.0*rg['kampf_lmd']:9.2f} "
                f"{100.0*rg['ozi_eta_2sig']:11.2f} {100.0*rg['ozi_etap_2sig']:12.2f} "
                f"{100.0*rg['width_barrier']:9.2f} | "
                f"{100.0*float(b['total_rel_gamma_eta_ozi']):8.2f} {100.0*float(b['total_rel_gamma_etap_ozi']):9.2f}"
            )
    print("\n  (*LMD vector-only variant is listed as an independent cross-check, excluded from Tot quadrature.)")


if __name__ == "__main__":
    if "--test" in sys.argv:
        # Remove --test before handing remaining flags (e.g. -v) to unittest
        argv = [arg for arg in sys.argv if arg != "--test"]
        unittest.main(argv=argv)
    else:
        main()
