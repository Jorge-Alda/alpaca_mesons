"""LO strong widths of K+ -> pi+ pi0 a and K_L -> pi0 pi0 a (GeV units).

Amplitudes derive from scripts/derive_kplus_pi_pi_alp_generic_pi0.py and
scripts/derive_k0_pi0_pi0_alp.py (see memory/alp/three-pseudoscalar/
kplus-piplus-pi0-alp-lo.md and k0-pi0-pi0-alp-lo.md). Tree level, O(1/f_a),
no weak vertices. m_{K0}^2=B_0(m_s+m_d) at LO is replaced by the PDG K0 mass.
All final particles are labelled (1,2,3)=(pi, pi0, a); amplitudes are written
in the Mandelstam variables s12=(p1+p2)^2 and s23=(p2+p3)^2, and the width is
a double integral over them.
"""
import numpy as np

F_PI = 0.093  # GeV; project normalisation f_pi ~ 93 MeV (tr(l_i l_j)=2 delta_ij)
M_KPLUS = 0.493677
M_K0 = 0.497611           # also used for K_L
M_PIPLUS = 0.13957039
M_PI0 = 0.1349768
ABS_EPS_K = 2.228e-3
PHASE_EPS_K = np.deg2rad(43.52)
EPS_K = ABS_EPS_K*np.exp(1j*PHASE_EPS_K)


def _lambda(x, y, z):
    return x*x + y*y + z*z - 2*x*y - 2*x*z - 2*y*z


def _integral(amp2, M, m1, m2, m3, order=32):
    """Integral of amp2(s12, s23) over the Dalitz region (no 1/S, no prefactor)."""
    lo, hi = (m1+m2)**2, (M-m3)**2
    if hi <= lo:
        return 0.0
    x, w = np.polynomial.legendre.leggauss(order)
    theta = 0.25*np.pi*(x+1)                  # s12 = lo+(hi-lo) sin^2(theta)
    s12 = lo + (hi-lo)*np.sin(theta)**2
    ds12 = (hi-lo)*np.sin(2*theta)*0.25*np.pi*w
    mid = (m2**2+m3**2 + (s12+m2**2-m1**2)*(M**2-s12-m3**2)/(2*s12))
    half = np.sqrt(np.maximum(_lambda(s12, m1**2, m2**2)
                              * _lambda(M**2, s12, m3**2), 0))/(2*s12)
    s23 = mid[:, None] + half[:, None]*x[None, :]
    values = amp2(s12[:, None], s23)
    return float(np.sum(ds12*np.sum(w[None, :]*half[:, None]*values, axis=1)))


def _width(amp2, M, m1, m2, m3, symmetry, order):
    return _integral(amp2, M, m1, m2, m3, order)/(symmetry*256*np.pi**3*M**3)


def _alp_dot_momenta(s12, s23, M, m1, m2, ma):
    s13 = M**2 + m1**2 + m2**2 + ma**2 - s12 - s23
    return (s13-m1**2-ma**2)/2, (s23-m2**2-ma**2)/2     # q.p1, q.p2


def kplus_pipi0_amplitude(s12, s23, c_ds, ma, fa, d_u, d_d, d_s):
    """M(K+ -> pi+(p1) pi0(p2) a(q)); depends on c_sd = conj(c_ds)."""
    c_sd = np.conj(c_ds)
    qp1, qp2 = _alp_dot_momenta(s12, s23, M_KPLUS, M_PIPLUS, M_PI0, ma)
    return (M_K0**2*c_sd/(fa*F_PI*(M_K0**2-ma**2))
            * (d_d*qp1 + d_u*qp2 - d_s*(qp1+qp2+ma**2)))


def kl_pi0pi0_amplitude(s12, s23, c_ds, ma, fa, d_u, d_d, d_s):
    """M(K_L -> pi0(p1) pi0(p2) a(q)) with complex eps_K (chiral-field phases)."""
    c_sd = np.conj(c_ds)
    qp1, qp2 = _alp_dot_momenta(s12, s23, M_K0, M_PI0, M_PI0, ma)
    F = (d_d-d_s)**2*(qp1+qp2) - 2*d_d*d_s*ma**2
    coupling = (1+EPS_K)*c_sd + (1-EPS_K)*c_ds
    return (coupling/(2*np.sqrt(1+abs(EPS_K)**2))
            * M_K0**2*F/(fa*F_PI*(M_K0**2-ma**2)))


def kplus_pipi0_width(c_ds, ma, fa, d_u, d_d, d_s, order=32):
    """Gamma(K+ -> pi+ pi0 a) in GeV; c_ds may be complex, fa in GeV."""
    amp2 = lambda s12, s23: abs(kplus_pipi0_amplitude(
        s12, s23, c_ds, ma, fa, d_u, d_d, d_s))**2
    return _width(amp2, M_KPLUS, M_PIPLUS, M_PI0, ma, 1, order)


def kl_pi0pi0_width(c_ds, ma, fa, d_u, d_d, d_s, order=32):
    """Gamma(K_L -> pi0 pi0 a) in GeV; includes the 1/2 identical-pion factor."""
    amp2 = lambda s12, s23: abs(kl_pi0pi0_amplitude(
        s12, s23, c_ds, ma, fa, d_u, d_d, d_s))**2
    return _width(amp2, M_K0, M_PI0, M_PI0, ma, 2, order)
