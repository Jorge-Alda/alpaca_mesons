"""Tests for alpaca_chiral.kaon_two_pion_alp: .venv/bin/python -m unittest scripts.test_kaon_two_pion_alp"""
import unittest
import numpy as np
from scipy.integrate import dblquad
from alpaca_chiral import kaon_two_pion_alp as k

IDEAL = (1, -1, 0)

class Tests(unittest.TestCase):
    def test_kplus_vs_adaptive(self):
        c, ma, fa = 1e-3*np.exp(0.7j), 0.05, 1e3
        amp2 = lambda s12, s23: abs(k.kplus_pipi0_amplitude(s12, s23, c, ma, fa, *(0.9, -1.1, 0.2)))**2
        M, m1, m2 = k.M_KPLUS, k.M_PIPLUS, k.M_PI0
        lo, hi = (m1+m2)**2, (M-ma)**2
        def lim(s):
            mid = m2**2+ma**2+(s+m2**2-m1**2)*(M**2-s-ma**2)/(2*s)
            h = np.sqrt(k._lambda(s, m1**2, m2**2)*k._lambda(M**2, s, ma**2))/(2*s)
            return mid-h, mid+h
        ref = dblquad(lambda t, s: amp2(s, t), lo, hi, lambda s: lim(s)[0], lambda s: lim(s)[1], epsabs=0, epsrel=1e-10)[0]
        ref /= 256*np.pi**3*M**3
        self.assertAlmostEqual(k.kplus_pipi0_width(c, ma, fa, 0.9, -1.1, 0.2)/ref, 1, places=9)

    def test_massless_equal_pion_closed_form(self):
        # derive_kplus_pi_pi_alp_width.py closed form (ideal pi0, m_a=0, equal pion masses)
        M, mp, c, fa = k.M_KPLUS, 0.138, 2e-3, 500.0
        amp2 = lambda s12, s23: (k.M_K0**2*abs(c)/(k.F_PI*fa*k.M_K0**2))**2*(
            (-1)*(k._alp_dot_momenta(s12, s23, M, mp, mp, 0)[0]) + k._alp_dot_momenta(s12, s23, M, mp, mp, 0)[1])**2
        got = k._width(amp2, M, mp, mp, 0.0, 1, 48)
        b = np.sqrt(1-4*mp**2/M**2)
        br = (b*(3*b**6+13*b**4-315*b**2+315)/64
              + 3*(b**8+4*b**6+30*b**4-140*b**2+105)/128*np.log((1-b)/(1+b)))
        want = c**2*M**5/(3072*np.pi**3*fa**2*k.F_PI**2)*br
        self.assertAlmostEqual(got/want, 1, places=6)

    def test_order_convergence_and_threshold(self):
        a = k.kl_pi0pi0_width(1e-3j+2e-3, 0.1, 1e3, 1, -1, 0, order=16)
        b = k.kl_pi0pi0_width(1e-3j+2e-3, 0.1, 1e3, 1, -1, 0, order=64)
        self.assertAlmostEqual(a/b, 1, places=10)
        self.assertEqual(k.kl_pi0pi0_width(1e-3, 0.3, 1e3, *IDEAL), 0.0)
        self.assertEqual(k.kplus_pipi0_width(1e-3, 0.3, 1e3, *IDEAL), 0.0)

    def test_kl_cp_structure(self):
        # real c_ds: unsuppressed; purely imaginary c_ds: suppressed by |eps_K|
        re = k.kl_pi0pi0_width(1e-3, 0.05, 1e3, *IDEAL)
        im = k.kl_pi0pi0_width(1e-3j, 0.05, 1e3, *IDEAL)
        self.assertAlmostEqual(im/re, k.ABS_EPS_K**2/(1+k.ABS_EPS_K**2), places=8)

    def test_kl_matches_k0_symbolic(self):
        # eps_K -> 0, real c: M(KL) = sqrt2 * M(K0) with M(K0) from the derivation
        s12, s23, ma, fa, c = 0.09, 0.2, 0.05, 1e3, 1e-3
        qp1, qp2 = k._alp_dot_momenta(s12, s23, k.M_K0, k.M_PI0, k.M_PI0, ma)
        d = (0.3, -0.8, 0.4)
        F = (d[1]-d[2])**2*(qp1+qp2)-2*d[1]*d[2]*ma**2
        k0 = c*k.M_K0**2*F/(np.sqrt(2)*fa*k.F_PI*(k.M_K0**2-ma**2))
        old = k.EPS_K; k.EPS_K = 0j
        try:
            kl = k.kl_pi0pi0_amplitude(s12, s23, c, ma, fa, *d)
        finally: k.EPS_K = old
        self.assertAlmostEqual(kl/(np.sqrt(2)*k0), 1, places=12)
if __name__ == '__main__': unittest.main()
