"""LO K0, K0bar -> pi0 pi0 a and K_L -> pi0 pi0 a, generic diagonal pi0 generator.

Same conventions as derive_kplus_pi_pi_alp_generic_pi0.py. Fields in Phi:
K0 = sqrt2 E_ds (annihilates incoming K0), K0bar = sqrt2 E_sd (annihilates K0bar).
The two pi0 are labelled a,b (distinct labels give the full Feynman rule, no 1/2).
Run:  .venv/bin/python scripts/derive_k0_pi0_pi0_alp.py [--test]
"""
import sys, unittest
import sympy as sp

f_a, f_pi, B_0 = sp.symbols('f_a f_pi B_0', positive=True)
m_u, m_d, m_s, m_a = sp.symbols('m_u m_d m_s m_a', real=True)
d_u, d_d, d_s = sp.symbols('d_u d_d d_s', real=True)
x_K, x_a, x_b, y_K, y_a, y_b = sp.symbols('xK xa xb yK ya yb')
qp, qp1, qp2 = sp.symbols('q_dot_p q_dot_p1 q_dot_p2')
eps = sp.symbols('epsilon')
c_sd, c_ds = sp.symbols('c_sd c_ds')   # c_ds = conj(c_sd) for Hermitian c
h_sd, h_ds = sp.symbols('h_sd h_ds')   # M_a^{-1}(C) entries
cu, cd, cs, hu, hd, hs = sp.symbols('c_uu c_dd c_ss h_uu h_dd h_ss')

def unit(i, j): return sp.Matrix(3, 3, lambda r, c: int(r == i and c == j))
def comm(a, b): return a*b-b*a
def anti(a, b): return a*b+b*a

Minv = sp.diag(hu, hd, hs)+h_sd*unit(2, 1)+h_ds*unit(1, 2)
cAP = sp.diag(cu, cd, cs)+c_sd*unit(2, 1)+c_ds*unit(1, 2)
D = sp.diag(d_u, d_d, d_s)
m_q = sp.diag(m_u, m_d, m_s)
K0sq = B_0*(m_s+m_d)

def amplitude(Kmat):
    Phi = x_K*Kmat+(x_a+x_b)*D
    dPhi = y_K*Kmat+(y_a+y_b)*D
    kin = -sp.trace(Minv*comm(Phi, comm(Phi, dPhi)))/(6*f_a*f_pi)
    mass = B_0*sp.trace(Phi**3*anti(cAP+Minv, m_q))/(6*f_a*f_pi)
    k = lambda f: sp.diff(kin, f, *[v for v in (x_K, x_a, x_b) if v != {y_K: x_K, y_a: x_a, y_b: x_b}[f]])
    # d_mu a -> +iq; incoming d -> -ip; outgoing d -> +ip
    amp = sp.diff(mass, x_K, x_a, x_b)+k(y_K)*qp-k(y_a)*qp1-k(y_b)*qp2
    return sp.expand(amp)

amp_K0 = amplitude(sp.sqrt(2)*unit(1, 2))
amp_K0bar = amplitude(sp.sqrt(2)*unit(2, 1))

# Inverse mass map: off-diagonal entries, no trace term.
hmap = {h_sd: -K0sq*c_sd/(K0sq-m_a**2), h_ds: -K0sq*c_ds/(K0sq-m_a**2)}
cons = {qp: qp1+qp2+m_a**2}
def phys(a): return sp.factor(sp.expand(a.subs(hmap).subs(cons)))
M_K0, M_K0bar = phys(amp_K0), phys(amp_K0bar)

# Chiral-field convention: CP|K0> = -|K0bar> (Phi -> -Phi^T), so the CP-odd
# K2 = (K0 + K0bar)/sqrt2 and K_L = N[(1+eps) K0 + (1-eps) K0bar], N=1/sqrt(2(1+|eps|^2)).
# (With the PDG phase CP|K0>=+|K0bar> one has K0bar_PDG = -K0bar_chiral, and the
# PDG form pK0 - qK0bar_PDG is the same state.)
N = 1/sp.sqrt(2*(1+eps*sp.conjugate(eps)))
M_KL = sp.simplify(N*((1+eps)*M_K0+(1-eps)*M_K0bar))
F = (d_d-d_s)**2*(qp1+qp2)-2*d_d*d_s*m_a**2
M_KL_closed = ((1+eps)*c_sd+(1-eps)*c_ds)*K0sq*F/(2*f_a*f_pi*sp.sqrt(1+eps*sp.conjugate(eps))*(K0sq-m_a**2))

def show(l, v): print(f'{l}:\n{sp.latex(v)}\n')

class Tests(unittest.TestCase):
    def test_diag_sources_drop(self):
        for a in (amp_K0, amp_K0bar):
            for s in (hu, hd, hs, cu, cd, cs): self.assertEqual(a.coeff(s), 0)
    def test_K0_uses_sd_only(self):
        self.assertEqual(amp_K0.coeff(h_ds), 0); self.assertEqual(amp_K0.coeff(c_ds), 0)
        self.assertEqual(amp_K0bar.coeff(h_sd), 0); self.assertEqual(amp_K0bar.coeff(c_sd), 0)
    def test_symmetric_in_pions(self):
        sw = {qp1: qp2, qp2: qp1}
        self.assertEqual(sp.simplify(M_K0-M_K0.subs(sw, simultaneous=True)), 0)
    def test_KL_closed_form(self):
        self.assertEqual(sp.simplify(M_KL-M_KL_closed), 0)
    def test_K0_closed_form(self):
        self.assertEqual(sp.simplify(M_K0-c_sd*K0sq*F/(sp.sqrt(2)*f_a*f_pi*(K0sq-m_a**2))), 0)
    def test_no_qp(self):
        self.assertFalse(M_K0.has(qp))

if __name__ == '__main__':
    if '--test' in sys.argv: unittest.main(argv=[sys.argv[0]])
    else:
        show('K0 amplitude, generic sources', amp_K0)
        show('K0bar amplitude, generic sources', amp_K0bar)
        show('M(K0)', M_K0); show('M(K0bar)', M_K0bar)
        show('M(KL)', M_KL)
