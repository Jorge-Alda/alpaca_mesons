"""K+ -> pi+ pi0 a at LO with a generic diagonal neutral-meson matrix.

Recheck of derive_kplus_pi_pi_alp.py: pi0 = diag(d_u, d_d, d_s) (no isospin
assumption), and the sources M_a^{-1}(C), c_q^{AP} carry arbitrary diagonal
(flavour-conserving) entries plus the s-d / d-s (flavour-violating) entries.
Natural units, S=1+iT, u,d,s order.

Run:  .venv/bin/python scripts/derive_kplus_pi_pi_alp_generic_pi0.py
Test: .venv/bin/python scripts/derive_kplus_pi_pi_alp_generic_pi0.py --test
"""
import sys
import unittest
import sympy as sp

f_a, f_pi, B_0 = sp.symbols('f_a f_pi B_0', positive=True)
m_u, m_d, m_s, m_a = sp.symbols('m_u m_d m_s m_a', real=True)
d_u, d_d, d_s = sp.symbols('d_u d_d d_s', real=True)  # pi0 generator diagonal
x_K, x_p, x_0 = sp.symbols('K_plus pi_minus pi_zero')
y_K, y_p, y_0 = sp.symbols('dK_plus dpi_minus dpi_zero')
qp, qp_plus, qp_zero = sp.symbols('q_dot_p q_dot_p_plus q_dot_p_zero')

def unit(i, j):
    return sp.Matrix(3, 3, lambda r, c: int(r == i and c == j))
def comm(a, b): return a*b-b*a
def anti(a, b): return a*b+b*a

def source(name):
    """Generic Hermitian-allowed source: diagonal + sd + ds entries."""
    dg = sp.symbols(f'{name}_uu {name}_dd {name}_ss')
    sd, ds = sp.symbols(f'{name}_sd {name}_ds')
    return sp.diag(*dg)+sd*unit(2, 1)+ds*unit(1, 2), dg, sd, ds

Minv, Minv_diag, h_sd, h_ds = source('h')    # M_a^{-1}(C)
cAP, cAP_diag, c_sd, c_ds = source('c')      # c_q^{AP}

K_plus = sp.sqrt(2)*unit(0, 2)
pi_minus = sp.sqrt(2)*unit(1, 0)
pi_zero = sp.diag(d_u, d_d, d_s)
Phi = x_K*K_plus+x_p*pi_minus+x_0*pi_zero
dPhi = y_K*K_plus+y_p*pi_minus+y_0*pi_zero
m_q = sp.diag(m_u, m_d, m_s)

kinetic = -sp.trace(Minv*comm(Phi, comm(Phi, dPhi)))/(6*f_a*f_pi)
mass = B_0*sp.trace(Phi**3*anti(cAP+Minv, m_q))/(6*f_a*f_pi)

kin_K = sp.diff(kinetic, y_K, x_p, x_0)
kin_p = sp.diff(kinetic, y_p, x_K, x_0)
kin_0 = sp.diff(kinetic, y_0, x_K, x_p)
mass_c = sp.diff(mass, x_K, x_p, x_0)
# d_mu a -> +i q, incoming K d -> -i p, outgoing d -> +i p
amplitude = sp.factor(sp.expand(mass_c+kin_K*qp-kin_p*qp_plus-kin_0*qp_zero))

# Inverse mass map on the sd entry (no trace term for an off-diagonal entry):
# C_sd=-B0(m_s+m_d)c_sd, [M_a(X)]_sd=(B0(m_s+m_d)-m_a^2)X_sd
K0sq = B_0*(m_s+m_d)
h_val = -K0sq*c_sd/(K0sq-m_a**2)
amp_phys = sp.factor(sp.expand(amplitude.subs(h_sd, h_val)))
# momentum conservation: q.p = q.p_+ + q.p_0 + m_a^2
amp_cons = sp.factor(sp.expand(amp_phys.subs(qp, qp_plus+qp_zero+m_a**2)))

def show(label, v): print(f'{label}:\n{sp.latex(v)}\n')

class Tests(unittest.TestCase):
    def test_diagonal_sources_drop(self):
        full = sp.expand(amplitude)
        for s in list(Minv_diag)+list(cAP_diag)+[h_ds, c_ds]:
            self.assertEqual(full.coeff(s), 0)
    def test_closed_form(self):
        closed = K0sq*c_sd/(f_a*f_pi*(K0sq-m_a**2)) * (
            d_u*qp_zero + d_d*qp_plus - d_s*(qp_plus+qp_zero+m_a**2))
        self.assertEqual(sp.simplify(amp_cons-closed), 0)
    def test_ideal_limit_matches_old(self):
        ideal = amp_cons.subs({d_u: 1, d_d: -1, d_s: 0})
        old = -K0sq*c_sd/(f_a*f_pi*(K0sq-m_a**2))*(qp_plus-qp_zero)
        self.assertEqual(sp.simplify(ideal-old), 0)
    def test_momentum_conservation_eliminates_qp(self):
        self.assertFalse(amp_cons.has(qp))

if __name__ == '__main__':
    if '--test' in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        show('kinetic coefficients (dK,dpi-,dpi0)', sp.Tuple(*[sp.factor(k) for k in (kin_K, kin_p, kin_0)]))
        show('mass coefficient', sp.factor(mass_c))
        show('amplitude, generic sources', amplitude)
        show('amplitude, inverse mass map substituted', amp_phys)
        show('amplitude, momentum conservation used', amp_cons)
        show('ideal pi0 limit', sp.factor(amp_cons.subs({d_u: 1, d_d: -1, d_s: 0})))
