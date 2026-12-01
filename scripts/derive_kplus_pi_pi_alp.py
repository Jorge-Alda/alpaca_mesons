"""LO K+ -> pi+ pi0 a, natural units and S=1+iT.

Run: .venv/bin/python scripts/derive_kplus_pi_pi_alp.py
Test: .venv/bin/python scripts/derive_kplus_pi_pi_alp.py --test
All momenta enter the vertex; matrices are in u,d,s order.
"""
import sys
import unittest
import sympy as sp

f_a, f_pi, B_0 = sp.symbols('f_a f_pi B_0', positive=True)
m_u, m_d, m_s, m_a = sp.symbols('m_u m_d m_s m_a', real=True)
c_sd, h_sd = sp.symbols('c_{sd}^{AP} (M_a^{-1}(C))_{sd}')
x_K, x_plus, x_zero = sp.symbols('K_plus pi_minus pi_zero')
d_K, d_plus, d_zero = sp.symbols('dK_plus dpi_minus dpi_zero')
q_dot_p, q_dot_p_plus, q_dot_p_zero = sp.symbols('q_dot_p q_dot_p_plus q_dot_p_zero')

def unit(i, j):
    return sp.Matrix(3, 3, lambda row, col: int(row == i and col == j))

def comm(left, right):
    return left*right-right*left

def anti(left, right):
    return left*right+right*left

# Incoming K+ and outgoing pi+ use K+ and pi- interpolating fields.
K_plus = sp.sqrt(2)*unit(0, 2)
pi_minus = sp.sqrt(2)*unit(1, 0)
pi_zero = sp.diag(1, -1, 0)
Phi = x_K*K_plus+x_plus*pi_minus+x_zero*pi_zero
dPhi = d_K*K_plus+d_plus*pi_minus+d_zero*pi_zero
m_q = sp.diag(m_u, m_d, m_s)
c_AP = c_sd*unit(2, 1)
M_inverse_C = h_sd*unit(2, 1)
kinetic = -sp.trace(M_inverse_C*comm(Phi,comm(Phi,dPhi)))/(6*f_a*f_pi)
mass = B_0*sp.trace(Phi**3*anti(c_AP+M_inverse_C,m_q))/(6*f_a*f_pi)
kinetic_coefficients = [sp.diff(kinetic, d_K, x_plus, x_zero),
                        sp.diff(kinetic, d_plus, x_K, x_zero),
                        sp.diff(kinetic, d_zero, x_K, x_plus)]
mass_coefficient = sp.diff(mass,x_K,x_plus,x_zero)
# Fourier factors: -k_a.k_i with k_a=-q, k_K=p, k_plus=-p_plus,
# k_zero=-p_zero.
amplitude = sp.factor(mass_coefficient+kinetic_coefficients[0]*q_dot_p
                      -kinetic_coefficients[1]*q_dot_p_plus
                      -kinetic_coefficients[2]*q_dot_p_zero)
h_value = -B_0*(m_d+m_s)*c_sd/(B_0*(m_d+m_s)-m_a**2)
amplitude_invariant = sp.factor(amplitude.subs(h_sd,h_value))

def show(label, value):
    print(f'{label}:\n{sp.latex(value)}\n')

class Tests(unittest.TestCase):
    def test_flavour_selection(self):
        source = sp.Matrix(3,3,sp.symbols('c0:9'))
        tr = sp.diff(sp.trace(source*comm(Phi,comm(Phi,dPhi))),d_plus,x_K,x_zero)
        self.assertEqual(sp.simplify(tr-6*source[2,1]),0)
    def test_soft_alp(self):
        self.assertEqual(sp.simplify(amplitude_invariant.subs({q_dot_p:0,q_dot_p_plus:0,q_dot_p_zero:0,m_a:0})),0)
    def test_momentum_conservation(self):
        direct=sp.simplify(amplitude.subs(q_dot_p,q_dot_p_plus+q_dot_p_zero+m_a**2))
        self.assertFalse(direct.has(q_dot_p))

if __name__ == '__main__':
    if '--test' in sys.argv:
        unittest.main(argv=[sys.argv[0]])
    else:
        show('K+, pi- and pi0 generators',sp.Tuple(K_plus,pi_minus,pi_zero))
        show('kinetic interaction',kinetic)
        show('mass interaction',mass)
        show('kinetic field coefficients',sp.Tuple(*kinetic_coefficients))
        show('mass field coefficient',mass_coefficient)
        show('amplitude',amplitude)
        show('off-diagonal inverse mass map',h_value)
        show('amplitude in invariant source',amplitude_invariant)
        show('amplitude using momentum conservation',sp.factor(amplitude_invariant.subs(q_dot_p,q_dot_p_plus+q_dot_p_zero+m_a**2)))
