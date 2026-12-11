"""Physical charged-pair C-even vector quark DA; unequal quark masses allowed.

All variables are dimensionless except s (GeV^2); B_nl are functions of s and
factorization scale. Invoke: .venv/bin/python scripts/derive_c_even_two_pion_da_moments.py
"""
import sympy as sp


def derive():
    z, zeta, beta, cos_theta = sp.symbols('z zeta beta cos_theta', real=True)
    B00, B01, B10, B11, B12 = sp.symbols('B_00 B_01 B_10 B_11 B_12')
    # For each diagonal flavour independently; coefficients are not shared.
    distribution = 6*z*(1-z)/(2*sp.sqrt(6)) * (
        B00*sp.legendre(0, 2*zeta-1) + B01*sp.legendre(1, 2*zeta-1)
        + sp.gegenbauer(1, sp.Rational(3, 2), 2*z-1)*(
            B10*sp.legendre(0, 2*zeta-1)
            + B11*sp.legendre(1, 2*zeta-1)
            + B12*sp.legendre(2, 2*zeta-1)))
    # Charge conjugation: quark vector operator is C-odd under endpoint reversal.
    # The C-even charged-pair projection is separately even in pion exchange.
    projected = sp.expand((distribution-distribution.subs(z, 1-z)
        +distribution.subs(zeta, 1-zeta)-distribution.subs({z:1-z,zeta:1-zeta}, simultaneous=True))/4)
    zeroth = sp.simplify(sp.integrate(projected, (z, 0, 1)))
    first = sp.factor(sp.integrate((2*z-1)*projected, (z, 0, 1)))
    physical_angle = sp.expand(first.subs(zeta, (1+beta*cos_theta)/2))
    partial_waves = [sp.factor((2*degree+1)*sp.integrate(
        physical_angle*sp.legendre(degree, cos_theta), (cos_theta, -1, 1))/2)
        for degree in (0, 2)]
    return distribution, projected, zeroth, first, partial_waves


def main():
    print('Each diagonal quark flavour is independent; m_u != m_d; physical beta, N_c=3; leading twist; n<=1.')
    distribution, projected, zeroth, first, partial_waves = derive()
    for label, expression in [('Input expansion', distribution), ('C-even projection', projected),
                              ('Zeroth z moment', zeroth), ('First z moment', first),
                              ('Physical S wave', partial_waves[0]), ('Physical D wave', partial_waves[1])]:
        print(f'{label}:\n{sp.latex(expression)}\n')


if __name__ == '__main__':
    main()
