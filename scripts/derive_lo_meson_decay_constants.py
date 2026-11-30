"""Derive LO axial-current matrix elements; run with .venv/bin/python scripts/derive_lo_meson_decay_constants.py.

Natural units; U=exp(i Phi/f_pi), r=v+a, l=v-a, and matrix entries are
independent so that the result holds for any normalized meson generator.
"""

import sympy as sp


def derive():
    f_pi = sp.symbols('f_pi', positive=True)
    expansion = sp.symbols('epsilon', real=True)
    derivative_meson = sp.Matrix(3, 3, lambda a, b: sp.Symbol(f'dPhi_{a}{b}'))
    axial_source = sp.Matrix(3, 3, lambda a, b: sp.Symbol(f'a_{a}{b}'))
    meson = sp.Matrix(3, 3, lambda a, b: sp.Symbol(f'Phi_{a}{b}'))
    u = sp.eye(3) + sp.I * expansion * meson / f_pi
    u_dagger = sp.eye(3) - sp.I * expansion * meson / f_pi
    # Differentiate the matrix exponential series and retain terms linear in
    # meson and source fields; higher terms do not enter the quadratic result.
    derivative_u = sp.I * expansion * derivative_meson / f_pi
    derivative_u += -sp.I * expansion * axial_source * u - sp.I * u * expansion * axial_source
    derivative_u = derivative_u.applyfunc(lambda x: sp.expand(x).coeff(expansion, 1) * expansion)
    derivative_u_dagger = -sp.I * expansion * derivative_meson / f_pi
    derivative_u_dagger += sp.I * expansion * axial_source * u_dagger + sp.I * u_dagger * expansion * axial_source
    derivative_u_dagger = derivative_u_dagger.applyfunc(lambda x: sp.expand(x).coeff(expansion, 1) * expansion)
    lagrangian = sp.expand((f_pi**2 * sp.trace(derivative_u * derivative_u_dagger) / 4))
    current = sp.Matrix(3, 3, lambda a, b: sp.diff(lagrangian, axial_source[b, a]))
    current = current.subs(expansion, 1).applyfunc(sp.expand)
    return f_pi, derivative_meson, axial_source, lagrangian, current


def main():
    f_pi, derivative_meson, axial_source, lagrangian, current = derive()
    print('LO chiral kinetic Lagrangian, through quadratic order:')
    print(sp.latex(lagrangian))
    print('Derivative with respect to the axial source, matrix current:')
    print(sp.latex(current))
    print('Current at zero axial source:')
    print(sp.latex(current.subs({x: 0 for x in axial_source})))
    print('Matrix element coefficient after the derivative of the field:')
    print(sp.latex(f_pi * derivative_meson))


if __name__ == '__main__':
    main()
