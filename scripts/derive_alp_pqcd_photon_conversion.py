"""Photon-conversion contribution to a -> gamma pi+ pi- in natural units.

Run: .venv/bin/python scripts/derive_alp_pqcd_photon_conversion.py
This is one contribution, not the full hard-scattering amplitude.
"""
import sympy as sp


def derive():
    e, c_gamma_A, f_a, alpha_s, f_pi, s, scale = sp.symbols(
        'e c_gamma_A f_a alpha_s f_pi s scale', nonzero=True, real=True
    )
    k = sp.Matrix(sp.symbols('k0:4', real=True))
    q = sp.Matrix(sp.symbols('q0:4', real=True))
    epsilon = sp.Matrix(sp.symbols('epsilon0:4', real=True))
    difference = sp.Matrix(sp.symbols('d0:4', real=True))
    epsilon_contraction = sp.det(sp.Matrix.hstack(k, epsilon, q, difference))
    # Analytic continuation Q^2=-s-i0 at tree level, away from s=0.
    pion_form_factor = (16 * sp.pi * alpha_s * f_pi**2 / sp.Symbol('Q_squared')).subs(
        sp.Symbol('Q_squared'), -s
    )
    coefficient = e**3 * c_gamma_A * pion_form_factor / (4 * sp.pi**2 * f_a * s)
    amplitude = sp.factor(coefficient * epsilon_contraction)
    c_gamma, n_c = sp.symbols('c_gamma N_c', real=True)
    charges = sp.diag(*sp.symbols('Q_u Q_d Q_s', real=True))
    axial = sp.diag(*sp.symbols('c_u c_d c_s', real=True))
    kappa = sp.diag(*sp.symbols('kappa_u kappa_d kappa_s', real=True))
    invariant = c_gamma + 2*n_c*sp.trace(charges**2 * axial)
    transformed = (c_gamma - 2*n_c*sp.trace(charges**2 * kappa)
                   + 2*n_c*sp.trace(charges**2 * (axial+kappa)))
    redefinition_test = sp.simplify(transformed-invariant)
    gauge_test = sp.simplify(amplitude.subs(dict(zip(epsilon, k)), simultaneous=True))
    scaled = sp.simplify(amplitude.subs(
        {**{v: scale*v for v in list(k)+list(q)+list(difference)}, s: scale**2*s},
        simultaneous=True,
    ))
    return locals()


def main():
    result = derive()
    for label, key in [('Timelike pion form factor', 'pion_form_factor'),
                       ('Conversion amplitude up to common phase', 'amplitude'),
                       ('Photon invariant under axial rotations', 'redefinition_test'),
                       ('Photon Ward identity', 'gauge_test'),
                       ('Scale ratio', 'scaled')]:
        value = result[key]
        if key == 'scaled':
            value = sp.simplify(value / result['amplitude'])
        print(f'{label}:\n{sp.latex(value)}\n')


if __name__ == '__main__':
    main()
