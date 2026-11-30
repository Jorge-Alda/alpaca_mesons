"""Derive amplitude mass counting; run with .venv/bin/python scripts/derive_alp_pqcd_baryon_scaling.py.

Natural units: masses in GeV, f_B in GeV^2. This gives mass powers only;
the hard coefficients, their phase, and the full scale dependence are unknown.
"""
import sympy as sp


def derive():
    """Solve for the mass power and include one additional helicity flip."""
    mass_power = sp.Symbol('n', integer=True)
    # An invariant 1 -> 2 amplitude has dimension one; f_B has dimension two.
    dimension_relation = sp.Eq(2 * 2 - 1 + mass_power, 1)
    power_before_flip = sp.solve(dimension_relation, mass_power)[0]
    power_after_flip = sp.simplify(power_before_flip - 1)
    alp_mass = sp.Symbol('m_a', positive=True)
    strong_coupling = sp.Function(r'\alpha_s')(alp_mass)
    gluon_factor = strong_coupling**3 * alp_mass**power_after_flip
    quark_factor = strong_coupling**2 * alp_mass**power_after_flip
    print('Amplitude dimension relation:\n' + sp.latex(dimension_relation) + '\n')
    print('Mass power before one flip:\n' + sp.latex(power_before_flip) + '\n')
    print('Mass power after one flip:\n' + sp.latex(power_after_flip) + '\n')
    print('Gluon-source coupling and mass factor:\n'
          + sp.latex(gluon_factor) + '\n')
    print('Quark-source coupling and mass factor:\n'
          + sp.latex(quark_factor) + '\n')
    return power_before_flip, power_after_flip, gluon_factor, quark_factor


if __name__ == '__main__':
    derive()
