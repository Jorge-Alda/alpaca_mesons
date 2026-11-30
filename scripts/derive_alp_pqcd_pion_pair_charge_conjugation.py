"""C-parity check of a vector-current pion-pair edge ansatz.

Run: .venv/bin/python scripts/derive_alp_pqcd_pion_pair_charge_conjugation.py
Natural units; pair invariants are in GeV^2. No physical inputs are invented.
"""

import sympy as sp


def derive():
    """Return the vector-current contractions and the C-symmetry condition."""
    s12, s13 = sp.symbols('s_12 s_13', real=True)
    pion_mass_squared = sp.symbols('m_pi_squared', real=True)
    neutral_mass_squared = sp.symbols('m_pi0_squared', real=True)
    first_coefficient, second_coefficient, form_factor = sp.symbols('bachelor_coefficient pair_coefficient F_pi')

    # pi0 is particle 1, pi+ is 2 and pi- is 3.
    bachelor_dot_plus = (s12 - neutral_mass_squared - pion_mass_squared) / 2
    bachelor_dot_minus = (s13 - neutral_mass_squared - pion_mass_squared) / 2
    bachelor_contraction = sp.simplify(bachelor_dot_plus - bachelor_dot_minus)
    # (p_plus+p_minus).(p_plus-p_minus) = p_plus^2-p_minus^2 = 0.
    pair_contraction = sp.simplify(pion_mass_squared - pion_mass_squared)
    vector_contribution = form_factor * (
        first_coefficient * bachelor_contraction + second_coefficient * pair_contraction
    )
    exchanged = vector_contribution.xreplace({s12: s13, s13: s12})
    coefficient_condition = sp.solve(sp.Eq(vector_contribution - exchanged, 0), first_coefficient)
    return s12, s13, bachelor_contraction, pair_contraction, vector_contribution, exchanged, coefficient_condition


def main():
    _, _, bachelor_contraction, pair_contraction, vector, exchanged, condition = derive()
    print('Bachelor contraction:', sp.latex(bachelor_contraction))
    print('Pair-momentum contraction:', sp.latex(pair_contraction))
    print('C-odd exchange check:', sp.simplify(vector + exchanged))
    print('C-even condition on the vector coefficient:', condition)
    print('A C-even two-pion matrix element and its process-dependent coefficient remain necessary.')


if __name__ == '__main__':
    main()
