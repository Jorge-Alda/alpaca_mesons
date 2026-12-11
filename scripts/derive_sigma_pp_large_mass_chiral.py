#!/usr/bin/env python3
"""Large-m_sigma expansion of the LO chiral width of sigma -> P_i P_j (only-up model).

Units: natural units, all masses, decay constants and B_0 in GeV; widths in GeV.

Inputs (memory/alp/radial-mode/couplings-and-decays/finite-mixing/
murayama-sigma-two-pseudoscalar-decays.md, "Charged states, width and limits"):

* width
  Gamma = |g_ij|^2 sqrt([m_sigma^2-(m_i+m_j)^2][m_sigma^2-(m_i-m_j)^2])
          / (16 pi m_sigma^3 (1+delta_ij));
* charged pairs (pi+ pi-, K+ K-): g = B_0 m_u / f_a, delta_ij = 0;
* neutral pairs of the poles a, pi0, eta, eta_prime (identical pairs included):
  g_ij = [m_sigma^2 - m_i^2 - m_j^2 + m_i^2 m_j^2 f_a^2/(B_0 m_u f_pi^2)]
         / (f_a sqrt(N(m_i^2) N(m_j^2)));
* model relations m_sigma^2 = B_0 m_u f_pi^2/f_a^2 + 2 lambda f_a^2 and
  f_a = sqrt(2) m_u / kappa_u (scripts/implementation/only_up_inputs.py).

Expansion convention: m_sigma -> infinity at fixed f_a (equivalently fixed
kappa_u); m_sigma is varied through the quartic coupling lambda only.  The pole
masses m_i, m_j and the normalizations N(m_r^2) do not depend on lambda, so they
are constants of the expansion.  The expansion is in m_i^2/m_sigma^2 and, for
neutral pairs, also in m_i^2 m_j^2 f_a^2/(B_0 m_u f_pi^2 m_sigma^2), which grows
as 1/kappa_u^2; the neutral series therefore needs
m_sigma^2 >> m_i^2 m_j^2 f_a^2/(B_0 m_u f_pi^2) as well as m_sigma >> m_i, m_j
(e.g. for eta eta_prime at kappa_u = 1e-4 this term is about 5e6 GeV^2).  Only the LO chiral width is expanded; it is not a statement
about the validity of chiral perturbation theory at large m_sigma.

Results (relative correction r_1 defined by Gamma = Gamma_0 (1 + r_1/m_sigma^2 + ...)):

* charged: Gamma_0 = B_0^2 m_u^2/(16 pi f_a^2 m_sigma) = B_0^2 kappa_u^2/(32 pi m_sigma),
  r_1 = -(m_i^2 + m_j^2);
* neutral: Gamma_0 = m_sigma^3/(16 pi f_a^2 N_i N_j (1+delta_ij))
                   = kappa_u^2 m_sigma^3/(32 pi m_u^2 N_i N_j (1+delta_ij)),
  r_1 = 2 m_i^2 m_j^2 f_a^2/(B_0 m_u f_pi^2) - 3 (m_i^2 + m_j^2).

Invocation:
    .venv/bin/python scripts/derive_sigma_pp_large_mass_chiral.py
"""
import sympy as sp

sigma_mass = sp.Symbol('m_sigma', positive=True)
first_mass, second_mass = sp.symbols('m_i m_j', positive=True)
first_normalization, second_normalization = sp.symbols('N_i N_j', positive=True)
B_0, up_mass, f_a, f_pi, kappa_u = sp.symbols('B_0 m_u f_a f_pi kappa_u', positive=True)
inverse_sigma_mass = sp.Symbol('t', positive=True)  # t = 1/m_sigma

SERIES_ORDER = 7  # terms in t kept before truncation; enough for two corrections


def phase_space_factor():
    """Return sqrt([m_sigma^2-(m_i+m_j)^2][m_sigma^2-(m_i-m_j)^2])."""
    return sp.sqrt((sigma_mass**2 - (first_mass + second_mass)**2)
                   * (sigma_mass**2 - (first_mass - second_mass)**2))


def charged_vertex():
    """Return g_{pi+pi-} = g_{K+K-} = B_0 m_u / f_a."""
    return B_0*up_mass/f_a


def neutral_vertex():
    """Return the closed-form only-up vertex g_ij for two neutral poles."""
    return ((sigma_mass**2 - first_mass**2 - second_mass**2
             + first_mass**2*second_mass**2*f_a**2/(B_0*up_mass*f_pi**2))
            / (f_a*sp.sqrt(first_normalization*second_normalization)))


def exact_width(vertex, identical=False):
    """Return the exact LO width for the given vertex (sympy expression, GeV)."""
    symmetry = 2 if identical else 1
    return vertex**2*phase_space_factor()/(16*sp.pi*sigma_mass**3*symmetry)


def charged_exact_width():
    """Return the exact LO width of sigma -> pi+ pi- or K+ K-."""
    return exact_width(charged_vertex())


def neutral_exact_width(identical=False):
    """Return the exact LO width of sigma -> P_i P_j for neutral poles."""
    return exact_width(neutral_vertex(), identical)


def large_mass_expansion(width, order=2):
    """Return (leading term, power of m_sigma, [r_1, ..., r_order]).

    Gamma = leading * (1 + sum_k r_k / m_sigma^(2k) + ...), from the series of
    Gamma at t = 1/m_sigma -> 0.
    """
    in_t = width.subs(sigma_mass, 1/inverse_sigma_mass)
    series = sp.expand(sp.series(in_t, inverse_sigma_mass, 0, SERIES_ORDER).removeO())
    # Shift by t^SHIFT so that all powers are non-negative, then take the lowest one.
    shift = 10
    polynomial = sp.Poly(sp.expand(series*inverse_sigma_mass**shift), inverse_sigma_mass)
    lowest_degree = min(monomial[0] for monomial in polynomial.monoms())
    power_in_t = lowest_degree - shift
    leading_in_t = sp.factor(polynomial.coeff_monomial(inverse_sigma_mass**lowest_degree)
                             * inverse_sigma_mass**power_in_t)
    ratio = sp.expand(sp.series(sp.simplify(in_t/leading_in_t), inverse_sigma_mass, 0,
                                2*order + 1).removeO())
    corrections = [sp.factor(ratio.coeff(inverse_sigma_mass, 2*k)) for k in range(1, order + 1)]
    for k in range(1, 2*order + 1, 2):
        assert sp.simplify(ratio.coeff(inverse_sigma_mass, k)) == 0
    leading = sp.factor(leading_in_t.subs(inverse_sigma_mass, 1/sigma_mass))
    return leading, -power_in_t, corrections


def charged_expansion(order=2):
    """Return (leading, power, corrections) for the charged channels."""
    return large_mass_expansion(charged_exact_width(), order)


def neutral_expansion(identical=False, order=2):
    """Return (leading, power, corrections) for the neutral channels."""
    return large_mass_expansion(neutral_exact_width(identical), order)


def in_terms_of_kappa_u(expression):
    """Replace f_a by sqrt(2) m_u / kappa_u."""
    return sp.factor(expression.subs(f_a, sp.sqrt(2)*up_mass/kappa_u))


def _numerical(expression, values, digits=None):
    """Substitute values; with digits, inputs are taken as exact rationals of the given floats."""
    if digits:
        exact_values = {symbol: sp.Rational(values[symbol.name]) for symbol in expression.free_symbols}
        return sp.N(expression.subs(exact_values), digits)
    return float(expression.subs({symbol: values[symbol.name] for symbol in expression.free_symbols}))


def width_numerical(kind, values, identical=False, truncation=None, digits=None):
    """Evaluate the exact width (truncation=None) or the truncated expansion.

    kind is 'charged' or 'neutral'; values maps symbol names (m_sigma, m_i,
    m_j, B_0, m_u, f_a, f_pi, N_i, N_j) to numbers in GeV.  truncation=k keeps
    the leading term times (1 + sum_{n<=k} r_n/m_sigma^(2n)).  With digits the
    result is a high-precision sympy Float, otherwise a Python float.
    """
    if truncation is None:
        width = charged_exact_width() if kind == 'charged' else neutral_exact_width(identical)
        return _numerical(width, values, digits)
    leading, _, corrections = (charged_expansion() if kind == 'charged'
                               else neutral_expansion(identical))
    series = leading*(1 + sum(correction/sigma_mass**(2*(n + 1))
                              for n, correction in enumerate(corrections[:truncation])))
    return _numerical(series, values, digits)


def quartic_coupling_for_mass(sigma_mass_value, f_a_value, B_0_value, up_mass_value, f_pi_value):
    """Return lambda with m_sigma^2 = B_0 m_u f_pi^2/f_a^2 + 2 lambda f_a^2."""
    return ((sigma_mass_value**2 - B_0_value*up_mass_value*f_pi_value**2/f_a_value**2)
            / (2*f_a_value**2))


def main():
    for label, (leading, power, corrections) in (
            ('charged (pi+ pi-, K+ K-)', charged_expansion()),
            ('neutral, i != j', neutral_expansion(False)),
            ('neutral, i = j', neutral_expansion(True))):
        print(label)
        print('  leading term       :', leading)
        print('  leading, kappa_u   :', in_terms_of_kappa_u(leading))
        print('  power of m_sigma   :', power)
        print('  r_1 (of 1/m_s^2)   :', sp.expand(corrections[0]))
        print('  r_1, kappa_u       :', sp.expand(in_terms_of_kappa_u(corrections[0])))
        print('  r_2 (of 1/m_s^4)   :', corrections[1])


if __name__ == '__main__':
    main()
