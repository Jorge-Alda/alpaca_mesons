#!/usr/bin/env python3
"""Meson-pole terms of the LO axial coupling of the ALP to the proton.

Invocation:
    .venv/bin/python scripts/evaluate_alp_proton_vertex_poles.py

Conventions of Alda:2026nrd: L = (partial_mu a / f_a) c^A_pp pbar gamma^mu gamma5 p,
tr(lambda_P lambda_Q) = 2 delta_PQ for the mesons, f_pi = 93 MeV, and
    c^A_pp = -[ sum_q Delta q (M_a^{-1}(C))_qq + S~_B (tr M_a^{-1}(C) + c_GA) ].
The meson part is taken from evaluate_alp_neutral_meson_content.py. Couplings
are flavour diagonal and stored as (uu, dd, ss) vectors. Masses and momenta are
in GeV. Leading chiral order, first order in f_pi/f_a, stable mesons.

The explanation is in memory/alp/production/alp-proton-vertex-poles.md.
"""

import numpy as np
import sympy as sp

import evaluate_alp_neutral_meson_content as meson_calculation
from evaluate_alp_neutral_meson_content import MEASURED_ETA_MASS, MESON_NAMES, print_row

# eq:axial_charges_lattice of Alda:2026nrd, MSbar at 2 GeV: (Delta u, Delta d, Delta s).
PROTON_AXIAL_CHARGES = np.array([0.832, -0.417, -0.037])
PROTON_AXIAL_CHARGE_ERRORS = np.array([0.028, 0.022, 0.018])  # taken as uncorrelated
# eq:stilde_value of Alda:2026nrd.
SINGLET_COEFFICIENT = 0.025  # S~_B
SINGLET_COEFFICIENT_NAIVE_ERROR = 0.031
SINGLET_COEFFICIENT_CONSERVATIVE_ERROR = 0.062

PROTON_MASS = 0.938272  # GeV
COLLISION_ENERGY = 13600.0  # sqrt(s), GeV

ALP_MASSES = (0.05, 0.25, 0.40, 0.65, 0.75, 0.85, 1.0)  # GeV
COUPLING_CHOICES = {  # (c_GA, diagonal of c_q^AP)
    "gluonic: c_GA = 1, c_q^AP = 0": (1.0, (0.0, 0.0, 0.0)),
    "isovector: c_GA = 0, c_q^AP = (1, -1, 0)": (0.0, (1.0, -1.0, 0.0)),
    "isoscalar: c_GA = 0, c_q^AP = (1, 1, 0)": (0.0, (1.0, 1.0, 0.0)),
    "isoscalar, derivative couplings only: c_GA = 2, c_q^AP = (1, 1, 0)": (2.0, (1.0, 1.0, 0.0)),
}
GLUONIC_COUPLINGS = COUPLING_CHOICES["gluonic: c_GA = 1, c_q^AP = 0"]

BREMSSTRAHLUNG_ALP_MASS = 0.5  # GeV
RAPIDITIES = (0.0, 2.0, 4.0, 6.0, 7.0, 8.0, 9.0, 10.0)
TRANSVERSE_MOMENTA = (0.1, 0.5)  # GeV
FORM_FACTOR_SCALES = (0.5, 1.0, 2.0)  # Lambda, GeV


def derive_proton_axial_coupling():
    """Evaluate the traces of eq:baryoncouplings for B_1 = B_2 = p.

    Returns c^A_pp written with Delta q, the general (not diagonal) matrix
    M_a^{-1}(C), and the symbols (Delta u, Delta d, Delta s), S~_B, c_GA.
    """
    inverse = sp.Matrix(3, 3, lambda row, column: sp.Symbol(f"Minv_{row}{column}"))
    d_baryon, f_baryon, s_baryon = sp.symbols("D_B F_B S_B")
    charges = sp.symbols("Delta_u Delta_d Delta_s")
    singlet_coefficient, gluon_coupling = sp.symbols("Stilde_B c_GA")
    proton = sp.zeros(3, 3)
    proton[0, 2] = 1  # position of p in the octet matrix, tr(lambda lambda^dagger) = 1
    coupling = (
        -(d_baryon + f_baryon) * (proton.H * inverse * proton).trace()
        - (d_baryon - f_baryon) * (proton.H * proton * inverse).trace()
        - ((s_baryon + singlet_coefficient) * inverse.trace() + singlet_coefficient * gluon_coupling)
        * (proton.H * proton).trace()
    )
    # eq:axial_matching solved for D_B, F_B, S_B.
    matching = sp.solve(
        [
            d_baryon + f_baryon + s_baryon - charges[0],
            s_baryon - charges[1],
            d_baryon - f_baryon + s_baryon - charges[2],
        ],
        [d_baryon, f_baryon, s_baryon],
    )
    return sp.expand(coupling.subs(matching)), inverse, charges, singlet_coefficient, gluon_coupling


def meson_proton_couplings(generators, charges, singlet_coefficient):
    """Coefficients g_P of L = (g_P / f_pi) partial_mu P pbar gamma^mu gamma5 p."""
    return -(generators @ np.asarray(charges) + singlet_coefficient * generators.sum(axis=1)) / 2


def pole_terms(
    alp_mass,
    couplings=GLUONIC_COUPLINGS,
    charges=PROTON_AXIAL_CHARGES,
    singlet_coefficient=SINGLET_COEFFICIENT,
    eta_pole_mass=None,
):
    """pi0, eta and eta' terms of c^A_pp: meson content times g_P.

    eta_pole_mass replaces the LO eta mass in the denominator only. This is a
    diagnostic of the LO limitation, not a consistent LO evaluation.
    """
    masses, generators = meson_calculation.neutral_mesons()
    if eta_pole_mass is not None:
        masses = np.array([masses[0], eta_pole_mass, masses[2]])
    content = meson_calculation.meson_content(
        alp_mass, meson_calculation.invariant_coupling_matrix(*couplings), masses, generators
    )
    return content * meson_proton_couplings(generators, charges, singlet_coefficient)


def term_without_pole(couplings=GLUONIC_COUPLINGS, singlet_coefficient=SINGLET_COEFFICIENT):
    """The part -S~_B c_GA of c^A_pp."""
    return -singlet_coefficient * couplings[0]


def proton_axial_coupling(alp_mass, couplings=GLUONIC_COUPLINGS, **parameters):
    """Total c^A_pp; keyword arguments as in pole_terms."""
    singlet_coefficient = parameters.get("singlet_coefficient", SINGLET_COEFFICIENT)
    return pole_terms(alp_mass, couplings, **parameters).sum() + term_without_pole(
        couplings, singlet_coefficient
    )


def coherent_to_incoherent_ratio(alp_mass, couplings=GLUONIC_COUPLINGS, **parameters):
    """|c^A_pp|^2 divided by the sum of the squared pole terms."""
    squares = np.sum(pole_terms(alp_mass, couplings, **parameters) ** 2)
    return proton_axial_coupling(alp_mass, couplings, **parameters) ** 2 / squares


def charge_derivatives(alp_mass, couplings=GLUONIC_COUPLINGS):
    """Derivatives of the pole terms (rows) with respect to Delta q (columns)."""
    return np.array(
        [
            pole_terms(alp_mass, couplings, charges=unit_charge, singlet_coefficient=0.0)
            for unit_charge in np.eye(3)
        ]
    ).T


def ratio_charge_error(
    alp_mass, couplings=GLUONIC_COUPLINGS, singlet_coefficient=SINGLET_COEFFICIENT
):
    """Error of the ratio from Delta q, to first order in the errors."""
    terms = pole_terms(alp_mass, couplings, singlet_coefficient=singlet_coefficient)
    total = terms.sum() + term_without_pole(couplings, singlet_coefficient)
    squares = np.sum(terms**2)
    derivatives = charge_derivatives(alp_mass, couplings)
    gradient = (
        2 * total * derivatives.sum(axis=0) / squares
        - 2 * total**2 * (terms @ derivatives) / squares**2
    )
    return np.linalg.norm(gradient * PROTON_AXIAL_CHARGE_ERRORS)


def ratio_charge_interval(
    alp_mass,
    couplings=GLUONIC_COUPLINGS,
    singlet_coefficient=SINGLET_COEFFICIENT,
    number_of_samples=200_000,
):
    """Central 68% interval of the ratio for Gaussian Delta q (fixed random seed)."""
    generator = np.random.default_rng(20261231)
    deviations = generator.normal(size=(number_of_samples, 3)) * PROTON_AXIAL_CHARGE_ERRORS
    terms = (
        pole_terms(alp_mass, couplings, singlet_coefficient=singlet_coefficient)
        + deviations @ charge_derivatives(alp_mass, couplings).T
    )
    total = terms.sum(axis=1) + term_without_pole(couplings, singlet_coefficient)
    return np.percentile(total**2 / np.sum(terms**2, axis=1), [15.865, 84.135])


def vanishing_masses(
    couplings=GLUONIC_COUPLINGS,
    charges=PROTON_AXIAL_CHARGES,
    singlet_coefficient=SINGLET_COEFFICIENT,
    eta_pole_mass=None,
):
    """All real ALP masses with c^A_pp = 0, from a polynomial in m_a^2.

    c^A_pp prod_P (m_P^2 - m_a^2) is a polynomial of at most third degree.
    """
    masses = meson_calculation.neutral_mesons()[0]
    if eta_pole_mass is not None:
        masses = np.array([masses[0], eta_pole_mass, masses[2]])
    numerators = masses**2 * pole_terms(0.0, couplings, charges, singlet_coefficient, eta_pole_mass)
    factors = [np.array([-1.0, mass**2]) for mass in masses]
    polynomial = term_without_pole(couplings, singlet_coefficient) * np.polymul(
        np.polymul(factors[0], factors[1]), factors[2]
    )
    for meson in range(3):
        others = [factors[other] for other in range(3) if other != meson]
        polynomial = np.polyadd(polynomial, numerators[meson] * np.polymul(*others))
    roots = np.roots(polynomial)
    real_roots = roots[np.abs(np.imag(roots)) < 1e-12].real
    return np.sort(np.sqrt(real_roots[real_roots > 0]))


def vanishing_mass_errors(
    vanishing_mass, couplings=GLUONIC_COUPLINGS, singlet_coefficient=SINGLET_COEFFICIENT
):
    """Error of a vanishing mass from Delta q (GeV), and its derivative in S~_B (GeV)."""
    meson_masses, generators = meson_calculation.neutral_mesons()
    terms = pole_terms(vanishing_mass, couplings, singlet_coefficient=singlet_coefficient)
    mass_derivative = np.sum(
        terms * 2 * vanishing_mass / (meson_masses**2 - vanishing_mass**2)
    )
    charge_error = np.linalg.norm(
        charge_derivatives(vanishing_mass, couplings).sum(axis=0) * PROTON_AXIAL_CHARGE_ERRORS
    )
    return charge_error / abs(mass_derivative), (
        -singlet_coefficient_derivative(vanishing_mass, couplings) / mass_derivative
    )


def singlet_coefficient_derivative(alp_mass, couplings=GLUONIC_COUPLINGS, eta_pole_mass=None):
    """d c^A_pp / d S~_B = -(tr M_a^{-1}(C) + c_GA)."""
    return proton_axial_coupling(
        alp_mass,
        couplings,
        charges=np.zeros(3),
        singlet_coefficient=1.0,
        eta_pole_mass=eta_pole_mass,
    )


def light_cone_fraction(rapidity, transverse_momentum, alp_mass):
    """(E + k_z)/(E_p + p_z) = m_T e^y / sqrt(s), neglecting m_p^2/s."""
    return np.hypot(transverse_momentum, alp_mass) * np.exp(rapidity) / COLLISION_ENERGY


def longitudinal_fractions(rapidity, transverse_momentum, alp_mass):
    """Exact k_z/p_z in the rest frame of the other proton, and in the c.m. frame."""
    transverse_mass = np.hypot(transverse_momentum, alp_mass)
    beam_rapidity = np.arccosh(COLLISION_ENERGY / (2 * PROTON_MASS))
    return (
        transverse_mass
        * np.sinh(rapidity + beam_rapidity)
        / (PROTON_MASS * np.sinh(2 * beam_rapidity)),
        transverse_mass * np.sinh(rapidity) / (PROTON_MASS * np.sinh(beam_rapidity)),
    )


def bremsstrahlung_denominator(fraction, transverse_momentum, alp_mass):
    """H (GeV^2) of Blinov:2021say, eq:brem_amp_partial."""
    return (
        transverse_momentum**2 + fraction**2 * PROTON_MASS**2 + (1 - fraction) * alp_mass**2
    )


def squared_proton_form_factor(offshellness, scale):
    """F_pp*^2 with offshellness = m_p^2 - (p-k)^2 = H/z (GeV^2)."""
    return (scale**4 / (scale**4 + offshellness**2)) ** 2


def minimal_offshellness(transverse_momentum, alp_mass):
    """Smallest H/z (GeV^2) for z < 1, and the z where it is reached (m_T < m_p)."""
    transverse_mass = np.hypot(transverse_momentum, alp_mass)
    return 2 * transverse_mass * PROTON_MASS - alp_mass**2, transverse_mass / PROTON_MASS


def smallest_rapidity_for_offshellness(maximal_offshellness, transverse_momentum, alp_mass):
    """Smallest y with H/z <= maximal_offshellness, or None if there is none.

    H/z = m_T^2/z + z m_p^2 - m_a^2, so the condition is quadratic in z.
    """
    transverse_mass = np.hypot(transverse_momentum, alp_mass)
    half_sum = (maximal_offshellness + alp_mass**2) / 2
    discriminant = half_sum**2 - (transverse_mass * PROTON_MASS) ** 2
    if discriminant < 0:
        return None
    fraction = (half_sum - np.sqrt(discriminant)) / PROTON_MASS**2
    return np.log(fraction * COLLISION_ENERGY / transverse_mass) if fraction < 1 else None


def derive_offshellness():
    """(p-k)^2 - m_p^2 + H/z for on-shell p and k, z the light-cone fraction."""
    fraction, beam_plus, proton_mass, alp_mass, transverse_momentum = sp.symbols(
        "z p_plus m_p m_a p_T", positive=True
    )
    alp_plus = fraction * beam_plus
    alp_minus = (transverse_momentum**2 + alp_mass**2) / alp_plus
    beam_minus = proton_mass**2 / beam_plus
    difference_squared = (beam_plus - alp_plus) * (beam_minus - alp_minus) - transverse_momentum**2
    denominator = (
        transverse_momentum**2 + fraction**2 * proton_mass**2 + (1 - fraction) * alp_mass**2
    )
    return sp.simplify(difference_squared - proton_mass**2 + denominator / fraction)


def derive_subtraction_near_pole():
    """Pole subtraction in w_a of Blinov:2021say, Eq. (5.14), at fixed kinematics.

    Near m_P the coupling is numerator/(m_P^2 - m_a^2) + regular_part(m_a), and
    the squares of the other pole terms add up to other_squares(m_a). Returns the
    ratio of the subtracted w_a to w_a of the pole term, its value at m_a = m_P,
    its first derivative there, and the symbols (m_a, m_P, numerator, regular_part).
    """
    alp_mass, meson_mass, proton_mass, transverse_momentum, fraction, decay_constant = sp.symbols(
        "m_a m_P m_p p_T z f_a", positive=True
    )
    numerator = sp.Symbol("numerator", nonzero=True)
    regular_part = sp.Function("regular_part")
    other_squares = sp.Function("other_squares")
    denominator = (
        transverse_momentum**2 + fraction**2 * proton_mass**2 + (1 - fraction) * alp_mass**2
    )

    def emission_probability(squared_coupling):
        return (
            squared_coupling
            / decay_constant**2
            / (16 * sp.pi**2)
            * (1 - fraction)
            * fraction
            / denominator**2
            * (
                (
                    alp_mass**2
                    + transverse_momentum**2
                    - alp_mass**2 * fraction
                    - proton_mass**2 * fraction**2
                )
                ** 2
                / (fraction**2 * (1 - fraction))
                + 4 * proton_mass**2 * transverse_momentum**2 / (1 - fraction)
            )
        )

    pole = numerator / (meson_mass**2 - alp_mass**2)
    subtracted = (
        emission_probability((pole + regular_part(alp_mass)) ** 2)
        - emission_probability(pole**2)
        - emission_probability(other_squares(alp_mass))
    )
    ratio = sp.expand(sp.cancel(sp.together(subtracted / emission_probability(pole**2))))
    value = sp.simplify(ratio.subs(alp_mass, meson_mass))
    slope = sp.simplify(sp.diff(ratio, alp_mass).subs(alp_mass, meson_mass).doit())
    return ratio, value, slope, (alp_mass, meson_mass, numerator, regular_part)


def subtraction_slope(meson, couplings=GLUONIC_COUPLINGS, singlet_coefficient=SINGLET_COEFFICIENT):
    """-4 m_P R(m_P)/numerator (1/GeV), with R the coupling without the pole of P."""
    meson_mass = meson_calculation.neutral_mesons()[0][meson]
    numerator = (
        meson_mass**2 * pole_terms(0.0, couplings, singlet_coefficient=singlet_coefficient)[meson]
    )
    masses, generators = meson_calculation.neutral_mesons()
    traces = generators @ meson_calculation.invariant_coupling_matrix(*couplings)
    proton_couplings = meson_proton_couplings(generators, PROTON_AXIAL_CHARGES, singlet_coefficient)
    regular_part = term_without_pole(couplings, singlet_coefficient) + sum(
        traces[other] * proton_couplings[other] / (masses[other] ** 2 - meson_mass**2)
        for other in range(3)
        if other != meson
    )
    return -4 * meson_mass * regular_part / numerator


def print_vertex_table(couplings, singlet_coefficient, eta_pole_mass=None):
    print("m_a: pi0, eta, eta' terms, no pole, total, ratio, ratio-1, error, 68% interval")
    for alp_mass in ALP_MASSES:
        parameters = {
            "singlet_coefficient": singlet_coefficient,
            "eta_pole_mass": eta_pole_mass,
        }
        ratio = coherent_to_incoherent_ratio(alp_mass, couplings, **parameters)
        values = [
            *pole_terms(alp_mass, couplings, **parameters),
            term_without_pole(couplings, singlet_coefficient),
            proton_axial_coupling(alp_mass, couplings, **parameters),
            ratio,
            ratio - 1,
        ]
        if eta_pole_mass is None:
            values.append(ratio_charge_error(alp_mass, couplings, singlet_coefficient))
            values.extend(ratio_charge_interval(alp_mass, couplings, singlet_coefficient))
        print_row(f"{alp_mass:g}", values)


def main():
    coupling, *_ = derive_proton_axial_coupling()
    print("c^A_pp from the traces of eq:baryoncouplings:\n ", coupling)

    masses, generators = meson_calculation.neutral_mesons()
    singlet_edges = [
        SINGLET_COEFFICIENT + sign * SINGLET_COEFFICIENT_CONSERVATIVE_ERROR for sign in (-1, 1)
    ]
    singlet_values = [singlet_edges[0], SINGLET_COEFFICIENT, singlet_edges[1]]
    print("\ng_P of pi0, eta, eta' for S~_B = -0.037, 0.025, 0.087:")
    for value in singlet_values:
        print_row(f"{value:g}", meson_proton_couplings(generators, PROTON_AXIAL_CHARGES, value))

    for label, couplings in COUPLING_CHOICES.items():
        for value in singlet_values:
            print(f"\n{label}; S~_B = {value:g}")
            print_vertex_table(couplings, value)

    print("\nReference values with Delta s = -0.036, gluonic, S~_B = 0.025: total, ratio")
    reference_charges = np.array([0.832, -0.417, -0.036])
    for alp_mass in ALP_MASSES:
        print_row(
            f"{alp_mass:g}",
            [
                proton_axial_coupling(alp_mass, charges=reference_charges),
                coherent_to_incoherent_ratio(alp_mass, charges=reference_charges),
            ],
        )

    print("\nALP masses [MeV] with c^A_pp = 0; meson poles at", 1e3 * masses)
    for label, couplings in COUPLING_CHOICES.items():
        print(label)
        for value in (
            singlet_edges[0],
            SINGLET_COEFFICIENT - SINGLET_COEFFICIENT_NAIVE_ERROR,
            0.0,
            SINGLET_COEFFICIENT,
            SINGLET_COEFFICIENT + SINGLET_COEFFICIENT_NAIVE_ERROR,
            singlet_edges[1],
        ):
            print_row(f"{value:g}", 1e3 * vanishing_masses(couplings, singlet_coefficient=value))
        print("  mass, error from Delta q [MeV], change [MeV] for S~_B + 0.01, at S~_B = 0.025")
        for vanishing_mass in vanishing_masses(couplings):
            charge_error, singlet_slope = vanishing_mass_errors(vanishing_mass, couplings)
            print_row("", [1e3 * vanishing_mass, 1e3 * charge_error, 10 * singlet_slope])

    print("\nDiagnostic of LO: measured eta mass in the eta denominator, gluonic, S~_B = 0.025")
    print_vertex_table(GLUONIC_COUPLINGS, SINGLET_COEFFICIENT, MEASURED_ETA_MASS)
    print("Vanishing masses [MeV]:", 1e3 * vanishing_masses(eta_pole_mass=MEASURED_ETA_MASS))

    print("\nGluonic: d c^A_pp/d S~_B with the LO and with the measured eta mass")
    for alp_mass in (0.0, *ALP_MASSES):
        print_row(
            f"{alp_mass:g}",
            [
                singlet_coefficient_derivative(alp_mass),
                singlet_coefficient_derivative(alp_mass, eta_pole_mass=MEASURED_ETA_MASS),
            ],
        )

    print(f"\nBremsstrahlung, m_a = {BREMSSTRAHLUNG_ALP_MASS} GeV, sqrt(s) = 13.6 TeV")
    print("(p-k)^2 - m_p^2 + H/z with the light-cone fraction:", derive_offshellness())
    for transverse_momentum in TRANSVERSE_MOMENTA:
        kinematics = (transverse_momentum, BREMSSTRAHLUNG_ALP_MASS)
        print(f"p_T = {transverse_momentum} GeV; y: z, k_z/p_z (other proton at rest), "
              "k_z/p_z (c.m.), H, H/z [GeV^2], F_pp*^2 for Lambda = 0.5, 1, 2 GeV")
        for rapidity in RAPIDITIES:
            fraction = light_cone_fraction(rapidity, *kinematics)
            if fraction >= 1:
                print_row(f"{rapidity:g}", [fraction])
                print("           not allowed: z > 1")
                continue
            denominator = bremsstrahlung_denominator(fraction, *kinematics)
            print_row(
                f"{rapidity:g}",
                [
                    fraction,
                    *longitudinal_fractions(rapidity, *kinematics),
                    denominator,
                    denominator / fraction,
                    *(
                        squared_proton_form_factor(denominator / fraction, scale)
                        for scale in FORM_FACTOR_SCALES
                    ),
                ],
            )
        smallest, best_fraction = minimal_offshellness(*kinematics)
        print("  smallest H/z [GeV^2], its z, its y:", smallest, best_fraction,
              np.log(COLLISION_ENERGY / PROTON_MASS))
        print("  F_pp*^2 there:",
              [float(squared_proton_form_factor(smallest, scale)) for scale in FORM_FACTOR_SCALES])
        print("  y with z = 1:", -np.log(light_cone_fraction(0.0, *kinematics)))
        for maximal in (1.0, 2.0, 4.0):
            print(f"  smallest y with H/z < {maximal:g} GeV^2:",
                  smallest_rapidity_for_offshellness(maximal, *kinematics))

    ratio, value, slope, _ = derive_subtraction_near_pole()
    print("\nSubtracted w_a divided by w_a of the pole term:", ratio)
    print("At m_a = m_P:", value, "; first derivative:", slope)
    print("Gluonic: (|total|^2 - sum of squares)/(squared term of P) at m_a - m_P [MeV]")
    print_row("", [-20, -10, -5, -1, 1, 5, 10, 20])
    for meson, name in enumerate(MESON_NAMES):
        values = []
        for shift in (-0.02, -0.01, -0.005, -0.001, 0.001, 0.005, 0.01, 0.02):
            terms = pole_terms(masses[meson] + shift)
            total = terms.sum() + term_without_pole()
            values.append((total**2 - np.sum(terms**2)) / terms[meson] ** 2)
        print_row(name, values)
        print(f"           first derivative: {1e-3 * subtraction_slope(meson):.5g} per MeV")


if __name__ == "__main__":
    main()
