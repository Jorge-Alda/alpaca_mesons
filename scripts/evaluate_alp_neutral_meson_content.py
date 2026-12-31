#!/usr/bin/env python3
"""Field-redefinition-invariant pi0, eta and eta' content of a light ALP at LO.

Invocation:
    .venv/bin/python scripts/evaluate_alp_neutral_meson_content.py

Conventions of Alda:2026nrd: tr(lambda_P lambda_Q) = 2 delta_PQ, f_pi = 93 MeV,
    C = -B0 {m_q, c_q^AP} - (m0^2 / N_f) c_GA 1,
    content_P = tr(C lambda_P) / (m_P^2 - m_a^2)   [units of f_pi/f_a].
Only flavour-diagonal couplings enter, so every matrix is stored as the
three-vector of its (uu, dd, ss) entries. Masses are in GeV.

First order in f_pi/f_a and leading order in the chiral and 1/N_c expansion.
The explanation is in memory/alp/production/alp-neutral-meson-content.md.
"""

import numpy as np
from scipy.optimize import brentq

NUMBER_OF_FLAVOURS = 3
PION_DECAY_CONSTANT = 0.093  # GeV
# Central fit values of Alda:2026nrd, eq:fit_mesonic, in GeV^2.
B0_QUARK_MASSES = np.array([6568.0, 11740.0, 235921.0]) * 1e-6  # B0 (m_u, m_d, m_s)
SINGLET_MASS_SQUARED = 0.67124  # m0^2
MEASURED_ETA_MASS = 0.547862  # GeV, tab:mesonfit_inputs of Alda:2026nrd

MESON_NAMES = ("pi0", "eta", "eta'")
ALP_MASSES = (0.05, 0.25, 0.4, 0.65, 0.85, 1.0, 1.5, 2.0)  # GeV
COUPLING_CHOICES = {
    "c_GA = 1": (1.0, (0.0, 0.0, 0.0)),
    "c_uu^AP = 1": (0.0, (1.0, 0.0, 0.0)),
    "c_dd^AP = 1": (0.0, (0.0, 1.0, 0.0)),
    "c_ss^AP = 1": (0.0, (0.0, 0.0, 1.0)),
}


def meson_mass_matrix(singlet_mass_squared=SINGLET_MASS_SQUARED):
    """Matrix of A -> B0 {m_q, A} + (m0^2/N_f) tr(A) 1 on diagonal matrices A."""
    return 2 * np.diag(B0_QUARK_MASSES) + singlet_mass_squared / NUMBER_OF_FLAVOURS


def neutral_mesons(singlet_mass_squared=SINGLET_MASS_SQUARED):
    """Return the masses (GeV) and the generators (rows) of pi0, eta, eta'."""
    masses_squared, eigenvectors = np.linalg.eigh(meson_mass_matrix(singlet_mass_squared))
    generators = np.sqrt(2) * eigenvectors.T
    # Phases of Alda:2026nrd: positive uu entry for all three mesons.
    generators *= np.sign(generators[:, :1])
    return np.sqrt(masses_squared), generators


def invariant_coupling_matrix(
    gluon_coupling, axial_quark_couplings, singlet_mass_squared=SINGLET_MASS_SQUARED
):
    """Diagonal of C (GeV^2) for c_GA and the diagonal of c_q^AP."""
    return (
        -2 * B0_QUARK_MASSES * np.asarray(axial_quark_couplings)
        - singlet_mass_squared / NUMBER_OF_FLAVOURS * gluon_coupling
    )


def meson_content(alp_mass, coupling_matrix, meson_masses, generators):
    """Return tr(C lambda_P)/(m_P^2 - m_a^2), in units of f_pi/f_a."""
    return generators @ coupling_matrix / (np.asarray(meson_masses) ** 2 - alp_mass**2)


def flavour_content(alp_mass, coupling_matrix, meson_masses, generators):
    """Return the (uu, dd, ss) entries of M_a^{-1}(C)."""
    content = meson_content(alp_mass, coupling_matrix, meson_masses, generators)
    return content @ generators / 2


def excluded_mass_interval(meson_mass, coupling_trace, alp_decay_constant, maximal_content=0.1):
    """ALP masses (GeV) between which |(f_pi/f_a) content_P| > maximal_content."""
    half_width = PION_DECAY_CONSTANT / alp_decay_constant * abs(coupling_trace) / maximal_content
    return (
        np.sqrt(max(meson_mass**2 - half_width, 0.0)),
        np.sqrt(meson_mass**2 + half_width),
    )


def singlet_mass_squared_for_eta_mass(eta_mass=MEASURED_ETA_MASS):
    """m0^2 (GeV^2) for which the LO eta mass takes the given value."""
    return brentq(lambda value: neutral_mesons(value)[0][1] - eta_mass, 0.1, 50.0, xtol=1e-13)


def print_row(label, values):
    print(f"{label:>10s} " + " ".join(f"{value:12.5g}" for value in values))


def main():
    masses, generators = neutral_mesons()
    print("LO masses [MeV] and generators diag(uu, dd, ss), trace:")
    for name, mass, generator in zip(MESON_NAMES, masses, generators):
        print_row(name, [1e3 * mass, *generator, generator.sum()])

    for label, (gluon, quarks) in COUPLING_CHOICES.items():
        coupling_matrix = invariant_coupling_matrix(gluon, quarks)
        print(f"\n{label}: tr(C lambda_P) [GeV^2] for pi0, eta, eta'")
        print_row("", generators @ coupling_matrix)
        print("m_a [GeV]: content (pi0, eta, eta'), then squares [f_pi/f_a, (f_pi/f_a)^2]")
        for alp_mass in (0.0, *ALP_MASSES):
            content = meson_content(alp_mass, coupling_matrix, masses, generators)
            print_row(f"{alp_mass:g}", [*content, *content**2])

    print("\nAny coupling, m_a [GeV]: ratio to m_a -> 0 limit, then ratio to -C/m_a^2 limit")
    for alp_mass in ALP_MASSES:
        low_mass_ratio = masses**2 / (masses**2 - alp_mass**2)
        high_mass_ratio = -(alp_mass**2) / (masses**2 - alp_mass**2)
        print_row(f"{alp_mass:g}", [*low_mass_ratio, *high_mass_ratio])

    gluonic = invariant_coupling_matrix(1.0, (0.0, 0.0, 0.0))
    print("\nc_GA = 1: (uu, dd, ss) entries of M_a^{-1}(C)")
    for alp_mass in (*ALP_MASSES, *np.sqrt(2 * B0_QUARK_MASSES)):
        print_row(f"{alp_mass:.5g}", flavour_content(alp_mass, gluonic, masses, generators))

    print("\nc_GA = 1: smallest f_a [GeV] with every |(f_pi/f_a) content_P| < 0.1")
    for alp_mass in ALP_MASSES:
        content = meson_content(alp_mass, gluonic, masses, generators)
        print_row(f"{alp_mass:g}", [10 * PION_DECAY_CONSTANT * np.max(np.abs(content))])
    print("c_GA = 1: m_a intervals [MeV] with |(f_pi/f_a) content_P| > 0.1")
    for alp_decay_constant in (10.0, 100.0, 1000.0):
        for name, mass, trace in zip(MESON_NAMES, masses, generators @ gluonic):
            interval = excluded_mass_interval(mass, trace, alp_decay_constant)
            print_row(f"{alp_decay_constant:g} {name}", [1e3 * bound for bound in interval])

    shifted_masses = np.array([masses[0], MEASURED_ETA_MASS, masses[2]])
    refitted_singlet = singlet_mass_squared_for_eta_mass()
    refitted_masses, refitted_generators = neutral_mesons(refitted_singlet)
    refitted_gluonic = invariant_coupling_matrix(1.0, (0.0, 0.0, 0.0), refitted_singlet)
    print("\nSensitivity to m_eta, c_GA = 1. Second case: m0^2 [GeV^2], m_eta, m_eta' [GeV]")
    print_row("", [refitted_singlet, *refitted_masses[1:]])
    print("m_a: eta content (LO; measured pole mass, same residue; m0^2 changed), eta' (LO; m0^2 changed)")
    for alp_mass in (0.0, *ALP_MASSES):
        central = meson_content(alp_mass, gluonic, masses, generators)
        shifted = meson_content(alp_mass, gluonic, shifted_masses, generators)
        refitted = meson_content(alp_mass, refitted_gluonic, refitted_masses, refitted_generators)
        print_row(f"{alp_mass:g}", [central[1], shifted[1], refitted[1], central[2], refitted[2]])
    print("Measured/LO eta pole factor for any coupling at the same residue:")
    for alp_mass in (0.0, *ALP_MASSES):
        ratio = (masses[1] ** 2 - alp_mass**2) / (MEASURED_ETA_MASS**2 - alp_mass**2)
        print_row(f"{alp_mass:g}", [ratio])


if __name__ == "__main__":
    main()
