#!/usr/bin/env python3
"""LO rates of ALP emission from partons in pp collisions at 13.6 TeV.

Invocation (system interpreter that provides the `parton` package):
    python3 scripts/evaluate_alp_parton_production_rates.py

L = (alpha_s c_GA/4 pi)(a/f_a) G Gtilde (Alda:2026nrd), c_GA = 1, c_q^AP = 0,
f_a = 1 TeV; every rate scales as c_GA^2/f_a^2. NNPDF40_nnlo_as_01180, central
member, with its own alpha_s. Five massless quark flavours in the PDFs. Energies
in GeV, cross sections in pb. The renormalisation and factorisation scales are
equal and never below the lowest scale of the PDF set (1.65 GeV).
The explanation is in memory/alp/production/alp-parton-production-rates.md.
"""

from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

import evaluate_alp_neutral_meson_content as neutral
from derive_alp_parton_amplitudes import (
    gluon_fusion_strength,
    splitting_probability,
    squared_gg_to_ag,
    squared_qg_to_aq,
    squared_qqbar_to_ag,
)

PDF_SET = "NNPDF40_nnlo_as_01180"
COLLISION_ENERGY = 13600.0
ALP_DECAY_CONSTANT = 1000.0
GLUON_COUPLING = 1.0
PICOBARN = 0.3893793721e9  # GeV^-2 in pb
QUARK_FLAVOURS = (1, 2, 3, 4, 5)
TRANSVERSE_MOMENTUM_CUTS = (3.0, 5.0, 10.0, 20.0, 30.0, 50.0, 100.0)
SCALE_FACTORS = (0.5, 1.0, 2.0)
# Co:2022bqq, Eq. (14), 14 TeV: mesons per collision for pi0, eta, eta'
MESONS_PER_COLLISION = np.array([33.0, 3.8, 0.48])
ASSUMED_INELASTIC_CROSS_SECTION = 80e9  # pb; assumption, not an input of a source


# ---------------------------------------------------------------------------
# Parton distributions and strong coupling
# ---------------------------------------------------------------------------


@lru_cache
def pdf_member(member=0):
    from parton import PDF

    return PDF(PDF_SET, member)


@lru_cache
def strong_coupling_spline():
    """Splines of alpha_s in log Q^2 below and above the bottom threshold."""
    info = pdf_member().pdfset.info
    scales, values = np.array(info["AlphaS_Qs"]), np.array(info["AlphaS_Vals"])
    split = np.flatnonzero(np.diff(scales) == 0)[0] + 1
    return scales[split], [
        CubicSpline(2 * np.log(scales[part]), values[part])
        for part in (slice(None, split), slice(split, None))
    ]


def strong_coupling(scale):
    threshold, (below, above) = strong_coupling_spline()
    scale = np.asarray(scale, float)
    return np.where(scale < threshold, below(2 * np.log(scale)), above(2 * np.log(scale)))


def allowed_scale(scale):
    return np.maximum(scale, pdf_member().pdfset.info["QMin"])


def parton_densities(fraction, scale, member=0):
    """x f(x, scale): gluon, quarks (5, ...), antiquarks (5, ...). member: 0 is the central one."""
    distributions = pdf_member(member)

    def density(flavour):
        return np.asarray(distributions.xfxQ2(flavour, fraction, scale**2, grid=False), float)

    return (
        density(21),
        np.array([density(flavour) for flavour in QUARK_FLAVOURS]),
        np.array([density(-flavour) for flavour in QUARK_FLAVOURS]),
    )


# ---------------------------------------------------------------------------
# QCD 2 -> 2 squared amplitudes, units g_s^4, spin and colour averaged
# ---------------------------------------------------------------------------


def qcd_different_quarks(s, t, u):
    """q q' -> q q'; t connects the two q."""
    return 4 / 9 * (s**2 + u**2) / t**2


def qcd_identical_quarks(s, t, u):
    return (
        4 / 9 * ((s**2 + u**2) / t**2 + (s**2 + t**2) / u**2) - 8 / 27 * s**2 / (t * u)
    )


def qcd_annihilation_to_other_quarks(s, t, u):
    return 4 / 9 * (t**2 + u**2) / s**2


def qcd_quark_antiquark(s, t, u):
    """q qbar -> q qbar; t connects the two q."""
    return 4 / 9 * ((s**2 + u**2) / t**2 + (t**2 + u**2) / s**2) - 8 / 27 * u**2 / (s * t)


def qcd_annihilation_to_gluons(s, t, u):
    return 32 / 27 * (t**2 + u**2) / (t * u) - 8 / 3 * (t**2 + u**2) / s**2


def qcd_gluons_to_quarks(s, t, u):
    return 1 / 6 * (t**2 + u**2) / (t * u) - 3 / 8 * (t**2 + u**2) / s**2


def qcd_quark_gluon(s, t, u):
    """q g -> q g; t connects the two q."""
    return (s**2 + u**2) / t**2 - 4 / 9 * (s**2 + u**2) / (s * u)


def qcd_gluons(s, t, u):
    return 9 / 2 * (3 - t * u / s**2 - s * u / t**2 - s * t / u**2)


# ---------------------------------------------------------------------------
# Hadronic distributions
# ---------------------------------------------------------------------------


def gauss_legendre(lower, upper, nodes):
    points, weights = np.polynomial.legendre.leggauss(nodes)
    return (
        lower + (upper - lower) * (points + 1) / 2,
        (upper - lower) * weights / 2,
    )


def parton_kinematics(
    transverse_momentum, rapidities, recoil_nodes, mass, collision_energy=COLLISION_ENERGY
):
    """Grid in (rapidity of the observed particle, rapidity of the recoiling parton)."""
    transverse_mass = np.sqrt(transverse_momentum**2 + mass**2)
    observed = np.asarray(rapidities, float)
    room_forward = collision_energy - transverse_mass * np.exp(observed)
    room_backward = collision_energy - transverse_mass * np.exp(-observed)
    allowed = (room_forward > transverse_momentum) & (room_backward > transverse_momentum)
    allowed &= room_forward * room_backward > transverse_momentum**2
    room_forward = np.where(allowed, room_forward, collision_energy)
    room_backward = np.where(allowed, room_backward, collision_energy)
    upper = np.log(room_forward / transverse_momentum)[:, None]
    lower = -np.log(room_backward / transverse_momentum)[:, None]
    points, weights = np.polynomial.legendre.leggauss(recoil_nodes)
    recoil = lower + (upper - lower) * (points + 1) / 2
    recoil_weights = allowed[:, None] * (upper - lower) * weights / 2
    observed = observed[:, None]
    first = (transverse_mass * np.exp(observed) + transverse_momentum * np.exp(recoil)) / collision_energy
    second = (transverse_mass * np.exp(-observed) + transverse_momentum * np.exp(-recoil)) / collision_energy
    s = first * second * collision_energy**2
    t = mass**2 - first * collision_energy * transverse_mass * np.exp(-observed)
    u = mass**2 - second * collision_energy * transverse_mass * np.exp(observed)
    return first, second, s, t, u, recoil_weights


def alp_luminosity_sum(densities_first, densities_second, s, t, u, mass):
    """Sum over partons of x f x f |M|^2, units alpha_s^3 c_GA^2/f_a^2; t = (p1 - p_a)^2."""
    gluon1, quarks1, antiquarks1 = densities_first
    gluon2, quarks2, antiquarks2 = densities_second
    sea1, sea2 = (quarks1 + antiquarks1).sum(0), (quarks2 + antiquarks2).sum(0)
    annihilation = (quarks1 * antiquarks2 + antiquarks1 * quarks2).sum(0)
    return np.array(
        [
            gluon1 * gluon2 * squared_gg_to_ag(s, t, u, mass**2),
            sea1 * gluon2 * squared_qg_to_aq(s, u, t) + gluon1 * sea2 * squared_qg_to_aq(s, t, u),
            annihilation * squared_qqbar_to_ag(s, t, u),
        ]
    )


def jet_luminosity_sum(densities_first, densities_second, s, t, u, active_flavours):
    """Same for QCD, units g_s^4, with either final parton as the observed jet.

    Returns the terms in which the observed jet is a gluon, and a quark or
    antiquark; t = (p1 - p_jet)^2.
    """
    gluon1, quarks1, antiquarks1 = densities_first
    gluon2, quarks2, antiquarks2 = densities_second
    sum1, sum2 = quarks1.sum(0) + antiquarks1.sum(0), quarks2.sum(0) + antiquarks2.sum(0)
    identical = (quarks1 * quarks2 + antiquarks1 * antiquarks2).sum(0)
    opposite = (quarks1 * antiquarks2 + antiquarks1 * quarks2).sum(0)
    different = sum1 * sum2 - identical - opposite

    def both(function):
        return function(s, t, u) + function(s, u, t)

    # Identical final partons: factor 1/2 times two jets.
    gluon_jets = (
        gluon1 * gluon2 * qcd_gluons(s, t, u)
        + sum1 * gluon2 * qcd_quark_gluon(s, u, t)
        + gluon1 * sum2 * qcd_quark_gluon(s, t, u)
        + opposite * qcd_annihilation_to_gluons(s, t, u)
    )
    quark_jets = (
        gluon1 * gluon2 * active_flavours * both(qcd_gluons_to_quarks)
        + sum1 * gluon2 * qcd_quark_gluon(s, t, u)
        + gluon1 * sum2 * qcd_quark_gluon(s, u, t)
        + different * both(qcd_different_quarks)
        + identical * qcd_identical_quarks(s, t, u)
        + opposite
        * (
            both(qcd_quark_antiquark)
            + (active_flavours - 1) * both(qcd_annihilation_to_other_quarks)
        )
    )
    return np.array([gluon_jets, quark_jets])


def transverse_momentum_spectra(
    transverse_momentum,
    scale_factor,
    mass=None,
    rapidity_nodes=(12, 14),
    recoil_nodes=48,
    rapidity_intervals=((0.0, 2.0), (2.0, 5.0)),
    collision_energy=COLLISION_ENERGY,
    member=0,
):
    """dsigma/dp_T [pb/GeV] of the ALP (mass given) or of inclusive jets (mass None).

    Returns the values integrated over each rapidity interval (rows), split into the
    gg, qg and q qbar initial states for the ALP and into gluon and quark jets.
    The scale is scale_factor * sqrt(p_T^2 + m_a^2). member: 0 for the central PDF
    or the number of a replica.
    """
    alp_mass = 0.0 if mass is None else mass
    scale = allowed_scale(scale_factor * np.hypot(transverse_momentum, alp_mass))
    alpha_s = strong_coupling(scale)
    results = []
    for (lower, upper), nodes in zip(rapidity_intervals, rapidity_nodes):
        rapidities, weights = gauss_legendre(lower, upper, nodes)
        first, second, s, t, u, recoil_weights = parton_kinematics(
            transverse_momentum, rapidities, recoil_nodes, alp_mass, collision_energy
        )
        measure = weights[:, None] * recoil_weights / (16 * np.pi * s**2)
        first, second = np.minimum(first, 1.0), np.minimum(second, 1.0)
        densities = parton_densities(first, scale, member), parton_densities(second, scale, member)
        if mass is None:
            active_flavours = 5 if scale > 4.92 else 4
            summed = jet_luminosity_sum(*densities, s, t, u, active_flavours)
            coupling = (4 * np.pi * alpha_s) ** 2
        else:
            summed = alp_luminosity_sum(*densities, s, t, u, mass)
            coupling = alpha_s**3 * GLUON_COUPLING**2 / ALP_DECAY_CONSTANT**2
        results.append(
            PICOBARN * 2 * transverse_momentum * coupling * np.sum(summed * measure, axis=(-2, -1))
        )
    return np.array(results)


def cross_sections_above_cuts(mass, scale_factor, nodes=6, **grid):
    """sigma(p_T > cut) [pb]: rows are the cuts; columns |y_a| < 5 and 2 < y_a < 5.

    Also returns the part from p_T > 1 TeV and the fractions of the gg, qg and
    q qbar initial states (|y_a| < 5).
    """
    kinks = [value / scale_factor for value in (1.65, 4.92)]
    edges = sorted(
        {*TRANSVERSE_MOMENTUM_CUTS, 200.0, 400.0, 1000.0, 2500.0, 6000.0}
        | {kink for kink in kinks if kink > TRANSVERSE_MOMENTUM_CUTS[0]}
    )
    segments = []
    for lower, upper in zip(edges[:-1], edges[1:]):
        logarithms, weights = gauss_legendre(np.log(lower), np.log(upper), nodes)
        segments.append(
            sum(
                weight * np.exp(logarithm)
                * transverse_momentum_spectra(np.exp(logarithm), scale_factor, mass, **grid)
                for logarithm, weight in zip(logarithms, weights)
            )
        )
    segments = np.array(segments)  # (segment, rapidity interval, initial state)
    above = np.cumsum(segments[::-1], axis=0)[::-1]
    regions = np.stack([2 * above.sum(1), above[:, 1]], axis=1)  # (edge, region, initial state)
    selected = [edges.index(cut) for cut in TRANSVERSE_MOMENTUM_CUTS]
    totals = regions[selected].sum(-1)
    fractions = regions[selected, 0] / totals[:, :1]
    return totals, regions[edges.index(1000.0)].sum(-1), fractions


def inclusive_gluon_fusion(mass, scale_factor, nodes=80):
    """sigma(g g -> a) [pb] at order alpha_s^2: all y, |y| < 5, and 2 < y < 5."""
    scale = float(allowed_scale(scale_factor * mass))
    limit = np.log(COLLISION_ENERGY / mass)
    prefactor = PICOBARN * gluon_fusion_strength(
        float(strong_coupling(scale)), GLUON_COUPLING, ALP_DECAY_CONSTANT
    )

    def integral(lower, upper):
        rapidity, weights = gauss_legendre(lower, upper, nodes)
        root = mass / COLLISION_ENERGY
        member = pdf_member()
        product = member.xfxQ2(21, root * np.exp(rapidity), scale**2, grid=False) * member.xfxQ2(
            21, root * np.exp(-rapidity), scale**2, grid=False
        )
        return prefactor * np.sum(weights * product)

    central, forward, outside = integral(0, 2), integral(2, 5), integral(5, limit)
    return np.array([2 * (central + forward + outside), 2 * (central + forward), forward])


# ---------------------------------------------------------------------------
# Comparison with the meson-pole estimate
# ---------------------------------------------------------------------------


def gluonic_meson_content(alp_mass):
    """Invariant content of pi0, eta, eta' for c_GA = 1, c_q^AP = 0, units f_pi/f_a."""
    masses, generators = neutral.neutral_mesons()
    coupling = neutral.invariant_coupling_matrix(GLUON_COUPLING, np.zeros(3))
    return neutral.meson_content(alp_mass, coupling, masses, generators)


def pole_estimate_per_collision(alp_mass):
    ratio = neutral.PION_DECAY_CONSTANT / ALP_DECAY_CONSTANT
    return ratio**2 * MESONS_PER_COLLISION @ gluonic_meson_content(alp_mass) ** 2


def critical_meson_to_jet_ratio(alp_to_jet_ratio, alp_mass, meson=1):
    """[dsigma_P/dp_T]/[dsigma_jet/dp_T] at which pole estimate and parton emission agree."""
    ratio = neutral.PION_DECAY_CONSTANT / ALP_DECAY_CONSTANT
    return alp_to_jet_ratio / (ratio * gluonic_meson_content(alp_mass)[meson]) ** 2


def momentum_sum_rule_crossing(alp_mass, scale_factor, region=0):
    """p_T [GeV] above which parton emission exceeds the pole estimate for any fragmentation.

    Holds for mesons that are not decay products of each other. LO collinear fragmentation gives dsigma_P/dp_T = sum_i int dz/z D_i^P(z)
    dsigma_i/dp_T(p_T/z). If the gluon and quark spectra fall faster than p_T^-2, the
    momentum sum rule sum_P int dz z D_i^P <= 1 gives sum_P dsigma_P/dp_T <
    dsigma_jet/dp_T, so the pole estimate is below max_P(content_P^2) times the
    jet spectrum. region: 0 for |y| < 5, 1 for 2 < y < 5.
    """
    largest = np.argmax(np.abs(gluonic_meson_content(alp_mass)))

    def difference(logarithm):
        transverse_momentum = np.exp(logarithm)
        alp = transverse_momentum_spectra(transverse_momentum, scale_factor, alp_mass).sum(-1)
        jets = transverse_momentum_spectra(transverse_momentum, scale_factor).sum(-1)
        ratio = alp.sum() / jets.sum() if region == 0 else alp[1] / jets[1]
        return np.log(critical_meson_to_jet_ratio(ratio, alp_mass, largest))

    return np.exp(brentq(difference, np.log(5.0), np.log(50.0), xtol=1e-4))


def equal_probability_virtuality(alp_mass, polarisations="transverse"):
    """sqrt(t_max) [GeV] at which P(g* -> g a) equals the pole estimate per collision."""

    def difference(virtuality):
        return (
            float(strong_coupling(virtuality)) ** 2
            * splitting_probability(virtuality**2, polarisations=polarisations)
            * (GLUON_COUPLING / ALP_DECAY_CONSTANT) ** 2
            / pole_estimate_per_collision(alp_mass)
            - 1
        )

    return brentq(difference, 2.0, 1e5)


def main():
    print("sigma(pp -> a + jet) [pb], f_a = 1 TeV, scale/m_T = 1 (0.5, 2)")
    for mass in (0.3, 1.0):
        results = [cross_sections_above_cuts(mass, factor) for factor in SCALE_FACTORS]
        for region, label in enumerate(("|y_a| < 5", "2 < y_a < 5")):
            print(f"  m_a = {mass} GeV, {label}")
            for index, cut in enumerate(TRANSVERSE_MOMENTUM_CUTS):
                low, central, high = (result[0][index, region] for result in results)
                fractions = results[1][2][index]
                print(
                    f"    p_T > {cut:5g}: {central:.4g} ({low:.4g}, {high:.4g})"
                    + (f"  gg/qg/qq = {np.round(fractions, 3)}" if region == 0 else "")
                )
        print("    from p_T > 1 TeV (|y_a| < 5):", f"{results[1][1][0]:.4g}")

    print("\nsigma(gg -> a) [pb] at order alpha_s^2, scale/m_a = 1 (0.5, 2): all y; |y|<5; 2<y<5")
    for mass in (2.0, 3.0, 5.0):
        low, central, high = (inclusive_gluon_fusion(mass, factor) for factor in SCALE_FACTORS)
        print(f"  m_a = {mass}: " + "; ".join(
            f"{c:.4g} ({l:.4g}, {h:.4g})" for l, c, h in zip(low, central, high)
        ))

    masses = (0.25, 0.65)
    contents = [gluonic_meson_content(mass) for mass in masses]
    print("\nSquared content (pi0, eta, eta'):", *(np.round(content**2, 4) for content in contents))
    print("dsigma/dp_T, ratio to inclusive jets (0.5, 2), critical eta/jet ratio at", masses)
    for region, label in enumerate(("|y| < 5", "2 < y < 5")):
        print(" ", label, ": p_T, a [pb/GeV], jets [pb/GeV], ratio, critical ratios (0.5, 2)")
        for transverse_momentum in TRANSVERSE_MOMENTUM_CUTS:
            values = {mass: [] for mass in masses}
            for factor in SCALE_FACTORS:
                jets = transverse_momentum_spectra(transverse_momentum, factor).sum(-1)
                jets = 2 * jets.sum() if region == 0 else jets[1]
                for mass in masses:
                    alp = transverse_momentum_spectra(transverse_momentum, factor, mass).sum(-1)
                    alp = 2 * alp.sum() if region == 0 else alp[1]
                    values[mass].append((alp, jets, alp / jets))
            low, central, high = values[masses[0]]
            text = f"    {transverse_momentum:5g} {central[0]:.4g} {central[1]:.4g} {central[2]:.4g} ({low[2]:.4g}, {high[2]:.4g})"
            for mass in masses:
                low, central, high = (
                    critical_meson_to_jet_ratio(value[2], mass) for value in values[mass]
                )
                text += f" | {central:.4g} ({low:.4g}, {high:.4g})"
            print(text)

    print("\np_T [GeV] above which parton emission exceeds the pole estimate for any fragmentation")
    for mass in masses:
        for region, label in enumerate(("|y| < 5", "2 < y < 5")):
            low, central, high = (
                momentum_sum_rule_crossing(mass, factor, region) for factor in SCALE_FACTORS
            )
            print(f"  m_a = {mass}, {label}: {central:.3g} ({low:.3g}, {high:.3g})")

    print("\nPole estimate per collision, times assumed 80 mb [pb]; sqrt(t_max) of equal probability")
    for mass in (0.25, 0.3, 0.65, 1.0):
        estimate = pole_estimate_per_collision(mass)
        print(
            f"  m_a = {mass}: {estimate:.4g}, {estimate * ASSUMED_INELASTIC_CROSS_SECTION:.4g} pb;"
            f" transverse {equal_probability_virtuality(mass):.4g} GeV,"
            f" metric sum {equal_probability_virtuality(mass, 'metric sum'):.4g} GeV"
        )


if __name__ == "__main__":
    main()
