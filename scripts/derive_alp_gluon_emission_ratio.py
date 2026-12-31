#!/usr/bin/env python3
"""Ratios of ALP to gluon emission in massless 2 -> 2 scattering, and the ALP spectrum.

Invocation (the hadronic part needs an interpreter with the `parton` package;
without it only the partonic part is printed):
    python3 scripts/derive_alp_gluon_emission_ratio.py

L = (alpha_s c_GA/4 pi)(a/f_a) G Gtilde (Alda:2026nrd), massless quarks, m_a = 0
unless stated, lowest order in alpha_s. s = (p1+p2)^2, t = (p1-k)^2,
u = (p2-k)^2, with k the momentum of the ALP or of the gluon that it replaces.
In q g the quark is p1. GeV units; hadronic cross sections in pb. The explanation
is in memory/alp/production/alp-gluon-emission-ratio.md.
"""

import importlib.util

import numpy as np
import sympy as sp

import evaluate_alp_parton_production_rates as rates
from derive_alp_parton_amplitudes import (
    squared_gg_to_ag,
    squared_qg_to_aq,
    squared_qqbar_to_ag,
)

CHANNELS = ("gg", "qg", "qqbar")


def angular_denominators(s, t, u):
    """Denominators D in R = alpha_s c_GA^2 p_T^2/(96 pi^3 f_a^2 D), for gg, qg, q qbar."""
    squared_transverse_momentum = t * u / s
    return (
        1 - squared_transverse_momentum / s,
        -t / s + 4 * u**2 / (9 * s**2),
        4 / 9 - squared_transverse_momentum / s,
    )


def emission_ratios(s, t, u):
    """|M|^2(ALP)/|M|^2(gluon) for gg, qg, q qbar, units alpha_s c_GA^2/f_a^2."""
    return tuple(t * u / s / (96 * np.pi**3 * value) for value in angular_denominators(s, t, u))


def symbolic_differences():
    """Expressions that vanish if the closed forms hold; keys describe the identity."""
    s, pt2, alp_mass2, t = sp.symbols("s p_T2 m_a2 t", real=True)
    u = -s - t
    squares, fourth_powers = s**2 + t**2 + u**2, s**4 + t**4 + u**4
    nine_halves = sp.Rational(9, 2)
    coefficient = t * u / s / (96 * sp.pi**3)
    qcd = (4 * sp.pi) ** 2  # g_s^4 in units alpha_s^2
    gluon_sum = 3 - t * u / s**2 - s * u / t**2 - s * t / u**2
    alp = (
        3 * fourth_powers / (8 * sp.pi * s * t * u),
        (s**2 + t**2) / (-u) / (6 * sp.pi),
        4 * (t**2 + u**2) / (9 * sp.pi * s),
    )
    gluon = (
        nine_halves * gluon_sum,
        (s**2 + t**2) / u**2 - sp.Rational(4, 9) * (s**2 + t**2) / (s * t),
        sp.Rational(32, 27) * (t**2 + u**2) / (t * u) - sp.Rational(8, 3) * (t**2 + u**2) / s**2,
    )
    denominators = (
        1 - t * u / s**2,
        -t / s + sp.Rational(4, 9) * u**2 / s**2,
        sp.Rational(4, 9) - t * u / s**2,
    )
    differences = {
        "fourth powers": fourth_powers - squares**2 / 2,
        "gluon amplitude": gluon_sum - squares**3 / (8 * s**2 * t**2 * u**2),
        "squares": squares - 2 * s * (s - t * u / s),
    }
    for name, first, second, denominator in zip(CHANNELS, alp, gluon, denominators):
        differences["ratio " + name] = first / (qcd * second) - coefficient / denominator

    # First order in m_a^2 at fixed s and p_T^2 = t u/s, with t + u = m_a^2 - s
    sum_of_squares = (alp_mass2 - s) ** 2 - 2 * s * pt2  # t^2 + u^2
    numerators = {
        "gg": s**4 + sum_of_squares**2 - 2 * (s * pt2) ** 2 + alp_mass2**4,
        "qqbar": sum_of_squares,
    }
    expected = {"gg": -2 * (s - 2 * pt2) / (s - pt2) ** 2, "qqbar": -2 / (s - 2 * pt2)}
    for name, numerator in numerators.items():
        slope = (sp.diff(numerator, alp_mass2) / numerator).subs(alp_mass2, 0)
        differences["mass correction " + name] = slope - expected[name]

    # Hadronic kinematics: momentum fractions, lower limit and change of variable
    first, scaled, forward, recoil = sp.symbols("x_1 x_T e_y e_r", positive=True)
    second = first * scaled / forward / (2 * first - scaled * forward)
    partonic_t, partonic_u = -first * scaled / forward / 2, -second * scaled * forward / 2
    differences["momentum conservation"] = first * second + partonic_t + partonic_u
    differences["p_T"] = partonic_t * partonic_u / (first * second) - scaled**2 / 4
    lower_limit = scaled * forward / (2 - scaled / forward)
    differences["lower limit"] = second.subs(first, lower_limit) - 1
    # x_1 in terms of the rapidity of the recoiling parton: dx_1/(x_1 - x_T e^y/2) = dy_r
    first_from_recoil = scaled * (forward + recoil) / 2
    differences["recoil rapidity"] = (
        recoil * sp.diff(first_from_recoil, recoil) - (first_from_recoil - scaled * forward / 2)
    )
    differences["second fraction"] = (
        second.subs(first, first_from_recoil) - scaled * (1 / forward + 1 / recoil) / 2
    )
    return {name: sp.simplify(value) for name, value in differences.items()}


def hadronic_spectra(transverse_momentum, rapidity, collision_energy=13600.0, nodes=200):
    """d^2sigma/(dp_T dy) [pb/GeV] at m_a = 0 from the integral over x_1, mu = p_T.

    Rows: ALP (c_GA = 1, f_a = 1 TeV) and the gluon that it replaces; columns gg,
    qg (both orders) and q qbar. Both use the same PDFs and alpha_s.
    """
    scaled = 2 * transverse_momentum / collision_energy
    shift = scaled * np.exp(rapidity) / 2
    lower_limit = scaled * np.exp(rapidity) / (2 - scaled * np.exp(-rapidity))
    # The points are uniform in log(x_1 - shift); the integration variable is x_1.
    logarithms, weights = rates.gauss_legendre(
        np.log(lower_limit - shift), np.log(1 - shift), nodes
    )
    first = shift + np.exp(logarithms)
    first_weights = weights * np.exp(logarithms)
    second = first * scaled * np.exp(-rapidity) / (2 * first - scaled * np.exp(rapidity))
    s = first * second * collision_energy**2
    t = -first * collision_energy * transverse_momentum * np.exp(-rapidity)
    u = -second * collision_energy * transverse_momentum * np.exp(rapidity)
    scale = rates.allowed_scale(transverse_momentum)
    alpha_s = float(rates.strong_coupling(scale))
    gluon1, quarks1, antiquarks1 = rates.parton_densities(np.minimum(first, 1), scale)
    gluon2, quarks2, antiquarks2 = rates.parton_densities(np.minimum(second, 1), scale)
    all1, all2 = (quarks1 + antiquarks1).sum(0), (quarks2 + antiquarks2).sum(0)
    opposite = (quarks1 * antiquarks2 + antiquarks1 * quarks2).sum(0)
    alp = np.array([
        gluon1 * gluon2 * squared_gg_to_ag(s, t, u, 0.0),
        all1 * gluon2 * squared_qg_to_aq(s, u, t) + gluon1 * all2 * squared_qg_to_aq(s, t, u),
        opposite * squared_qqbar_to_ag(s, t, u),
    ]) * alpha_s**3 * rates.GLUON_COUPLING**2 / rates.ALP_DECAY_CONSTANT**2
    # Two identical final gluons: factor 1/2 times two observed gluons.
    gluon = np.array([
        gluon1 * gluon2 * rates.qcd_gluons(s, t, u),
        all1 * gluon2 * rates.qcd_quark_gluon(s, u, t)
        + gluon1 * all2 * rates.qcd_quark_gluon(s, t, u),
        opposite * rates.qcd_annihilation_to_gluons(s, t, u),
    ]) * (4 * np.pi * alpha_s) ** 2
    # f = (x f)/x cancels the factor x_1 x_2 of the measure.
    measure = first_weights / (first - shift) / (16 * np.pi * s**2)
    return rates.PICOBARN * 2 * transverse_momentum * np.sum(
        np.array([alp, gluon]) * measure, axis=-1
    )


def spectrum_from_recoil_rapidity(transverse_momentum, rapidity, mass=0.0, recoil_nodes=200):
    """The same ALP spectrum from evaluate_alp_parton_production_rates.py (gg, qg, q qbar)."""
    return rates.transverse_momentum_spectra(
        transverse_momentum, 1.0, mass, rapidity_nodes=(1,), recoil_nodes=recoil_nodes,
        rapidity_intervals=((rapidity - 0.5, rapidity + 0.5),),
    )[0]


def mean_inverse_denominators(transverse_momentum, rapidity):
    """Averages of 1/D over the gluon spectrum: gg, qg, q qbar, and their sum."""
    alp, gluon = hadronic_spectra(transverse_momentum, rapidity)
    alpha_s = float(rates.strong_coupling(rates.allowed_scale(transverse_momentum)))
    unit = (
        alpha_s * (rates.GLUON_COUPLING * transverse_momentum / rates.ALP_DECAY_CONSTANT) ** 2
        / (96 * np.pi**3)
    )
    return np.array([*(alp / gluon), alp.sum() / gluon.sum()]) / unit


def main():
    print("Symbolic differences (must be 0):")
    for name, value in symbolic_differences().items():
        print(f"  {name}: {value}")
    if importlib.util.find_spec("parton") is None:
        print("No `parton` package: hadronic part omitted.")
        return
    print("d2sigma/dp_T dy [pb/GeV], f_a = 1 TeV: gg, qg, q qbar; ratio to the existing code")
    for transverse_momentum, rapidity in ((10.0, 0.0), (30.0, 3.0)):
        alp = hadronic_spectra(transverse_momentum, rapidity)[0]
        print(f"  p_T={transverse_momentum:g}, y={rapidity:g}:", alp,
              alp / spectrum_from_recoil_rapidity(transverse_momentum, rapidity))
    print("Mean 1/D: gg, qg, q qbar, sum; f_pi sqrt(96 pi^3/(alpha_s <1/D>)) [GeV], gg and sum")
    for rapidity in (0.0, 3.0):
        for transverse_momentum in (3.0, 5.0, 10.0, 30.0, 100.0):
            means = mean_inverse_denominators(transverse_momentum, rapidity)
            alpha_s = float(rates.strong_coupling(transverse_momentum))
            crossing = rates.neutral.PION_DECAY_CONSTANT * np.sqrt(
                96 * np.pi**3 / (alpha_s * means[[0, 3]])
            )
            print(f"  y={rapidity:g}, p_T={transverse_momentum:g}:", means.round(3), crossing.round(2))
    print("[sigma(m_a)/sigma(0) - 1] p_T^2/m_a^2 at y = 0, all channels, scale m_T")
    for transverse_momentum in (5.0, 10.0, 30.0):
        massless = spectrum_from_recoil_rapidity(transverse_momentum, 0.0).sum()
        print(f"  p_T={transverse_momentum:g}:", [
            round((spectrum_from_recoil_rapidity(
                transverse_momentum, 0.0, fraction * transverse_momentum
            ).sum() / massless - 1) / fraction**2, 3) for fraction in (0.05, 0.1)
        ])


if __name__ == "__main__":
    main()
