#!/usr/bin/env python3
"""ALP emission from partons against the meson-pole estimate with measured spectra.

Invocation (system interpreter that provides the `parton` package):
    python3 scripts/evaluate_alp_measured_meson_comparison.py
It prints the tables and writes plots/alp_parton_emission_vs_meson_poles.pdf.

pp at sqrt(s) = 13 TeV, L = (alpha_s c_GA/4 pi)(a/f_a) G Gtilde (Alda:2026nrd),
c_GA = 1, c_q^AP = 0, f_a = 1 TeV. The ratio of the two contributions does not
depend on c_GA and f_a. Compared at equal p_T, averaged over the same rapidity:
    LO pp -> a + jet, d2sigma_a/(dp_T dy)
    (f_pi/f_a)^2 sum_P content_P(m_a)^2 d2sigma_P/(dp_T dy), P = pi0, eta, eta'.
Measured spectra: ALICE:2024vgi (eta, eta/pi0), Glimos:2026zko (eta'), LHCb:2023iyw
(eta, eta', eta/pi0). Energies in GeV, cross sections in pb.
The explanation is in memory/alp/production/alp-parton-emission-vs-measured-mesons.md.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from pathlib import Path
from typing import Callable

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares

import evaluate_alp_neutral_meson_content as neutral
import evaluate_alp_parton_production_rates as parton_rates

REPOSITORY = Path(__file__).resolve().parents[1]
EXTRACTS = REPOSITORY / "memory" / "extracts"
FIGURE = REPOSITORY / "plots" / "alp_parton_emission_vs_meson_poles.pdf"

COLLISION_ENERGY = 13000.0
MIDRAPIDITY, FORWARD, MORE_FORWARD = WINDOWS = ("|y| < 0.8", "2.5 < y < 3.5", "3 < y < 4")
# |y| < 0.8 is symmetric, so half of it is enough for an average.
INTEGRATION_INTERVALS = ((0.0, 0.8), (2.5, 3.5), (3.0, 4.0))
WINDOW_WIDTHS = {MIDRAPIDITY: 1.6, FORWARD: 1.0, MORE_FORWARD: 1.0}
ALP_MASSES = (0.05, 0.25, 0.4, 0.65, 0.85)
TABLE_MASSES = (0.25, 0.65)
TABLE_MOMENTA = {
    MIDRAPIDITY: (1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0),
    FORWARD: (1.6, 2.0, 3.0, 5.0, 7.0, 9.0),
    MORE_FORWARD: (1.6, 2.0, 3.0, 5.0, 7.0, 9.0),
}
CUTS = (2.0, 3.0, 5.0, 10.0)
LUMINOSITY_ERROR_ALICE = 0.016  # ALICE:2024vgi, not part of the listed systematics
NORMALISATION_ERROR_THESIS = 0.0158  # Glimos:2026zko
# Glimos:2026zko quotes BR(eta -> gamma gamma) = 72.12% once and 39.41% elsewhere.
POSSIBLE_ETAPRIME_FACTOR = 72.12 / 39.41
MILLIBARN = 1e9  # pb
ETA_MASS, ETAPRIME_MASS = neutral.MEASURED_ETA_MASS, 0.95778

# LHCb:2023iyw, Tables tab:etapi0_forward (2.5 < y < 3.5) and tab:etapi0_backward
# (3 < |y| < 4), pp at 13 TeV: eta/pi0, statistical and systematic error, in the
# p_T bins of the eta cross section.
FORWARD_ETA_OVER_PION = {
    FORWARD: """0.279 0.015 0.060  0.275 0.014 0.045  0.311 0.015 0.050  0.308 0.014 0.047
        0.297 0.014 0.045  0.331 0.011 0.048  0.332 0.011 0.046  0.387 0.012 0.048
        0.371 0.013 0.048  0.388 0.014 0.048  0.390 0.014 0.047  0.402 0.016 0.051
        0.410 0.017 0.053  0.381 0.018 0.046  0.410 0.020 0.050  0.410 0.015 0.050
        0.422 0.018 0.053  0.397 0.022 0.053  0.423 0.028 0.062  0.467 0.026 0.064
        0.444 0.054 0.079""",
    MORE_FORWARD: """0.272 0.016 0.061  0.286 0.017 0.053  0.312 0.018 0.059  0.284 0.016 0.062
        0.300 0.016 0.047  0.315 0.013 0.055  0.308 0.012 0.051  0.342 0.013 0.048
        0.364 0.015 0.049  0.371 0.016 0.047  0.373 0.016 0.047  0.387 0.017 0.053
        0.391 0.020 0.048  0.363 0.022 0.042  0.373 0.022 0.048  0.387 0.017 0.048
        0.402 0.022 0.050  0.409 0.027 0.056  0.365 0.030 0.054  0.400 0.027 0.063
        0.437 0.061 0.093""",
}


# ---------------------------------------------------------------------------
# Measured meson spectra
# ---------------------------------------------------------------------------


@dataclass
class MeasuredSpectrum:
    """d2sigma/(dp_T dy) [pb/GeV]: a smooth reference times interpolated data/reference.

    Outside the measured range data/reference keeps its value at the last point.
    """

    transverse_momenta: np.ndarray  # where the spectrum equals the measured value
    values: np.ndarray
    relative_errors: np.ndarray
    reference: Callable

    def __call__(self, transverse_momentum, error_shift=0.0):
        """error_shift: number of standard deviations by which all points are moved."""
        logarithm, nodes = np.log(transverse_momentum), np.log(self.transverse_momenta)
        ratio = np.log(self.values / self.reference(self.transverse_momenta))
        error = np.interp(logarithm, nodes, self.relative_errors)
        return (
            self.reference(transverse_momentum)
            * np.exp(np.interp(logarithm, nodes, ratio))
            * (1 + error_shift * error)
        )


def read_table(relative_path, rapidity_low=None):
    """Columns of an extract as a dictionary of arrays."""
    lines = [
        line
        for line in (EXTRACTS / relative_path).read_text().splitlines()
        if line and not line.startswith("#")
    ]
    names = lines[0].split(",")
    rows = np.array([[float(entry) for entry in line.split(",")] for line in lines[1:]])
    table = dict(zip(names, rows.T))
    if rapidity_low is not None:
        selected = table["y_low"] == rapidity_low
        table = {name: column[selected] for name, column in table.items()}
    return table


def relative_error(table, *further_errors):
    return np.sqrt(
        (table["stat"] ** 2 + table["syst"] ** 2) / table["value"] ** 2
        + sum(error**2 for error in further_errors)
    )


def tsallis_spectrum(transverse_momentum, rapidity_density, temperature, power, mass):
    """d2sigma/(dp_T dy), Eq. (7.1) of Glimos:2026zko times 2 pi p_T; rapidity_density = dsigma/dy."""
    kinetic = np.hypot(transverse_momentum, mass) - mass
    return (
        transverse_momentum
        * rapidity_density
        * (power - 1)
        * (power - 2)
        / (power * temperature * (power * temperature + mass * (power - 2)))
        * (1 + kinetic / (power * temperature)) ** -power
    )


def alice_eta_fit(transverse_momentum):
    """Fit published by ALICE:2024vgi (Table tab:TCMParams), times 2 pi p_T."""
    kinetic = np.hypot(transverse_momentum, ETA_MASS) - ETA_MASS
    invariant = 5.95e9 * np.exp(-kinetic / 0.173) + 3.15e9 * (
        1 + transverse_momentum**2 / (0.81**2 * 2.93)
    ) ** -2.93
    return 2 * np.pi * transverse_momentum * invariant


def thesis_etaprime_fit(transverse_momentum):
    """Fit of Glimos:2026zko (Table 7.1), 5 < p_T < 50 GeV."""
    return tsallis_spectrum(transverse_momentum, 1.44e9, 0.33, 6.24, ETAPRIME_MASS)


def bin_average(function, lower, upper, nodes=16):
    points, weights = np.polynomial.legendre.leggauss(nodes)
    momenta = (lower + upper) / 2 + (upper - lower) / 2 * points
    return np.sum(weights * function(momenta)) / 2


def momenta_of_bin_averages(function, lower, upper):
    """p_T in each bin at which the function equals its average over the bin."""
    return np.array(
        [
            brentq(lambda p: function(p) - bin_average(function, low, high), low, high)
            for low, high in zip(lower, upper)
        ]
    )


def fit_forward_eta(table):
    """Tsallis fit to bin averages [pb/GeV]; statistical and systematic errors in quadrature."""
    error = relative_error(table)
    bins = list(zip(table["pt_low"], table["pt_high"]))

    def residuals(parameters):
        amplitude, temperature, power = np.exp(parameters)

        def function(p):
            return tsallis_spectrum(p, amplitude, temperature, power, ETA_MASS)

        averages = np.array([bin_average(function, *edges) for edges in bins])
        return np.log(averages / (table["value"] * MILLIBARN)) / error

    solution = least_squares(residuals, np.log([1e10, 0.2, 6.5]))
    return np.exp(solution.x), 2 * solution.cost


@lru_cache
def measured_spectra(window):
    """Spectra of eta and eta', and eta/pi0 as (p_T, value, relative error)."""
    if window == MIDRAPIDITY:
        table = read_table("ALICE:2024vgi/eta-invariant-xsec-13tev.csv")
        momenta = table["pt_centre"]  # already shifted within the bins by ALICE
        eta = MeasuredSpectrum(
            momenta,
            2 * np.pi * momenta * table["value"],
            relative_error(table, LUMINOSITY_ERROR_ALICE),
            alice_eta_fit,
        )
        table = read_table("Glimos:2026zko/etaprime-invariant-xsec-13tev.csv")
        momenta = momenta_of_bin_averages(
            lambda p: thesis_etaprime_fit(p) / p, table["pt_low"], table["pt_high"]
        )
        etaprime = MeasuredSpectrum(
            momenta,
            2 * np.pi * momenta * table["value"],
            relative_error(table, NORMALISATION_ERROR_THESIS),
            thesis_etaprime_fit,
        )
        table = read_table("ALICE:2024vgi/eta-over-pi0-13tev.csv")
        return eta, etaprime, (table["pt_centre"], table["value"], relative_error(table))

    rapidity_low = INTEGRATION_INTERVALS[WINDOWS.index(window)][0]
    table = read_table("LHCb:2023iyw/eta-dsdpt-pp13tev.csv", rapidity_low)
    parameters, _ = fit_forward_eta(table)

    def reference(transverse_momentum):
        return tsallis_spectrum(transverse_momentum, *parameters, ETA_MASS)

    def spectrum(columns):
        momenta = momenta_of_bin_averages(reference, columns["pt_low"], columns["pt_high"])
        return MeasuredSpectrum(
            momenta, MILLIBARN * columns["value"], relative_error(columns), reference
        )

    ratios = np.array(FORWARD_ETA_OVER_PION[window].split(), float).reshape(-1, 3)
    return (
        spectrum(table),
        spectrum(read_table("LHCb:2023iyw/etaprime-dsdpt-pp13tev.csv", rapidity_low)),
        (table["pt_centre"], ratios[:, 0], np.hypot(ratios[:, 1], ratios[:, 2]) / ratios[:, 0]),
    )


def meson_spectra(window, transverse_momentum, error_shift=0.0, etaprime_factor=1.0):
    """d2sigma_P/(dp_T dy) [pb/GeV] of pi0, eta, eta' (rows).

    error_shift moves all spectra together. pi0 = eta/(eta/pi0). Below the first
    eta' point (5 GeV at midrapidity, 3 GeV forward) eta'/eta keeps its value there:
    this is an extrapolation.
    """
    eta, etaprime, (ratio_momenta, ratio, ratio_error) = measured_spectra(window)
    momentum = np.asarray(transverse_momentum, float)
    logarithm, nodes = np.log(momentum), np.log(ratio_momenta)
    eta_values = eta(momentum, error_shift)
    pion_values = eta_values / (
        np.interp(logarithm, nodes, ratio)
        * (1 - error_shift * np.interp(logarithm, nodes, ratio_error))
    )
    first = etaprime.transverse_momenta[0]
    etaprime_values = np.where(
        momentum < first,
        eta(momentum) * etaprime(first, error_shift) / eta(first),
        etaprime(momentum, error_shift),
    )
    return np.array([pion_values, eta_values, etaprime_factor * etaprime_values])


# ---------------------------------------------------------------------------
# The two contributions
# ---------------------------------------------------------------------------


def squared_contents(alp_mass, measured_eta_mass=False):
    """Squared content of pi0, eta, eta' for c_GA = 1, units (f_pi/f_a)^2.

    measured_eta_mass: variation (a) of the content record, i.e. the measured
    eta mass in the pole denominator with the LO residue.
    """
    masses, generators = neutral.neutral_mesons()
    if measured_eta_mass:
        masses = np.array([masses[0], ETA_MASS, masses[2]])
    coupling = neutral.invariant_coupling_matrix(parton_rates.GLUON_COUPLING, np.zeros(3))
    return neutral.meson_content(alp_mass, coupling, masses, generators) ** 2


def squared_decay_constant_ratio():
    """(f_pi/f_a)^2."""
    return (neutral.PION_DECAY_CONSTANT / parton_rates.ALP_DECAY_CONSTANT) ** 2


def pole_estimate(
    window,
    transverse_momentum,
    alp_mass,
    measured_eta_mass=False,
    error_shift=0.0,
    etaprime_factor=1.0,
    selected_mesons=(1, 1, 1),
):
    """(f_pi/f_a)^2 sum_P content_P^2 d2sigma_P/(dp_T dy) [pb/GeV]."""
    weights = np.array(selected_mesons) * squared_contents(alp_mass, measured_eta_mass)
    spectra = meson_spectra(window, transverse_momentum, error_shift, etaprime_factor)
    return squared_decay_constant_ratio() * np.tensordot(weights, spectra, axes=1)


@lru_cache(maxsize=None)
def parton_level_spectra(
    transverse_momentum, scale_factor, alp_mass=None, member=0, rapidity_nodes=4, recoil_nodes=48
):
    """d2sigma/(dp_T dy) [pb/GeV] in the three windows, for the ALP or for LO jets (mass None)."""
    integrated = parton_rates.transverse_momentum_spectra(
        transverse_momentum,
        scale_factor,
        alp_mass,
        rapidity_nodes=(rapidity_nodes,) * 3,
        recoil_nodes=recoil_nodes,
        rapidity_intervals=INTEGRATION_INTERVALS,
        collision_energy=COLLISION_ENERGY,
        member=member,
    ).sum(-1)
    return integrated / np.array([upper - lower for lower, upper in INTEGRATION_INTERVALS])


def parton_emission(window, transverse_momentum, alp_mass, scale_factor=1.0, member=0):
    return parton_level_spectra(transverse_momentum, scale_factor, alp_mass, member)[
        WINDOWS.index(window)
    ]


EMISSION_GRID = np.geomspace(1.5, 60.0, 60)


@lru_cache(maxsize=None)
def emission_on_grid(window, alp_mass, scale_factor):
    return np.array(
        [parton_emission(window, float(p), alp_mass, scale_factor) for p in EMISSION_GRID]
    )


def interpolated_emission(window, transverse_momentum, alp_mass, scale_factor=1.0):
    """Log-log interpolation of parton_emission for 1.5 < p_T < 60 GeV."""
    values = emission_on_grid(window, alp_mass, scale_factor)
    return np.exp(np.interp(np.log(transverse_momentum), np.log(EMISSION_GRID), np.log(values)))


PDF_ERROR_MOMENTA = (1.7, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0)


@lru_cache
def relative_pdf_errors(scale_factor, replicas=100):
    """Standard deviation over the PDF replicas / central emission; (p_T, window)."""
    results = []
    for momentum in PDF_ERROR_MOMENTA:
        values = np.array(
            [
                parton_level_spectra(momentum, scale_factor, 0.25, member, 2, 24)
                for member in range(replicas + 1)
            ]
        )
        results.append(values[1:].std(0, ddof=1) / values[0])
    return np.array(results)


def reduced_emission(window, transverse_momentum, alp_mass, scale_factor, pdf_shift):
    """Emission lowered by pdf_shift standard deviations of the PDF replicas.

    At least 1% of the central value is kept: at the lowest scales two standard
    deviations exceed 100%.
    """
    error = np.interp(
        np.log(transverse_momentum),
        np.log(PDF_ERROR_MOMENTA),
        relative_pdf_errors(scale_factor)[:, WINDOWS.index(window)],
    )
    return interpolated_emission(window, transverse_momentum, alp_mass, scale_factor) * (
        np.maximum(1 - pdf_shift * error, 0.01)
    )


# ---------------------------------------------------------------------------
# Crossings
# ---------------------------------------------------------------------------


def largest_measured_momentum(window):
    return 55.0 if window == MIDRAPIDITY else 10.0


def crossing_momentum(window, alp_mass, scale_factor=1.0, pdf_shift=0.0, **pole_options):
    """Highest p_T [GeV] at which the two contributions are equal.

    Returns 1.5 if emission from partons is larger from 1.5 GeV on, and infinity if
    it is smaller at the largest measured p_T.
    """

    def difference(logarithm):
        momentum = np.exp(logarithm)
        return np.log(
            reduced_emission(window, momentum, alp_mass, scale_factor, pdf_shift)
            if pdf_shift
            else interpolated_emission(window, momentum, alp_mass, scale_factor)
        ) - np.log(pole_estimate(window, momentum, alp_mass, **pole_options))

    grid = np.log(np.geomspace(1.5, largest_measured_momentum(window), 120))
    below = np.flatnonzero(difference(grid) < 0)
    if below.size == 0:
        return 1.5
    if below[-1] == grid.size - 1:
        return np.inf
    return np.exp(brentq(difference, grid[below[-1]], grid[below[-1] + 1], xtol=1e-6))


def unfavourable_options(window, error_shift):
    """All combinations of scale, eta mass and eta' normalisation with raised data."""
    factors = (1.0, POSSIBLE_ETAPRIME_FACTOR) if window == MIDRAPIDITY else (1.0,)
    return [
        dict(
            scale_factor=scale,
            pdf_shift=error_shift,
            measured_eta_mass=mass_choice,
            error_shift=error_shift,
            etaprime_factor=factor,
        )
        for scale, mass_choice, factor in product(
            parton_rates.SCALE_FACTORS, (False, True), factors
        )
    ]


def smallest_ratio(window, transverse_momentum, alp_mass, error_shift):
    """Smallest emission/pole ratio among unfavourable_options."""
    ratios = []
    for options in unfavourable_options(window, error_shift):
        options = dict(options)
        emission = reduced_emission(
            window, transverse_momentum, alp_mass, options.pop("scale_factor"), options.pop("pdf_shift")
        )
        ratios.append(emission / pole_estimate(window, transverse_momentum, alp_mass, **options))
    return min(ratios)


def pole_dominated_intervals(window, transverse_momentum, measured_eta_mass=False):
    """ALP masses [GeV] in 0.02-1.1 GeV for which the pole estimate exceeds the emission.

    The emission at m_a = 0.25 GeV is used; its dependence on m_a is below 1% for
    p_T >= 5 GeV.
    """
    emission = parton_emission(window, transverse_momentum, 0.25)
    grid = np.linspace(0.02, 1.1, 21601)
    spectra = meson_spectra(window, transverse_momentum)
    pole = squared_decay_constant_ratio() * np.array(
        [squared_contents(mass, measured_eta_mass) @ spectra for mass in grid]
    )
    larger = np.concatenate([[False], pole > emission, [False]])
    edges = np.flatnonzero(np.diff(larger.astype(int)))
    return [(grid[start], grid[stop - 1]) for start, stop in zip(edges[::2], edges[1::2])]


# ---------------------------------------------------------------------------
# Integrated cross sections
# ---------------------------------------------------------------------------


def integrate_logarithmically(function, edges, nodes=8):
    """Integral of function(p_T) dp_T, Gauss-Legendre in log p_T between consecutive edges."""
    total = 0.0
    for lower, upper in zip(edges[:-1], edges[1:]):
        logarithms, weights = parton_rates.gauss_legendre(np.log(lower), np.log(upper), nodes)
        momenta = np.exp(logarithms)
        total += sum(w * p * function(float(p)) for w, p in zip(weights, momenta))
    return total


HIGH_MOMENTUM_EDGES = (10.0, 20.0, 40.0, 100.0, 300.0, 1000.0, 6000.0)


@lru_cache
def integrated_emission(alp_mass, scale_factor):
    """Emission above CUTS [pb] in the full windows; (cut, window)."""
    widths = np.array([WINDOW_WIDTHS[window] for window in WINDOWS])
    kinks = [value / scale_factor for value in (1.65, 4.92)]
    results = []
    for cut in CUTS:
        edges = sorted({cut, *CUTS, *HIGH_MOMENTUM_EDGES, *kinks})
        edges = [edge for edge in edges if edge >= cut]
        results.append(
            widths
            * integrate_logarithmically(
                lambda p: parton_level_spectra(p, scale_factor, alp_mass), edges, 5
            )
        )
    return np.array(results)


def forward_to_central_bound(window, transverse_momentum, **options):
    """Pole estimate at midrapidity times the forward/central ratio at the last LHCb point.

    Used above 10 GeV in the forward windows; the spectrum there is not measured.
    It is an upper estimate if the ratio does not increase with p_T.
    """
    last = measured_spectra(window)[0].transverse_momenta[-1]
    central = {name: value for name, value in options.items() if name != "alp_mass"}
    mass = options["alp_mass"]
    return (
        pole_estimate(MIDRAPIDITY, transverse_momentum, mass, **central)
        * pole_estimate(window, last, mass, **central)
        / pole_estimate(MIDRAPIDITY, last, mass, **central)
    )


def integrated_pole_estimate(window, alp_mass, cut, forward_bound=False, **options):
    """Pole estimate above the cut [pb] in the full window.

    Above the last measured point the smooth reference is used (forward_bound: the
    upper estimate forward_to_central_bound above 10 GeV).
    """

    def function(momentum):
        if forward_bound and momentum > 10.0:
            return forward_to_central_bound(window, momentum, alp_mass=alp_mass, **options)
        return pole_estimate(window, momentum, alp_mass, **options)

    edges = sorted({cut, *(value for value in (*CUTS, 20.0, 50.0, 200.0) if value > cut)})
    return WINDOW_WIDTHS[window] * integrate_logarithmically(function, edges, 12)


# ---------------------------------------------------------------------------
# Comparison with the estimate from meson yields per collision
# ---------------------------------------------------------------------------


def midrapidity_eta_yield(lower=0.0, upper=np.inf, function=None):
    """dsigma_eta/dy [mb] at |y| < 0.8 from the interpolated data, or from the given function."""
    if function is None:
        function = measured_spectra(MIDRAPIDITY)[0]
    return quad(function, lower, upper, limit=300, epsrel=1e-6)[0] / MILLIBARN


def pole_estimate_fraction_below(cut, alp_mass, **options):
    """Fraction of the pole estimate at |y| < 0.8 below the cut, and its integral per unit y [pb].

    Below 0.4 GeV the fit of ALICE:2024vgi and constant eta/pi0 and eta'/eta are used.
    """

    def integral(low, high, intervals):
        return integrate_logarithmically(
            lambda p: pole_estimate(MIDRAPIDITY, p, alp_mass, **options),
            np.geomspace(low, high, intervals + 1),
        )

    below, above = integral(1e-3, cut, 24), integral(cut, 200.0, 16)
    return below / (below + above), below + above


# ---------------------------------------------------------------------------
# LO jets against measured mesons
# ---------------------------------------------------------------------------


def jet_spectrum(window, transverse_momentum, scale_factor=1.0):
    return parton_level_spectra(transverse_momentum, scale_factor)[WINDOWS.index(window)]


def jet_spectral_index(window, transverse_momentum, scale_factor=1.0, step=1.1):
    """n in dsigma_jet/dp_T ~ p_T^-n."""
    values = [
        jet_spectrum(window, transverse_momentum * factor, scale_factor)
        for factor in (1 / step, step)
    ]
    return np.log(values[0] / values[1]) / (2 * np.log(step))


JET_GRID = np.geomspace(1.5, 6400.0, 120)


@lru_cache(maxsize=None)
def jets_on_grid(window, scale_factor):
    values = [float(jet_spectrum(window, float(p), scale_factor)) for p in JET_GRID]
    return np.maximum(values, 1e-300)  # zero beyond the kinematic limit


def interpolated_jet_spectrum(window, transverse_momentum, scale_factor=1.0):
    logarithms = np.log(jets_on_grid(window, scale_factor))
    return np.exp(np.interp(np.log(transverse_momentum), np.log(JET_GRID), logarithms))


def unit_fragmentation_spectrum(jet_function, transverse_momentum, falloff):
    """int dz/z D(z) jet(p_T/z) for D(z) = (falloff + 1)(1 - z)^falloff / z, int dz z D = 1."""
    fractions, weights = parton_rates.gauss_legendre(0.02, 1.0, 60)
    shape = (falloff + 1) * (1 - fractions) ** falloff / fractions
    return np.sum(weights / fractions * shape * jet_function(transverse_momentum / fractions))


def implied_momentum_fraction(window, transverse_momentum, scale_factor=1.0, falloff=3.0):
    """Mean fraction of parton momentum carried by pi0+eta+eta' that LO needs for the data.

    Illustration with an assumed shape of the fragmentation function, equal for all
    partons and not taken from a source.
    """
    unit = unit_fragmentation_spectrum(
        lambda p: interpolated_jet_spectrum(window, p, scale_factor), transverse_momentum, falloff
    )
    return meson_spectra(window, transverse_momentum).sum(0) / unit


def etaprime_to_eta(window):
    """p_T, eta'/eta and the error of the eta' data, at the eta' points."""
    eta, etaprime, _ = measured_spectra(window)
    ratio = etaprime.values / eta(etaprime.transverse_momenta)
    return etaprime.transverse_momenta, ratio, ratio * etaprime.relative_errors


def thesis_normalisation_comparison(window, factor):
    """Differences, in standard deviations, between forward and midrapidity eta'/eta.

    At the LHCb points above 5 GeV; only the errors of eta' are used. factor
    multiplies the midrapidity eta' spectrum.
    """
    momenta, ratio, error = etaprime_to_eta(MIDRAPIDITY)
    forward_momenta, forward_ratio, forward_error = etaprime_to_eta(window)
    selected = forward_momenta > momenta[0]
    central = factor * np.interp(forward_momenta[selected], momenta, ratio)
    central_error = factor * np.interp(forward_momenta[selected], momenta, error)
    return (forward_ratio[selected] - central) / np.hypot(forward_error[selected], central_error)


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def format_band(central, *others):
    return f"{central:9.3g} ({min(others):.3g}, {max(others):.3g})"


def print_spectra():
    for alp_mass in TABLE_MASSES:
        for window in WINDOWS:
            print(f"\nm_a = {alp_mass} GeV, {window}: p_T; emission (mu/2, 2mu) [pb/GeV];")
            print("  pole estimate +- data error [pb/GeV], share pi0/eta/eta';")
            print("  ratio (scale), (data +-1 sigma); ratio with measured m_eta; eta only; eta' x 1.83")
            for momentum in TABLE_MOMENTA[window]:
                low, central, high = (
                    parton_emission(window, momentum, alp_mass, factor)
                    for factor in parton_rates.SCALE_FACTORS
                )
                pole, up, down = (
                    float(pole_estimate(window, momentum, alp_mass, error_shift=shift))
                    for shift in (0, 1, -1)
                )
                shares = [
                    pole_estimate(window, momentum, alp_mass, selected_mesons=row) / pole
                    for row in np.eye(3)
                ]
                alternatives = [
                    central / pole_estimate(window, momentum, alp_mass, **options)
                    for options in (
                        dict(measured_eta_mass=True),
                        dict(selected_mesons=(0, 1, 0)),
                        dict(etaprime_factor=POSSIBLE_ETAPRIME_FACTOR),
                    )
                ]
                print(
                    f"  {momentum:4g} | {format_band(central, low, high)} | {pole:.3g} +{up - pole:.2g}"
                    f" -{pole - down:.2g} [{shares[0]:.2f}/{shares[1]:.2f}/{shares[2]:.2f}] |"
                    f" {format_band(central / pole, low / pole, high / pole)}"
                    f" ({central / up:.3g}, {central / down:.3g}) | "
                    + " | ".join(f"{value:.3g}" for value in alternatives)
                )


def print_crossings():
    print("\nRelative PDF error of the emission; rows p_T =", PDF_ERROR_MOMENTA, "columns windows")
    for factor in parton_rates.SCALE_FACTORS:
        print(f"  mu/m_T = {factor}:", *np.round(relative_pdf_errors(factor), 3).tolist())
    print("\nCrossing p_T [GeV]: central (scale), (data +-1 sigma); measured m_eta; eta only;")
    print("eta' x 1.83; least favourable combination with 1 sigma and 2 sigma")
    for window, alp_mass in product(WINDOWS, ALP_MASSES):
        low, central, high = (
            crossing_momentum(window, alp_mass, factor) for factor in parton_rates.SCALE_FACTORS
        )
        down, up = (crossing_momentum(window, alp_mass, error_shift=shift) for shift in (-1, 1))
        others = [
            crossing_momentum(window, alp_mass, **options)
            for options in (
                dict(measured_eta_mass=True),
                dict(selected_mesons=(0, 1, 0)),
                dict(etaprime_factor=POSSIBLE_ETAPRIME_FACTOR),
            )
        ]
        worst = [
            max(
                crossing_momentum(window, alp_mass, **options)
                for options in unfavourable_options(window, shift)
            )
            for shift in (1, 2)
        ]
        print(
            f"  {window:14s} {alp_mass:4g}: {format_band(central, low, high)} ({down:.3g}, {up:.3g}) | "
            + " | ".join(f"{value:.3g}" for value in (*others, *worst))
        )
    print("\nFactor by which LO would have to be too large; central, then least favourable 1, 2 sigma")
    for window, alp_mass in product(WINDOWS, ALP_MASSES):
        text = f"  {window:14s} {alp_mass:4g}:"
        for momentum in (3.0, 5.0, 10.0 if window == MIDRAPIDITY else 9.0):
            central = parton_emission(window, momentum, alp_mass) / pole_estimate(
                window, momentum, alp_mass
            )
            worst = [smallest_ratio(window, momentum, alp_mass, shift) for shift in (1, 2)]
            text += f"  p_T={momentum:g}: {central:.3g}, {worst[0]:.3g}, {worst[1]:.3g} |"
        print(text)
    print("\nm_a intervals [GeV] in which the pole estimate is larger (LO m_eta; measured m_eta)")
    for momentum in (5.0, 10.0, 20.0):
        for choice in (False, True):
            intervals = pole_dominated_intervals(MIDRAPIDITY, momentum, choice)
            print(f"  p_T = {momentum:g}:", ", ".join(f"{a:.4f}-{b:.4f}" for a, b in intervals))


def print_integrals():
    print("\nCross sections above the cut in the full window [pb]: emission (scale); pole +- data;")
    print("ratio; pole with the upper estimate above 10 GeV (forward only)")
    for alp_mass, (index, window) in product(TABLE_MASSES, enumerate(WINDOWS)):
        for row, cut in enumerate(CUTS):
            low, central, high = (
                integrated_emission(alp_mass, factor)[row, index]
                for factor in parton_rates.SCALE_FACTORS
            )
            pole, up, down = (
                integrated_pole_estimate(window, alp_mass, cut, error_shift=shift)
                for shift in (0, 1, -1)
            )
            text = (
                f"  {alp_mass} {window:14s} p_T > {cut:4g}: {format_band(central, low, high)} |"
                f" {pole:.3g} +{up - pole:.2g} -{pole - down:.2g} | {central / pole:.3g}"
            )
            if window != MIDRAPIDITY:
                bound = integrated_pole_estimate(window, alp_mass, cut, forward_bound=True)
                text += f" | {bound:.3g}, ratio {central / bound:.3g}"
            print(text)


def print_total_comparison():
    measured = midrapidity_eta_yield(0.4, 60.0)
    extrapolated = midrapidity_eta_yield(0.0, 0.4)
    alternative = midrapidity_eta_yield(
        0.0, 0.4, lambda p: tsallis_spectrum(p, 17.13e9, 0.219, 6.22, ETA_MASS)
    )
    crude = parton_rates.MESONS_PER_COLLISION[1] * parton_rates.ASSUMED_INELASTIC_CROSS_SECTION
    print("\ndsigma_eta/dy at |y| < 0.8 [mb]: 0.4-60 GeV; extrapolation below 0.4 GeV (two fits)")
    print(f"  {measured:.4g}; {extrapolated:.3g}, {alternative:.3g}")
    total = measured + extrapolated
    print(f"  crude eta total {crude / MILLIBARN:.4g} mb = {crude / MILLIBARN / total:.3g} units of")
    print(f"  rapidity at the midrapidity density; kinematic range {2 * np.log(COLLISION_ENERGY / ETA_MASS):.3g}")
    for cut in (1.0, 2.0, 3.0, 5.0):
        print(f"  eta below {cut:g} GeV: {1 - midrapidity_eta_yield(cut, 60.0) / total:.4f}")
    for alp_mass in TABLE_MASSES:
        for cut in (2.0, 3.0):
            fraction, density = pole_estimate_fraction_below(cut, alp_mass)
            only_eta, eta_density = pole_estimate_fraction_below(cut, alp_mass, selected_mesons=(0, 1, 0))
            print(
                f"  m_a = {alp_mass}: pole estimate per unit y {density:.4g} pb (eta only {eta_density:.4g}),"
                f" below {cut:g} GeV {fraction:.4f} (eta only {only_eta:.4f})"
            )
        crude_total = parton_rates.pole_estimate_per_collision(alp_mass) * parton_rates.ASSUMED_INELASTIC_CROSS_SECTION
        emission = integrated_emission(alp_mass, 1.0)[CUTS.index(3.0), 0]
        print(
            f"    crude inclusive estimate {crude_total:.4g} pb; emission above 3 GeV / pole estimate"
            f" at all p_T, |y| < 0.8: {emission / (WINDOW_WIDTHS[MIDRAPIDITY] * density):.3g}"
        )


def print_jet_comparison():
    print("\nLO jets: p_T; d2sigma_jet/(dp_T dy) [pb/GeV]; eta/jet (mu/2, 2 mu); (pi0+eta+eta')/jet;")
    print("local power of the jets; momentum fraction needed for falloff 2, 3, 4")
    for window in WINDOWS:
        print(" ", window)
        for momentum in TABLE_MOMENTA[window]:
            jets = [jet_spectrum(window, momentum, factor) for factor in parton_rates.SCALE_FACTORS]
            spectra = meson_spectra(window, momentum)
            fractions = [
                float(implied_momentum_fraction(window, momentum, falloff=falloff)) for falloff in (2, 3, 4)
            ]
            print(
                f"    {momentum:4g} {jets[1]:.3g} {format_band(spectra[1] / jets[1], spectra[1] / jets[0], spectra[1] / jets[2])}"
                f" {spectra.sum() / jets[1]:.3g} {jet_spectral_index(window, momentum):.3g} {np.round(fractions, 2)}"
            )
    print("\neta'/eta at the eta' points, with the error of eta'")
    for window in WINDOWS:
        points = zip(*etaprime_to_eta(window))
        print(f"  {window}:", " ".join(f"{p:.3g}: {r:.3f}+-{e:.3f}" for p, r, e in points))
    for window, factor in product(WINDOWS[1:], (1.0, POSSIBLE_ETAPRIME_FACTOR)):
        pulls = thesis_normalisation_comparison(window, factor)
        print(f"  {window} minus midrapidity x {factor:.3g}: {np.round(pulls, 2)} standard deviations")
    print("Forward/midrapidity eta spectrum at 2, 3, 5, 9 GeV")
    momenta = np.array([2.0, 3.0, 5.0, 9.0])
    central = measured_spectra(MIDRAPIDITY)[0](momenta)
    for window in WINDOWS[1:]:
        print(f"  {window}: {np.round(measured_spectra(window)[0](momenta) / central, 3)}")


def save_figure(path=FIGURE):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, columns = plt.subplots(
        2, 2, figsize=(9, 6.2), sharex="col", height_ratios=(2.2, 1), constrained_layout=True
    )
    for (upper, lower), window in zip(columns.T, (MIDRAPIDITY, FORWARD)):
        momenta = np.geomspace(1.6, largest_measured_momentum(window), 100)
        for alp_mass, colour in zip(TABLE_MASSES, ("tab:blue", "tab:red")):
            pole, down, up = (
                pole_estimate(window, momenta, alp_mass, error_shift=shift) for shift in (0, -1, 1)
            )
            emission = np.array(
                [
                    interpolated_emission(window, momenta, alp_mass, factor)
                    for factor in parton_rates.SCALE_FACTORS
                ]
            )
            if alp_mass == TABLE_MASSES[0]:  # the emission does not depend on m_a visibly
                upper.plot(momenta, emission[1], color="black", label=r"LO $pp\to a+$jet")
                upper.fill_between(momenta, emission.min(0), emission.max(0), color="black", alpha=0.2)
            upper.plot(momenta, pole, color=colour, ls="--", label=rf"meson poles, $m_a={alp_mass}$ GeV")
            upper.fill_between(momenta, down, up, color=colour, alpha=0.25)
            lower.plot(momenta, emission[1] / pole, color=colour)
            lower.fill_between(
                momenta, emission.min(0) / up, emission.max(0) / down, color=colour, alpha=0.25
            )
        for axis in (upper, lower):
            axis.set_xscale("log")
            axis.set_yscale("log")
            axis.axvspan(1.6, 3.0, color="grey", alpha=0.12, lw=0)
            axis.set_xlim(momenta[0], momenta[-1])
        lower.axhline(1, color="black", lw=0.8)
        ticks = [value for value in (2, 3, 5, 10, 20, 50) if value <= momenta[-1]]
        lower.set_xticks(ticks, [str(value) for value in ticks])
        lower.minorticks_off()
        lower.set_xlabel(r"$p_T$ [GeV]")
        label = window.replace("|y| < 0.8", r"$|y|<0.8$").replace("2.5 < y < 3.5", r"$2.5<y<3.5$")
        upper.set_title(rf"{label}, $\sqrt{{s}}=13$ TeV, $f_a=1$ TeV, $c_{{GA}}=1$", fontsize=10)
    columns[0, 0].set_ylabel(r"$d^2\sigma/dp_T\,dy$ [pb/GeV]")
    columns[1, 0].set_ylabel("emission / poles")
    columns[0, 0].legend(fontsize=8)
    figure.savefig(path, metadata={"CreationDate": None})
    plt.close(figure)


def main():
    for window in WINDOWS[1:]:
        table = read_table("LHCb:2023iyw/eta-dsdpt-pp13tev.csv", float(window.split()[0]))
        parameters, chi_squared = fit_forward_eta(table)
        print(f"Tsallis fit {window}: dsigma/dy, T, n = {parameters}, chi^2 = {chi_squared:.3g}/18")
    print_spectra()
    print_crossings()
    print_integrals()
    print_total_comparison()
    print_jet_comparison()
    save_figure()


if __name__ == "__main__":
    main()
