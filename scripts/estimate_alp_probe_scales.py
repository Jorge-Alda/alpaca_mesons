#!/usr/bin/env python3
"""Conditional collider and exterior-field ALP benchmarks.

Run: .venv/bin/python scripts/estimate_alp_probe_scales.py
     .venv/bin/python scripts/estimate_alp_probe_scales.py --test
Uses GeV, metres and gauss. Collider data reproduce the rounded H2 tables.
The continuum exterior calculation is a diagnostic model with no medium screening.
"""
import math
import sys
import unittest
import numpy as np
import sympy as sp
from scipy.integrate import quad

HBARC_GEV_M = 1.973269804e-16
ALPHA = 1/137.035999177
ELECTRON_MASS = 0.00051099895
MUON_MASS = 0.1056583755
CRITICAL_ELECTRON_FIELD_GAUSS = 4.414e13
# m_a, F(0,0), Gamma_ee, Gamma_mumu, as displayed in the H2 tables.
COLLIDER_INPUTS = (
    (.05, -4.846e-5, 2.869e-24, 0),
    (.25, -4.428e-5, 4.058e-23, 3.860e-20),
    (.40, -7.783e-5, 3.065e-22, 2.961e-19),
    (.65, -6.843e-6, 4.344e-24, 8.048e-21),
    (.85, -6.419e-5, 9.040e-22, 6.840e-19),
    (1.0, 1.586e-4, 7.631e-21, 4.957e-18),
)


def derive_dipole_integral():
    radius, initial_radius, outer_radius = sp.symbols('r r_0 R', positive=True)
    integral = sp.integrate((initial_radius/radius)**6, (radius, initial_radius, outer_radius))
    integral_infinity = sp.limit(integral, outer_radius, sp.oo)
    return radius, initial_radius, outer_radius, sp.factor(integral), sp.factor(integral_infinity)


def gamma_gamma(mass, form_factor):
    return math.pi*ALPHA**2*mass**3*form_factor**2/4


def interval_probability(partial_width, total_width, beta_gamma, start_m, end_m):
    length = beta_gamma*HBARC_GEV_M/total_width
    return partial_width/total_width*(math.exp(-start_m/length)-math.exp(-end_m/length))


def collider_benchmarks():
    for mass, form_factor, gamma_e, gamma_mu in COLLIDER_INPUTS:
        gamma_photon = gamma_gamma(mass, form_factor)
        gamma_known = gamma_photon+gamma_e+gamma_mu
        ctau = HBARC_GEV_M/gamma_known
        print(f'm={mass:g} GeV Gamma_gamma={gamma_photon:.8e} GeV known_ctau={ctau:.7g} m')
        if mass == .25:
            total_probability = interval_probability(gamma_known, gamma_known, 10, .01, 1.)
            muon_probability = interval_probability(gamma_mu, gamma_known, 10, .01, 1.)
            print(f'  beta_gamma=10, 0.01-1 m total P={total_probability:.9g}, muon P={muon_probability:.9g}, per million={1e6*muon_probability:.7g}')


def exterior_values(mass, coupling, field_gauss, energy=.1, initial_radius_m=30000.):
    # The momentum is perpendicular to B, so m^2+p_perp^2=E^2 exactly.
    momentum = math.sqrt(energy**2-mass**2)
    beta_gamma = momentum/mass
    field_e = ELECTRON_MASS**2 * field_gauss / CRITICAL_ELECTRON_FIELD_GAUSS
    landau_levels = (energy**2-4*ELECTRON_MASS**2)/(8*field_e)
    gamma_photon = coupling**2*mass**3/(64*math.pi)
    photon_length_m = beta_gamma*HBARC_GEV_M/gamma_photon
    ratio_initial = (16/3)*(field_e*energy/mass**3)**2
    magnetic_tau_infinity = ratio_initial*initial_radius_m/(5*photon_length_m)
    outer_radius_m = 100000.
    magnetic_tau_100km = magnetic_tau_infinity*(1-(initial_radius_m/outer_radius_m)**5)
    photon_tau_100km = (outer_radius_m-initial_radius_m)/photon_length_m
    # Include competing gamma-gamma survival and the declining magnetic hazard.
    def integrand(distance):
        u = 1+distance/initial_radius_m
        tau_field = magnetic_tau_infinity*(1-u**-5)
        return ratio_initial/photon_length_m*u**-6*math.exp(-distance/photon_length_m-tau_field)
    probability, error = quad(integrand, 0, np.inf, epsabs=1e-14, epsrel=1e-10)
    return dict(momentum=momentum, field_e=field_e, landau_levels=landau_levels,
                photon_length_m=photon_length_m, ratio_initial=ratio_initial,
                magnetic_tau_infinity=magnetic_tau_infinity, magnetic_tau_100km=magnetic_tau_100km,
                photon_tau_100km=photon_tau_100km, probability=probability, integration_error=error)


def dalitz_ratio(mass, form_factor_ratio=None):
    """Leading-order muon Dalitz-to-two-photon width ratio, optionally H2 normalized TFF."""
    lower = 4*MUON_MASS**2
    upper = mass**2
    def density(s):
        factor = 1 if form_factor_ratio is None else abs(form_factor_ratio(s))**2
        return (2*ALPHA/(3*math.pi*s)*(1-s/upper)**3
                *(1+2*MUON_MASS**2/s)*math.sqrt(1-lower/s)*factor)
    ratio, error = quad(density, lower, upper, epsabs=1e-13, epsrel=1e-9, limit=200)
    return ratio, error


def dalitz_benchmarks():
    import alp_doubly_virtual_tff_library as tff
    import alp_lepton_pair_loop as loop
    params = tff.ALPTFFParameters()
    for mass in (.25, .4):
        config = loop._with_compact_quadrature(loop.default_gluophilic_tff_config(mass), loop.LoopEvalConfig())
        decomp = tff.spectral_decomposition(mass, tff.gluophilic_couplings(c_g=1., f_a=1000.), params, config)
        def form_factor(s):
            return tff.evaluate_tff_from_decomposition(decomp, s, 0, params, config)/decomp.f_00
        pointlike, error = dalitz_ratio(mass)
        h2, h2_error = dalitz_ratio(mass, form_factor)
        print(f'm={mass:g} GeV Dalitz/gammagamma pointlike={pointlike:.9g} H2={h2:.9g} quad_errors={error:.2g},{h2_error:.2g}', flush=True)


def astro_benchmarks():
    for mass in (.01, .02):
        for field in (1e14, 1e15):
            for coupling in (1e-9, 1e-7):
                values = exterior_values(mass, coupling, field)
                print(f'm={mass:g} GeV B={field:.0e} G g={coupling:.0e} GeV^-1 p={values["momentum"]:.6g} GeV eB={values["field_e"]:.6g} GeV^2 nmax~{values["landau_levels"]:.4g} gamma_length={values["photon_length_m"]:.7g} m R0={values["ratio_initial"]:.7g} tau_B(inf)={values["magnetic_tau_infinity"]:.7g} tau_B(100km)={values["magnetic_tau_100km"]:.7g} tau_gg(100km)={values["photon_tau_100km"]:.7g} P_B={values["probability"]:.7g}')
    print(f'fraction of integrated B^2 between 30 and 100 km: {1-(30/100)**5:.8f}')
    benchmark = exterior_values(.01, 1e-7, 1e15)
    arriving_energy_erg = 1e51
    deposited_energy_erg = arriving_energy_erg * benchmark['probability']
    fa_over_cg_gev = 1.858 * ALPHA / (math.pi * 1e-7)
    print(f'arriving energy={arriving_energy_erg:.3e} erg; magnetic pair energy assuming full stopping={deposited_energy_erg:.7g} erg; fraction of 10^50 erg={deposited_energy_erg/1e50:.7g}; low-mass f_a/|c_G|={fa_over_cg_gev/1000:.7g} TeV')


class TestProbeScales(unittest.TestCase):
    def test_dipole_integral(self):
        _, initial_radius, _, _, integral_infinity = derive_dipole_integral()
        self.assertEqual(integral_infinity, initial_radius/5)

    def test_probability_scale_and_bound(self):
        self.assertAlmostEqual(interval_probability(1e-18, 1e-18, 10, 0, math.inf), 1.)
        self.assertLess(interval_probability(1e-20, 2e-18, 10, .01, 1), interval_probability(1e-20, 1e-18, 10, .01, 1))

    def test_dalitz_threshold(self):
        self.assertGreater(dalitz_ratio(.25)[0], 0)
        self.assertGreater(dalitz_ratio(.4)[0], dalitz_ratio(.25)[0])

    def test_field_and_coupling_scaling(self):
        reference = exterior_values(.01, 1e-9, 1e14)
        self.assertAlmostEqual(exterior_values(.01, 1e-9, 1e15)['magnetic_tau_infinity']/reference['magnetic_tau_infinity'],100.)
        self.assertAlmostEqual(exterior_values(.01, 1e-7, 1e14)['magnetic_tau_infinity']/reference['magnetic_tau_infinity'],10000.)


if __name__ == '__main__':
    if '--test' in sys.argv:
        sys.argv.remove('--test')
        unittest.main()
    elif '--dalitz' in sys.argv:
        dalitz_benchmarks()
    else:
        _, _, _, integral, integral_infinity = derive_dipole_integral()
        print('dipole integral =', sp.latex(integral))
        print('dipole integral to infinity =', sp.latex(integral_infinity))
        collider_benchmarks()
        astro_benchmarks()
