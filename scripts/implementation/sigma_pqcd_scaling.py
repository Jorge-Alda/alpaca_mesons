#!/usr/bin/env python3
"""pQCD-like scaling estimate of sigma -> P_i P_j at large m_sigma (only-up model).

This is a SCALING ESTIMATE WITH UNKNOWN NORMALIZATION, not a calculation.
Units: GeV for masses, decay constants, B_0 and widths.

Amplitude.  The only coupling of sigma to quarks is L > -(m_u/f_a) sigma u-bar u,
so for a charged pair g_{pi+pi-} = (m_u/f_a) F(m_sigma^2) with
F(q^2) = <P P|u-bar u|0>.  At leading chiral order F = B_0.  The pQCD-like
form (labelled inference: one twist-2 and one twist-3 distribution amplitude)
replaces it by

    F_pQCD(q^2) = C alpha_s B_0 f_pi^2 / q^2,

with C a free dimensionless constant (reference value C = 16 pi, by analogy
with the asymptotic pion vector form factor 16 pi alpha_s f_pi^2/Q^2 of
Lepage:1980fj) and alpha_s fixed (default alpha_s(m_Z) = 0.1180,
ParticleDataGroup:2024cfk), without running.  f_pi = 92.3 MeV from
only_up_inputs is used for both pi+ pi- and K+ K- (no separate f_K).  B_0 is
the leading-order value of only_up_inputs (no scale dependence is included).

Neutral pairs (assumption).  In the Cartesian on-shell vertex used by
only_up_decays.sigma_two_pseudoscalar_width,
    g_ij = B_0/(2 f_a) tr(S_10 {Phi_i, Phi_j}) + 2 lambda f_a c_i c_j,
only the first (quark-source) term is a QCD scalar form factor.  The
pQCD-like neutral vertex multiplies only that term by C alpha_s f_pi^2/m_sigma^2;
the scalar-potential term 2 lambda f_a c_i c_j is kept.  Its leading m_sigma^3
width is therefore unchanged.

Derivation and checks: scripts/derive_sigma_pp_pqcd_scaling.py.

Example:
    .venv/bin/python -c "from scripts.implementation.sigma_pqcd_scaling import \
sigma_two_pseudoscalar_pqcd_width as w; print(w(1.0, 1e-3, ['pi+', 'pi-']))"
"""
import math

import numpy as np

if __package__:
    from .only_up_decays import spectrum  # noqa: F401  (sets the import path)
    from .only_up_inputs import only_up_inputs, PION_DECAY_CONSTANT, B_ZERO, UP_MASS
else:
    from only_up_decays import spectrum  # noqa: F401
    from only_up_inputs import only_up_inputs, PION_DECAY_CONSTANT, B_ZERO, UP_MASS

STRONG_COUPLING_AT_Z_MASS = 0.1180  # alpha_s(m_Z), ParticleDataGroup:2024cfk
REFERENCE_NORMALIZATION = 16*math.pi  # C, by analogy with Lepage:1980fj Eq. (4.5)
NEUTRAL_LABELS = {'a', 'pi0', 'eta', 'eta_prime'}
CHARGED_PAIRS = ({'pi+', 'pi-'}, {'K+', 'K-'})


def radial_mass(kappa_u, quartic_coupling):
    """Return m_sigma = sqrt(B_0 m_u f_pi^2/f_a^2 + 2 lambda f_a^2) in GeV."""
    f_a = math.sqrt(2)*UP_MASS/kappa_u
    return math.sqrt(B_ZERO*UP_MASS*PION_DECAY_CONSTANT**2/f_a**2 + 2*quartic_coupling*f_a**2)


def maximum_radial_mass(kappa_u):
    """Return the largest m_sigma (GeV) allowed by lambda <= 2 pi at fixed kappa_u.

    m_sigma,max^2 = 4 pi f_a^2 + B_0 m_u f_pi^2/f_a^2 with f_a = sqrt(2) m_u/kappa_u
    (tree-level unitarity, memory/alp/radial-mode/couplings-and-decays/
    murayama-alp-unitarity.md).  The separate bound kappa_u <= 16 pi f_pi/B_0
    is not applied here.
    """
    f_a = math.sqrt(2)*UP_MASS/kappa_u
    return math.sqrt(4*math.pi*f_a**2 + B_ZERO*UP_MASS*PION_DECAY_CONSTANT**2/f_a**2)


def form_factor_ratio(sigma_mass, normalization=REFERENCE_NORMALIZATION,
                      strong_coupling=STRONG_COUPLING_AT_Z_MASS):
    """Return F_pQCD/F_chiral = C alpha_s f_pi^2/m_sigma^2 (dimensionless)."""
    return normalization*strong_coupling*PION_DECAY_CONSTANT**2/sigma_mass**2


def vertex_terms(kappa_u, quartic_coupling, mesons):
    """Return the two terms of the Cartesian on-shell vertex and the kinematics.

    Output dictionary (GeV): 'scalar_source_term' = B_0/(2 f_a) tr(S_10 {Phi_i, Phi_j}),
    'potential_term' = 2 lambda f_a c_i c_j, 'angular_components' = (c_i, c_j),
    'masses' = (m_i, m_j), 'sigma_mass'.  The construction is the one of
    only_up_decays.sigma_two_pseudoscalar_width; their sum is its vertex.
    Only neutral pairs of a, pi0, eta, eta_prime and the pairs pi+ pi-, K+ K-
    are accepted.
    """
    from calculate_alp_three_pseudoscalar_finite import prepare_amplitude

    inputs = only_up_inputs(kappa_u)
    labels = [name if name != 'a' else 'pi0' for name in mesons]
    amplitude = prepare_amplitude(inputs['f_a'], inputs['m_a0'], inputs['hat_S'],
                                  inputs['hat_P'], inputs['hat_Theta'], labels + ['pi0'],
                                  f_pi=inputs['f_pi'], B_0=inputs['B_0'],
                                  m_0_squared=inputs['m_0_squared'])
    legs = [amplitude.external[0] if name == 'a' else amplitude.external[index+1]
            for index, name in enumerate(mesons)]
    (first, first_angular), (second, second_angular) = legs
    f_a, B_0 = inputs['f_a'], inputs['B_0']
    up_mass = inputs['hat_S'][0][0, 0]
    scalar_source = np.diag([up_mass, 0., 0.])
    return {
        'scalar_source_term': B_0/(2*f_a)*np.trace(scalar_source @ (first @ second + second @ first)),
        'potential_term': 2*quartic_coupling*f_a*first_angular*second_angular,
        'angular_components': (first_angular, second_angular),
        'masses': tuple(amplitude.masses[name] for name in mesons),
        'sigma_mass': radial_mass(kappa_u, quartic_coupling),
    }


def two_body_width(vertex, sigma_mass, first_mass, second_mass, identical):
    """Return |g|^2 sqrt(lambda(m_sigma^2, m_i^2, m_j^2))/(16 pi m_sigma^3 (1+delta_ij)), GeV."""
    if sigma_mass <= first_mass + second_mass:
        return 0.
    phase_space = math.sqrt((sigma_mass**2 - (first_mass + second_mass)**2)
                            * (sigma_mass**2 - (first_mass - second_mass)**2))
    return float(abs(vertex)**2*phase_space/(16*math.pi*sigma_mass**3*(1 + identical)))


def sigma_two_pseudoscalar_pqcd_width(kappa_u, quartic_coupling, mesons,
                                      normalization=REFERENCE_NORMALIZATION,
                                      strong_coupling=STRONG_COUPLING_AT_Z_MASS):
    """Return the pQCD-like scaling estimate of Gamma(sigma -> P_i P_j) in GeV.

    Scaling estimate with unknown normalization: `normalization` is the free
    constant C, `strong_coupling` a fixed alpha_s.  The quark-source term of
    the Cartesian vertex is multiplied by C alpha_s f_pi^2/m_sigma^2:
    charged pairs (pi+ pi-, K+ K-) get g = (m_u/f_a) C alpha_s B_0 f_pi^2/m_sigma^2,
    neutral pairs of a, pi0, eta, eta_prime keep the scalar-potential term
    unchanged (assumption).  The exact two-body phase space is used; its large-mass
    limit for charged pairs is charged_pqcd_asymptotic_width.  All other pairs
    give 0, as in only_up_decays.sigma_two_pseudoscalar_width.
    """
    if not (set(mesons) <= NEUTRAL_LABELS or set(mesons) in CHARGED_PAIRS):
        return 0.
    terms = vertex_terms(kappa_u, quartic_coupling, mesons)
    sigma_mass = terms['sigma_mass']
    vertex = (form_factor_ratio(sigma_mass, normalization, strong_coupling)*terms['scalar_source_term']
              + terms['potential_term'])
    return two_body_width(vertex, sigma_mass, *terms['masses'], mesons[0] == mesons[1])


def charged_pqcd_asymptotic_width(kappa_u, quartic_coupling,
                                  normalization=REFERENCE_NORMALIZATION,
                                  strong_coupling=STRONG_COUPLING_AT_Z_MASS):
    """Return C^2 alpha_s^2 B_0^2 m_u^2 f_pi^4/(16 pi f_a^2 m_sigma^5) in GeV.

    Large-mass power law of the pQCD-like width of sigma -> pi+ pi- and
    sigma -> K+ K- (meson masses neglected, same f_pi for both pairs).
    Scaling estimate with unknown normalization.
    """
    f_a = math.sqrt(2)*UP_MASS/kappa_u
    sigma_mass = radial_mass(kappa_u, quartic_coupling)
    return (normalization**2*strong_coupling**2*B_ZERO**2*UP_MASS**2*PION_DECAY_CONSTANT**4
            / (16*math.pi*f_a**2*sigma_mass**5))
