"""SN/PNS ALP emissivity from B1 -> B2 a hyperon transitions (s->d ALP couplings).

Use:   from sn_hyperon_alp_emissivity import epsilon
       epsilon(cA_over_fa, cV_over_fa, ma, T)  # GeV^-1, GeV^-1, GeV, GeV -> {channel: erg/s/g}
Tests: .venv/bin/python -m unittest scripts/sn_hyperon_alp_emissivity.py

Inputs: Alda:2026nrd Sec. V pointlike LO baryon couplings (memory/alp/baryon/
finite-mixing-baryon-couplings.md), L = d_mu a/f_a  B2bar gamma^mu (c^V + c^A g5) B1;
Camalich et al. arXiv:2002.04623 Sec. III.D for the PNS model and emissivity
formula (their Eq. 13), generalised to m_a != 0 and to Sigma^0, Sigma^+.

Units: every dimensionful quantity is in GeV or a power of GeV (masses, momenta,
temperatures, chemical potentials, m_a in GeV; c/f_a in GeV^-1; densities in GeV^3;
widths in GeV; volume emission rates in GeV^5), except epsilon (erg s^-1 g^-1).

Assumptions:
* Only the sd entries of the ALP sources are on: c^{VS}_{ds}=c^{VS}_{sd} (input
  cV_over_fa, divided by f_a) and c^{AP}_{ds}=c^{AP}_{sd} (input cA_over_fa), real.
  Off-diagonal sources are traceless, so c_GA=0, there is no pi0/eta mixing, and
  M_a^{-1}(C)_{ds} = -m_K^2/(m_K^2-m_a^2) c^{AP}_{ds} with m_K^2 = B0 (m_d+m_s).
  Pole-normalisation correction O(f_pi^2/f_a^2) dropped.
* Free (non-interacting) finite-T Fermi gases n,p,Lambda,Sigma^{0,+,-},e,nu_e with
  chemical equilibrium mu_i = B_i mu_n + Q_i (mu_nu - mu_e); fixed baryon density,
  charge neutrality and lepton fraction Y_L.  Hyperon-nucleon interactions ignored.
* Spin-summed |M|^2 is parity-even, so V and A do not interfere in Gamma.
* ALP escapes freely (no trapping/absorption) and carries energy E_a.
"""

import functools
import unittest

import numpy as np
from scipy.optimize import fsolve

# ----------------------------------------------------------------- constants (GeV)
GEV_TO_ERG = 1.602176634e-3
HBARC_GEV_FM = 0.1973269804            # GeV fm
HBARC_GEV_CM = HBARC_GEV_FM * 1e-13    # GeV cm
HBAR_GEV_S = 6.582119569e-25           # GeV s
GEV_TO_G = 1.78266192e-24
NB_NUC = 0.16 * HBARC_GEV_FM**3        # 0.16 fm^-3 in GeV^3
M_NUCLEON_MASS_DENSITY = 0.939         # GeV, converts n_B to a mass density
MN, MP, ME = 0.939565, 0.938272, 0.000511
MASS = {"n": MN, "p": MP, "L": 1.115683, "S0": 1.192642, "S+": 1.18937, "S-": 1.197449}
BARYON_Q = {"n": 0, "p": 1, "L": 0, "S0": 0, "S+": 1, "S-": -1}
D_B, F_B = 0.80, 0.46          # LO axial constants (g_A = D+F)
M_K2 = 0.497611**2             # m_K0^2 = B0 (m_d + m_s) in GeV^2, LO

CHANNELS = [("L", "n", "Lambda->n a"), ("S0", "n", "Sigma0->n a"), ("S+", "p", "Sigma+->p a")]


# --------------------------------------------------- baryon matrices / couplings
def octet_matrices():
    """lambda_B with B = sum_B lambda_B B_field, tr(lambda_B^dagger lambda_B') = delta."""
    s2, s6 = np.sqrt(2.0), np.sqrt(6.0)
    z = np.zeros((3, 3))

    def m(entries):
        a = z.copy()
        for (i, j), v in entries.items():
            a[i, j] = v
        return a
    return {
        "p": m({(0, 2): 1}), "n": m({(1, 2): 1}), "S+": m({(0, 1): 1}),
        "S-": m({(1, 0): 1}), "S0": m({(0, 0): 1 / s2, (1, 1): -1 / s2}),
        "L": m({(0, 0): 1 / s6, (1, 1): 1 / s6, (2, 2): -2 / s6}),
        "X-": m({(2, 0): 1}), "X0": m({(2, 1): 1}),
    }


def baryon_couplings_over_fa(initial, final, cA_over_fa, cV_over_fa, ma):
    """(c^V_{fi}/f_a, c^A_{fi}/f_a) in GeV^-1 of the vertex initial -> final + a.

    Alda:2026nrd Sec. V:  c^V = -tr(c^VS [l1^+, l2]),
    c^A = -(D+F) tr(l1^+ X l2) - (D-F) tr(l1^+ l2 X),  X = M_a^{-1}(C),
    with B1 = final, B2 = initial, c^VS_ds = cV_over_fa f_a, and
    X_ds = -m_K^2/(m_K^2 - m_a^2) c^AP_ds, c^AP_ds = cA_over_fa f_a.
    """
    lam = octet_matrices()
    l1, l2 = lam[final], lam[initial]
    flavour_ds = np.zeros((3, 3))
    flavour_ds[1, 2] = flavour_ds[2, 1] = 1.0           # (d,s) entries; flavour order u,d,s
    cv = -np.trace(cV_over_fa * flavour_ds @ (l1.T @ l2 - l2 @ l1.T))
    x = -M_K2 / (M_K2 - ma**2) * cA_over_fa * flavour_ds
    ca = -(D_B + F_B) * np.trace(l1.T @ x @ l2) - (D_B - F_B) * np.trace(l1.T @ l2 @ x)
    return float(cv), float(ca)


def width(initial, final, cA_over_fa, cV_over_fa, ma):
    """Rest-frame width Gamma(initial -> final + a) in GeV.

    Pointlike vertex: M = [(m1-m2) cV ubar u - (m1+m2) cA ubar g5 u]/f_a, where
    (cV, cA)/f_a are the baryon couplings.
    Gamma = |p|/(8 pi m1^2) * (1/2) sum |M|^2.
    """
    m1, m2 = MASS[initial], MASS[final]
    if ma >= m1 - m2:
        return 0.0
    cv, ca = baryon_couplings_over_fa(initial, final, cA_over_fa, cV_over_fa, ma)
    lam = (m1**2 - (m2 + ma) ** 2) * (m1**2 - (m2 - ma) ** 2)
    pk = np.sqrt(lam) / (2 * m1)
    gamma_v = cv**2 * (m1 - m2) ** 2 * ((m1 + m2) ** 2 - ma**2)
    gamma_a = ca**2 * (m1 + m2) ** 2 * ((m1 - m2) ** 2 - ma**2)
    return float(pk / (8 * np.pi * m1**2) * (gamma_v + gamma_a))


# ----------------------------------------------------------------- PNS gas model
def fermi(x):
    return 0.5 * (1.0 - np.tanh(0.5 * x))


_GL_X, _GL_W = np.polynomial.legendre.leggauss(240)


def density(m, mu, T, g, pmax=3.0):
    """Particle minus antiparticle number density in GeV^3 of a free Fermi gas."""
    p = 0.5 * pmax * (_GL_X + 1)
    w = 0.5 * pmax * _GL_W
    e = np.sqrt(p**2 + m**2)
    integ = p**2 * (fermi((e - mu) / T) - fermi((e + mu) / T))
    return g / (2 * np.pi**2) * np.sum(w * integ)


def solve_equilibrium(T, nB, YL, species):
    """Chemical potentials (GeV) of the PNS gas at temperature T (GeV), baryon density
    nB (GeV^3) and lepton fraction YL."""

    def mus(v):
        mu_n, mu_e, mu_nu = v
        return {s: mu_n + BARYON_Q[s] * (mu_nu - mu_e) for s in species}, mu_e, mu_nu

    def eqs(v):
        mu, mu_e, mu_nu = mus(v)
        nbar = sum(density(MASS[s], mu[s], T, 2) for s in species)
        ncharge = sum(BARYON_Q[s] * density(MASS[s], mu[s], T, 2) for s in species)
        ne = density(ME, mu_e, T, 2)
        nnu = density(0.0, mu_nu, T, 1)
        return [(nbar - nB) / nB, (ncharge - ne) / nB, ((ne + nnu) / nB - YL)]

    sol, info, ier, msg = fsolve(eqs, [0.98, 0.20, 0.15], full_output=True, xtol=1e-12)
    if ier != 1 or max(abs(np.array(eqs(sol)))) > 1e-8:
        raise RuntimeError(f"equilibrium solve failed: {msg}")
    mu, mu_e, mu_nu = mus(sol)
    return {"mu": mu, "mu_e": mu_e, "mu_nu": mu_nu, "nB": nB,
            "n": {s: density(MASS[s], mu[s], T, 2) for s in species}}


# ------------------------------------------------------------------ emissivity
def volume_emission_rate(initial, final, cA_over_fa, cV_over_fa, ma, T, mu_i, mu_f,
                         boltzmann=False, npts=200):
    """Energy emitted in ALPs per unit time and volume, Q, in GeV^5.

    Q = g_i int d^3p/(2pi)^3 f_i(E) (m1/E) Gamma
          * 1/(E+ - E-) int_{E-}^{E+} dE_f (E - E_f) [1 - f_f(E_f)],
    with E_a = E - E_f by energy conservation; the final-baryon lab energy is flat on
    [E-, E+] because the rest-frame decay is isotropic.  For ma=0 this is Eq. (13) of
    2002.04623 (their prefactor m_n^3 is m_1^3 here: boost of the initial-baryon frame).
    T, mu_i, mu_f in GeV.
    """
    m1, m2 = MASS[initial], MASS[final]
    gamma = width(initial, final, cA_over_fa, cV_over_fa, ma)
    if gamma == 0.0:
        return 0.0
    lam = (m1**2 - (m2 + ma) ** 2) * (m1**2 - (m2 - ma) ** 2)
    kstar = np.sqrt(lam) / (2 * m1)
    estar = (m1**2 + m2**2 - ma**2) / (2 * m1)
    pmax = 2.5
    p = 0.5 * pmax * (_GL_X + 1)
    wp = 0.5 * pmax * _GL_W
    e = np.sqrt(p**2 + m1**2)
    ep = (e * estar + p * kstar) / m1                      # E_f maximum
    em = (e * estar - p * kstar) / m1                      # E_f minimum
    t, wt = np.polynomial.legendre.leggauss(npts)
    ef = 0.5 * (ep - em)[:, None] * (t[None, :] + 1) + em[:, None]
    wf = 0.5 * (ep - em)[:, None] * wt[None, :]
    f_f = fermi((ef - mu_f) / T)
    avg = np.sum(wf * (e[:, None] - ef) * (1 - f_f), axis=1) / (ep - em)
    f_i = np.exp(-(e - mu_i) / T) if boltzmann else fermi((e - mu_i) / T)
    integrand = 2 / (2 * np.pi**2) * p**2 * f_i * (m1 / e) * avg
    return float(gamma * np.sum(wp * integrand))


@functools.lru_cache(maxsize=32)
def _equilibrium(T, nB, YL, lambda_only_gas):
    """Cached PNS composition: chemical potentials (GeV) of all baryons, mass density (g/cm^3)."""
    species = ("n", "p", "L") if lambda_only_gas else tuple(MASS)
    eq = solve_equilibrium(T, nB, YL, list(species))
    shift = eq["mu_nu"] - eq["mu_e"]
    mu = {s: eq["mu"].get(s, eq["mu"]["n"] + BARYON_Q[s] * shift) for s in MASS}
    rho = nB / HBARC_GEV_CM**3 * M_NUCLEON_MASS_DENSITY * GEV_TO_G
    return mu, rho


def epsilon(cA_over_fa, cV_over_fa, ma, T, nB=NB_NUC, YL=0.3,
            lambda_only_gas=False, boltzmann=False):
    """ALP energy-loss rate per unit mass of the PNS, erg s^-1 g^-1, per channel.

    Inputs
      cA_over_fa : c^{AP}_{ds}/f_a = (c^A_ds - c^P_ds)/f_a, in GeV^-1
                   (equals c^A_ds/f_a when c^P_ds = 0)
      cV_over_fa : c^{VS}_{ds}/f_a = (c^V_ds - c^S_ds)/f_a, in GeV^-1
      ma         : ALP mass, GeV
      T          : PNS temperature, GeV
    Keyword options
      nB (GeV^3), YL : baryon density (default 0.16 fm^-3) and lepton fraction
      lambda_only_gas : n,p,e,nu,Lambda only gas (the 2002.04623 setup; Sigma channels
                        are then still evaluated with mu_Sigma0 = mu_n, mu_Sigma+ = mu_p)
      boltzmann : Boltzmann instead of Fermi-Dirac initial hyperon distribution
    Returns
      dict {"Lambda->n a": eps, "Sigma0->n a": eps, "Sigma+->p a": eps}; zero for a
      channel when ma >= m_initial - m_final.
    """
    mu, rho = _equilibrium(float(T), float(nB), float(YL), bool(lambda_only_gas))
    mu_final = {"n": mu["n"], "p": mu["p"]}
    out = {}
    for ini, fin, name in CHANNELS:
        q = volume_emission_rate(ini, fin, cA_over_fa, cV_over_fa, ma, T,
                                 mu[ini], mu_final[fin], boltzmann=boltzmann)   # GeV^5
        q_cgs = q * GEV_TO_ERG / HBARC_GEV_CM**3 / HBAR_GEV_S                  # erg s^-1 cm^-3
        out[name] = float(q_cgs / rho)
    return out


# ------------------------------------------------------------------------ tests
class Tests(unittest.TestCase):
    def test_form_factors_match_camalich_table(self):
        cv, ca = baryon_couplings_over_fa("L", "n", 1.0, 1.0, 0.0)
        self.assertAlmostEqual(abs(cv), np.sqrt(1.5), places=6)          # f1 = -1.22
        self.assertAlmostEqual(abs(ca), (D_B + 3 * F_B) / np.sqrt(6), places=6)  # g1=-0.89
        cv, ca = baryon_couplings_over_fa("S+", "p", 1.0, 1.0, 0.0)
        self.assertAlmostEqual(abs(cv), 1.0, places=6)                    # f1 = -1.00
        self.assertAlmostEqual(abs(ca), abs(D_B - F_B), places=6)         # g1 = 0.34
        cv0, _ = baryon_couplings_over_fa("S0", "n", 1.0, 1.0, 0.0)
        self.assertAlmostEqual(abs(cv0), 1 / np.sqrt(2), places=6)

    def test_width_threshold_and_limit(self):
        dm = MASS["L"] - MASS["n"]
        self.assertEqual(width("L", "n", 1.0, 1.0, dm + 1e-6), 0.0)
        self.assertGreater(width("L", "n", 1.0, 1.0, 0.0), 0.0)
        # no V-A interference
        gv, ga = width("L", "n", 0.0, 1.0, 0.1), width("L", "n", 1.0, 0.0, 0.1)
        self.assertAlmostEqual(width("L", "n", 1.0, 1.0, 0.1) / (gv + ga), 1.0, places=12)

    def test_boltzmann_nonrel_limit(self):
        # Eq.(14): Q = n_L * dm * Gamma with unblocked nucleon (n_L Boltzmann-suppressed)
        T, mu = 0.030, 0.900
        q = volume_emission_rate("L", "n", 0.0, 1.0, 0.0, T, mu, -100.0, boltzmann=True)
        gamma = width("L", "n", 0.0, 1.0, 0.0)
        dm = MASS["L"] - MASS["n"]
        nL = density(MASS["L"], mu, T, 2)
        self.assertAlmostEqual(q / (nL * gamma * dm), 1.0, delta=0.15)

    def test_epsilon_function(self):
        # Fermi-Dirac, T=30 MeV: matches the reference values for unit couplings at ma=0
        e = epsilon(0.0, 1.0, 0.0, 0.030)
        self.assertAlmostEqual(e["Lambda->n a"] / 6.7e38, 1.0, delta=0.02)
        e = epsilon(1.0, 0.0, 0.0, 0.030)
        self.assertAlmostEqual(e["Sigma0->n a"] / 8.9e36, 1.0, delta=0.02)
        self.assertEqual(epsilon(1.0, 1.0, 0.180, 0.030)["Lambda->n a"], 0.0)
        # quadratic in couplings
        a, b = epsilon(2.0, 0.0, 0.050, 0.030), epsilon(1.0, 0.0, 0.050, 0.030)
        self.assertAlmostEqual(a["Lambda->n a"] / b["Lambda->n a"], 4.0, places=9)

    def test_equilibrium_constraints(self):
        eq = solve_equilibrium(0.030, NB_NUC, 0.3, list(MASS))
        self.assertAlmostEqual(sum(eq["n"].values()) / eq["nB"], 1.0, places=6)
