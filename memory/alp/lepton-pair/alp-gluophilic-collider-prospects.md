---
title: Flavour-conserving collider and beam-dump prospects for gluophilic a -> l+l-
status: mixed
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Messerli:2025rnv, ParticleDataGroup:2024cfk, NA60:2016nad]
provenance: numerical-computation
---

# Scope and inputs

The [two-photon loop calculation](alp-gluophilic-lepton-pair-loop.md) gives partial widths for $c_G=1$, $f_a=1\,\mathrm{TeV}$ and vanishing direct fermion and photon couplings at the hadronic scale. The table gives selected Hypothesis 2 results in the conventions of `Alda:2026nrd` and `Messerli:2025rnv`.

| $m_a$ [GeV] | $\Gamma_{\mu\mu}/\Gamma_{\gamma\gamma}$ | $\Gamma_{ee}/\Gamma_{\gamma\gamma}$ |
|---:|---:|---:|
| 0.05 | 0 | $2.34\times10^{-7}$ |
| 0.25 | $3.01\times10^{-5}$ | $3.17\times10^{-8}$ |
| 0.40 | $1.83\times10^{-5}$ | $1.89\times10^{-8}$ |
| 0.65 | $1.50\times10^{-5}$ | $8.08\times10^{-9}$ |
| 0.85 | $6.46\times10^{-6}$ | $8.54\times10^{-9}$ |
| 1.00 | $4.71\times10^{-6}$ | $7.26\times10^{-9}$ |

The two-body dimuon rate vanishes at threshold. It exceeds the electron rate by a factor of about 1850 at $0.65\,\mathrm{GeV}$ and about 8550 at the model zero near $0.63\,\mathrm{GeV}$, where both ratios to the diphoton width are undefined.

A branching fraction and proper lifetime require the total width. Assuming diphoton dominance gives $c\tau_a\simeq16\,\mathrm{m}$ at $50\,\mathrm{MeV}$. Above their thresholds the channels $\pi^+\pi^-\gamma$, $3\pi$ and $\eta\pi\pi$ require a consistent calculation. The Dalitz channel $a\to\gamma\mu^+\mu^-$ samples $F_{a\gamma^*\gamma}(s,0)$ and gives a continuum in dimuon mass. Its rate is estimated below. Photon acceptance requires a detector model.

# Proper lengths and displaced dimuons

The [calculation](../../../scripts/estimate_alp_probe_scales.py) uses the rounded form factors and partial widths in the [Hypothesis 2 tables](alp-gluophilic-lepton-pair-loop.md) and the [diphoton normalization](alp-magnetic-field-lepton-decay.md). At each mass it computes $\Gamma_{\gamma\gamma}=\pi\alpha_{\rm em}^2 m_a^3 |F(0,0)|^2/4$ and adds the two dilepton widths. The positivity of additional partial widths gives

$$
c\tau_a\le\frac{\hbar c}{\Gamma_{\gamma\gamma}+\Gamma_{ee}+\Gamma_{\mu\mu}}.
$$

| $m_a$ [GeV] | 0.05 | 0.25 | 0.40 | 0.65 | 0.85 | 1.00 |
|---|---:|---:|---:|---:|---:|---:|
| Upper limit on $c\tau_a$ [m] | 16.1 | 0.154 | 0.0122 | 0.367 | 0.00187 | 0.000188 |

These limits scale as $(f_a/(|c_G|\,1\,\mathrm{TeV}))^2$ for the benchmark source. The large value at $0.65\,\mathrm{GeV}$ reflects the small diphoton width. Open hadronic modes can shorten the lifetime substantially there.

For a fixed boost, integrate the exponential decay law over the flight path and multiply by the dimuon branching fraction. With $\ell_a=\beta\gamma c\tau_a$, the probability for a direct dimuon decay between distances $L_1$ and $L_2$ is

$$
\frac{\Gamma_{\mu\mu}}{\Gamma_{\rm tot}}
\left(e^{-L_1/\ell_a}-e^{-L_2/\ell_a}\right).
$$

At $0.25\,\mathrm{GeV}$, use the three widths above as an approximation to $\Gamma_{\rm tot}$, set $\beta\gamma=10$, and accept flight distances from $1\,\mathrm{cm}$ to $1\,\mathrm{m}$. About $47\%$ decay there, with about $14$ direct dimuon decays per million ALPs entering this geometry before reconstruction losses. At fixed $\Gamma_{\mu\mu}$, additional widths decrease the survival probability at each point along the path. This makes the direct yield an upper estimate for the specified input flux. A shielded detector requires survival to the end of the shielding. For $\ell_a\gg L_2$ the probability is instead limited by the short path inside the detector.

# Direct and radiative dimuons

The [pseudoscalar spectrum](../../extracts/NA60:2016nad/pseudoscalar-dalitz-spectrum.md) in `NA60:2016nad` Eq. (4) applies at leading electromagnetic order after replacing the parent and its transition form factor. With $s=M^2$ the dimuon invariant mass squared, integrate

$$
\frac{1}{\Gamma_{\gamma\gamma}}\frac{d\Gamma(a\to\gamma\mu^+\mu^-)}{ds}
=\frac{2\alpha_{\rm em}}{3\pi s}
\left(1-\frac{s}{m_a^2}\right)^3
\left(1+\frac{2m_\mu^2}{s}\right)
\sqrt{1-\frac{4m_\mu^2}{s}}\,
\left|\frac{F(s,0)}{F(0,0)}\right|^2
$$

from $4m_\mu^2$ to $m_a^2$. The [script](../../../scripts/estimate_alp_probe_scales.py) first sets the form-factor ratio to unity and then evaluates the [Hypothesis 2 form factor](alp-doubly-virtual-tff-library.md) with a dispersive $\rho$ and narrow $\omega,\phi$. The normalization assumes $F(0,0)\ne0$.

| $m_a$ [GeV] | Pointlike $\Gamma_{\gamma\mu\mu}/\Gamma_{\gamma\gamma}$ | Hypothesis 2 $\Gamma_{\gamma\mu\mu}/\Gamma_{\gamma\gamma}$ | Direct $\Gamma_{\mu\mu}/\Gamma_{\gamma\gamma}$ |
|---:|---:|---:|---:|
| 0.25 | $1.16\times10^{-6}$ | $1.40\times10^{-6}$ | $3.01\times10^{-5}$ |
| 0.40 | $1.67\times10^{-4}$ | $2.23\times10^{-4}$ | $1.83\times10^{-5}$ |

Near threshold the photon has little phase space. At $0.40\,\mathrm{GeV}$ the radiative mode gives more pairs, but only the direct mode peaks at $M=m_a$. A radiative search can reconstruct $m_{\gamma\mu\mu}$ if the photon is detected. For radiative production followed by a direct decay, the photon instead reconstructs the parent together with the dimuon pair.

Run `.venv/bin/python scripts/estimate_alp_probe_scales.py` and repeat with `--dalitz` for the spectra and `--test` for the checks.

# Production channels

Gluon fusion with a hard recoil, forward production and proton beam dumps are possible sources. Production spectra, boosts, backgrounds and detector efficiencies are required to compare dimuon and diphoton searches or infer a reach in $f_a/c_G$. The widths below use `ParticleDataGroup:2024cfk`.

## Flavour-conserving quarkonium, $e^+e^-$, and light-meson decays

All channels below are fully allowed by $C$-parity, $G$-parity, and strong isospin for the dominant $I^G(J^{PC}) = 0^+(0^{-+})$ component of a gluophilic ALP:

1. **Radiative quarkonium and narrow-vector decays $V^0 \to \gamma a(\to\mu^+\mu^-)$:**
   $C(V^0) = -1 = C(\gamma)C(a)$ is strictly allowed:
   - $J/\psi \to \gamma a(\to\mu^+\mu^-)$ (BESIII, $\Gamma_{J/\psi} \approx 93\,\mathrm{keV}$) and $\Upsilon(1S) \to \gamma a(\to\mu^+\mu^-)$ (Belle II, BaBar, $\Gamma_\Upsilon \approx 54\,\mathrm{keV}$): ultra-narrow widths, direct $Q\bar Q \to \gamma g^*g^* \to \gamma a$ production proportional to $c_G$ across the entire $2m_\mu < m_a \le 1.0\,\mathrm{GeV}$ window, and a dimuon peak with a recoil photon and a parent-mass constraint.
   - $\phi \to \gamma a(\to\mu^+\mu^-)$ ($m_a < 1.02\,\mathrm{GeV}$, $\Gamma_\phi \approx 4.25\,\mathrm{MeV}$, KLOE/BESIII) and $\omega \to \gamma a(\to\mu^+\mu^-)$ ($m_a < 783\,\mathrm{MeV}$, $\Gamma_\omega \approx 8.7\,\mathrm{MeV}$): directly probe the same odd-parity $a V \gamma$ vertices entering our TFF.
2. **Strong vector-associated quarkonium and $e^+e^-$ production ($J/\psi \to (\omega, \phi) a(\to\mu^+\mu^-)$ and $e^+e^- \to (\omega, \phi) a(\to\mu^+\mu^-)$):**
   $0^-(1^{--}) \to 0^-(1^{--}) + 0^+(0^{-+})$ is allowed by $C$, $G$, and strong isospin (unlike $\omega/\phi \to \rho^0 a \to \pi^+\pi^- a$, which requires isospin breaking).
3. **Strong light-meson decays $\eta' \to \pi^+\pi^- a(\to\mu^+\mu^-)$ and $\eta \to \pi^+\pi^- a(\to\mu^+\mu^-, e^+e^-)$:**
   $0^+(0^{-+}) \to (\pi^+\pi^-)_{0^+} + a(0^+)$ is strong-isospin, $C$-, and $G$-allowed (exact analogue of $\eta' \to \pi^+\pi^-\eta$). $\eta' \to \pi^+\pi^- a$ reaches $m_a < 679\,\mathrm{MeV}$ with $\Gamma_{\eta'} \approx 188\,\mathrm{keV}$ ($\sim 800\times$ narrower than $\rho$) and an all-charged $\pi^+\pi^-\mu^+\mu^-$ final state (BESIII, KLOE, GlueX, LHCb); $\eta \to \pi^+\pi^- a$ reaches $m_a < 269\,\mathrm{MeV}$ with $\Gamma_\eta \approx 1.3\,\mathrm{keV}$.

## Complementarity to flavour-changing decays

Flavour-changing decays such as $B \to K^{(*)} a(\to\mu^+\mu^-)$ and $K \to \pi a(\to\mu^+\mu^-)$ are highly sensitive to UV-scale gluophilic ALPs via top-loop renormalization-group generation of $c_t(\mu)$ (`Bauer:2020jbp`), but depend directly on the UV scale $\Lambda$ and UV electroweak/top matching. The flavour-conserving processes above constrain $c_G(\mu_{\mathrm{had}})$ independently of UV flavour-changing running.

# Selection rules

- **Exact $C$-parity prohibition of $V^0 \to P^0 a$:** For any neutral vector $V^0 \in \{\rho^0, \omega, \phi, J/\psi, \Upsilon\}$ ($C = -1$) and any neutral pseudoscalar $P^0 \in \{\pi^0, \eta, \eta'\}$ ($C = +1$), the final state $P^0 a$ has $C(P^0 a) = (+1)(+1) = +1 \neq C(V^0)$. Hence $\rho^0 \to \pi^0 a$, $\omega \to \pi^0 a$, $\phi \to \pi^0 a$, $\phi \to \eta a$, and $J/\psi \to \pi^0/\eta\, a$ are strictly forbidden in QCD + QED (matching the exact commutator zero $\operatorname{tr}(T_{V^0}[T_{P^0}, \widehat c_q^A]) = 0$ in [flavor-conserving-neutral-vector-selection-rule.md](../three-pseudoscalar/flavor-conserving-neutral-vector-selection-rule.md)).
- For an isoscalar ALP, $G(\rho^\pm)=+1$ and $G(\pi^\pm)=-1$ forbid $\rho^\pm\to\pi^\pm a$ in the isospin limit. The decays $\omega,\phi\to\rho^0 a$ also require isospin breaking. The size of either amplitude depends on $m_a$ through mixing, especially near a pole. The factor $m_d-m_u$ alone gives no numerical bound.
