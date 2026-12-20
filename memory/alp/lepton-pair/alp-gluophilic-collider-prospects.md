---
title: Flavour-conserving collider and beam-dump prospects for gluophilic a -> l+l-
status: mixed
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Messerli:2025rnv, ParticleDataGroup:2024cfk]
provenance: assumption
---

# Scope and inputs

This note summarizes the collider, meson-decay, and beam-dump phenomenology of the two-photon-induced leptonic decays $a \to \ell^+\ell^-$ ($\ell = e, \mu$) for a purely gluophilic ALP ($c_G \neq 0$, $c_q^{AP} = c_\gamma = c_\ell = 0$ at $\mu_{\mathrm{had}}$) across $2m_e < m_a \le 1.0\,\mathrm{GeV}$. Partial widths and branching ratios use our computed values in [alp-gluophilic-lepton-pair-loop.md](alp-gluophilic-lepton-pair-loop.md) (`Messerli:2025rnv` formalism in `Alda:2026nrd` conventions), resonance widths use `ParticleDataGroup:2024cfk`, and neutral-vector commutator selection rules follow [flavor-conserving-neutral-vector-selection-rule.md](../three-pseudoscalar/flavor-conserving-neutral-vector-selection-rule.md). No unverified experimental upper limits are asserted; the discussion below combines established symmetry selection rules and computed $\Gamma_{\ell\ell}, \Gamma_{\gamma\gamma}$ widths with qualitative experimental-sensitivity assessments.

# 1. Branching fractions and proper decay lengths $c\tau_a$

Scaling from $f_a = 1\,\mathrm{TeV}, c_G = 1$ (with $\Gamma \propto c_G^2 / f_a^2$ and $c\tau_a \propto f_a^2 / c_G^2$) divides $2m_e < m_a \le 1.0\,\mathrm{GeV}$ into three experimental regimes:

| Mass window | $\Gamma_{\mu\mu}/\Gamma_{\gamma\gamma}$ | $\Gamma_{ee}/\Gamma_{\gamma\gamma}$ | Dominant total width $\Gamma_{\mathrm{tot}}$ | Approx. $\mathrm{Br}(a\to\mu^+\mu^-)$ | $c\tau_a$ at $f_a = 1\,\mathrm{TeV}$ |
|---|---:|---:|---|---|---|
| $2m_e < m_a < 2m_\mu$ ($1\text{--}211\,\mathrm{MeV}$) | $0$ | $\sim 2\times 10^{-7}$ | $\Gamma_{\gamma\gamma}$ | $0$ ($\mathrm{Br}_{ee} \sim 2\times 10^{-7}$) | $\sim 16\,\mathrm{m}$ at $50\,\mathrm{MeV}$ (long-lived) |
| $2m_\mu < m_a < 3m_\pi$ ($211\text{--}405\,\mathrm{MeV}$) | $(1.8\text{--}3.0)\times 10^{-5}$ | $(1.9\text{--}3.2)\times 10^{-8}$ | $\Gamma_{\gamma\gamma}$ (plus tiny $\pi^+\pi^-\gamma$ above $280\,\mathrm{MeV}$) | $(1.8\text{--}3.0)\times 10^{-5}$ | $1.2\text{--}15\,\mathrm{cm}$ (displaced vertex) |
| $3m_\pi < m_a \le 1.0\,\mathrm{GeV}$ ($405\text{--}1000\,\mathrm{MeV}$) | $(4.7\text{--}6.5)\times 10^{-6}$ | $(7.3\text{--}8.5)\times 10^{-9}$ | $a\to 3\pi$, $\pi^+\pi^-\gamma$, and $\eta\pi\pi$ ($>818\,\mathrm{MeV}$) | $\sim 10^{-6}\to 10^{-7}$ | $\lesssim 0.5\,\mathrm{mm} \to \text{few}\,\mu\mathrm{m}$ (prompt) |

Key physical consequences:
- **Dimuon dominance over electrons:** Due to $m_\ell^2 / m_a^2$ helicity suppression, $a \to \mu^+\mu^-$ exceeds $a \to e^+e^-$ by $\sim 500\text{--}1000\times$ everywhere above $2 m_\mu$. Below $2 m_\mu$, $\mathrm{Br}(a \to e^+e^-) \sim 10^{-8}\text{--}10^{-7}$ is overwhelmed by $a \to \gamma\gamma$ ($\mathrm{Br} \approx 1$).
- **Golden displaced dimuon window ($211\text{--}405\,\mathrm{MeV}$):** $\mathrm{Br}(a \to \mu^+\mu^-) \sim (2\text{--}3)\times 10^{-5}$ (comparable to $\eta \to \mu^+\mu^-$) coincides with macroscopic displaced decay lengths $c\tau_a \sim 1\text{--}20\,\mathrm{cm}\times (f_a / 1\,\mathrm{TeV})^2 / c_G^2$, suppressing prompt Drell--Yan and meson-Dalitz backgrounds.
- **Diphoton blind spot ($m_a^* \approx 0.626\,\mathrm{GeV}$):** Where $F_{a\gamma\gamma}(0,0)$ vanishes by $\pi^0/\eta/\eta'$ interference, $\Gamma(a\to\gamma\gamma) \to 0$ identically while $\Gamma(a\to\mu^+\mu^-) = 2.35\times 10^{-21}\,\mathrm{GeV}$ ($f_a = 1\,\mathrm{TeV}$) stays nonzero, so dimuon searches remain sensitive where diphoton searches vanish (although strong hadronic decays $a \to 3\pi, \pi^+\pi^-\gamma$ dominate $\Gamma_{\mathrm{tot}}$).

# 2. Promising flavour-conserving collider and beam-dump channels

## Direct gluon fusion and forward / beam-dump production

1. **Displaced and prompt LHC gluon fusion ($pp \to a(\to\mu^+\mu^-) + j$ / $+ X$):**
   Low-$x$ gluon luminosity provides the largest direct production rate for $c_G$. Because collinear gluon PDFs lose perturbative control at $Q^2 \sim m_a^2 \le 1\,\mathrm{GeV}^2$, requiring a recoiling hard jet ($pp \to a(\to\mu^+\mu^-) + j$, $p_T^j \gtrsim 10\text{--}30\,\mathrm{GeV}$) restores perturbative production control and aligns with LHCb and CMS dimuon scouting triggers. Despite the small $\mathrm{Br}(a \to \mu^+\mu^-)$, dimuons outperform sub-GeV $a \to \gamma\gamma$ at hadron colliders because diphotons suffer from huge $\pi^0/\eta\to\gamma\gamma$ backgrounds and merged electromagnetic clusters.
   - In $211\text{--}405\,\mathrm{MeV}$, displaced dimuon vertices at LHCb ($f_a \sim 0.3\text{--}5\,\mathrm{TeV}$) offer very low background.
   - In $405\text{--}1000\,\mathrm{MeV}$, prompt dimuon bump-hunting (LHCb, CMS scouting, away from $\eta, \omega, \phi$ peaks) remains cleaner than multi-neutral $3\pi/\eta\pi\pi$ final states and covers $m_a^* \approx 0.626\,\mathrm{GeV}$.
2. **Proton beam-dump and forward LHC detectors:**
   For $f_a \sim 1\text{--}100\,\mathrm{TeV}$ in $211\text{--}405\,\mathrm{MeV}$, boosted decay lengths $\gamma c\tau_a \sim 1\text{--}10^5\,\mathrm{m}$ fall directly within the acceptance of shielded proton beam-dump and forward LHC experiments, where $a$ is produced via gluon fragmentation and $\pi^0/\eta/\eta'$ mixing and decays into nearly background-free displaced $\mu^+\mu^-$ pairs.

## Clean flavour-conserving quarkonium, $e^+e^-$, and light-meson decays

All channels below are fully allowed by $C$-parity, $G$-parity, and strong isospin for the dominant $I^G(J^{PC}) = 0^+(0^{-+})$ component of a gluophilic ALP:

1. **Radiative quarkonium and narrow-vector decays $V^0 \to \gamma a(\to\mu^+\mu^-)$:**
   $C(V^0) = -1 = C(\gamma)C(a)$ is strictly allowed:
   - $J/\psi \to \gamma a(\to\mu^+\mu^-)$ (BESIII, $\Gamma_{J/\psi} \approx 93\,\mathrm{keV}$) and $\Upsilon(1S) \to \gamma a(\to\mu^+\mu^-)$ (Belle II, BaBar, $\Gamma_\Upsilon \approx 54\,\mathrm{keV}$): ultra-narrow widths, direct $Q\bar Q \to \gamma g^*g^* \to \gamma a$ production proportional to $c_G$ across the entire $2m_\mu < m_a \le 1.0\,\mathrm{GeV}$ window, and clean $\gamma\mu^+\mu^-$ invariant-mass reconstruction.
   - $\phi \to \gamma a(\to\mu^+\mu^-)$ ($m_a < 1.02\,\mathrm{GeV}$, $\Gamma_\phi \approx 4.25\,\mathrm{MeV}$, KLOE/BESIII) and $\omega \to \gamma a(\to\mu^+\mu^-)$ ($m_a < 783\,\mathrm{MeV}$, $\Gamma_\omega \approx 8.7\,\mathrm{MeV}$): directly probe the same odd-parity $a V \gamma$ vertices entering our TFF.
2. **Strong vector-associated quarkonium and $e^+e^-$ production ($J/\psi \to (\omega, \phi) a(\to\mu^+\mu^-)$ and $e^+e^- \to (\omega, \phi) a(\to\mu^+\mu^-)$):**
   $0^-(1^{--}) \to 0^-(1^{--}) + 0^+(0^{-+})$ is allowed by $C$, $G$, and strong isospin (unlike $\omega/\phi \to \rho^0 a \to \pi^+\pi^- a$, which requires isospin breaking).
3. **Strong light-meson decays $\eta' \to \pi^+\pi^- a(\to\mu^+\mu^-)$ and $\eta \to \pi^+\pi^- a(\to\mu^+\mu^-, e^+e^-)$:**
   $0^+(0^{-+}) \to (\pi^+\pi^-)_{0^+} + a(0^+)$ is $100\%$ strong-isospin, $C$-, and $G$-allowed (exact analogue of $\eta' \to \pi^+\pi^-\eta$). $\eta' \to \pi^+\pi^- a$ reaches $m_a < 679\,\mathrm{MeV}$ (covering the full $211\text{--}405\,\mathrm{MeV}$ golden window) with $\Gamma_{\eta'} \approx 188\,\mathrm{keV}$ ($\sim 800\times$ narrower than $\rho$) and an all-charged $\pi^+\pi^-\mu^+\mu^-$ final state (BESIII, KLOE, GlueX, LHCb); $\eta \to \pi^+\pi^- a$ reaches $m_a < 269\,\mathrm{MeV}$ with $\Gamma_\eta \approx 1.3\,\mathrm{keV}$.

## Complementarity to flavour-changing decays

Flavour-changing decays such as $B \to K^{(*)} a(\to\mu^+\mu^-)$ and $K \to \pi a(\to\mu^+\mu^-)$ are highly sensitive to UV-scale gluophilic ALPs via top-loop renormalization-group generation of $c_t(\mu)$ (`Bauer:2020jbp`), but depend directly on the UV scale $\Lambda$ and UV electroweak/top matching. The flavour-conserving processes above constrain $c_G(\mu_{\mathrm{had}})$ independently of UV flavour-changing running.

# 3. Why $\rho \to \pi a$ and $\omega \to \pi a$ are forbidden or uncompetitive

- **Exact $C$-parity prohibition of $V^0 \to P^0 a$:** For any neutral vector $V^0 \in \{\rho^0, \omega, \phi, J/\psi, \Upsilon\}$ ($C = -1$) and any neutral pseudoscalar $P^0 \in \{\pi^0, \eta, \eta'\}$ ($C = +1$), the final state $P^0 a$ has $C(P^0 a) = (+1)(+1) = +1 \neq C(V^0)$. Hence $\rho^0 \to \pi^0 a$, $\omega \to \pi^0 a$, $\phi \to \pi^0 a$, $\phi \to \eta a$, and $J/\psi \to \pi^0/\eta\, a$ are strictly forbidden in QCD + QED (matching the exact commutator zero $\operatorname{tr}(T_{V^0}[T_{P^0}, \widehat c_q^A]) = 0$ in [flavor-conserving-neutral-vector-selection-rule.md](../three-pseudoscalar/flavor-conserving-neutral-vector-selection-rule.md)).
- **Double suppression of $\rho^\pm \to \pi^\pm a$:** Although $\rho^\pm$ is not a $C$ eigenstate, $G(\rho^\pm) = +1$ and $G(\pi^\pm) = -1$ forbid the dominant $I^G = 0^+$ gluophilic component. Only the isospin-breaking $I^G = 1^-$ component enters via $\operatorname{tr}(T_{\rho^-}[T_{\pi^+}, \widehat c_q^A]) = (\widehat c_q^A)_{dd} - (\widehat c_q^A)_{uu}$ (suppressed by $m_d - m_u$), and the broad total width $\Gamma_\rho \approx 149\,\mathrm{MeV}$ further suppresses $\mathrm{Br}(\rho^\pm \to \pi^\pm a)$ and degrades resonance tagging.

# Open inputs for future quantitative reach projections

Computing exact $\mathrm{Br}(a \to \mu^+\mu^-)$ and $c\tau_a$ across $405\text{--}1000\,\mathrm{MeV}$ requires combining our $\Gamma(a\to\ell^+\ell^-)$ and $\Gamma(a\to\gamma\gamma)$ with the repository's $a \to 3\pi$, $a \to \pi^+\pi^-\gamma$, and $a \to \eta\pi\pi$ widths (carrying the $16\text{--}20\%$ LO $U(3)$ singlet normalization systematic above $0.4\,\mathrm{GeV}$). Quantitative LHC production rates below $1\,\mathrm{GeV}$ require a recoiling-jet matched calculation ($pp \to a + j$) to control low-$x$ gluon PDF uncertainties.
