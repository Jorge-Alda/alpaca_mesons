---
title: Astrophysical scoping of magnetized a -> e+e- in supernovae and GRB engines
status: conjectured
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [GomezDumm:2026rkn, GomezDumm:2026jwe, Alda:2026nrd, Bauer:2020jbp, Messerli:2025rnv]
provenance: assumption
---

# Scope and evidence status

This note records order-of-magnitude astrophysical scoping estimates for magnetized $a \to e^+e^-$ transitions of quark- and/or gluon-coupled ALPs in core-collapse supernovae (CCSNe), proto-magnetars, collapsars, and binary neutron-star (BNS) merger remnants, using the project conventions of [alp-magnetic-field-lepton-decay.md](alp-magnetic-field-lepton-decay.md) (`Alda:2026nrd`; `Bauer:2020jbp`; `Messerli:2025rnv`; `GomezDumm:2026rkn`; `GomezDumm:2026jwe`).

All decay probabilities and parameter-space regions below are **order-of-magnitude scoping estimates** (neglecting detailed radial transport and assuming uniform benchmark $B$ over $R_B = 10\,\mathrm{km}$), not validated astrophysical exclusion bounds.

# 1. Relativistic boost and plasma effects in CCSNe

Unlike the rest-frame $\pi^0$ kinematics of `GomezDumm:2026jwe`, ALPs thermally emitted from a proto-neutron star (PNS, $T \sim 30\text{--}50\,\mathrm{MeV}$) are relativistic, with $E_a \sim 3T \sim 100\text{--}150\,\mathrm{MeV}$ and transverse momentum $p_\perp = |\vec p|\sin\theta \sim 50\text{--}100\,\mathrm{MeV}$. Including the local photon plasma frequency $\omega_p(r)$ in the magnetized $\gamma^{(2)}$ propagator of [alp-magnetic-field-lepton-decay.md](alp-magnetic-field-lepton-decay.md) gives the lab-frame optical-theorem rate
$$
\Gamma_{\mathrm{lab}}(a(p) \to e^+e^-; B)
= \frac{1}{E_a}\,
\frac{\left|e^2 B\, F_{a\gamma^*\gamma}(m_a^2, 0)\right|^2 (m_a^2 + p_\perp^2)}
     {\left|m_a^2 - \omega_p^2(r) - \Pi_{\gamma_2\gamma_2}(p; B)\right|^2}
\left(-\operatorname{Im}\Pi_{\gamma_2\gamma_2}^{(e)}(p; B)\right),
$$
where $e^2 F_{a\gamma\gamma}(0,0) = g_{a\gamma\gamma} = \frac{\alpha_{\mathrm{em}}}{\pi f_a}\widehat c_\gamma$ in `Bauer:2020jbp`/`Alda:2026nrd` conventions.

Two kinematic consequences govern astrophysical environments:
1. **Boosted continuum enhancement ($m_a > 2 m_e$ and $m_a \gtrsim \omega_p, \sqrt{|\Pi_{\gamma_2\gamma_2}|}$):** Because $p_\parallel^2 = m_a^2 + p_\perp^2 \sim (100\,\mathrm{MeV})^2 \gg 8 B_e$ even at $B = 10^{16}\,\mathrm{G}$ ($B_e \approx 6\times 10^{-5}\,\mathrm{GeV}^2$), many electron Landau levels remain open ($n_{\max} \gg 1$), lifting the rest-frame LLL $(m_e/m_a)^2$ suppression. The lab-frame ratio acquires the Lorentz-boost factor $(E_a\sin\theta / m_a)^2$:
   $$
   \frac{\Gamma_{\mathrm{lab}}(a \to e^+e^-; B)}{\Gamma_{\mathrm{lab}}(a \to \gamma\gamma)}
   \simeq \frac{16}{3}\left(\frac{eB\, E_a \sin\theta}{m_a^3}\right)^2
   \left|\frac{F_{a\gamma^*\gamma}(m_a^2, 0)}{F_{a\gamma\gamma}(0,0)}\right|^2.
   $$
2. **Magnetic pair creation below the rest-frame threshold ($m_a \lesssim 2 m_e$):** Even when $m_a < 2 m_e$, $p_\perp \gg 2 m_e$ opens $a(p) + B \to e^+e^-$ driven by $-\operatorname{Im}\Pi_{\gamma_2\gamma_2}^{(e)} = E_a\,\Gamma_{\gamma^{(2)}\to e^+e^-}(p_\perp, B)$, connecting continuously to coherent $a \to \gamma^{(2)}$ conversion in the magnetosphere followed by immediate $\gamma + B \to e^+e^-$.

# 2. Order-of-magnitude decay probabilities across $R_B = 10\,\mathrm{km}$

Strong magnetic fields are confined to the PNS vicinity ($R_B \sim 10\text{--}30\,\mathrm{km} = 10^6\,\mathrm{cm}$, falling as $r^{-3}$ outside), with $B \sim 10^{12}\text{--}10^{14}\,\mathrm{G}$ ($B_e \sim 10^{-8}\text{--}6\times 10^{-7}\,\mathrm{GeV}^2$) in ordinary CCSNe and $B \sim 10^{15}\text{--}10^{16}\,\mathrm{G}$ ($B_e \sim 6\times 10^{-6}\text{--}6\times 10^{-5}\,\mathrm{GeV}^2$) in proto-magnetars, collapsars, and BNS merger remnants. By contrast, vacuum $a \to \gamma\gamma$ acts over $R_* \sim 10^{12}\text{--}10^{13}\,\mathrm{cm}$ (explosion-energy bounds) up to $10^{15}\text{--}10^{23}\,\mathrm{cm}$ (external gamma-ray bounds).

For benchmark kinematics $E_a = 100\,\mathrm{MeV}$, $p_\perp = 70\,\mathrm{MeV}$, $F_{a\gamma^*\gamma}(m_a^2,0) \simeq F_{a\gamma\gamma}(0,0)$, and negligible plasma screening ($\omega_p \ll m_a$, applicable outside the dense core), the order-of-magnitude conversion probability $P_{e^+e^-}(R_B) \simeq 1 - \exp(-\Gamma_{\mathrm{lab}} R_B)$ across $R_B = 10\,\mathrm{km}$ is:

| $m_a$ | $g_{a\gamma\gamma}$ | $P(B=10^{14}\,\mathrm{G})$ | $P(B=10^{15}\,\mathrm{G})$ | $P(B=10^{16}\,\mathrm{G})$ | Vacuum $\ell_{\gamma\gamma}^{\mathrm{lab}}$ |
|---|---|---:|---:|---:|---:|
| $100\,\mathrm{MeV}$ | $10^{-9}\,\mathrm{GeV}^{-1}$ | $\sim 10^{-11}$ | $\sim 10^{-9}$ | $\sim 7\times 10^{-8}$ | $4\times 10^9\,\mathrm{cm}$ |
| $10\,\mathrm{MeV}$ | $10^{-9}\,\mathrm{GeV}^{-1}$ | $\sim 2\times 10^{-10}$ | $\sim 2\times 10^{-8}$ | $\sim 2\times 10^{-6}$ | $4\times 10^{13}\,\mathrm{cm}$ |
| $10\,\mathrm{MeV}$ | $10^{-7}\,\mathrm{GeV}^{-1}$ | $\sim 2\times 10^{-6}$ | $\sim 2\times 10^{-4}$ | $\sim 2\times 10^{-2}$ | $4\times 10^9\,\mathrm{cm}$ |
| $2\,\mathrm{MeV}$ | $10^{-7}\,\mathrm{GeV}^{-1}$ | $\sim 6\times 10^{-5}$ | $\sim 6\times 10^{-3}$ | $\sim 0.6$ | $2.5\times 10^{12}\,\mathrm{cm}$ |
| $\le 1\,\mathrm{MeV}$ (mag. pair prod.) | $10^{-9}\,\mathrm{GeV}^{-1}$ | $\sim 2\times 10^{-4}$ | $\sim 4\times 10^{-3}$ | $\sim 0.08$ | $\ge 10^{17}\,\mathrm{cm}$ |

**Plasma screening and resonance caveat:** Inside the dense PNS core ($\mu_e \sim 100\text{--}200\,\mathrm{MeV}$), $\omega_p \sim 6\text{--}11\,\mathrm{MeV}$ screens the propagator whenever $m_a < \omega_p$. Outside the neutrinosphere ($r \sim 15\text{--}50\,\mathrm{km}$), $\omega_p(r)$ drops rapidly from $\sim \mathrm{MeV}$ to $\ll \mathrm{keV}$, so ALPs with $m_a \lesssim 10\,\mathrm{MeV}$ traverse both a resonant surface $\omega_p(r) = m_a$ and a low-$\omega_p$ magnetized zone.

# 3. Expected impact on astrophysical bounds and promising windows

1. **Standard SN gamma-ray flash bounds ($m_a \gtrsim 10\,\mathrm{MeV}$, weak coupling $g_{a\gamma\gamma} \lesssim 10^{-9}\,\mathrm{GeV}^{-1}$):**
   No material change is expected: even at $B = 10^{16}\,\mathrm{G}$, $P_{e^+e^-}(R_B) \ll 10^{-5}$, leaving the escaping ALP flux virtually unaffected.
2. **Strong-coupling / cosmological-triangle window ($m_a \sim 1\text{--}10\,\mathrm{MeV}$, $g_{a\gamma\gamma} \sim 10^{-7}\text{--}10^{-5}\,\mathrm{GeV}^{-1}$) in strongly magnetized CCSNe:**
   - External gamma-ray flash and Galactic $511\,\mathrm{keV}$ positron-injection bounds can weaken once $P_{e^+e^-}(R_B) \sim \mathcal{O}(1)$, because ALPs convert into trapped $e^+e^-$ pairs inside the PNS magnetosphere instead of escaping to $r > R_*$.
   - Calorimetric explosion-energy bounds can **strengthen markedly for gluophilic/hadronic ALPs**: strong hadronic production ($NN \to NNa$, $\pi^- p \to na$) yields total emitted ALP energies up to $E_a \sim 10^{52}\text{--}10^{53}\,\mathrm{erg}$ at fixed $g_{a\gamma\gamma} \sim \frac{\alpha_{\mathrm{em}}}{\pi f_a}\widehat c_\gamma$, so even $P_{e^+e^-}(R_B) \sim 10^{-3}\text{--}10^{-2}$ deposits $\sim 10^{50}\text{--}10^{51}\,\mathrm{erg}$ directly behind the stalled supernova shock ($r \sim 20\text{--}100\,\mathrm{km}$), exceeding the $\sim 10^{50}\,\mathrm{erg}$ explosion energy of low-energy Type II-P supernovae where vacuum $\ell_{\gamma\gamma}^{\mathrm{lab}} \gtrsim R_*$ would otherwise allow escape.
3. **Light ALPs ($m_a \lesssim \text{few}\,\mathrm{MeV}$, including $m_a < 2 m_e$) in proto-magnetars, collapsars, and BNS merger remnants ($B \sim 10^{15}\text{--}10^{16}\,\mathrm{G}$):**
   - Unlike vacuum $a \to \gamma\gamma$ ($\Gamma_{\gamma\gamma} \propto m_a^3$, turning off as $m_a \to 0$), boosted $a + B \to e^+e^-$ saturates once $m_a^2 \lesssim |\Pi_{\gamma_2\gamma_2}| \sim (0.5\text{--}1\,\mathrm{MeV})^2$, giving $P_{e^+e^-} \sim 10^{-3}\text{--}10^{-1}$ even at $g_{a\gamma\gamma} \sim 10^{-9}\,\mathrm{GeV}^{-1}$.
   - In an exposed magnetosphere (e.g., BNS merger remnant or late-time proto-magnetar), produced $\sim 50\,\mathrm{MeV}$ $e^\pm$ pairs radiate synchrotron photons in the $10^{15}\,\mathrm{G}$ field and trigger QED pair cascades, shifting the observational signature from prompt $\sim 100\,\mathrm{MeV}$ diphotons into hard X-rays / soft gamma rays ($\mathrm{keV}\text{--}\mathrm{MeV}$) or engine-scale ($10\text{--}100\,\mathrm{km}$) fireballs; in a collapsar jet funnel, pair injection modifies jet pair loading and radiative efficiency.
   - *(Note: extragalactic GRB propagation bounds on ultra-light ALPs $m_a \lesssim 10^{-7}\,\mathrm{eV}$ probe coherent $\gamma \leftrightarrow a$ oscillations in $\mu\mathrm{G}$ fields, where $eB$ is far too small for $a \to e^+e^-$.)*
4. **Photophobic cancellation points:**
   When couplings cancel in $F_{a\gamma\gamma}(0,0)$ (such as our purely gluophilic crossing near $m_a^* \approx 0.626\,\mathrm{GeV}$ or quark/gluon cancellations), hadronic PNS production remains unsuppressed and $F_{a\gamma^*\gamma}(m_a^2, 0)$ (plus $B$-induced isospin breaking at extreme $B$) does not vanish at the same point, keeping magnetized $a \to e^+e^-$ active where vacuum $a \to \gamma\gamma$ bounds disappear.

# 4. Open ingredients required for a quantitative astrophysical study

To move from scoping estimates to validated bounds, a dedicated calculation must combine:
1. Full magnetized QED polarization $\Pi_{\gamma_2\gamma_2}(p; B)$ (both real and imaginary parts) at finite $p_\perp \neq 0$, rather than the rest-frame $p_\perp = 0$ formula of `GomezDumm:2026rkn` Eq. (A.17);
2. Radial proto-magnetar / CCSN / BNS-remnant profiles $B(r)$, $\omega_p(r)$, and $T(r)$, including coherent and resonant ($\omega_p(r) = m_a$) conversion outside the neutrinosphere;
3. Hadronic ALP production spectra from $NN \to NNa$ and $\pi N \to N a$ in our `Alda:2026nrd` convention;
4. Synchrotron cascade / shock-deposition transport to compare calorimetric and $\mathrm{keV}\text{--}\mathrm{MeV}$ observables directly against existing SN and GRB datasets.
