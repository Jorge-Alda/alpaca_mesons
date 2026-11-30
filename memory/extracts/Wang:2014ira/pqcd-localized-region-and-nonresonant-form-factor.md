---
title: PQCD three-body framework with a two-hadron distribution amplitude applied to a localized region of the Dalitz plot
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Wang:2014ira, Chen:2002th]
provenance: literature
---

Source: [@Wang:2014ira] (arXiv:1402.5280), TeX in `memory/sources/Wang:2014ira/tex/B2PPP-v3.tex`. Notation: $\omega^2=p^2$ pair invariant mass squared, $\eta=\omega^2/m_B^2$, $\zeta$ momentum fraction of the $\pi^+$ in the pair (dimensionful invariants in GeV$^2$).

# Factorization and region [@Wang:2014ira]

- $\mathcal A=\phi_B\otimes H\otimes\phi_{h_1h_2}\otimes\phi_{h_3}$ [@Chen:2002th], with a single hard gluon in $H$. The contribution of two hard gluons, with all three pair invariant masses of order $m_B^2$, is power suppressed. The dominant contribution comes from the region where at least one pair has invariant mass below $O(\bar\Lambda m_B)$, $\bar\Lambda=m_B-m_b$. The pair $\phi_{h_1h_2}$ "appropriately describes the nonperturbative dynamics of a two-meson system in the localized region of phase space, say $m^2_{\pi^+\pi^-\,\rm low}<0.4$ GeV$^2$".
- Rate in the localized region: $\Gamma=\frac{G_F^2m_B}{512\pi^4}\int_{\eta_{\min}}^{\eta_{\max}}d\eta(1-\eta)\int_0^{\zeta_{\max}}d\zeta\,|\mathcal A|^2$, with $\eta_{\max}=m^2_{\min}/m_B^2$, $\eta_{\min}=4m_\pi^2/m_B^2$, $\zeta_{\max}=1-m^2_{\max}/[(1-\eta)m_B^2]$. The cuts are $m^2_{\pi^+\pi^-\rm low}<m^2_{\min}=0.4$ GeV$^2$ and $m^2_{\pi^+\pi^-\rm high}>m^2_{\max}=15$ GeV$^2$ for $B^+\to\pi^+\pi^-\pi^+$; these coincide with the LHCb regions of the CP asymmetry measurement. The source quotes $m^2_{\pi^+\pi^-\rm low}<0.4$ GeV$^2$ as an example of the localized region where the two-meson amplitude applies; it gives no separate derivation of a validity cut. For $\pi^+\pi^-K^+$: $m^2_{K^+\pi^-\rm high}<15$ GeV$^2$, $0.08<m^2_{\pi^+\pi^-\rm low}<0.66$ GeV$^2$.
- Predicted direct CP asymmetries in these regions: $A_{CP}(\pi^+\pi^-\pi^\pm)=0.519^{+0.124}_{-0.219}(\omega_B)^{+0.108}_{-0.091}(a_2^\pi)^{+0.027}_{-0.032}(m_0^\pi)$ against the LHCb value $0.584\pm0.082\pm0.027\pm0.007$; $A_{CP}(\pi^+\pi^-K^\pm)=-0.018^{+0.024}_{-0.044}(\omega_B)^{+0.006}_{-0.009}(a_2)^{+0.002}_{-0.003}(m_0)$.

# Two-pion distribution amplitudes and form factors [@Wang:2014ira]

- Leading partial waves: $\phi^{v,t}_{\pi\pi}=\frac{3F_{\pi,t}(\omega^2)}{\sqrt{2N_c}}z(1-z)(2\zeta-1)$, $\phi^s_{\pi\pi}=\frac{3F_s(\omega^2)}{\sqrt{2N_c}}z(1-z)$.
- Non-resonant timelike form factors for arbitrary $\omega^2$, complex with Watson phases: $F_\pi(\omega^2)=\dfrac{m^2e^{i\delta_1^1(\omega)}}{\omega^2+m^2}$, $F_t=\dfrac{m_0^\pi m^2e^{i\delta_1^1}}{\omega^3+m_0^\pi m^2}$, $F_s=\dfrac{m_0^\pi m^2e^{i\delta_0^0}}{\omega^3+m_0^\pi m^2}$, with $m=1$ GeV fixed by $m_{J/\psi}^2|F_\pi(m_{J/\psi}^2)|^2\sim0.9$ GeV$^2$; the result also agrees with low-energy data for $\omega<1$ GeV and with an NLO PQCD calculation of the timelike pion form factor.
- Phases for $2m_\pi<\omega<0.7$ GeV: $\delta_0^0(\omega)=\pi(\omega-2m_\pi)$, $\delta_1^1(\omega)=1.4\pi(\omega-2m_\pi)^2$ (parametrizations of $\pi\pi$ phase-shift data in GeV).
- Short-distance strong phase from the $b$-quark decay kernel is added to the rescattering phase.
