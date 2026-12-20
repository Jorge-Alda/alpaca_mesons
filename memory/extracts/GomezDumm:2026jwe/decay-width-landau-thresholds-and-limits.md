---
title: Decay width, Landau thresholds, and vacuum polarization in GomezDumm:2026jwe
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [GomezDumm:2026jwe, GomezDumm:2026rkn]
provenance: literature
---

# Moving-frame and rest-frame decay width

Integrating out the unphysical gauge-dependent momenta $q^2, k^2$ via the $p'\to p$ prescription yields the general moving-frame decay width [@GomezDumm:2026jwe, Sec. II.C, Eqs. (13), (17)--(21)]:
$$
\Gamma_{e^+e^-} = \frac{1}{2E_\pi}\frac{B_e}{2\pi}\sum_{n,m=0}^\infty \int\frac{dq^3}{4\pi q^0}\frac{dk^3}{4\pi k^0}\,\delta(E_\pi - q^0 - k^0)\delta(p^3 - q^3 - k^3)\sum_{\alpha,\beta}\big|\widetilde{\mathcal{M}}_{i(p)\to f}\big|^2,
$$
with spin-summed squared reduced amplitude [@GomezDumm:2026jwe, Eq. (21)]:
$$
\sum_{\alpha,\beta}\big|\widetilde{\mathcal{M}}_{i(p)\to f}\big|^2 = 4(|J_V|^2 + |J_A|^2)\Big[(p_\parallel\cdot q_\parallel)(p_\parallel\cdot k_\parallel) + (\tilde p_\parallel\cdot q_\parallel)(\tilde p_\parallel\cdot k_\parallel) + m_e^2 p_\parallel^2\Big] + 8 B_e\sqrt{nm}\,(|J_V|^2 - |J_A|^2)\,p_\parallel^2.
$$

In the $\pi^0$ rest frame $p^\mu = (m_{\pi^0},0,0,0)$, only $n=m$ contributes, giving [@GomezDumm:2026jwe, Eqs. (22)--(25) (`nmax`)]:
$$
J_V = \frac{\pi e G_{\pi qq}\tan\Theta}{m_{\pi^0}}(2-\delta_{n0})\delta_{mn}, \qquad
J_A = -\frac{s\pi e G_{\pi qq}\tan\Theta}{m_{\pi^0}}\delta_{n0}\delta_{mn},
$$
$$
\sum_{\alpha,\beta}\big|\widetilde{\mathcal{M}}_{i(p)\to f}\big|^2 = (4\pi e G_{\pi qq}\tan\Theta)^2\big[4n B_e + (2-\delta_{n0})m_e^2\big]\delta_{mn},
$$
and the exact rest-frame decay width
$$
\Gamma_{e^+e^-}(B_e) = \frac{4\alpha B_e}{m_{\pi^0}^2}\big(G_{\pi qq}\tan\Theta\big)^2 \sum_{n=0}^{n_{\max}}\frac{4n B_e + (2-\delta_{n0})m_e^2}{\sqrt{m_{\pi^0}^2 - 8n B_e - 4m_e^2}},
$$
with Landau-level cutoff
$$
n_{\max} = \mathrm{floor}\!\left(\frac{m_{\pi^0}^2 - 4m_e^2}{8 B_e}\right).
$$

# Exact LLL threshold, scaling regimes, and numerical benchmarks

- **Lowest Landau level (LLL) threshold**: Eq. (25) fixes the exact threshold above which only $n=m=0$ is open as
$$
eB_{\mathrm{LLL}} = \frac{m_{\pi^0}^2 - 4m_e^2}{8} \simeq 2.28\times 10^{-3}\,\mathrm{GeV}^2
$$
  (factor $1/8$ in the denominator, arising from $m_{\pi^0} = 2\sqrt{m_e^2 + 2n B_e}$ at $n=1$) [@GomezDumm:2026jwe, Sec. III].
- **LLL ($n=0$) suppression and $(eB)^3$ growth**: For $eB > eB_{\mathrm{LLL}}$, both leptons occupy $n=m=0$ and the numerator reduces to $m_e^2$ because massless LLL leptons are chirality/helicity eigenstates whose rest-frame conservation forbids one-photon decay at $m_e\to 0$ [@GomezDumm:2026jwe, Sec. II.C]. Because $\tan\Theta \propto eB$, $\Gamma_{e^+e^-}$ scales approximately as $(eB)^3$ up to $eB\sim 1\,\mathrm{GeV}^2$ [@GomezDumm:2026jwe, Sec. III, Fig. 2].
- **Jump below $eB_{\mathrm{LLL}}$**: Immediately below $eB_{\mathrm{LLL}} \simeq 2.28\times 10^{-3}\,\mathrm{GeV}^2$, $n=m=1$ opens without the $m_e^2/m_{\pi^0}^2$ suppression, producing a jump of $\sim 5$ orders of magnitude (from $\sim 10^{-11}\,\mathrm{MeV}$ to a sizeable fraction $\sim 10\%$ of $\Gamma_{\gamma\gamma}\sim 8\times 10^{-6}\,\mathrm{MeV}$), followed by threshold peaks at $n=2,3,4,\dots$ [@GomezDumm:2026jwe, Secs. III--IV, Figs. 1--2].
- **Numerical benchmarks** [@GomezDumm:2026jwe, Sec. III, Figs. 1--2]:
  - Vacuum benchmark: $\mathrm{BR}(\pi^0\to e^+e^-)=(6.46\pm 0.33)\times 10^{-8}$, $\Gamma_{e^+e^-}(0)\approx 5\times 10^{-13}\,\mathrm{GeV}$.
  - Crossover with $\pi^0\to\gamma\gamma$: $\Gamma_{e^+e^-}(B) \sim \Gamma_{\gamma\gamma}(B)$ at $eB\sim 0.15\,\mathrm{GeV}^2$, becoming dominant at larger $eB$.
  - At $eB = 1\,\mathrm{GeV}^2$: $\Gamma_{e^+e^-} \simeq 0.7\times 10^{-3}\,\mathrm{MeV}$ (constant $G$, where $\tan\Theta\simeq 0.1$) and $\Gamma_{e^+e^-} \simeq 1.8\times 10^{-3}\,\mathrm{MeV}$ ($B$-dependent $G(B)$, where $\tan\Theta\simeq 0.3$).
- **Note on asymptotic ratio formulas**: `GomezDumm:2026jwe` does **not** display closed-form weak-field continuum ($16/3$) or LLL ($64$) formulas for $\Gamma_{e^+e^-}/\Gamma_{\gamma\gamma}$; it evaluates Eq. (24) numerically using the all-orders NJL inputs $\Theta(B)$, $G_{\pi qq}(B)$, and $m_{\pi^0}(B)$ from `GomezDumm:2026rkn`.

# Treatment of QED vacuum polarization $\Pi_{\gamma\gamma}^{(2)}$ and threshold singularities

- In `GomezDumm:2026jwe`, QED vacuum polarization (electron and muon loops) enters $\Theta(B)$ and $m_{\pi^0}(B)$ through $\mathcal{G}_{\gamma_2\gamma_2}$ taken from `GomezDumm:2026rkn`. After Eq. (25), `GomezDumm:2026jwe` notes that Eq. (24) is consistent with the absorptive part of the magnetized electron loop in $\mathcal{G}_{\gamma_2\gamma_2}$ derived in Appendix A of `GomezDumm:2026rkn` (Eqs. (A.16)--(A.18)).
- Because `GomezDumm:2026rkn` neglected $\operatorname{Im}\mathcal{G}_{\gamma_2\gamma_2}^{(e)}$ when solving for $\Theta(B)$ and $m_{\pi^0}(B)$, Eq. (24) of `GomezDumm:2026jwe` retains unregulated $1/\sqrt{m_{\pi^0}^2 - 8n B_e - 4m_e^2}$ threshold singularities at each $eB = (m_{\pi^0}^2 - 4m_e^2)/(8n)$ (visible as sharp spikes in Figs. 1--2 of `GomezDumm:2026jwe`).
