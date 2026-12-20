---
title: Gluophilic QCD axion mass, meson widths, and axion-photon coupling benchmarks
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Li:2026xhe]
provenance: literature
---

# Scope of phenomenological benchmarks

`Li:2026xhe` (`memory/sources/Li:2026xhe/draft.tex`) focuses exclusively on the **purely gluophilic minimal QCD axion** ($m_{a,0}=0$, $m_a^2\to 0$ in the $1/f_a$ amplitude coefficient, no tree-level quark or lepton couplings). It does **not** evaluate $a\to\ell^+\ell^-$ decays or scan arbitrary ALP masses $m_a$.

# QCD axion mass and meson benchmarks

Using the fitted even-parity LECs at the physical point ($m_\pi=135\,\mathrm{MeV}$, $m_K=494.20\,\mathrm{MeV}$ for LO parameter reconstruction), `Li:2026xhe` obtains [@Li:2026xhe, Sec. III.C, Eq. (72) (`eq:fit_axion_mass_result`), Tables II--IV]:
- **QCD axion mass** (at LO in $1/f_a^2$, NNLO in $\delta$):
$$
m_a = \frac{10^{12}\,\mathrm{GeV}}{f_a}\times
\begin{cases}
6.307_{-0.039}^{+0.040}\,\mu\mathrm{eV}, & \mathrm{NNLO\ I},\\
6.274_{-0.044}^{+0.043}\,\mu\mathrm{eV}, & \mathrm{NNLO\ II},
\end{cases}
$$
  with $f_a^2 m_a^2$ order breakdown (in $10^{-6}\,\mathrm{GeV}^4$, Table IV): LO $36.530_{-1.808}^{+1.897}$, NLO $+1.327_{-0.328}^{+0.307}$, NNLO $+1.924_{-1.725}^{+1.627}$ (NNLO I, combined NLO+NNLO $=+8.9\%$ of LO); LO $37.227_{-1.741}^{+1.847}$, NLO $+2.035_{-0.414}^{+0.446}$, NNLO $+0.104_{-1.952}^{+1.783}$ (NNLO II, combined NLO+NNLO $=+5.7\%$ of LO).
- **Physical-point meson masses and $\eta$--$\eta'$ parameters** (Tables II--III):
  - NNLO I: $m_K = 501.36(2.02)\,\mathrm{MeV}$, $m_\eta = 557.48_{-4.40}^{+4.34}\,\mathrm{MeV}$, $m_{\eta'} = 900.03_{-8.23}^{+8.29}\,\mathrm{MeV}$, $\mathcal{F}_0 = 110.63_{-1.93}^{+1.92}\,\mathrm{MeV}$, $F_8 = 110.31_{-0.94}^{+0.97}\,\mathrm{MeV}$, $\theta_0 = 0.30_{-1.74}^{+1.78\circ}$, $\theta_8 = -22.55_{-1.80}^{+1.92\circ}$, $m_s/\hat m = 34.49(78)$, $\theta_{\mathrm{LO}}^{\mathrm{rec}} = (-24.67_{-0.65}^{+0.62})^\circ$.
  - NNLO II: $m_K = 498.04_{-1.83}^{+1.89}\,\mathrm{MeV}$, $m_\eta = 552.31_{-4.62}^{+4.56}\,\mathrm{MeV}$, $m_{\eta'} = 891.54_{-7.09}^{+7.06}\,\mathrm{MeV}$, $\mathcal{F}_0 = 107.19_{-1.65}^{+1.69}\,\mathrm{MeV}$, $F_8 = 112.93_{-1.20}^{+1.22}\,\mathrm{MeV}$, $\theta_0 = -3.33_{-1.96}^{+1.93\circ}$, $\theta_8 = -23.91_{-2.07}^{+2.11\circ}$, $m_s/\hat m = 29.43_{-1.78}^{+1.60}$, $\theta_{\mathrm{LO}}^{\mathrm{rec}} = (-22.80_{-0.60}^{+0.65})^\circ$.
  - Note: for $m_{\eta'}^2$, NLO and NNLO contributions have opposite signs and large magnitudes ($\approx -70\%$ and $+52\%$ of LO in NNLO II), leaving $m_{\eta'}$ below the physical $957.78\,\mathrm{MeV}$.
- **Fitted two-photon widths** (Table VI, $\epsilon=\epsilon_{\mathrm{phys}}$ vs experimental inputs):
  - $\Gamma_{\pi^0\gamma\gamma}$: $7.852(117)\,\mathrm{eV}$ (I), $7.820(117)\,\mathrm{eV}$ (II) vs exp. $7.716(119)\,\mathrm{eV}$.
  - $\Gamma_{\eta\gamma\gamma}$: $0.429(17)\,\mathrm{keV}$ (I), $0.458(17)\,\mathrm{keV}$ (II) vs exp. $0.515(18)\,\mathrm{keV}$ (underestimated in both sets).
  - $\Gamma_{\eta'\gamma\gamma}$: $4.467(138)\,\mathrm{keV}$ (I), $4.415(139)\,\mathrm{keV}$ (II) vs exp. $4.340(140)\,\mathrm{keV}$.

# QCD-induced axion--photon coupling $C_{a\gamma}^{\mathrm{QCD}}$

Evaluating $C_{a\gamma}^{\mathrm{QCD}} = 8\pi^2 f_a F_{a\gamma^*\gamma}(0)$ (Eqs. (89)--(90)) yields the cumulative order-by-order results [@Li:2026xhe, Sec. IV.D, Eq. (91) (`eq:conclusion_axion_photon`), Table VII (`tab:axion_photon_orders`)]:

| Order | Input I ($\epsilon=0$) | Input I ($\epsilon_{\mathrm{phys}}$) | Input II ($\epsilon=0$) | Input II ($\epsilon_{\mathrm{phys}}$) |
|---|---|---|---|---|
| LO | $-1.5925$ | $-1.8777$ | $-1.5844$ | $-1.8430$ |
| LO + NLO | $-1.6501_{-0.0412}^{+0.0412}$ | $-1.9331_{-0.0366}^{+0.0365}$ | $-1.6614_{-0.0443}^{+0.0443}$ | $-1.9236_{-0.0312}^{+0.0311}$ |
| LO + NLO + NNLO | $-1.6465_{-0.0098}^{+0.0098}$ | $-1.9578_{-0.0138}^{+0.0138}$ | $-1.6465_{-0.0220}^{+0.0220}$ | $-1.9214_{-0.0315}^{+0.0314}$ |

Key findings noted by `Li:2026xhe` [@Li:2026xhe, Secs. IV.D, V]:
- **Final physical predictions** ($\epsilon=\epsilon_{\mathrm{phys}}$):
$$
g_{a\gamma\gamma}^{\mathrm{QCD}} = \frac{\alpha_{\mathrm{em}}}{2\pi f_a}\times
\begin{cases}
-1.9578_{-0.0138}^{+0.0138}, & \mathrm{NNLO\ I},\\
-1.9214_{-0.0315}^{+0.0314}, & \mathrm{NNLO\ II}.
\end{cases}
$$
- **Uncertainty caveat**: quoted errors are $\Delta\chi^2_{\mathrm{tot}}=1$ profile intervals from the odd-parity fit with the even-parity LECs held fixed and NDA priors imposed.
- **Isospin-breaking enhancement**: first-order strong isospin breaking increases $|C_{a\gamma}^{\mathrm{QCD}}|$ by $18.9\%$ (NNLO I) and $16.7\%$ (NNLO II) relative to the separately fitted $\epsilon=0$ solutions, driven predominantly by LO axion--meson mixing.
- **Higher-order convergence**: at $\epsilon=\epsilon_{\mathrm{phys}}$, the NLO shifts are $-0.0554$ (I) and $-0.0806$ (II), while the NNLO shifts are $-0.0247$ (I) and $+0.0023_{-0.0552}^{+0.0553}$ (II, reflecting a cancellation between individual NNLO terms).
- **Sensitivity near $E/N=2$**: although the two NNLO central values differ by only $\sim 2\%$, the near-cancellation $E/N + C_{a\gamma}^{\mathrm{QCD}}$ gives $0.0422$ (NNLO I) vs $0.0786$ (NNLO II), nearly a factor of two difference in $g_{a\gamma\gamma}$ at fixed $f_a$.
