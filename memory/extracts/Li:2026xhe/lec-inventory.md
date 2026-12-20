---
title: Complete even- and odd-parity LEC inventory in Li:2026xhe
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Li:2026xhe, Bali:2021qem, Adlarson:2016hpp, NA60:2016nad]
provenance: literature
---

# Renormalization scale and determination strategy

All renormalized LECs in `Li:2026xhe` (`memory/sources/Li:2026xhe/draft.tex`) are evaluated at renormalization scale $\mu = 770\,\mathrm{MeV}$ with fixed LO $U(1)_A$ singlet mass parameter $M_0 = 820\,\mathrm{MeV}$ [@Li:2026xhe, Sec. III.C].

- **Even-parity LECs**: determined by a joint 12-parameter fit (5 parameters at NLO) to lattice-QCD data ($m_\pi^2 \le 0.25\,\mathrm{GeV}^2$, including `Bali:2021qem` for $m_{\eta,\eta'}$, plus ETMC, UKQCD, RBC/UKQCD, HSC, and BMW data for $m_\eta, m_{\eta'}, \bar\theta_{qs}, F_q/F_\pi, F_s/F_K, F_\pi, F_K, m_K, F_K/F_\pi$) combined with physical $m_\eta, m_{\eta'}$ ($1\%$ assigned error), $F_\pi=92.07(80)\,\mathrm{MeV}$, $F_K=110.10(2.10)\,\mathrm{MeV}$, and phenomenological inputs for $\mathcal{F}_0, F_8, \theta_0, \theta_8, m_s/\hat m$ (Table II) [@Li:2026xhe, Sec. III.C]. No resonance saturation is used for the fitted $\mathcal{O}(p^4)$ LECs; the five $\mathcal{O}(N_C p^6)$ couplings $C_i$ have their relative ratios fixed from two prior literature resonance/fit sets (Eq. (69)) multiplied by a single fitted normalization $\alpha$.
- **Odd-parity LECs**: with the even-parity LECs held fixed at NNLO I or NNLO II, six odd-parity parameters are fitted to low-energy singly virtual TFF data (including `Adlarson:2016hpp` and `NA60:2016nad` for $\eta$, plus A2/NA62 for $\pi^0$ and L3/BESIII for $\eta'$) and $\Gamma(\pi^0/\eta/\eta'\to\gamma\gamma)$, regularized by zero-centered Gaussian NDA priors [@Li:2026xhe, Sec. IV.C, Eq. (88) (`eq:tff_fit_nda`)]:
$$
\sigma_j^{\mathrm{NDA}} = (16\pi^2)^{-1} \quad (\text{for }\tilde L_2+2\tilde L_3), \qquad
\sigma_j^{\mathrm{NDA}} = (16\pi^2\Lambda_\chi^2)^{-1} \quad (\text{for the five }\mathcal{O}(p^6)\text{ LECs}),
$$
with $\Lambda_\chi = 4\pi F_\pi$ and $F_\pi = 92.28\,\mathrm{MeV}$. Uncertainties are single-parameter $\Delta\chi^2=1$ profile intervals (not rescaled by $\chi^2/\mathrm{dof}$).

# Even-parity LECs (quadratic mixing, masses, decay constants)

From [@Li:2026xhe, Eqs. (4), (14)--(18), (69), Table I (`tab:lattice_lecs`), Appendix A]:

| Parameter | Chiral/$\delta$ order | Role in axion--meson quadratic sector | NLO | NNLO I | NNLO II |
|---|---|---|---|---|---|
| $F_0\,[\mathrm{MeV}]$ | LO ($\delta^0$) | Chiral-limit decay-constant normalization | $94.04_{-0.40}^{+0.40}$ | $94.59_{-1.91}^{+1.94}$ | $91.48_{-2.01}^{+2.05}$ |
| $M_0\,[\mathrm{MeV}]$ | LO ($\delta^0$) | Leading $U(1)_A$ singlet mass ($\frac{F_0^2}{12}M_0^2 X^2$) | $820$ (fixed) | $820$ (fixed) | $820$ (fixed) |
| $10^3 L_5$ | NLO ($\delta^1$, $N_C p^4$) | Kinetic $\mathcal{K}_A$ ($u_\mu u^\mu\chi_+$), $F_P$, mass re-expression | $1.530_{-0.022}^{+0.022}$ | $1.634_{-0.140}^{+0.139}$ | $1.104_{-0.148}^{+0.154}$ |
| $10^3 L_8$ | NLO ($\delta^1$, $N_C p^4$) | Mass $\mathcal{M}_A^2$ ($\chi_+^2+\chi_-^2$), mass re-expression | $0.734_{-0.018}^{+0.018}$ | $0.362_{-0.043}^{+0.045}$ | $0.342_{-0.058}^{+0.070}$ |
| $\Lambda_1$ | NLO ($\delta^1$, $p^2$) | Singlet/axion kinetic mixing ($-\frac{F_0^2}{12}\Lambda_1 D_\mu X D^\mu X$) | $-0.181_{-0.018}^{+0.018}$ | $0.114_{-0.058}^{+0.060}$ | $0.233_{-0.068}^{+0.071}$ |
| $\Lambda_2$ | NLO ($\delta^1$, $p^2$) | Singlet/axion mass mixing ($-\frac{F_0^2}{12}\Lambda_2 X\langle\chi_-\rangle$) | $-0.038_{-0.030}^{+0.030}$ | $-0.302_{-0.122}^{+0.131}$ | $-0.537_{-0.144}^{+0.145}$ |
| $10^3 L_4$ | NNLO ($\delta^2$, $p^4$) | Double-trace kinetic $\mathcal{K}_A$ ($\langle u_\mu u^\mu\rangle\langle\chi_+\rangle$) | --- | $-0.651_{-0.089}^{+0.085}$ | $-0.478_{-0.089}^{+0.083}$ |
| $10^3 L_6$ | NNLO ($\delta^2$, $p^4$) | Double-trace mass $\mathcal{M}_A^2$ ($\langle\chi_+\rangle^2$) | --- | $-0.229_{-0.054}^{+0.050}$ | $-0.248_{-0.051}^{+0.047}$ |
| $10^3 L_7$ | NNLO ($\delta^2$, $p^4$) | Double-trace mass $\mathcal{M}_A^2$ ($\langle\chi_-\rangle^2$, $\eta$--$\eta'$ & $\pi^0$--$\eta^{(\prime)}$) | --- | $0.565_{-0.091}^{+0.095}$ | $0.185_{-0.139}^{+0.133}$ |
| $10^3 L_{18}$ | NNLO ($\delta^2$, $p^4$) | Singlet kinetic mixing $\mathcal{K}_A$ ($\langle u_\mu\rangle\langle u^\mu\chi_+\rangle$) | --- | $0.633_{-0.135}^{+0.136}$ | $0.049_{-0.154}^{+0.160}$ |
| $10^3 L_{25}$ | NNLO ($\delta^2$, $p^4$) | Singlet/axion mass mixing $\mathcal{M}_A^2$ ($X\langle\chi_+\chi_-\rangle$) | --- | $-0.177_{-0.069}^{+0.071}$ | $-0.200_{-0.072}^{+0.073}$ |
| $10^3 v_2^{(2)}$ | NNLO ($\delta^2$, $N_C^{-1}p^2$) | Singlet/axion mass mixing ($\frac{F_0^2}{4}v_2^{(2)}X^2\langle\chi_+\rangle$) | --- | $-12.860_{-10.154}^{+10.091}$ | $2.433_{-11.609}^{+12.145}$ |
| $\alpha$ (for $C_i$) | NNLO ($\delta^2$, $N_C p^6$) | Common scale of $(C_{12},C_{14},C_{17},C_{19},C_{31})$ in Eq. (69) | --- | $0.089_{-0.123}^{+0.123}$ | $-0.460_{-0.140}^{+0.142}$ |
| $L_{46}, L_{53}$ | NNLO ($\delta^2$, $p^4$) | Direct $D_\mu\Theta$ axion--meson kinetic mixing ($\mathcal{S}_{\pi,\eta,\eta'}\propto L_{46}+L_{53}$ in App. A.2) | --- | **not fitted / not quoted** | **not fitted / not quoted** |

The five $\mathcal{O}(N_C p^6)$ even-parity LECs are parameterized as [@Li:2026xhe, Eq. (69) (`eq:fit_ci_schemes`)]:
$$
(C_{12}, C_{14}, C_{17}, C_{19}, C_{31}) = \alpha\times 10^{-3}\,\mathrm{GeV}^{-2}\times
\begin{cases}
(-0.34,\,-0.87,\,0.17,\,-0.27,\,-0.46), & \mathrm{NNLO\ I},\\
(-0.34,\,-0.83,\,0.01,\,-0.48,\,-0.63), & \mathrm{NNLO\ II},
\end{cases}
$$
with roles: $C_{12}$ generates the NNLO four-derivative matrix $\mathcal{C}_A$ ($\delta'\propto 32C_{12}/F_0^2$, App. A.1); $(C_{14}+C_{17})$ enters the kinetic matrix $\mathcal{K}_A$ (App. A.2); and $(3C_{19}+2C_{31})$ enters the mass matrix $\mathcal{M}_A^2$ (App. A.3). Fit qualities are $\chi^2/\mathrm{dof} = 351.71/148 = 2.38$ (NLO), $294.30/141 = 2.09$ (NNLO I), and $284.90/141 = 2.02$ (NNLO II).

Note on $L_{46}$ and $L_{53}$: they enter Eq. (17) ($L_{46}D_\mu\Theta\langle u^\mu\chi_+\rangle + i L_{53} D^\mu D_\mu\Theta\langle\chi_-\rangle$) and appear exclusively in the NNLO axion--meson kinetic mixing shifts $\mathcal{S}_\pi, \mathcal{S}_\eta, \mathcal{S}_{\eta'}$ (Appendix A.2) as the combination $L_{46}+L_{53}$. They do not enter purely mesonic observables, are absent from Table I, and have no numerical values quoted in `Li:2026xhe` (where $C_{a\gamma}^{\mathrm{QCD}}$ is evaluated at $m_a^2\to 0$).

# Odd-intrinsic-parity LECs (vertices and linear TFF slopes)

`Li:2026xhe` uses the $U(3)$ ChPT odd-parity operator notation of Eqs. (23)--(25) rather than the $SU(3)$ $C_i^W$ numbering. From [@Li:2026xhe, Eqs. (23)--(25), (75)--(78), Table V (`tab:tff_fit_lecs`)]:

| Parameter | Chiral/$\delta$ order | Units | Role in $F_{P\gamma^*\gamma^*}(q_1^2,q_2^2)$ | Input I ($\epsilon=0$) | Input I ($\epsilon_{\mathrm{phys}}$) | Input II ($\epsilon=0$) | Input II ($\epsilon_{\mathrm{phys}}$) |
|---|---|---|---|---|---|---|---|
| $10^3 L_8^{6,\epsilon}$ | NLO ($\delta^2$, $N_C p^6$) | $\mathrm{GeV}^{-2}$ | Quark-mass $(0,0)$ vertex ($\pi^0,\eta_8,\eta_0$) | $-0.305_{-0.125}^{+0.126}$ | $-0.188_{-0.175}^{+0.176}$ | $-0.321_{-0.122}^{+0.122}$ | $-0.230_{-0.225}^{+0.224}$ |
| $10^3 L_{19}^{6,\epsilon}$ | NLO ($\delta^2$, $N_C p^6$) | $\mathrm{GeV}^{-2}$ | Universal linear $(q_1^2+q_2^2)$ slope ($\pi^0,\eta_8,\eta_0$) | $-1.448_{-0.052}^{+0.052}$ | $-1.450_{-0.052}^{+0.052}$ | $-1.284_{-0.044}^{+0.044}$ | $-1.289_{-0.044}^{+0.044}$ |
| $10^3(\tilde L_2+2\tilde L_3)$ | NLO ($\delta^2$, $p^4$) | $1$ | Singlet $\eta_0$ & direct $a\gamma\gamma$ $(0,0)$ vertex | $0.350_{-5.066}^{+5.066}$ | $0.441_{-4.881}^{+4.886}$ | $0.208_{-5.038}^{+5.038}$ | $0.172_{-5.018}^{+5.019}$ |
| $10^3 L_9^{6,\epsilon}$ | NNLO ($\delta^3$, $p^6$) | $\mathrm{GeV}^{-2}$ | Double-trace quark-mass $(0,0)$ vertex ($\pi^0[\epsilon],\eta_8,\eta_0$) | $-0.003_{-0.022}^{+0.022}$ | $-0.021_{-0.026}^{+0.026}$ | $0.015_{-0.031}^{+0.031}$ | $0.003_{-0.024}^{+0.024}$ |
| $10^3 L_{239}$ | NNLO ($\delta^3$, $p^6$) | $\mathrm{GeV}^{-2}$ | Singlet $\eta_0$ linear $(q_1^2+q_2^2)$ slope | $-3.724_{-0.259}^{+0.260}$ | $-3.725_{-0.260}^{+0.261}$ | $-2.633_{-0.206}^{+0.207}$ | $-2.651_{-0.207}^{+0.208}$ |
| $10^3 \Lambda_{442}$ | NNLO ($\delta^3$, $p^6$) | $\mathrm{GeV}^{-2}$ | Singlet $\eta_0$ & direct $a\gamma\gamma$ quark-mass $(0,0)$ vertex | $0.346_{-2.828}^{+2.828}$ | $0.325_{-2.794}^{+2.790}$ | $0.203_{-2.853}^{+2.853}$ | $0.220_{-2.908}^{+2.906}$ |
| $L_3^{6,\epsilon}$ | NLO ($\delta^2$, $N_C p^6$) | $\mathrm{GeV}^{-2}$ | In Eq. (24); absent from neutral $P\gamma^*\gamma^*$ Eqs. (75)--(78) | --- | --- | --- | --- |
| $L_{237}, L_{238}, L_{258}$ | NNLO ($\delta^3$, $p^6$) | $\mathrm{GeV}^{-2}$ | In Eq. (25); vanish for EM since $\langle f_+^{\mu\nu}\rangle=0$ | --- | --- | --- | --- |
| $\mathcal{O}(N_C p^8)$ LECs | NNLO ($\delta^3$, $N_C p^8$) | $\mathrm{GeV}^{-4}$ | Would supply local $(q_1^2)^2+(q_2^2)^2$ and $q_1^2 q_2^2$ terms | **neglected** | **neglected** | **neglected** | **neglected** |

Fit statistics in Table V ($\mathrm{dof}=173$ nominal augmented count): $\chi^2_{\mathrm{tot}}/\mathrm{dof} = 238.03/173=1.38$ (Input I, $\epsilon=0$), $245.19/173=1.42$ (Input I, $\epsilon_{\mathrm{phys}}$), $199.03/173=1.15$ (Input II, $\epsilon=0$), and $203.27/173=1.17$ (Input II, $\epsilon_{\mathrm{phys}}$), with $\chi^2_{\mathrm{NDA}} \in [0.39, 0.73]$ in all four fits.
