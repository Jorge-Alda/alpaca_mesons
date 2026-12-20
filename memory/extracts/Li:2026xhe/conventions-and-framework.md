---
title: Large-Nc U(3) ChPT framework and conventions in Li:2026xhe
status: literature
created: 2026-12-20
updated: 2026-12-20
bibtex_keys: [Li:2026xhe, Herrera-Siklody:1996tqr, Kaiser:2000gs]
provenance: literature
---

# Flavor group, dynamical $\eta'$, and $\delta$-expansion

The auditable source is `memory/sources/Li:2026xhe/draft.tex`. `Li:2026xhe` works in **large-$N_C$ $U(3)$ ChPT** (`Herrera-Siklody:1996tqr`, `Kaiser:2000gs`), retaining the pseudoscalar singlet $\eta_0$ (and hence $\eta'$) as an explicit dynamical degree of freedom alongside the octet $(\pi, K, \eta_8)$ [@Li:2026xhe, Sec. II, Eqs. (3)--(9)].

The simultaneous chiral and $1/N_C$ expansion is organized by a single small parameter $\delta$ [@Li:2026xhe, Eqs. (10)--(12) (`eq:delta_counting`, `eq:combined_counting`)]:
$$
p \sim \mathcal{O}(\sqrt{\delta}), \qquad m_q \sim \mathcal{O}(\delta), \qquad \frac{1}{N_C} \sim \mathcal{O}(\delta),
\qquad F_0 \sim \mathcal{O}(\sqrt{N_C}), \qquad B \sim \mathcal{O}(N_C^0).
$$
An operator of standard chiral dimension $D_p$ has $\delta$-order
$$
D_\delta = \frac{D_p}{2} + D_{N_C^{-1}}, \qquad D_{N_C^{-1}} = -2 + N_{\mathrm{tr}} + N_\theta,
$$
where $N_{\mathrm{tr}}$ is the number of flavor traces (including implicit traces) and $N_\theta$ counts powers of $\psi+\Theta$ and derivatives of $\Theta$ ($\psi+\Theta\sim\mathcal{O}(1)$, $D_\mu\Theta\sim\mathcal{O}(\sqrt{\delta})$). Each additional meson loop raises the order by $\mathcal{O}(\delta^2)$; consequently, one-loop corrections first enter at **NNLO** ($\mathcal{O}(\delta^2)$ in the even sector, $\mathcal{O}(\delta^3)$ in the odd sector), and two-loop diagrams do not enter through NNLO [@Li:2026xhe, Sec. II].

Strong isospin breaking is included to first order in $\epsilon = B(m_u - m_d)$, with $\epsilon_{\mathrm{phys}} = -5.1608\times 10^{-3}\,\mathrm{GeV}^2$ [@Li:2026xhe, Secs. III.A, IV.C].

# Axion Lagrangian and chiral basis

`Li:2026xhe` starts from the purely gluophilic QCD axion Lagrangian [@Li:2026xhe, Eq. (1) (`eq:axion_qcd`)]:
$$
\mathcal{L}_a^{\mathrm{QCD}} = \frac{1}{2}\partial_\mu a\,\partial^\mu a - \frac{1}{2}m_{a,0}^2 a^2 - \frac{a}{f_a}\frac{\alpha_s}{8\pi} G_{\mu\nu}^A \widetilde G^{A\mu\nu},
$$
with $m_{a,0}=0$ for the minimal QCD axion (and no tree-level quark or electromagnetic couplings in the QCD-induced piece). Rather than removing $a G\widetilde G$ by a quark axial rotation, `Li:2026xhe` retains the gluonic coupling and matches it directly into the $U(3)$ singlet sector via $\theta\to\Theta=\theta+a/f_a$ [@Li:2026xhe, Eqs. (2)--(3) (`eq:theta_source`, `eq:X_definition`)]:
$$
X \equiv \log(\det U) + i\Theta = i(\psi + \Theta), \qquad \psi \equiv -i\log(\det U),
$$
setting the external source $\theta(x)\to 0$ in physical amplitudes so that $X = i(\psi + a/f_a)$.

# Chiral building blocks and normalizations

The nonet parameterization and building blocks are [@Li:2026xhe, Eqs. (4)--(9), (19), (26)--(27)]:
$$
U = u^2 = \exp\!\left(\frac{i\sqrt{2}\Phi}{F_0}\right), \qquad
u_\mu = i u^\dagger D_\mu U u^\dagger, \qquad
\chi_\pm = u^\dagger\chi u^\dagger \pm u\chi^\dagger u, \qquad
\chi = 2B(s+ip),
$$
$$
D_\mu U = \partial_\mu U - i(v_\mu + a_\mu)U + i U(v_\mu - a_\mu), \qquad
h_{\mu\nu} = \nabla_\mu u_\nu + \nabla_\nu u_\mu,
$$
with $\Phi_{11}=\frac{\pi^0}{\sqrt{2}}+\frac{\eta_8}{\sqrt{6}}+\frac{\eta_0}{\sqrt{3}}$, $\Phi_{22}=-\frac{\pi^0}{\sqrt{2}}+\frac{\eta_8}{\sqrt{6}}+\frac{\eta_0}{\sqrt{3}}$, $\Phi_{33}=-\frac{2\eta_8}{\sqrt{6}}+\frac{\eta_0}{\sqrt{3}}$, and $\Phi_{12}=\pi^+$, $\Phi_{13}=K^+$, $\Phi_{23}=K^0$. Throughout `Li:2026xhe`, the decay-constant normalization is kept as the chiral-limit parameter $F_0$ (not re-expanded in terms of $F_\pi$). The LO even-parity Lagrangian is [@Li:2026xhe, Eqs. (4)--(5) (`eq:LO`)]:
$$
\mathcal{L}_{\mathrm{even}}^{(0)} = \frac{F_0^2}{4}\langle u_\mu u^\mu\rangle + \frac{F_0^2}{4}\langle\chi_+\rangle + \frac{F_0^2}{12}M_0^2 X^2, \qquad M_0^2 = \frac{6\tau}{F_0^2}.
$$
For odd-parity operators, external electromagnetic fields are inserted via $r_\mu = l_\mu = -e Q A_\mu$, $Q = \mathrm{diag}(2/3,-1/3,-1/3)$ [@Li:2026xhe, Eq. (21)], with [@Li:2026xhe, Eqs. (26)--(27)]:
$$
R_{\mu\nu} = \partial_\mu r_\nu - \partial_\nu r_\mu - i[r_\mu,r_\nu], \qquad
L_{\mu\nu} = \partial_\mu l_\nu - \partial_\nu l_\mu - i[l_\mu,l_\nu],
$$
$$
G_{\mu\nu} = R_{\mu\nu}U + U L_{\mu\nu}, \qquad
H_{\mu\nu} = R_{\mu\nu}U - U L_{\mu\nu}, \qquad
f_\pm^{\mu\nu} = u L^{\mu\nu} u^\dagger \pm u^\dagger R^{\mu\nu} u, \qquad
(A)_\pm = u^\dagger A u^\dagger \pm u A^\dagger u.
$$

# Metric, Levi-Civita convention, and TFF / coupling normalizations

- **Metric**: $(+,-,-,-)$ [@Li:2026xhe, Eqs. (1), (4)].
- **Levi-Civita convention**: `Li:2026xhe` writes $\widetilde G^{A\mu\nu} = \frac{1}{2}\varepsilon^{\mu\nu\rho\sigma}G^A_{\rho\sigma}$ (after Eq. (1)), $\tilde R_{\mu\nu} = \frac{1}{2}\epsilon_{\mu\nu\alpha\beta}R^{\alpha\beta}$ and $\tilde L_{\mu\nu} = \frac{1}{2}\epsilon_{\mu\nu\alpha\beta}L^{\alpha\beta}$ (Eq. (27)), and the WZW one-meson two-photon term [@Li:2026xhe, Eq. (22) (`eq:WZW`)]:
$$
\mathcal{L}_{\mathrm{WZW}}^{(1)} = -\frac{\sqrt{2} N_C e^2}{8\pi^2 F_0}\epsilon^{\mu\nu\alpha\beta}\partial_\mu A_\nu \partial_\alpha A_\beta \langle Q^2\Phi\rangle.
$$
  Note: `Li:2026xhe` does **not** print an explicit numerical equation fixing $\epsilon^{0123}=+1$ vs $-1$ in `draft.tex`.
- **Two-photon amplitude and TFF normalization**: In the bare basis $b\in\{\pi^0,\eta_8,\eta_0,a\}$ (and analogously for physical states $P\in\{\pi^0,\eta,\eta',a\}$), [@Li:2026xhe, Eqs. (73)--(74), (86)--(87) (`eq:tff_bare_amplitude`, `eq:tff_bare_lo`, `eq:tff_normalized_definition`, `eq:tff_width_definition`)]:
$$
\mathcal{M}_b(q_1,q_2) = -i e^2 \mathcal{G}_b(q_1^2,q_2^2)\epsilon_{\mu\nu\alpha\beta}\varepsilon_1^{*\mu}\varepsilon_2^{*\nu} q_1^\alpha q_2^\beta,
\qquad
\boldsymbol{\mathcal{G}}^{(\delta=1)} = \frac{1}{4\pi^2 F_0}\left(1,\frac{1}{\sqrt{3}},2\sqrt{\frac{2}{3}},0\right)^T,
$$
$$
F_{P\gamma^*\gamma}(q^2) = F_{P\gamma^*\gamma^*}(q^2,0), \qquad
\widehat F_P(q^2) = \frac{F_{P\gamma^*\gamma}(q^2)}{F_{P\gamma^*\gamma}(0)}, \qquad
\Gamma(P\to\gamma\gamma) = \frac{\pi\alpha_{\mathrm{em}}^2 m_P^3}{4}|F_{P\gamma^*\gamma}(0)|^2.
$$
- **Axion--photon coupling normalization**: [@Li:2026xhe, Eqs. (89)--(90) (`eq:axion_photon_coupling`)]:
$$
g_{a\gamma\gamma} = \frac{\alpha_{\mathrm{em}}}{2\pi f_a}\left(\frac{E}{N} + C_{a\gamma}^{\mathrm{QCD}}\right), \qquad
g_{a\gamma\gamma}^{\mathrm{QCD}} = e^2 F_{a\gamma^*\gamma}(0) = \frac{\alpha_{\mathrm{em}}}{2\pi f_a}C_{a\gamma}^{\mathrm{QCD}}, \qquad
C_{a\gamma}^{\mathrm{QCD}} = 8\pi^2 f_a F_{a\gamma^*\gamma}(0).
$$

# Kinematic domain

- Even-parity lattice-QCD fit: $m_\pi^2 \le 0.25\,\mathrm{GeV}^2$ at fixed physical strange-quark mass trajectory [@Li:2026xhe, Secs. III.B--III.C, Eq. (67)].
- Odd-parity TFF fit: low-energy singly virtual data restricted to the $\pi^0$ Dalitz region, timelike $\eta$ data with $q^2 \le (0.47\,\mathrm{GeV})^2$, and spacelike/timelike $\eta'$ data with $|q^2| \le 0.40\,\mathrm{GeV}^2$, plus on-shell $\Gamma(P\to\gamma\gamma)$ [@Li:2026xhe, Sec. IV.C].
- Axion--photon evaluation: real photons ($q_1^2=q_2^2=0$), leading $\mathcal{O}(1/f_a)$ term with $m_{a,0}=0$ and $m_a^2\to 0$ in its coefficient [@Li:2026xhe, Sec. IV.D].
