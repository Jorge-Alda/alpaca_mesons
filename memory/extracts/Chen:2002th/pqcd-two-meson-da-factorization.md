---
title: PQCD formalism for B -> h1 h2 h3 with two-meson distribution amplitudes, dominant region and endpoint smearing by the pair invariant mass
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chen:2002th]
provenance: literature
---

Source: [@Chen:2002th] (arXiv:hep-ph/0209043), TeX in `memory/sources/Chen:2002th/tex/b3kpp.tex`. Notation: $w^2=P^2$ invariant mass squared of the pair $h_1h_2$, $\eta=w^2/M_B^2$, $\zeta=P_1^+/P^+$, $P_T^2=\zeta(1-\zeta)w^2$ transverse momentum of each meson in the pair, $\bar\Lambda=M_B-m_b$ (dimensionful, GeV).

# Factorization formula and dominant region [@Chen:2002th]

- Amplitude: $\mathcal M=\Phi_B\otimes H\otimes\Phi_{h_1h_2}\otimes\Phi_{h_3}$, with a hard kernel $H$ containing a single hard gluon. A direct evaluation of kernels with two hard gluons is not practical, and that region is power suppressed.
- Dominant kinematic region: at least one pair of light mesons with invariant mass of order $\bar\Lambda M_B$ for non-resonant contributions and of order $\bar\Lambda^2$ for resonant ones; e.g. all three mesons carry momenta of order $M_B$ but two move almost parallel. In this region collinear factorization applies to the topology with one-meson emission (topology I), which has no end-point singularity. The region where all three pairs have invariant mass of order $M_B^2$ is power suppressed; it is the one calculable with two hard gluon exchanges.
- Power counting of the topologies (I: single-meson emission, B transition to the pair; II: two-meson emission, product of a heavy-to-light form factor and a timelike light-light form factor; IIs: scalar vertex; III: annihilation): $\mathcal M_{\rm I}:\mathcal M_{\rm II}:\mathcal M_{\rm IIs}:\mathcal M_{\rm III}=1:1:m_0/M_B:\bar\Lambda/M_B$ [@Chen:2002th, Eq. (`pow`)]. Topology I scales like $(\bar\Lambda M_B)^{-2}$ for non-resonant pairs; for resonant pairs the factor $(\bar\Lambda M_B)^{-1}$ of the pair is replaced by $\bar\Lambda^{-2}$.

# Endpoint smearing by the pair invariant mass [@Chen:2002th]

The kernels depend on $x_1zM_B^2+P_T^2$ and $zM_B^2+P_T^2$, e.g. $\mathcal F^{P(u)}_{e4}\propto\int dx_1dz\,\Phi_B(x_1)/(x_1zM_B^2+P_T^2)\cdot\{\dots/(zM_B^2+P_T^2)+\dots/(x_1M_B^2)\}$, with hard scales $t_e^{(1)}=\max[\sqrt zM_B,P_T]$, $t_e^{(2)}=\max[\sqrt{x_1}M_B,P_T]$. "The invariant mass of the two-pion system, proportional to $P_T$, smears the end-point singularities from $z\to0$": the collinear factorization formulas are well defined [@Chen:2002th]. The same statement is made in [@Chen:2004az].

# Rate and the whole range of $w^2$ [@Chen:2002th]

$\Gamma=\frac{G_F^2M_B^5}{512\pi^4}\int_0^1d\eta\,(1-\eta)\int_0^1d\zeta\,|\mathcal M|^2$: the integral runs over the whole range of $\eta$, with no cut in $w^2$; the large-$w^2$ behaviour is controlled by the form factors below.

# Two-meson distribution amplitudes and form factors [@Chen:2002th]

- Leading Gegenbauer term: $\Phi_{v,t}=\frac{3F_{\pi,t}(w^2)}{\sqrt{2N_c}}z(1-z)(2\zeta-1)$, $\Phi_s=\frac{3F_s(w^2)}{\sqrt{2N_c}}z(1-z)$, with timelike form factors $F_{\pi,s,t}(0)=1$ (the $z$ dependence of $\Phi_s$ is an assumption). The distribution amplitudes are related to those of single pions through $\gamma\gamma^*\to\pi^+\pi^-$ at large $w^2$.
- PQCD power behaviour at large $w$: $F_\pi(w^2)\sim1/w^2$, $F_{s,t}/F_\pi\sim m_0/w$; twist-3 terms are down by $m_0/M_B$.
- Non-resonant parametrization for the whole range of $w^2$, Eq. (`non`): $F_\pi^{(nr)}(w^2)=\dfrac{m^2}{w^2+m^2}$, $F^{(nr)}_{s,t}(w^2)=\dfrac{m_0m^2}{w^3+m_0m^2}$, with $m=1$ GeV fixed by $M_{J/\psi}^2|F_\pi(M_{J/\psi}^2)|^2\sim0.9$ GeV$^2$.
- Resonant parametrization, Eq. (`res`): $F^{(r)}(w^2)=\dfrac{M_V^2}{\sqrt{(w^2-M_V^2)^2+\Gamma_V^2w^2}}-\dfrac{M_V^2}{w^2+M_V^2}$, which vanishes at $w=0$ and falls as $1/w^4$.
- Numbers for $B^+\to K^+\pi^+\pi^-$ ($m_0=1.4$ GeV for the pion and $1.7$ GeV for the kaon, $\phi_3=90^\circ$): non-resonant branching ratio $0.61\times10^{-6}$; through $\rho(770)K^+$ $1.8\times10^{-6}$ and through $f_0(980)K^+$ $13.2\times10^{-6}$ ($\Gamma_{f_0}=50$ MeV; $10.5\times10^{-6}$ for $60$ MeV).
- Non-factorizable contributions are suppressed by $\ln^{-1}(M_B/\bar\Lambda)$; topology III is $O(\bar\Lambda/M_B)$.
