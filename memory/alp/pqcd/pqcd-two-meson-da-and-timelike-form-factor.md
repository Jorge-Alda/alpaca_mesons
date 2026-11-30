---
title: Two-meson distribution amplitude and timelike form factor as the description of the Dalitz-plot edge
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Krankl:2015fha, Klein:2017xti, Chen:2002th, Wang:2014ira]
provenance: literature
---

Notation: $s$ or $w^2$ is the invariant mass squared of the pair $(P_iP_j)$; $z$ is the fraction of the pair momentum carried by the quark; $\zeta$ is the light-cone fraction of one meson of the pair; $N_c=3$. $F_\pi$ is the timelike pion vector form factor.

# Statements in the sources

- **Definition and normalization.** The leading-twist two-pion distribution amplitude $\Phi_\parallel(z,\zeta,s)$ is the matrix element $\langle\pi^+\pi^-|\bar q\,[x,0]\,q|0\rangle$ on the light cone. Its isovector part is normalized as $\int dz\,\Phi_\parallel^{I=1}(z,\zeta,s)=(2\zeta-1)F_\pi(s)$. At leading order the hard kernel does not depend on $z$, so the amplitude depends on $F_\pi(s)$ only, as the two-body amplitude depends on $f_\pi$ only [Krankl:2015fha, Sec. 4].
- **Amplitude at small $s_{+-}$** (leading order in $\alpha_s$, leading twist) [Krankl:2015fha, Eq. (`eq:Aedge`)]:
$$
\mathcal A\big|_{s_{+-}\ll1}=\frac{G_F}{\sqrt2}\Big[f_\pi m_\pi(a_1-a_4)F_t(\zeta,s_{+-})+m_B^2(a_2+a_4)(2\zeta-1)f_0(s_{+-})F_\pi(s_{+-})\Big],
$$
with $a_i$ combinations of Wilson coefficients, $f_0$ the $B\to\pi$ form factor and $F_t$ the $B\to\pi\pi$ form factor. The same expression is used over the whole plot in [Klein:2017xti, Eq. (`eq:ampli`)], without a cut in $s_{ij}$ and without matching to a central-region formula. The authors state that it can only be expected to work where the final-state interaction of the opposite-sign pair dominates [Klein:2017xti, Sec. 5].
- **Form factor input.** $F_\pi(s)$ is taken from the BaBar $e^+e^-\to\pi^+\pi^-(\gamma)$ data with a fit parametrization. The modulus is well measured up to $s\sim3.5$ GeV$^2$; the phase is not [Krankl:2015fha, Sec. 4; Klein:2017xti, Sec. 3].
- **Form-factor shape for the whole range of $s$** [Chen:2002th, Eq. (`non`)] (the same form with Watson phases $e^{i\delta}$ in [Wang:2014ira]):
$$
F_\pi^{(nr)}(w^2)=\frac{m^2}{w^2+m^2},\qquad F^{(nr)}_{s,t}(w^2)=\frac{m_0m^2}{w^3+m_0m^2},
$$
with $F(0)=1$. The parameter $m=1$ GeV is fixed by $M_{J/\psi}^2|F_\pi(M_{J/\psi}^2)|^2\sim0.9$ GeV$^2$ [Chen:2002th]; [Wang:2014ira] states that it also agrees with low-energy data for $\omega<1$ GeV and with a next-to-leading-order PQCD result for the timelike pion form factor. The chiral-enhancement mass is $m_0=1.4$ GeV for the pion and $1.7$ GeV for the kaon in [Chen:2002th]. The large-$w^2$ power behaviour is $F_\pi\sim1/w^2$ and $F_{s,t}/F_\pi\sim m_0/w$.
- **Resonant shape** [Chen:2002th, Eq. (`res`)]: $F^{(r)}(w^2)=M_V^2/\sqrt{(w^2-M_V^2)^2+\Gamma_V^2w^2}-M_V^2/(w^2+M_V^2)$, which vanishes at $w=0$ and falls as $1/w^4$.
- **Region of use.** In [Chen:2002th] the integral over the pair mass runs over the whole range, $\Gamma\propto\int_0^1d\eta\,(1-\eta)\int_0^1d\zeta\,|\mathcal M|^2$, with $\eta=w^2/M_B^2$ and no cut in $w^2$. In [Wang:2014ira] the localized region is $m^2_{\pi^+\pi^-\,\rm low}<0.4$ GeV$^2$, quoted as an example without a derivation of a validity cut. In [Krankl:2015fha] the validity condition is $s_{ab}\ll1$. A rate estimate for $B^+\to\rho\pi^+$ from a band $m_\rho\pm n\Gamma_\rho$ gives $2.4$ to $3.3\times10^{-6}$ against $8.3\pm1.2\times10^{-6}$ measured, which the source calls crude [Krankl:2015fha, Sec. 4].
- **Smearing of the end-point singularity.** In [Chen:2002th] the kernels depend on $x_1zM_B^2+P_T^2$ and $zM_B^2+P_T^2$, with $P_T^2=\zeta(1-\zeta)w^2$; the pair invariant mass smears the end-point singularity at $z\to0$.

# Interpretation for $a\to3P$ (not a source statement)

- The ALP edge description would be $\mathcal M(a\to P_kP_{ij})\,F_{P_iP_j}(s_{ij})$ at small $s_{ij}$. This is a transfer of the $B$-decay structure; none of the sources treats an ALP decay.
- The form factor in the sources is sourced for $\pi\pi$ (vector and scalar). A sourced form factor for $K\bar K$ or $\eta\pi$ pairs is not among the records read here; those pairs are unavailable until a source is added.
- The $1/s_{ij}$ pole of the ALP amplitude would be replaced by $F(s_{ij})$ times a two-body amplitude; the factor $m^2/(s+m^2)$ is a shape fitted to the $J/\psi$ datum above, with $m=1$ GeV, and is not derived for the ALP.
- Related records: [pqcd-b-decay-dalitz-edge-divergence-and-matching.md](pqcd-b-decay-dalitz-edge-divergence-and-matching.md).
