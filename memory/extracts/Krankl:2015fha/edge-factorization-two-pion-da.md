---
title: Edge factorization with two-pion distribution amplitudes and B -> pi pi form factors
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Krankl:2015fha]
provenance: literature
---

Source: [@Krankl:2015fha] (arXiv:1505.04111), Section 4. Notation: $k_{12}=k_1+k_2$, $k_{12}^2=m_B^2s_{12}$, $\zeta=k_1^+/k_{12}^+=s_{13}/(1-s_{12})$ is the light-cone fraction of the $\pi^+$, $z$ is the fraction of $k_{12}^+$ carried by the quark.

# Factorization formula where $s_{ab}\ll1$ [@Krankl:2015fha, Eq. (`s23small`)]

$$
\langle\pi^a\pi^b\pi^c|\mathcal O_i|B\rangle_{s_{ab}\ll1}=T_c^I\otimes F^{B\to\pi^c}\otimes\Phi_{\pi^a\pi^b}+T_{ab}^I\otimes F^{B\to\pi^a\pi^b}\otimes\Phi_{\pi^c}+T^{II}\otimes\Phi_B\otimes\Phi_{\pi^c}\otimes\Phi_{\pi^a\pi^b}.
$$

The hard kernels are those of two-body decays; the pair $(ab)$ replaces one of the two final mesons. The new non-perturbative inputs are the two-pion light-cone distribution amplitude $\Phi_{\pi\pi}$ and the $B\to\pi\pi$ form factor $F^{B\to\pi\pi}$.

# Two-pion distribution amplitude [@Krankl:2015fha, Sec. 4]

- Definition at leading twist: $S^q_{\alpha\beta}(z,k_1,k_2)=\frac{k_{12}^+}{4\pi}\int dx^-e^{-iz(k_{12}^+x^-)/2}\langle\pi^+(k_1)\pi^-(k_2)|\bar q_\beta(x)[x,0]q_\alpha(0)|0\rangle_{x^+=x_\perp=0}$, with decomposition $S=\frac14\Phi_\parallel(z,\zeta,k_{12}^2)\slashed k_{12}+\Phi_\perp\,\sigma_{\mu\nu}k_1^\mu k_2^\nu$.
- Normalization of the isovector vector amplitude: $\int dz\,\Phi_\parallel^{I=1}(z,\zeta,s)=(2\zeta-1)F_\pi(s)$, with $F_\pi$ the timelike pion vector form factor; the isosinglet integral vanishes by $C$ parity and isospin. At leading order the kernel does not depend on $z$, so the amplitude depends only on $F_\pi(s)$ (as the two-body amplitude depends only on $f_\pi$).
- $F_\pi(s)$ in the timelike region is taken from the BaBar $e^+e^-\to\pi^+\pi^-(\gamma)$ data with a fit parametrization. Its absolute value is well measured; its phase is not, and this matters for CP asymmetries.

# $B\to\pi\pi$ form factor [@Krankl:2015fha, Sec. 4]

Only the timelike form factor $F_t(\zeta,s_{12})$ enters at this order. A light-cone sum rule relates it to $\Phi_\parallel$ (a tentative expression, Eq. (`QCDSR`), final form deferred to a later paper).

# Amplitude at small $s_{+-}$, leading order and leading twist [@Krankl:2015fha, Eq. (`eq:Aedge`)]

$$
\mathcal A\big|_{s_{+-}\ll1}=\frac{G_F}{\sqrt2}\Big[f_\pi m_\pi(a_1-a_4)F_t(\zeta,s_{+-})+m_B^2(a_2+a_4)(2\zeta-1)f_0(s_{+-})F_\pi(s_{+-})\Big],
$$

with $a_i$ combinations of Wilson coefficients. The two terms are the current-produced amplitudes. $F_\pi$ contains the resonance and rescattering effects, including a non-perturbative strong phase, in contrast to two-body decays where the strong phases are perturbative at leading power.

# Region of validity and quoted numbers [@Krankl:2015fha]

- Validity: $s_{ab}\ll1$, i.e. $k_{12}^2\ll m_B^2$ (two collinear pions with small invariant mass compared with $m_B^2$).
- Estimate of the integrated rate in a band around the $\rho$, $s_\rho^\pm=(m_\rho\pm n\Gamma_\rho)^2/m_B^2$: $\widehat{\rm BR}(B^+\to\rho\pi^+)\simeq2.4,3.0,3.2,3.3\times10^{-6}$ for $n=1,2,3,4$ (measured $8.3\pm1.2\times10^{-6}$). Extending the band beyond $m_\rho\pm4\Gamma_\rho$ changes little. The source calls this estimate crude.
- Other three-body modes (kaons) need $B\to K\pi$, $B\to KK$ form factors and $K\pi$, $KK$ distribution amplitudes.
