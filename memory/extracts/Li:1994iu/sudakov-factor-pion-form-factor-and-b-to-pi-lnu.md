---
title: Sudakov factor in the modified hard-scattering approach, perturbative-fraction criterion, and matching to soft-pion theorems in B -> pi l nu
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Li:1994iu, Li:1992nu, Botts:1989kf]
provenance: literature
---

Source: [@Li:1994iu] (arXiv:hep-ph/9411308), TeX in `memory/sources/Li:1994iu/tex/9411308.tex`, Sections 2, 4, 5. This paper reviews the pion form factor result of [@Li:1992nu] and the Sudakov resummation of [@Botts:1989kf]; the latter two (not on arXiv) could not be read, so their formulas are quoted here only as reproduced in [@Li:1994iu]. Notation: $b$ conjugate to the parton transverse momentum $\mathbf k_T$ (the separation of the two valence quarks), $\Lambda\equiv\Lambda_{\rm QCD}$.

# Modified factorization formula for the pion form factor [@Li:1994iu, Eqs. (15), (16), (9)]

$$
F_\pi(Q^2)=16\pi C_F\int_0^1dx_1dx_2\,\phi(x_1)\phi(x_2)\int_0^\infty b\,db\,\alpha_s(t)K_0(\sqrt{x_1x_2}\,Qb)\,e^{-S(x_1,x_2,b,Q)},\qquad t=\max(\sqrt{x_1x_2}Q,1/b),
$$
$$
S=\sum_{i=1}^2\big[s(x_i,b,Q)+s(1-x_i,b,Q)\big]-\frac2{\beta_1}\ln\frac{\hat t}{\hat b},\qquad \hat q=\ln\frac{\xi Q}{\sqrt2\Lambda},\ \hat b=\ln\frac1{b\Lambda},\ \hat t=\ln\frac t\Lambda,\ \beta_1=\frac{33-2n_f}{12}.
$$

- $K_0$ is the Fourier transform of the gluon propagator to $b$ space; $s(\xi,b,Q)$ collects the double logarithms (leading and next-to-leading, Eq. (`sss`), with $A^{(1)}=4/3$). The factor $e^{-S}$ is the Sudakov factor.
- Behaviour: $S$ falls strongly at large $b$ and the Sudakov factor vanishes for $b>1/\Lambda$, which cuts the integration without a phenomenological parameter. For small $b$ the formula reduces to the collinear one ($b\to0$ limit). If $b$ is small, $\alpha_s(t)$ is small whatever the $x_i$; if $b$ is large and $x_1x_2Q^2$ small ($\alpha_s$ large), the Sudakov factor suppresses the region, which makes the perturbative calculation relatively self-consistent [@Li:1994iu].

# Perturbative-fraction criterion and matching to the soft region in $B\to\pi\ell\nu$ [@Li:1994iu, Sec. 4]

- Form factors $f_{1,2}(\eta)$ of $B\to\pi\ell\nu$ ($\eta$ the energy fraction of the pion) are computed with Sudakov factors and an upper cut $b_c$ on both $b$ integrals. The perturbative region is defined by $\alpha_s(1/b_c)<1$, i.e. $b_c<0.5/\Lambda$.
- Fraction of the contribution from this region: about $50\%$ at $\eta=0.3$, $55\%$ at $\eta=0.4$, $70\%$ at $\eta=1$. The calculation is accepted as reliable for $\eta\ge0.3$ (criterion from the pion form factor analysis [@Li:1992nu]).
- For small $\eta$ the soft-pion limit from heavy-quark effective theory is used: $\lim_{\eta\to0}f_2\approx\frac{2f_{B^*}}{\eta f_\pi}g_{BB^*\pi}$, and $\lim_{\eta\to0}R(\eta)=\frac{G_F^2m^5\eta}{192\pi^3}\frac{f_{B^*}^2}{f_\pi^2}g_{BB^*\pi}^2$, linear in $\eta$. With $\eta=0.3$, $f_{B^*}\approx1.1f_B$, $g_{BB^*\pi}\approx0.75$ this gives $f_2=9.5$, close to the PQCD value at $\eta=0.3$.
- Matching prescription: extrapolate the soft-pion result to intermediate $\eta$ and observe "a fair match between the soft pion and PQCD predictions around $\eta=0.3$". Modified PQCD is successful at large $\eta$ and worsens quickly in the soft-pion limit; the soft-pion technique overestimates in the perturbative region.
- Total rate by splitting at $\eta=0.3$: soft-pion formula for $\eta<0.3$ and PQCD for $\eta>0.3$: $0.6\times10^{-11}|V_{ub}|^2$ GeV from the soft-pion side and $1.9\times10^{-11}|V_{ub}|^2$ or $0.7\times10^{-11}|V_{ub}|^2$ GeV from the PQCD side (two $B$ wave-function models); total $2.5$ or $1.3\times10^{-11}|V_{ub}|^2$ GeV [@Li:1994iu]. This is an explicit example of a sharp split with a stated fraction per side.
- Saddle point of the Sudakov factor at $1/b_1=10\Lambda$ ($\Lambda=0.1$ GeV) or $6\Lambda$ ($\Lambda=0.2$ GeV): the hard gluon is off shell by roughly $8\Lambda m_b$ [@Li:1994iu].
