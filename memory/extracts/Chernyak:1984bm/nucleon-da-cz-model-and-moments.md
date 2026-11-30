---
title: Chernyak-Zhitnitsky model nucleon distribution amplitude, moments and the constant f_N
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chernyak:1984bm]
provenance: literature
---

Source: [@Chernyak:1984bm], Sec. 3, Eqs. (13)-(24), Tables 2-4 and Sec. 6, pages 57-65 (PDF pages 6-14). Eqs. (16), (20), (21), (24) and the first moments of Table 3 checked on page images. The first moments were additionally integrated numerically with $\varphi_{\rm as}=120x_1x_2x_3$ (read-only check, no script saved) and agree with Table 3 to the printed accuracy.

# Method

QCD sum rules for correlators of the leading-twist nucleon current $J^{(n_1)}_\lambda$ (isospin $1/2$, Eq. (11)) with three-quark operators carrying $n_i$ derivatives; the nucleon pole plus an "effective resonance" at $M_R\simeq1.5$ GeV; Borel window $1\lesssim M^2\lesssim2$ GeV$^2$ where nonperturbative terms are $10$-$40\%$ [@Chernyak:1984bm, Eqs. (12)-(15) and Sec. 3]. Vacuum inputs [Eq. (14)]: $\langle0|\tfrac{\alpha_s}{\pi}G^2|0\rangle=1.2\times10^{-2}$ GeV$^4$ and $\langle0|\sqrt{\alpha_s}\bar uu|0\rangle^2=1.8\times10^{-4}$ GeV$^6$. Mean duality interval $s_0\simeq2.5$-$3$ GeV$^2$; mean continuum contribution about $40\%$. The normalization scale of the moments is $\bar\mu^2\simeq1$-$1.5$ GeV$^2$ [Sec. 3, after Table 3]. The sum-rule coefficients of Tables 2 and 4 are not extracted.

# The constant $f_N$

- $|f_N|=(5.3\pm0.5)\times10^{-3}$ GeV$^2$ from the sum rules for $V^{(0,0,0)}$, $V^{(0,0,1)}$, $\varphi_N^{(0,0,0)}$ and Eq. (8) [@Chernyak:1984bm, Eq. (16)].
- Independent determination from the $T$ sum rule: $|f_N|=(5.2\pm0.6)\times10^{-3}$ GeV$^2$ [@Chernyak:1984bm, Eq. (24)].
- Earlier estimate from other sum rules: $(8\pm3)\times10^{-3}$ GeV$^2$, not in conflict [@Chernyak:1984bm, after Eq. (16)]. Using $|f_N|\simeq0.8\times10^{-2}$ GeV$^2$ with $\varphi_{\rm as}$ gives a neutron magnetic form factor two orders of magnitude too small and of the wrong sign [@Chernyak:1984bm, Sec. 4].

# Large-moment behaviour (duality)

At $\sum n_i\gg1$ the nucleon has its own duality interval; the moments behave as those of $\varphi_{\rm as}$, $|f_N|\langle\ldots\rangle\sim s_N^\infty\,\Gamma(n_1+2)\Gamma(n_2+2)\Gamma(n_3+2)/\Gamma(n_1+n_2+n_3+6)$ (Eq. (18)); therefore $V,A,T$ behave as $\varphi_{\rm as}$ at $x_i\to1$ [@Chernyak:1984bm, Eq. (18)].

# Model amplitude (two lowest Appell-polynomial orders) [@Chernyak:1984bm, Eqs. (19)-(21)]

At $\mu\simeq1$ GeV, with $\varphi_{\rm as}=120x_1x_2x_3$:
$$V=\varphi_{\rm as}\big[11.35(x_1^2+x_2^2)+8.82\,x_3^2-1.68\,x_3-2.94\big],\qquad A=\varphi_{\rm as}\big[6.72\,(x_2^2-x_1^2)\big],$$
$$\varphi_N=V-A=\varphi_{\rm as}\big[18.07\,x_1^2+4.63\,x_2^2+8.82\,x_3^2-1.68\,x_3-2.94\big],$$
$$T=\varphi_{\rm as}\big[13.44(x_1^2+x_2^2)+4.62\,x_3^2+0.84\,x_3-3.78\big].$$
Here quark 1 is the $u$ quark with spin parallel to the proton spin (see below).

First moments of the model (Table 3 of the source, model column; equal to the sum-rule ranges within errors): $\langle x_1\rangle,\langle x_2\rangle,\langle x_3\rangle$ for $V$: $0.39,0.39,0.22$; for $\varphi_N$: $0.63,0.15,0.22$; for $T$: $0.425,0.425,0.15$. Asymptotic values: $1/3$ each. Second moment examples: $\langle x_1^2\rangle=0.21$ ($V$), $0.40$ ($\varphi_N$) against $1/7$ asymptotic.

# Qualitative result

About $65\%$ of the proton longitudinal momentum is carried by one $u$ quark with spin along the proton spin, and the two other quarks carry about $15$-$20\%$ each [@Chernyak:1984bm, Sec. 6(i)]. This differs strongly both from $\varphi_{\rm as}$ and from the nonrelativistic form $\delta(x_1-\tfrac13)\delta(x_2-\tfrac13)$, which give wrong signs of the magnetic form factors (Sec. 1; see [baryon-counting-and-limitations.md](baryon-counting-and-limitations.md)). The leading-twist amplitude determines the signs and values of $G^{p,n}_M$ at $|q^2|\simeq10$-$20$ GeV$^2$ [@Chernyak:1984bm, Sec. 4]; details in [baryon-counting-and-limitations.md](baryon-counting-and-limitations.md).
