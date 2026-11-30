---
title: Leading-twist longitudinal and transverse vector-meson distribution amplitudes (K*, phi, rho)
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Ball:2007zt]
provenance: literature
---

Source: [@Ball:2007zt] (arXiv 0707.1201), Sec. 2.2 "Twist-2 Distributions"; TeX in `memory/sources/Ball:2007zt/tex/BBL4.tex`.

- The twist-2 distribution amplitudes $\phi_{2;K^*}^{\parallel}$ (longitudinal polarization) and $\phi_{2;K^*}^{\perp}$ (transverse polarization) are defined through the vector and tensor non-local matrix elements, with $\xi=2u-1$ [@Ball:2007zt, Eqs. (2.9), (2.10)]:

$$
\langle0|\bar q(x)\gamma_\mu s(-x)|K^*(P,\lambda)\rangle=f_{K^*}^\parallel m_{K^*}\Big\{\frac{e^{(\lambda)}x}{Px}P_\mu\int_0^1du\,e^{i\xi Px}\,\phi_{2;K^*}^\parallel(u)+\dots\Big\},
$$

$$
\langle0|\bar q(x)\sigma_{\mu\nu}s(-x)|K^*(P,\lambda)\rangle=if_{K^*}^\perp\Big\{(e^{(\lambda)}_\mu P_\nu-e^{(\lambda)}_\nu P_\mu)\int_0^1du\,e^{i\xi Px}\,\phi_{2;K^*}^\perp(u)+\dots\Big\},
$$

where the dots stand for higher-twist terms and the same definitions hold for $\rho$ and $\phi$ with the corresponding decay constants.
- Normalization of all these amplitudes: $\int_0^1du\,\phi(u)=1$ [@Ball:2007zt, Sec. 2.2].
- Longitudinal coupling $f_V^\parallel$ is scale independent and is the decay constant fixed from $V\to e^+e^-$ (or $\tau\to V\nu$); the transverse coupling $f_V^\perp(\mu)$ is scale dependent [@Ball:2007zt, table of parameters, `tab1`].
- Conformal expansion in Gegenbauer polynomials [@Ball:2007zt, label `eq:confexp`]: $\phi_2^{\parallel,\perp}(u,\mu)=6u\bar u\{1+\sum_{n\ge1}a_n^{\parallel,\perp}(\mu)\,C_n^{3/2}(2u-1)\}$, $\bar u=1-u$; numerical inputs in `vector-meson-twist-2-inputs.md`.
- Longitudinal $\rho$, $K^*$, $\phi$ mesons are the ones that satisfy the helicity-zero requirement of `../Brodsky:1981kj/hadron-helicity-conservation.md` at leading power; the transverse amplitude $\phi^\perp$ is defined by the tensor current and enters transversely polarized states (this link between helicity and the two amplitudes is an interpretation, not a statement of the source).
