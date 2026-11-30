---
title: Leading-twist K and pi distribution amplitude, normalization and Gegenbauer expansion
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Ball:2006wn]
provenance: literature
---

Source: [@Ball:2006wn] (arXiv hep-ph/0603063), Sec. 2; TeX in `memory/sources/Ball:2006wn/tex/v0703.tex`.

# Conventions

- Metric and Dirac matrices as in Bjorken-Drell, $\gamma_5=i\gamma^0\gamma^1\gamma^2\gamma^3$, $\epsilon_{0123}=1$, covariant derivative $D_\mu=\partial_\mu-igA_\mu$ [@Ball:2006wn, Sec. 2].
- Decay constant [@Ball:2006wn, label `eq:fP`]: $\langle0|\bar q(0)\gamma_\mu\gamma_5 s(0)|K(P)\rangle=if_KP_\mu$ with $f_K=160$ MeV (PDG value quoted). This is the normalization in which $f_\pi\simeq131$ MeV, a factor $\sqrt2$ above the $93$ MeV of `../Lepage:1980fj/meson-da-normalization-asymptotic-form.md`.

# Definition and normalization

$$
\langle0|\bar q(z)[z,-z]\gamma_z\gamma_5\,s(-z)|K(P)\rangle=if_K\,(pz)\int_0^1du\,e^{i\xi pz}\,\phi_{2;K}(u,\mu^2),\qquad\xi=2u-1,
$$

[@Ball:2006wn, label `eq:T2`], with $[x,y]$ the straight Wilson line, $\mu$ the renormalization (factorization) scale, and $\phi_{2;\bar K}(u)=\phi_{2;K}(1-u)$ for the antikaon. The local limit fixes $\int_0^1du\,\phi_{2;K}(u)=1$ [@Ball:2006wn, Sec. 2].

# Conformal (Gegenbauer) expansion

$$
\phi_{2;K}(u,\mu^2)=6u(1-u)\Big[1+\sum_{n=1}^\infty a_n^K(\mu^2)\,C_n^{3/2}(2u-1)\Big]
$$

[@Ball:2006wn, label `eq:confexp`]. The asymptotic DA is $6u(1-u)$. For the pion the same form holds with only even $n$ (G-parity). At leading-logarithmic accuracy [@Ball:2006wn, Sec. 2]

$$
a_n^{\rm LO}(\mu^2)=L^{\gamma_n^{(0)}/(2\beta_0)}\,a_n(\mu_0^2),\quad L=\frac{\alpha_s(\mu^2)}{\alpha_s(\mu_0^2)},\quad\beta_0=\frac{11N_c-2N_f}{3},
$$

$$
\gamma_n^{(0)}=8C_F\Big(\psi(n+2)+\gamma_E-\frac34-\frac{1}{2(n+1)(n+2)}\Big),
$$

and the paper also gives NLO evolution including mixing with lower moments. All $a_n$ with $n\ge1$ decrease logarithmically with $\mu$.

# Truncation used

The leading-twist model of the paper keeps the Gegenbauer series up to $n=2$ (i.e. $a_1^K$, $a_2^{K,\pi}$) and no higher terms [@Ball:2006wn, below the $a_2$ discussion]; numerical values are in `k-pi-gegenbauer-inputs.md`.
