---
title: Octet-baryon three-quark leading-twist DA, normalization f^B and first shape parameters (lattice)
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Bali:2015ykx, Braun:2014wpa]
provenance: literature
---

Source: [@Bali:2015ykx] (arXiv 1512.02050); TeX in `memory/sources/Bali:2015ykx/tex/Baryon_DAs_Lattice.tex`. $N_f=2+1$ clover fermions, pion masses down to 222 MeV, one lattice spacing region $a\approx0.0857$ fm (no continuum extrapolation).

# Expansion

- Leading-twist DAs $\Phi_\pm^B$, $\Pi^B$ (helicity-ordered quark basis) are expanded in orthogonal polynomials with autonomous one-loop scale dependence [@Bali:2015ykx, Eq. (`eq_da_parametrization`)]:
$$
\Phi_+^B=120\,x_1x_2x_3\big(\varphi_{00}^B\mathcal P_{00}+\varphi_{11}^B\mathcal P_{11}+\varphi_{20}^B\mathcal P_{20}+\varphi_{22}^B\mathcal P_{22}+\dots\big),
$$
$$
\Phi_-^B=120\,x_1x_2x_3\big(\varphi_{10}^B\mathcal P_{10}+\varphi_{21}^B\mathcal P_{21}+\dots\big),
$$
with $\mathcal P_{00}=1$, $\mathcal P_{10}=21(x_1-x_3)$, $\mathcal P_{11}=7(x_1-2x_2+x_3)$ and quadratic polynomials $\mathcal P_{20},\mathcal P_{21},\mathcal P_{22}$ listed in the source; $x_1+x_2+x_3=1$.
- The asymptotic DA is $120\,x_1x_2x_3$; its coefficients are the normalization constants $f^B=\varphi_{00}^B$ and $f_T^{B\ne\Lambda}=\pi_{00}^B$ (wave function at the origin in position space, mass dimension 2). For the nucleon $f_T^N=f^N$. These $\varphi^N_{nk}$ correspond to $f_N\varphi^N_{nk}$ of [@Braun:2014wpa].
- Scale evolution at one loop: $\varphi_{nk}^B(\mu)=\varphi_{nk}^B(\mu_0)\,(\alpha_s(\mu)/\alpha_s(\mu_0))^{\gamma_{nk}/\beta_0}$ [@Bali:2015ykx, Eq. (`eq_oneloop_evolution`)].

# Results ($\overline{\rm MS}$, $\mu^2=4$ GeV$^2$; units GeV$^2$; unconstrained fits, quoted as final)

| | $N$ | $\Sigma$ | $\Xi$ | $\Lambda$ |
|---|---|---|---|---|
| $f^B\times10^3$ | 3.60(6)(2) | 5.07(5)(2) | 5.38(5)(2) | 4.38(6)(2) |
| $\varphi_{11}^B\times10^3$ | 0.08(2)(1) | 0.17(1)(2) | 0.01(1)(2) | 0.18(1)(1) |
| $\varphi_{10}^B\times10^3$ | 0.060(19)(3) | $-0.069(10)(3)$ | 0.14(1)(1) | 0.48(2)(3) |

First error: statistical and chiral extrapolation; second: renormalization [@Bali:2015ykx, Table `table_extrapolatedUC`]. The constrained fit gives $f^N=3.61(3)(1)\times10^{-3}$ GeV$^2$, $\varphi^N_{11}=0.06(1)(1)\times10^{-3}$, $\varphi^N_{10}=0.074(10)(4)\times10^{-3}$ GeV$^2$ [@Bali:2015ykx, Table `table_extrapolated`]. Higher-twist constants: $\lambda_1^N=-48.4(4)(23)\times10^{-3}$ GeV$^2$ (constrained fit).

# Qualitative statements

- Shape parameters of the nucleon, $\varphi_{11}^N=\pi_{11}^N$ and $\varphi_{10}^N$, agree with [@Braun:2014wpa] and are about an order of magnitude smaller than old sum-rule estimates; hyperon shape parameters are up to an order of magnitude smaller than old sum-rule values; significant $SU(3)$-flavour-breaking effects in the DA shape are observed [@Bali:2015ykx, abstract and Sec. on results]. Second-order shape parameters ($\varphi_{2k}$) are not determined.
- The nucleon normalization is about $30\%$ larger than the $N_f=2$ result of [@Braun:2014wpa] at similar lattice spacing, with a continuum extrapolation expected to reduce it by a comparable amount; a controlled continuum limit is stated as a goal of future work [@Bali:2015ykx, Sec. on results].

# Baryon limitation (interpretation for this project)

A hard-scattering amplitude with a baryon pair needs two three-quark DAs with a dimension-2 normalization $f^B$ (a factor of order $10^{-3}$ GeV$^2$), several shape parameters whose $SU(3)$ pattern is only known at first order, and at least $n=6$ constituents; the counting rule gives $\mathcal M\propto m_a^{4-N}$ with $N=6$. No source here provides second-order shape parameters at fixed scale in the continuum limit, so this extract supports only a normalization-level (asymptotic-DA) estimate of the baryon-pair channels, with the shape-parameter dependence treated as an uncertainty.
