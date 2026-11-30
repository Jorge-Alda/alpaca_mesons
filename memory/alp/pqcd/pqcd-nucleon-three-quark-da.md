---
title: Nucleon and octet-baryon three-quark distribution amplitude
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chernyak:1984bm, Braun:2014wpa, Bali:2015ykx, Lepage:1979za]
provenance: literature
---

# Definition and symmetries

The leading-twist nucleon DA is defined by the matrix element of three quark fields with colour contracted with $\epsilon^{ijk}$, giving three functions $V$, $A$, $T$ [@Chernyak:1984bm, Eq. (5)]; $x_i$ are the longitudinal momentum fractions with $\sum_ix_i=1$ and $d^3x=dx_1dx_2dx_3\,\delta(1-\sum_ix_i)$. The constant $f_N$ is the value of the wave function at the origin; it has mass dimension $2$. The identity of the two $u$ quarks and isospin $1/2$ reduce the three functions to one, $\varphi_N(x_1,x_2,x_3)=V-A$ [@Chernyak:1984bm, Eqs. (7), (8)], normalized as $\int d^3x\,\varphi_N=1$. The lattice definition with chiral quark fields is in [@Braun:2014wpa, Eqs. (`varphi-N`), (`norm`)], with the same normalization $\int[dx]\,\varphi_N=1$.

# Asymptotic form and evolution

$\varphi_{\rm as}(x)=120\,x_1x_2x_3$. The expansion in orthogonal polynomials has coefficients with autonomous one-loop evolution, and $f_N(\mu_2)=f_N(\mu_1)\big(\alpha_s(\mu_2)/\alpha_s(\mu_1)\big)^{2/(3b_0)}$ [@Chernyak:1984bm, Eq. (9) and text before it]. Evolution is slow, and the amplitude approaches $\varphi_{\rm as}$ only at enormously large $\mu^2$ [@Chernyak:1984bm, Sec. 1]. In the lattice notation the polynomials are $\mathcal P_{00}=1$, $\mathcal P_{10}=21(x_1-x_3)$, $\mathcal P_{11}=7(x_1-2x_2+x_3)$ with coefficients $\varphi^B_{nk}$, one-loop evolution $\varphi^B_{nk}(\mu)=\varphi^B_{nk}(\mu_0)(\alpha_s(\mu)/\alpha_s(\mu_0))^{\gamma_{nk}/\beta_0}$ [@Bali:2015ykx, Eqs. (`eq_da_parametrization`), (`eq_oneloop_evolution`)].

# Normalization constant

| Source | Method | $f_N$ or $f^B$ [GeV$^2$] | Scale |
|---|---|---|---|
| [@Chernyak:1984bm, Eqs. (16), (24)] | QCD sum rules | $|f_N|=(5.3\pm0.5)\times10^{-3}$ and $(5.2\pm0.6)\times10^{-3}$ | $\mu^2\simeq1$-$1.5$ GeV$^2$ |
| [@Braun:2014wpa] | lattice, $N_f=2$ | $f_N=2.84(1)(33)\times10^{-3}$ | $\mu^2=4$ GeV$^2$ |
| [@Bali:2015ykx, Table `table_extrapolatedUC`] | lattice, $N_f=2+1$, one lattice spacing | $f^N=3.60(6)(2)$, $f^\Sigma=5.07(5)(2)$, $f^\Xi=5.38(5)(2)$, $f^\Lambda=4.38(6)(2)$ (all $\times10^{-3}$) | $\mu^2=4$ GeV$^2$ |

The nucleon value of [@Bali:2015ykx] is about $30\%$ larger than that of [@Braun:2014wpa], and a continuum extrapolation is expected to lower it by a comparable amount. Earlier sum-rule estimates are $(8\pm3)\times10^{-3}$ GeV$^2$ [@Chernyak:1984bm, after Eq. (16)].

# Shape parameters

- Model of [@Chernyak:1984bm, Eqs. (19)-(21)] at $\mu\simeq1$ GeV: $\varphi_N=\varphi_{\rm as}\,[18.07x_1^2+4.63x_2^2+8.82x_3^2-1.68x_3-2.94]$; about $65\%$ of the proton momentum is carried by one $u$ quark with spin along the proton spin ($\langle x_1\rangle\simeq0.63$), and $a_1\simeq0.41$, $a_2\simeq0.55$ [@Chernyak:1984bm, Sec. 6].
- Lattice, nucleon, at $\mu^2=2$ GeV$^2$: $\varphi_{10}=0.030(7)$, $\varphi_{11}=0.031(4)$, $\varphi_{20}=-0.01(9)$, $\varphi_{21}=-0.06(12)$, $\varphi_{22}=-0.02(15)$, momentum shares $37\%:31\%:31\%$, not extrapolated to the continuum [@Braun:2014wpa].
- Lattice, octet, at $\mu^2=4$ GeV$^2$ (units $10^{-3}$ GeV$^2$): $\varphi_{11}^B=0.08(2)(1)$, $0.17(1)(2)$, $0.01(1)(2)$, $0.18(1)(1)$ and $\varphi_{10}^B=0.060(19)(3)$, $-0.069(10)(3)$, $0.14(1)(1)$, $0.48(2)(3)$ for $N,\Sigma,\Xi,\Lambda$ [@Bali:2015ykx, Table `table_extrapolatedUC`]. Second-order parameters $\varphi_{2k}$ are not determined there.
- The lattice nucleon shape parameters are about an order of magnitude smaller than those of the old sum-rule models, and the hyperon ones are up to an order of magnitude smaller than old sum-rule values; sizeable SU(3) breaking in the shape is seen [@Bali:2015ykx, abstract; @Braun:2014wpa, abstract]. The two sources thus disagree with [@Chernyak:1984bm] on the shape, not only on the normalization.

Limitations are in [pqcd-baryon-limitations.md](pqcd-baryon-limitations.md). Factorization formula for baryons: [@Lepage:1979za, Eq. (1)], with the three-quark amplitude in [pqcd-collinear-factorization.md](pqcd-collinear-factorization.md).
