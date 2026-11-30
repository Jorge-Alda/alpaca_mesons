---
title: Lattice Gegenbauer moments a_1^K, a_2^pi, a_2^K and eta^8 at 2 GeV
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [RQCD:2019osh]
provenance: literature
---

Source: [@RQCD:2019osh] (arXiv 1903.08038, version v3 with addendum); TeX in `memory/sources/RQCD:2019osh/tex/mda.tex`.

# Definitions

- Leading-twist DA from the light-ray operator [@RQCD:2019osh, label `eq_Bethe`]: $\langle0|\bar q(z_2n)[z_2n,z_1n]\slashed n\gamma_5u(z_1n)|M(p)\rangle=if_M\,(p\cdot n)\int_0^1dx\,e^{-i(z_1x+z_2(1-x))p\cdot n}\,\phi_M(x,\mu^2)$, and decay constant $\langle0|\bar q\gamma_0\gamma_5u|M^+(p)\rangle=if_Mp_0$ (so $f_\pi\simeq130$ MeV normalization).
- Moments and Gegenbauer coefficients: $\langle\xi^n\rangle_M=\int_0^1dx\,(2x-1)^n\phi_M(x,\mu^2)$; $a_n^M=\frac{2(2n+3)}{3(n+1)(n+2)}\int_0^1dx\,C_n^{3/2}(2x-1)\phi_M(x,\mu^2)$; $\phi_M=6x(1-x)[1+\sum_na_n^MC_n^{3/2}(2x-1)]$. Also $a_1^M=\tfrac53\langle\xi\rangle_M$, $a_2^M=\tfrac7{12}[5\langle\xi^2\rangle_M-1]$ and $\langle\xi^4\rangle_M=\tfrac3{35}+\tfrac8{35}a_2^M+\tfrac8{77}a_4^M$.

# Results, $\overline{\rm MS}$, $\mu=2$ GeV, continuum and physical-point limit, $N_f=2+1$

Final values with three-loop matching (addendum, errors added in quadrature) [@RQCD:2019osh, addendum]:

$$
a_2^\pi=0.116^{+19}_{-20},\qquad a_1^K=0.0525^{+31}_{-33},\qquad a_2^K=0.106^{+15}_{-16}.
$$

The detailed table (statistical error, then systematic errors from renormalization $r$, continuum extrapolation $a$ and chiral extrapolation $m$):

| $M$ | scheme, order | $\langle\xi^2\rangle_M$ | $a_2^M$ |
|---|---|---|---|
| $\pi$ | SMOM, N$^3$LO | $0.240^{+6}_{-6}(2)_r(3)_a(2)_m$ | $0.116^{+16}_{-17}(4)_r(9)_a(5)_m$ |
| $\pi$ | SMOM, NNLO | $0.234^{+6}_{-6}(4)_r(4)_a(2)_m$ | $0.101^{+17}_{-17}(12)_r(10)_a(5)_m$ |
| $K$ | SMOM, N$^3$LO | $0.236^{+3}_{-4}(1)_r(3)_a(1)_m$ | $0.106^{+10}_{-12}(4)_r(9)_a(4)_m$ |
| $K$ | SMOM, NNLO | $0.231^{+4}_{-4}(4)_r(4)_a(1)_m$ | $0.090^{+10}_{-12}(11)_r(11)_a(4)_m$ |
| $\eta^8$ (inferred) | SMOM, N$^3$LO | $0.235^{+3}_{-4}(1)_r(3)_a(1)_m$ | $0.103^{+10}_{-13}(4)_r(9)_a(4)_m$ |
| $\eta^8$ (inferred) | SMOM, NNLO | $0.230^{+4}_{-4}(4)_r(4)_a(1)_m$ | $0.087^{+10}_{-13}(11)_r(11)_a(4)_m$ |

and $a_1^K=0.0533^{+18}_{-19}(6)_r(22)_a(18)_m$ (SMOM NNLO), $0.0525^{+17}_{-19}(3)_r(20)_a(17)_m$ (SMOM N$^3$LO) [@RQCD:2019osh, Tables `table_results`, `table_results_inclSMOM3`].

# Notes

- The $\eta^8$ entry is not computed directly: the second moment of the flavour-octet $\eta^8$ is inferred from the fitted $SU(3)$-breaking low-energy constants using the ChPT constraints, Eq. (`eq_eta`) of the paper. Within errors the second moments of $\pi$, $K$ and $\eta^8$ coincide. No singlet ($\eta^0$) or $\eta'$ value and no gluon amplitude are given [@RQCD:2019osh, discussion section].
- Comparison: the value for $a_2^\pi$ is smaller by a factor of about four than the original CZ model evolved to $2$ GeV; QCD sum rules with non-local condensates and recent $\gamma^*\gamma\to\pi^0$ data (BaBar, Belle) are compatible with the small value [@RQCD:2019osh, discussion section].
- $a_4$ cannot be extracted: with $1\%$ precision on both $\langle\xi^2\rangle_\pi$ and $\langle\xi^4\rangle_\pi$ the value of $a_4^\pi$ would still be overshadowed by the $a_2^\pi$ uncertainty. For two model forms that reproduce $a_2$ (truncated Gegenbauer and power-law $x^{\alpha}(1-x)^{\alpha}$), $\langle\xi^4\rangle_\pi=0.109^{+5}_{-5}$ and $0.112^{+7}_{-6}$ [@RQCD:2019osh, discussion section]. The two models give form factors differing by up to $10\%$.
- First inverse moment entering leading-order factorization: $\tfrac13\langle(1-x)^{-1}\rangle_M=1+a_1^M+a_2^M+a_3^M+\dots$ (sum of all Gegenbauer coefficients) [@RQCD:2019osh, discussion section].
