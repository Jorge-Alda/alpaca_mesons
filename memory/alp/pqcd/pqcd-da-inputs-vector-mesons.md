---
title: Vector-meson distribution amplitude inputs: rho, K*, phi and omega
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Ball:2007zt, Ball:2004rg, Chernyak:1983ej]
provenance: literature
---

# Definitions

The longitudinal and transverse twist-2 amplitudes $\phi^\parallel_{2;V}$ and $\phi^\perp_{2;V}$ are defined through the vector and the tensor current, normalized as $\int_0^1du\,\phi(u)=1$, with $\xi=2u-1$ [@Ball:2007zt, Eqs. (2.9), (2.10)]. The expansion is $\phi_2^{\parallel,\perp}(u,\mu)=6u\bar u\{1+\sum_{n\ge1}a_n^{\parallel,\perp}(\mu)C_n^{3/2}(2u-1)\}$, $\bar u=1-u$ [@Ball:2007zt, Eq. `eq:confexp`]. The longitudinal constant $f_V^\parallel$ is scale independent and fixed from $V\to e^+e^-$; the transverse constant $f_V^\perp(\mu)$ depends on the scale [@Ball:2007zt, Table `tab1`].

Helicity (interpretation, not a source statement): the longitudinal amplitude describes helicity-zero mesons, which satisfy the helicity rule at leading power ([pqcd-hadron-helicity-conservation.md](pqcd-hadron-helicity-conservation.md)); the transverse amplitude enters transversely polarized states. In the older notation of [@Chernyak:1983ej, Eqs. (4.12), (4.13)] the longitudinal and transverse $\rho$ amplitudes are defined by the vector and tensor currents with $f_\rho^V\simeq200$ MeV and $f_\rho^T\simeq200$ MeV.

# Values of [@Ball:2007zt, Table `tab1`] (decay constants in MeV; uncertainty in the last digit)

| | $\rho$ 1 GeV | $\rho$ 2 GeV | $K^*$ 1 GeV | $K^*$ 2 GeV | $\phi$ 1 GeV | $\phi$ 2 GeV |
|---|---|---|---|---|---|---|
| $f_V^\parallel$ | 216(3) | 216(3) | 220(5) | 220(5) | 215(5) | 215(5) |
| $f_V^\perp$ | 165(9) | 145(4) | 185(9) | 163(8) | 186(9) | 164(8) |
| $a_1^\parallel$ | 0 | 0 | 0.03(2) | 0.02(2) | 0 | 0 |
| $a_1^\perp$ | 0 | 0 | 0.04(3) | 0.03(3) | 0 | 0 |
| $a_2^\parallel$ | 0.15(7) | 0.10(5) | 0.11(9) | 0.08(6) | 0.18(8) | 0.13(6) |
| $a_2^\perp$ | 0.14(6) | 0.11(5) | 0.10(8) | 0.08(6) | 0.14(7) | 0.11(5) |

$a_1$ is nonzero only for the $K^*$ (SU(3) breaking). The numbers are quoted there from earlier work.

# Values of [@Ball:2004rg, Table `tab:fV`, Eqs. `a1`, `41`], including the omega

| | $\rho$ | $\omega$ | $K^*$ | $\phi$ |
|---|---|---|---|---|
| $f_V$ [MeV] | $205\pm9$ | $195\pm3$ | $217\pm5$ | $231\pm4$ |
| $f_V^T(1\ \text{GeV})$ [MeV] | $160\pm10$ | $145\pm10$ | $170\pm10$ | $200\pm10$ |
| $f_V^T(2.2\ \text{GeV})$ [MeV] | $147\pm10$ | $133\pm10$ | $156\pm10$ | $183\pm10$ |

At $\mu=1$ GeV: $a_1^\parallel(K^*)=a_1^\perp(K^*)=0.10\pm0.07$; $a_2^\parallel(\rho)=0.18\pm0.10$, $a_2^\parallel(K^*)=0.09\pm0.05$, $a_2^\parallel(\phi)=0\pm0.1$; $a_2^\perp(\rho)=0.2\pm0.1$, $a_2^\perp(K^*)=0.13\pm0.08$, $a_2^\perp(\phi)=0\pm0.1$. For the $\omega$, the values of the $\rho$ are adopted by isospin symmetry [@Ball:2004rg, Sec. 4.3]. The sum rules there have no clear Borel window and are unreliable for larger $n$; $a_{n\ge3}$ are dropped. The two papers differ (for example $a_2^\parallel(\phi)=0.18(8)$ against $0\pm0.1$), and this spread is a measure of the uncertainty.

# Older estimate (benchmark)

$f_\rho^V=194$ MeV and a longitudinal model $\varphi_\rho^V=\tfrac34(1-\zeta^2)[1+1.5(\zeta^2-\tfrac15)]$ at $\mu_0\simeq500$ MeV; for $K^*$ and $\phi$, $(f_{K^*}/f_\rho)^2=1.1$ and $(f_\phi/f_\rho)^2=1.3$ [@Chernyak:1983ej, Eqs. (4.16), (4.19), (6.9)].

# Missing inputs

- No $a_4$ or higher coefficients for any vector meson in the sources above ($n\ge3$ is dropped in both).
- No independent $\omega$ input: the $\omega$ DA shape is the $\rho$ shape by assumption, and only the decay constants of [@Ball:2004rg] are specific to the $\omega$. [@Ball:2007zt] does not list the $\omega$.
- $K^*$ and $\phi$ values differ between [@Ball:2007zt] and [@Ball:2004rg] (for example $a_1^\parallel(K^*)=0.03(2)$ at $1$ GeV against $0.10\pm0.07$); both sets should be used for the uncertainty range.
- No lattice determination of vector-meson DAs is in the sources used here.

Related: [pqcd-da-inputs-pseudoscalar-kaon.md](pqcd-da-inputs-pseudoscalar-kaon.md).
