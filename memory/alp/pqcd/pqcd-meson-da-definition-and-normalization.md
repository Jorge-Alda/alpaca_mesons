---
title: Meson distribution amplitude: definition, normalization, scale and decay-constant conventions
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Lepage:1980fj, Lepage:1979zb, Chernyak:1983ej, Ball:2006wn, Alda:2026nrd]
provenance: literature
---

# Convention warning: three normalizations of $f_\pi$

| Source | $f_\pi$ | Axial current matrix element | DA variable and normalization |
|---|---|---|---|
| [@Lepage:1980fj], [@Lepage:1979zb] | $\simeq93$ MeV (and $f_K\simeq107$-$112$ MeV) | $\langle0|J^\mu_W|\pi\rangle=\sqrt2\,f_\pi\,p^\mu$ for the charged weak current [@Lepage:1980fj, Eq. (2.23), read from a scan] | $x_1,x_2$ with $x_1+x_2=1$; $\int_0^1[dx]\,\phi=f_\pi/(2\sqrt3)$ for the asymptotic form |
| [@Chernyak:1983ej] | $133$ MeV | $\langle0|\bar d\gamma_\mu\gamma_5u|\pi(p)\rangle=ip_\mu f_\pi$ [@Chernyak:1983ej, Eq. (1.10)] | $\zeta=x_1-x_2\in[-1,1]$; $\int_{-1}^1d\zeta\,\varphi_\pi^A=1$ [@Chernyak:1983ej, Eq. (1.11)] |
| [@Ball:2006wn] (and the extracts of [@Feldmann:1998vh], [@Kroll:2002nt], [@Agaev:2014wna], [@RQCD:2019osh]) | $\simeq130$-$131$ MeV | $\langle0|\bar q\gamma_\mu\gamma_5s|K(P)\rangle=if_KP_\mu$ [@Ball:2006wn, Sec. 2] | $u\in[0,1]$; $\int_0^1du\,\phi=1$ |

The $93$ MeV and the $\simeq131$ MeV conventions differ by $\sqrt2$. [@Chernyak:1983ej] uses the second normalization of the current with $f_\pi=133$ MeV (the value from $\pi\to\mu\nu$), so it is not the $93$ MeV convention of [@Lepage:1980fj]; the source gives no conversion between them. Alda:2026nrd uses $f_\pi=0.093$ GeV, see [chi-minus-meson-source-convention.md](../shared/chi-minus-meson-source-convention.md). Whenever a decay constant from a source with $f_\pi\simeq131$ MeV enters a formula written with $f_\pi=93$ MeV, the ratio $f_H/f_\pi$ must be taken in the same convention on both sides.

Arithmetic relations between the normalizations (from the entries above, not written in the sources): with $\zeta=2u-1$, a DA normalized as $\int_0^1du\,\phi(u)=1$ is $\phi(u)=2\varphi(2u-1)$; and the asymptotic form of [@Lepage:1980fj] is $\phi_{\rm as}(x)=\sqrt3f_\pi\,x(1-x)=\frac{f_\pi}{2\sqrt3}\cdot6x(1-x)$ with $f_\pi=93$ MeV.

# Definition (decay-constant convention of [@Ball:2006wn])

$$
\langle0|\bar q(z)[z,-z]\gamma_z\gamma_5\,s(-z)|K(P)\rangle=if_K\,(pz)\int_0^1du\,e^{i\xi pz}\,\phi_{2;K}(u,\mu^2),\qquad\xi=2u-1,\quad\int_0^1du\,\phi_{2;K}(u)=1,
$$

with a straight Wilson line $[x,y]$ and $\mu$ the factorization scale [@Ball:2006wn, Sec. 2]. For the antikaon $\phi_{2;\bar K}(u)=\phi_{2;K}(1-u)$. The same definition with $\bar d\ldots u$ gives the pion DA; [@Chernyak:1983ej, Eq. (1.10)] is the equivalent definition in the variable $\zeta$.

# Gegenbauer expansion and asymptotic form

$$
\phi_{2;K}(u,\mu^2)=6u(1-u)\Big[1+\sum_{n\ge1}a_n^K(\mu^2)\,C_n^{3/2}(2u-1)\Big]
$$

[@Ball:2006wn, Sec. 2]. Only even $n$ occur for the pion (G-parity); the odd moments of the kaon measure the SU(3) breaking. At leading-logarithmic accuracy

$$
a_n(\mu^2)=\Big[\frac{\alpha_s(\mu^2)}{\alpha_s(\mu_0^2)}\Big]^{\gamma_n^{(0)}/(2\beta_0)}a_n(\mu_0^2),\qquad
\gamma_n^{(0)}=8C_F\Big(\psi(n+2)+\gamma_E-\frac34-\frac{1}{2(n+1)(n+2)}\Big),
$$

[@Ball:2006wn, Sec. 2]. In the older notation, the expansion is $\phi(x_i,Q)=x_1x_2\sum_na_nC_n^{3/2}(x_1-x_2)(\ln Q^2/\Lambda^2)^{-\gamma_n/\beta_0}$ [@Lepage:1980fj, Eq. (2.19)]. All $\gamma_n>0$ for $n>0$, so for $Q\to\infty$ only $n=0$ survives and $\phi\to\phi_{\rm as}\propto x(1-x)$ [@Lepage:1980fj, Eq. (2.22)]; the anomalous dimensions of the quark operators are given in [@Chernyak:1983ej, Eq. (3.51)].

# Evolution is slow

For $10\lesssim|q^2|\lesssim100$ GeV$^2$ the evolution of the DA is mild, and the amplitude stays far from $\phi_{\rm as}$; it approaches $\phi_{\rm as}$ only at extremely large scale [@Chernyak:1983ej, Sec. 1.4]. The scale at which the DA is evaluated is set by the internal momentum transfers of the process [@Chernyak:1983ej, Sec. 5.1.1].

# Sensitivity of a width to the DA shape (source example)

For $\chi_0\to\pi^+\pi^-$ the branching ratio changes by about two orders of magnitude between a narrow and a wide DA with the same normalization; the asymptotic form underestimates the rate at charmonium scales [@Chernyak:1983ej, Sec. 5.1.1 and ch. 5 introduction]. This concerns the central value and not only the uncertainty, and is the reason for the DA-parameter variation in the change.

Related: [pqcd-collinear-factorization.md](pqcd-collinear-factorization.md), numerical parameters in [pqcd-da-inputs-pseudoscalar-kaon.md](pqcd-da-inputs-pseudoscalar-kaon.md).
