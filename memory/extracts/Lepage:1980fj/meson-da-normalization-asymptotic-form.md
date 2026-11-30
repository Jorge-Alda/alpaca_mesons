---
title: Meson distribution amplitude normalization and asymptotic form (Lepage-Brodsky)
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Lepage:1980fj, Lepage:1979zb]
provenance: literature
---

# Convention warning

[@Lepage:1980fj] and [@Lepage:1979zb] use $f_\pi\simeq 93$ MeV, i.e. $\langle 0|\bar d\gamma^\mu\gamma_5 u|\pi^+\rangle$ with the $1/\sqrt2$-normalized current, and $f_K\simeq 107$-$112$ MeV in the same normalization. Most later sources in this project ([@Ball:2006wn], [@Feldmann:1998vh], [@Agaev:2014wna], [@RQCD:2019osh]) use $f_\pi\simeq 130$-$131$ MeV; the two differ by a factor $\sqrt2$. Alda:2026nrd uses $f_\pi=0.093$ GeV (see `memory/alp/shared/chi-minus-meson-source-convention.md`).

# Expansion and asymptotic form

- Solution of the evolution equation for a meson [@Lepage:1980fj, Eq. (2.19)]: $\phi(x_i,Q)=x_1x_2\sum_{n=0}^\infty a_n\,C_n^{3/2}(x_1-x_2)\,(\ln Q^2/\Lambda^2)^{-\gamma_n/\beta_0}$ (here $x_1+x_2=1$, so $x_1-x_2=2x_1-1$). The convergence of the series requires $\phi\le Kx_i^{\epsilon}$ as $x_i\to0$ (Eq. (2.21)).
- For $Q\to\infty$ only $n=0$ survives (all $\gamma_n>0$ for $n>0$) [@Lepage:1980fj, Eq. (2.22)]:

$$
\phi(x_i,Q)\;\to\;a_0\,x_1x_2\quad(\text{helicity-zero mesons}).
$$

- Normalization from the weak decay: the charged weak current has $\langle 0|J^\mu_W|\pi\rangle=\sqrt2\,f_\pi\,p^\mu$ (their Eq. (2.23), read from a scan), which with Eq. (2.22) gives the sum rule [@Lepage:1980fj, Eq. (2.24a)]; [@Lepage:1979zb, Eq. (11)]

$$
a_0=6\int_0^1[dx]\,\phi(x_i,Q)=\frac{3}{\sqrt{n_{\rm colors}}}\,f_\pi=\sqrt3\,f_\pi\qquad(f_\pi=93\ \text{MeV}),
$$

so that $\int_0^1dx\,\phi_{\rm as}(x)=f_\pi/(2\sqrt3)$ and $\phi_{\rm as}(x)=\sqrt3\,f_\pi\,x(1-x)$. The sum rule holds at every $Q^2$ up to $\mathcal{O}(\alpha_s(Q^2))$ corrections [@Lepage:1980fj, Sec. 2]. (The numerical identity $a_0=3f_\pi/\sqrt{n_{\rm colors}}$ was read from a garbled scan; it is consistent with $a_0=6\int\phi$ and the stated $f_\pi=93$ MeV.)
- Analogous results hold for the kaon (replace $f_\pi$ by $f_K$) and for longitudinally polarized $\rho$ mesons, normalized with $\rho\to e^+e^-$ [@Lepage:1980fj, Eq. (2.24b)]; [@Lepage:1979zb, Sec. 2]. The numerical coefficient in Eq. (2.24b) is not legible in the scan; use the $\rho$ inputs of [@Ball:2007zt] and [@Ball:2004rg] instead.
- Isospin symmetry makes $\phi(x_1,x_2)$ symmetric, so only even $n$ appear for the pion [@Lepage:1979zb, below Eq. (9)].
- The asymptotic form above holds for $|h_1+h_2|=0$; the $|h_1+h_2|=1$ case is listed separately in [@Lepage:1979zb, Eq. (10)] (not used here).

# Asymptotic meson form factors

- Pion form factor [@Lepage:1979zb, Eq. (14)]: $F_\pi(Q^2)\to 16\pi\,\alpha_s(Q^2)\,f_\pi^2/Q^2$ with $f_\pi=93$ MeV; identical with $f_\pi\to f_K$, $f_\rho$ for $F_K$, $F_\rho$.
- $\pi^0\to\gamma\gamma^*$ transition form factor [@Lepage:1980fj, Eq. (2.25)]: $F_{\pi\gamma}(Q^2)\to 2f_\pi/Q^2$ (same convention).
- Hard-scattering kernel for mesons with zero helicity [@Lepage:1979zb, Eq. (4)]: $T_H=16\pi C_F\,\alpha_s(Q^2)/\big(Q^2\,x_2y_2\big)$ (the $\propto 1/(x_2y_2)$ end-point singularity is integrable because of Eq. (2.21)); $C_F=4/3$.
