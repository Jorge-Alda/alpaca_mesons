---
title: Dimensional counting and the hard-scattering factorization scheme for the meson form factor
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chernyak:1983ej, Matveev:1973ra, Lepage:1980fj]
provenance: literature
---

Source: [@Chernyak:1983ej], Sec. 1.2 (Eqs. (1.1)-(1.4)) and Sec. 1.3 (Eqs. (1.5)-(1.9)), printed pages 176-182 (PDF pages 4-10). Equations were checked against page images; the text layer of the scan is noisy. $q$ is the momentum transfer, $\mu_0\sim 300$-$400$ MeV the soft hadronic scale.

# Counting rules

- Physical picture for a meson form factor: the struck quark must be turned around by one hard gluon (propagator $\sim 1/q^2$) and an intermediate quark (propagator $\sim 1/|q|$), a price $\sim 1/|q|^3$; the external quark lines carry spinors $u(x_ip_1)\sim\sqrt{x_i|p_1|}\,u_0$, giving a factor $q^2$ in total. Result [@Chernyak:1983ej, Eq. (1.1)]: $|\langle p_2|J_\mu|p_1\rangle|\sim \text{const}/|q|\sim |(p_2+p_1)_\mu\,\text{const}/q^2|$.
- Each additional quark of a baryon that is turned around brings one more quark propagator, one more gluon propagator and a pair of external spinors, $\sim 1/q^2$ in total [@Chernyak:1983ej, Eq. (1.2)].
- General form factor [@Chernyak:1983ej, Eq. (1.3)]: $F(q^2)\sim \text{const}/(q^2)^{n-1}$, with $n$ the minimal number of constituents ($n=2$ meson, $n=3$ baryon).
- Large-angle scattering [@Chernyak:1983ej, Eq. (1.4)]: $d\sigma/dt\sim s^{-2}\,(1/s)^{\sum n_i-2}\,f(\theta)$ at fixed angle, with $\sum n_i$ the minimal total number of constituents of all external hadrons. Examples quoted: $(d\sigma/dt)_{pp\to pp}\sim s^{-10}$, $(d\sigma/dt)_{\pi p\to\pi p}\sim s^{-8}$. This reproduces [@Matveev:1973ra] and agrees with [@Lepage:1980fj] (see [../Matveev:1973ra/dimensional-counting-rule-scattering.md](../Matveev:1973ra/dimensional-counting-rule-scattering.md)).
- The rule holds, up to loop logarithms, for any Lagrangian with dimensionless couplings in four dimensions; nothing is specific to QCD [@Chernyak:1983ej, below Eq. (1.4)]. The rule does not give (i) the dependence on hadron quantum numbers, (ii) the absolute normalization, (iii) the form of the logarithmic corrections, (iv) power corrections [@Chernyak:1983ej, Sec. 1.2].

# Factorization of the meson form factor (QCD scheme)

1. Lines with large virtuality ($\sim q^2$) are replaced by free propagators (lowest-order perturbation theory, justified by asymptotic freedom). The external soft quark lines remain Heisenberg field operators, joined by gauge strings $\exp(ig\int dx^\mu B_\mu)$ [@Chernyak:1983ej, Eq. (1.5) and items (1)-(5) after it].
2. The bilocal matrix element between the vacuum and a meson is the two-quark component of the meson wave function (distribution amplitude). For the pion, with $z_2-z_1$ on the light cone [@Chernyak:1983ej, Eq. (1.7)]:
$$\langle 0|\bar d(z_2)\,\gamma_\rho\gamma_5\,u(z_1)|\pi(p)\rangle = i p_\rho\int dx_1dx_2\,\delta(1-x_1-x_2)\,e^{-ix_1(z_1p)-ix_2(z_2p)}\,\varphi_\pi(x_1,x_2),$$
with gauge strings suppressed; $x_{1,2}$ are the longitudinal momentum fractions of quark and antiquark at $p_z\to\infty$.
3. Leading-power result [@Chernyak:1983ej, Eq. (1.8)]:
$$F_\pi(q^2)\to \frac{32}{9}\,\pi\alpha_s\,\frac{I_\pi}{-q^2},\qquad I_\pi=\int d^2x\,d^2y\,\varphi_\pi(y)\Big[\frac{e_u}{x_2y_2}-\frac{e_d}{x_1y_1}\Big]\varphi_\pi(x),$$
with $d^2x=dx_1dx_2\,\delta(1-x_1-x_2)$. The prefactor $\tfrac{32}{9}\pi\alpha_s$ was read from the page image; $e_{u,d}$ are the quark charges. The distribution amplitude fixes the absolute normalization; $q^2$-dependence sits entirely in the hard part.
4. The form factor involves the integral over $x_{1,2}$, not the wave function at the origin, because the Lorentz-contracted longitudinal size of the hadron, $\sim 1/|q|$, is resolved by the photon, while the transverse size $\sim 1/\mu_0$ is not [@Chernyak:1983ej, after Eq. (1.8)]. The integration over transverse momenta is cut off at $\mu$ and the distribution amplitude depends on $\mu$ (evolution: [da-evolution-and-asymptotic-form.md](da-evolution-and-asymptotic-form.md)).
5. Operator-expansion form: the amplitude is the matrix element of the lowest-twist term of an expansion in nonlocal quark(-gluon) operators; operators with more valence constituents (higher twist) are suppressed by additional powers of $1/|q|$ [@Chernyak:1983ej, Eq. (1.9) and text after it].

# Recipe for any leading-twist amplitude

For helicity-zero mesons [@Chernyak:1983ej, Sec. 2.1.1, steps (a)-(e)]: replace each meson by a collinear quark pair with momenta $x_1p$, $x_2p$ ($x_1+x_2=1$); write the Born diagrams; simplify with the quark equations of motion; insert the wave functions; take the traces and integrate over $x_i$. This applies to any exclusive amplitude governed by leading-twist operators [@Chernyak:1983ej, Sec. 2.1.1]; higher-twist operators need a more elaborate recipe ([@Chernyak:1983ej, ch. 9], not extracted).

# Convergence condition

The asymptotic law requires the wave functions to vanish at $x_i\to 0,1$ fast enough that the $x$-integrals converge (the hard denominators vanish at the end points) [@Chernyak:1983ej, Sec. 2.1.1, end]; end-point regions are treated in Sec. 3.5 of [@Chernyak:1983ej] (not extracted).
