---
title: Lepage:1980fj factorized pion form factor and its asymptotic $1/Q^2$ form
status: literature
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Lepage:1980fj]
provenance: literature
---

# Factorized pion form factor (Lepage:1980fj)

Equation numbers are those of the SLAC-PUB-2478 preprint version used here (`memory/sources/Lepage:1980fj/paper.pdf`).

## Factorization and counting

- Form factor as a convolution of distribution amplitudes $\phi$ and a hard-scattering amplitude $T_H$ computed from collinear on-shell valence partons, with corrections $1+\mathcal{O}(m^2/Q^2)$; for the proton $G_M$ [Lepage:1980fj, Eq. (1.1)] and $T_H=(\alpha_s(Q^2)/Q^2)^2\,T[1+\mathcal{O}(\alpha_s)]$ [Eq. (1.2)]. Generally each constituent after the first must be turned to the final direction by a gluon, giving $\alpha_s/Q^2$ per constituent; non-valence Fock states fall faster [text after Eq. (1.2)].
- Abstract: the dimensional counting rules (see [Brodsky:1973kr], [Matveev:1973ra]) for the power-law fall-off are "rigorous predictions of QCD, modulo calculable logarithmic corrections".

## Pion form factor

- Leading-order hard-scattering amplitude for $\gamma^*\pi\to\pi$ with one-gluon exchange [Lepage:1980fj, Eq. (4.3)]:
  $$T_H(x_i,y_i,Q)=\frac{16\pi C_F\,\alpha_s(Q^2)}{Q^2}\left[\frac{e_1}{x_2y_2}+\frac{e_2}{x_1y_1}\right]\left[1+\mathcal{O}(\alpha_s,m/Q)\right].$$
- Pion form factor with evolved distribution amplitude [Lepage:1980fj, Eq. (4.4)]:
  $$F_\pi(Q^2)=\frac{4\pi C_F\,\alpha_s(Q^2)}{Q^2}\left|\sum_{n=0,2,4,\dots}a_n\left(\ln\frac{Q^2}{\Lambda^2}\right)^{-\gamma_n}\right|^2\left[1+\mathcal{O}(\alpha_s,m/Q)\right].$$
- Asymptotic limit, $n=0$ term only [Lepage:1980fj, Eq. (4.5)]:
  $$F_\pi(Q^2)\to 16\pi\,\alpha_s(Q^2)\,\frac{f_\pi^2}{Q^2}.$$
- Therefore $Q^2F_\pi\to$ const $\times\,\alpha_s(Q^2)$: a pure $1/Q^2$ falloff times the running coupling, with logarithmic corrections from the anomalous dimensions $\gamma_n$ [Lepage:1980fj, Eqs. (4.4), (4.5), and the discussion of Fig. 12].

## Normalization of $f_\pi$

- $\langle 0|J^\mu_W|\pi^+\rangle=-\sqrt2 f_\pi p^\mu$ with $f_\pi\simeq 93$ MeV measured in $\pi\to\mu\nu$, and the sum rule $a_0=6\int[dx]\,\phi_\pi(x_i,Q)=3f_\pi/\sqrt{n_c}$ [Lepage:1980fj, Eqs. (2.23), (2.24a)]; the asymptotic helicity-zero form is $\phi\to a_0x_1x_2$ [Eq. (2.22)].
- So Eq. (4.5) holds with $f_\pi\approx93$ MeV. Compare [Farrar:1979aw] (factor $8\pi$ instead of $16\pi$ in its abstract) and [Cheng:2014rka] ($f_\pi=0.13$ GeV); see the extract `Farrar:1979aw/pion-form-factor-asymptotics.md`.

## Endpoint behaviour

- The $x$ integrals in the pion case converge because $\phi(x,Q)\propto x(1-x)$ vanishes at the ends (compositeness bound $\phi\lesssim(1-x)^\epsilon$ [Lepage:1980fj, Eq. (2.21)]); the baryon integrals "diverge linearly" if $\phi$ is replaced by a constant [text after Eq. (4.16)]. End-point regions are discussed in Sect. 4.C [Eqs. (4.17), (4.18)]: they are power suppressed.
- This analysis is for leading-twist distribution amplitudes only. A distribution amplitude that tends to a constant at the endpoint (as the twist-3 $\phi^P$ does, see [Cheng:2014rka]) is not covered.

## Limitations

- No scalar or pseudoscalar current is considered; the only currents are the electromagnetic and weak vector/axial ones.
