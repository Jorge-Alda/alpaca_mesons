---
title: Collinear hard-scattering factorization of exclusive amplitudes
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Lepage:1980fj, Lepage:1979zb, Lepage:1979za, Brodsky:1981kj, Chernyak:1983ej]
provenance: literature
---

# Statement

At large momentum transfer an exclusive amplitude is a convolution of one process-independent distribution amplitude (DA) per external hadron with a hard-scattering amplitude $T_H$ for the partonic process. For the proton magnetic form factor [@Lepage:1980fj, Eq. (1.1)]

$$
G_M(Q^2)=\int_0^1[dx]\int_0^1[dy]\,\phi^*(y_i,Q)\,T_H(x_i,y_i,Q)\,\phi(x_i,Q)\,\big[1+\mathcal{O}(m^2/Q^2)\big],\qquad [dx]=dx_1dx_2dx_3\,\delta\big(1-\textstyle\sum_i x_i\big).
$$

The meson form factor has the same structure with two momentum fractions [@Lepage:1979zb, Eq. (3)]; the baryon form factor is in [@Lepage:1979za, Eq. (1)]. The statement for a general hadronic amplitude, away from special points of the $x_i$ integrations, is in [@Brodsky:1981kj, Sec. 1]. The same scheme is derived for the pion form factor from nonlocal quark operators in [@Chernyak:1983ej, Eqs. (1.5)-(1.9)].

# Ingredients

- $T_H$ is, at leading order in $\alpha_s(Q^2)$, the sum of all connected tree diagrams of the partonic process in which each hadron is replaced by collinear, on-shell, massless valence partons. Transverse momenta and all masses are neglected in $T_H$ [@Lepage:1980fj, Sec. 1].
- Only the valence Fock state contributes at leading power. States with more constituents need more hard-gluon exchanges and carry extra factors $\alpha_s(Q^2)/Q^2$ [@Lepage:1980fj, Sec. 1].
- The DA is the valence light-cone wave function $\psi$ integrated over transverse momentum up to the scale $Q$: $\phi(x_i,Q)\propto\int^{k_\perp^2<Q^2}d^2k_\perp\,\psi(x_i,k_\perp)$ [@Lepage:1980fj, Eq. (1.3)]. It obeys an evolution equation in $Q$ [@Lepage:1980fj, Eq. (1.4)]; see [pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md).
- The perturbative expansions are $T_H=T_0+\alpha_s(Q^2)T_1+\dots$ and likewise for the evolution potential [@Lepage:1980fj, Sec. 1].
- Corrections: powers of $m/Q$, with $m$ a hadronic or quark mass scale, plus the logarithms from $\alpha_s(Q^2)$ and from DA evolution [@Lepage:1980fj, Sec. 1].

# Convergence and end points

- The DA vanishes at the end points as $\phi\sim(1-x_i)^{\epsilon}$ with $\epsilon>1$, and evolution drives $\epsilon\to2$; the $x_i$ integrals converge for $1-x_i\gg m/Q$ [@Lepage:1980fj, Sec. 1]. For helicity-zero mesons the hard amplitude contains the factor $1/(x_2y_2)$, which is integrable because of this behaviour [@Lepage:1979zb, Eq. (4)].
- The region $1-x_i\lesssim m/Q$ and the Landshoff pinch singularities are additional mechanisms. They give power-suppressed contributions for meson form factors, and are controlled by Sudakov factors for baryon form factors and for hadron-hadron scattering [@Brodsky:1981kj, Sec. 1; @Lepage:1980fj, Sec. 5].
- The asymptotic law requires DAs that vanish fast enough at $x_i\to0,1$ [@Chernyak:1983ej, Sec. 2.1.1].

# Recipe for helicity-zero mesons

Replace each meson by a collinear quark pair with momenta $x_1p$ and $x_2p$ ($x_1+x_2=1$), write the Born diagrams, simplify with the quark equations of motion, insert the DAs, take the traces and integrate over $x_i$ [@Chernyak:1983ej, Sec. 2.1.1]. This holds for any amplitude governed by leading-twist operators.

# Scope for this project

- The sources treat form factors, $2\to2$ scattering and decays of heavy quarkonium into two light hadrons (worked example of a width written as hard amplitude times DAs: $\chi_0\to\pi^+\pi^-$ in [@Chernyak:1983ej, Eqs. (5.1)-(5.4)]). They contain no ALP decay and no three-hadron final state.
- Assumption (interpretation, not a source statement): the amplitude for $a\to H_1\cdots H_n$ is $\mathcal{M}=\int\prod_i[dx_i]\,\phi_{H_i}(x_i)\,T_H$, with the ALP vertex inside $T_H$. That a timelike momentum $m_a^2$ in the initial state fits this scheme has to be checked in the derivation records.
- Related records: [pqcd-dimensional-counting-rule.md](pqcd-dimensional-counting-rule.md), [pqcd-hadron-helicity-conservation.md](pqcd-hadron-helicity-conservation.md), [pqcd-da-inputs-pseudoscalar-kaon.md](pqcd-da-inputs-pseudoscalar-kaon.md).
