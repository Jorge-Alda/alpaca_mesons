---
title: Collinear hard-scattering factorization for exclusive amplitudes (Lepage-Brodsky)
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Lepage:1980fj]
provenance: literature
---

# Factorization formula

Source: [@Lepage:1980fj], Sec. 1 (Eqs. (1.1)-(1.5)). The source text in `fulltext.md` is a machine conversion of a scanned preprint; equation numbers are from the paper and formulas below were checked against the surrounding text.

For the proton magnetic form factor at large $Q^2=-q^2$, the amplitude is a convolution of process-independent distribution amplitudes with a hard-scattering amplitude [@Lepage:1980fj, Eq. (1.1)]:

$$
G_M(Q^2)=\int_0^1[dx]\int_0^1[dy]\,\phi^*(y_i,Q)\,T_H(x_i,y_i,Q)\,\phi(x_i,Q)\,\big[1+\mathcal{O}(m^2/Q^2)\big],
$$

with $[dx]=dx_1dx_2dx_3\,\delta(1-\sum_i x_i)$. The structure is the same for any exclusive process: one distribution amplitude per external hadron, $T_H$ for the partonic process.

# Ingredients

- $T_H$ is, to leading order in $\alpha_s(Q^2)$, the sum of all connected tree (Born) diagrams for the partonic process in which each hadron is replaced by collinear, on-shell, massless valence partons. Transverse momenta and all particle masses are neglected in $T_H$ [@Lepage:1980fj, Sec. 1].
- Only the valence Fock state contributes at leading power: states with more constituents require more hard-gluon exchanges and give extra powers of $\alpha_s(Q^2)/Q^2$ (stated for light-cone gauge $A^+=0$; the paper gives a covariant-gauge interpretation in its Appendix C) [@Lepage:1980fj, Sec. 1].
- Distribution amplitude: with $x_i=(k^0_i+k^3_i)/(P^0+P^3)$, $\phi(x_i,Q)\propto\int^{k_\perp^2<Q^2}d^2k_\perp\,\psi(x_i,k_{\perp})$, where $\psi$ is the valence light-cone wave function [@Lepage:1980fj, Eq. (1.3)]. It is the amplitude to find the valence partons collinear up to the scale $Q$; it is process independent.
- Scale dependence: $\phi(x_i,Q)$ obeys an evolution equation, $Q^2\partial_{Q^2}\phi(x_i,Q)=\frac{\alpha_s(Q^2)}{4\pi}\int[dy]\,V(x_i,y_i)\,\phi(y_i,Q)$ [@Lepage:1980fj, Eq. (1.4)], solved by an expansion in eigenfunctions with anomalous dimensions $\gamma_n$ (Eq. (1.5)); each eigenfunction corresponds to a term in the operator product expansion near the light cone. For mesons the eigenfunctions are $x(1-x)\,C_n^{3/2}(2x-1)$ (see `meson-da-normalization-asymptotic-form.md`).
- Perturbative expansion: $T_H=T_0+\alpha_s(Q^2)T_1+\dots$ and $V=V_0+\alpha_s V_1+\dots$ [@Lepage:1980fj, Sec. 1].

# End-point behaviour

- The distribution amplitude vanishes as $\phi(x_i)\sim(1-x_i)^{\epsilon}$ with $\epsilon>1$ for $x_i\to 1$ (equivalently $\phi\le K x_i^{\epsilon}$ as $x_i\to 0$, Eq. (2.21)), and the evolution drives the exponent to $\epsilon\to 2$ as $Q\to\infty$; this makes the $x_i,y_i$ integrals converge for $(1-x_i)\gg m/Q$ [@Lepage:1980fj, Sec. 1].
- The region $1-x_i\lesssim m/Q$ (Drell-Yan-West type contribution) is suppressed by at least two powers of $\alpha_s(Q^2)$ (baryons) and by a Sudakov factor, so it is power suppressed; for mesons it is $\mathcal{O}(m/Q)$ [@Lepage:1980fj, Sec. 1].
- For fixed-angle hadron-hadron scattering, the paper states that end-point and Landshoff pinch singularities are additional (soft) mechanisms whose importance is discussed in its Sec. 5; the hard-scattering amplitude of Eq. (5.1) is the product of one distribution amplitude per hadron and $T_H(x_i,s,\theta_{\rm c.m.})$ [@Lepage:1980fj, Sec. 5].

# Use in this project (interpretation, not a source statement)

The same structure, with the ALP vertex inside $T_H$, defines the amplitude $\mathcal{M}(a\to H_1\cdots H_n)=\int\prod_i[dx_i]\,\phi_{H_i}(x_i)\,T_H$ proposed in the change `estimate-alp-exclusive-pqcd-widths`. The source treats form factors and $2\to2$ scattering; a decay with a timelike momentum $m_a^2$ is an extension to be checked in the derivation records.
