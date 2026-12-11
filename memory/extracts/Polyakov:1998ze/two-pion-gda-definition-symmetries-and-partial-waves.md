---
title: Two-pion distribution amplitudes: definition, symmetries and partial waves
status: literature
created: 2026-11-30
updated: 2026-11-30
bibtex_keys: [Polyakov:1998ze]
provenance: literature
---

Source: [@Polyakov:1998ze], Sec. 2, Eqs. (2.1)–(2.10). The two-pion light-cone distribution amplitude is the vacuum-to-outgoing-pion-pair matrix element of a gauge-linked bilocal quark operator. Its arguments are the quark momentum fraction $z$, the first pion's share of the pair momentum $\zeta=p_1^+/P^+$, and the pair invariant $w^2=P^2$:

$$
\Phi^{ab}_{\parallel}(z,\zeta,w^2)=\frac{1}{4\pi}\int dx^- e^{-izP^+x^-/2}\,{}_{\rm out}\!\langle\pi^a(p_1)\pi^b(p_2)|\bar\psi(x)\,\slashed n T\,\psi(0)|0\rangle\big|_{x^+=x_\perp=0}.
$$

The source decomposes the isospin channels into isoscalar $I=0$ and isovector $I=1$. Charge conjugation implies

$$
\Phi^{I=0}(z,\zeta,w^2)=-\Phi^{I=0}(1-z,\zeta,w^2)=\Phi^{I=0}(z,1-\zeta,w^2),
$$
$$
\Phi^{I=1}(z,\zeta,w^2)=\Phi^{I=1}(1-z,\zeta,w^2)=-\Phi^{I=1}(z,1-\zeta,w^2).
$$

Thus the C-even/isosinglet quark GDA is odd under interchange of quark and antiquark momentum fractions and even under exchange of the two pions. Its zeroth moment in $z$ vanishes, but higher odd Gegenbauer moments can be nonzero; the vanishing zeroth moment is not a vanishing GDA.

The twist-2 expansion is

$$
\Phi(z,\zeta,w^2)=6z(1-z)\sum_{n=0}^{\infty}\sum_{l=0}^{n+1}B_{nl}(w^2)C_n^{3/2}(2z-1)P_l(2\zeta-1).
$$

For the isoscalar channel, $n$ is odd and $l$ is even, permitting S, D, and higher even partial waves. For the isovector channel, $n$ is even and $l$ is odd. The isovector zeroth moment is fixed by the pion vector form factor, $\int_0^1dz\,\Phi_{\parallel}^{I=1}=(2\zeta-1)F_\pi(w^2)$; this normalization does not fix the isoscalar higher moments. The source gives ERBL scale evolution for the Gegenbauer coefficients.

**Scope for the ALP edge.** These are universal QCD pair matrix elements. In an ALP edge factorization, process dependence belongs to the hard coefficient multiplying the GDA (and to any additional transition matrix elements), which has to be derived for the ALP process. This source treats hard electroproduction and related exclusive reactions, not $a\to3\pi$; it supplies no ALP coefficient or overlap prescription.
