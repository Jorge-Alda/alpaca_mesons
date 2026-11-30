---
title: Hadron helicity conservation and the suppression of violating amplitudes
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Brodsky:1981kj, Lepage:1980fj, Lepage:1979za, Chernyak:1983ej]
provenance: literature
---

# Rule

In a hard exclusive process with light hadrons, the sum of the hadron helicities is conserved [@Brodsky:1981kj, Eq. (7)]:

$$
\sum_{\rm initial}\lambda_H-\sum_{\rm final}\lambda_H=0\qquad\text{up to corrections of order }m/Q .
$$

For $AB\to CD$ this is $h_A+h_B=h_C+h_D$ [@Lepage:1980fj, Sec. 5]; for a form factor $\Delta h=h_f-h_i=0$ [@Lepage:1980fj, Eq. (4.7a)]; the same statement is in [@Chernyak:1983ej, Sec. 2.2.1]. It is rigorous to all orders for a vector-gluon theory, and the conserved quantity is the hadron helicity, not the total angular momentum [@Lepage:1980fj, footnote 36].

# Derivation in the sources

1. The DA is the projection with orbital angular momentum $L_z=0$ along the hadron momentum, so the quark spins add to the hadron helicity [@Brodsky:1981kj, Eq. (6)].
2. Loop integrations in $T_H$ are of order $Q^2$, so quark and hadron masses are dropped up to $\mathcal{O}(m/Q)$; the vector-gluon vertex conserves quark helicity for massless quarks, so the total quark helicity is conserved in $T_H$ [@Brodsky:1981kj, Sec. 1, item (3); @Lepage:1980fj, Sec. 4].
3. Only flavour-singlet mesons of the $0^{-+}$ nonet can have a two-gluon valence component, and for them too the quark helicity equals the hadron helicity (zero). The rule therefore holds for all amplitudes with light mesons and baryons [@Brodsky:1981kj, Sec. 1, item (3)].
4. Scalar or tensor gluon couplings flip the quark helicity, so the rule is a property of the vector coupling [@Brodsky:1981kj, Sec. 1].

# Suppressed amplitudes

- Amplitudes that violate the rule are suppressed by powers of $m/Q$ with $m$ an effective quark mass [@Lepage:1980fj, Sec. 6]. Helicity-flip terms in $T_H$ also vanish near the end points of the $x_i$ integrations [@Lepage:1980fj, Sec. 4].
- Raising the helicity $|\lambda|$ of a meson by one unit costs a factor $M_R/|q|$, with $M_R$ the meson mass [@Chernyak:1983ej, Sec. 2.1.1]. General counting in the frame $\vec p_1+\vec p_2=0$, with $n$ the minimal number of constituents and $\lambda$ the current helicity [@Chernyak:1983ej, Eq. (2.6)]:

$$
\langle p_2,J_2,\lambda_2|J_\lambda(0)|p_1,J_1,\lambda_1\rangle\sim\Big(\frac{1}{\sqrt{|q^2|}}\Big)^{|\lambda_1-\lambda_2|+2n-3}.
$$

- A quark orbital angular momentum projection $L_z\ne0$ costs $k_\perp/|q|$; a quark helicity flip costs $m/|q|$ or $k_\perp/|q|$ [@Chernyak:1983ej, Sec. 2.1.2].
- Hadrons with $|\lambda|>1$ (mesons) or $|\lambda|>3/2$ (baryons) are suppressed [@Chernyak:1983ej, Sec. 2.2.1]; baryon form factors with a helicity change, or involving $|h|\ge3/2$ states such as the $\Delta$, are suppressed by powers of $m/Q$ [@Lepage:1979za, abstract].
- Gluonic constituents are an exception: the three-gluon vertex flips gluon helicity, so for gluonium final states the sum of hadron helicities is not conserved [@Chernyak:1983ej, Sec. 2.2.3].

# Consequences quoted in the sources

- For $e^+e^-\to\gamma^*\to H_AH_B$ the rule gives $\lambda_A+\lambda_B=0$, with $|\lambda|=0$ for mesons and $|\lambda|=1/2$ for baryons; the angular distributions are $\sin^2\theta$ for meson pairs and $1+\cos^2\theta$ for baryon pairs [@Brodsky:1981kj, Eq. (8)].
- Final states with a single transverse vector meson, such as $\rho\pi$, $\omega\pi$, $KK^*$, and $\rho_L\rho_T$, $\rho_T\rho_T$, $\Delta(\tfrac32)\Delta(-\tfrac32)$, are power suppressed relative to $\pi\pi$, $\rho_L\rho_L$ [@Brodsky:1981kj, Sec. 2; @Lepage:1980fj, Secs. 4, 6].
- Decay of a heavy $C$-even state into two light mesons: the unsuppressed channels have meson helicities $\lambda_1=\lambda_2=0$ (initial $S_z=0$) or $\lambda_1=-\lambda_2=\pm1$ (initial $|S_z|=2$); for $\lambda_1=\lambda_2=0$ and $J<2$ the naturality $(-1)^SP$ is conserved [@Chernyak:1983ej, Sec. 2.2.3].
- For helicity-zero pairs and similarly shaped DAs, $\pi^+\pi^-:K^+K^-:\rho^+\rho^-=f_\pi^4:f_K^4:4f_\rho^4\simeq1:2:7$ in the convention of [@Brodsky:1981kj, Sec. 2], valid when all DAs tend to $x(1-x)$. For $\chi_{0,2}\to K^+K^-$ against $\pi^+\pi^-$ the narrower kaon DA reduces the ratio to $0.70$-$0.75$ [@Chernyak:1983ej, Eq. (6.13)], so the naive $f^4$ ratios overestimate it.

# Scope for this project

The sources use a hard photon or a heavy initial state with a defined helicity. The initial ALP has spin zero, so for $a\to H_1\cdots H_n$ the rule (taking all hadrons as outgoing) reads $\sum_i\lambda_i=0$; this is the reading adopted in the design of `estimate-alp-exclusive-pqcd-widths` and is an interpretation, not a source statement. Which of the amplitudes survive at leading power is decided in [pqcd-alp-helicity-counting.md](pqcd-alp-helicity-counting.md), which derives $\sum_i\lambda_i=0$ for the chirality-conserving coupling $c_{GA}$ from quark-line chirality counting.

Related: [pqcd-collinear-factorization.md](pqcd-collinear-factorization.md), [pqcd-dimensional-counting-rule.md](pqcd-dimensional-counting-rule.md).
