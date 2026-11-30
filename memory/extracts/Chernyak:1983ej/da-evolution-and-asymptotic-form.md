---
title: Gegenbauer expansion, evolution and asymptotic form of meson distribution amplitudes
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chernyak:1983ej]
provenance: literature
---

Source: [@Chernyak:1983ej], Appendix B (Eqs. (B1)-(B5)), Sec. 3.7 (Eqs. (3.49)-(3.51)), Sec. 1.4, printed pages 183, 223-225, 308-310 (PDF pages 11, 51-52, 136-138). Equations read from page images (the text layer is partly garbled). Variable $\zeta=x_1-x_2$.

# Asymptotic form and conformal operators [@Chernyak:1983ej, App. B, Eqs. (B3)-(B5)]

- Multiplicatively renormalized operators are $\bar d\,\hat z\gamma_5\,C_n^{3/2}(i z\overleftrightarrow{D}/z\partial)\,u$, where $C_n^{3/2}$ are Gegenbauer polynomials, orthogonal with weight $(1-\zeta^2)$. The asymptotic amplitude follows from the Born-level two-point correlator and conformal invariance: $\varphi_{\rm as}(\zeta)=\tfrac34(1-\zeta^2)$.
- Decomposition [Eq. (B2)]: $\varphi(\zeta,\mu)=\varphi_{\rm as}(\zeta)\sum_n f^n(\mu)P_n(\zeta)$ with $P_n\propto C_n^{3/2}$ and coefficients evolving with the anomalous dimensions $\gamma_n$ (leading logarithms: $f^n(\mu_2)=f^n(\mu_1)[\alpha_s(\mu_2)/\alpha_s(\mu_1)]^{\gamma_n/b_0}$; the exponent form is consistent with the pion model, see below). The asymptotic form is purely perturbative and does not depend on the hadron; the constants $f^n$ carry the hadron dependence [@Chernyak:1983ej, App. B, after Eq. (B2)].
- Other asymptotic forms in the same appendix [Eq. (B5)]: for operators $\bar\psi\gamma_\mu(1\pm\gamma_5)\psi$ and $\bar\psi\sigma_{\mu\nu}\psi$ (twist 2): $\varphi_{\rm as}\sim(1-\zeta^2)$ with $C_n^{3/2}$; for $G_{\mu\nu}G_{\alpha\beta}$ (two gluons, twist 2): $\varphi_{\rm as}\sim(1-\zeta^2)^2$ with $C_n^{5/2}$.
- Three-particle operators [Eq. (B6)]: asymptotic amplitudes $x_1x_2x_3$ for the three-quark operators $\psi C\gamma_\mu(1\pm\gamma_5)\psi\,\psi$, $x_1x_2x_3^2$ for $\bar\psi\gamma_\mu(1\pm\gamma_5)\psi\,G_{\alpha\beta}$ ($x_3$ the gluon fraction) and $x_1^2x_2^2x_3^2$ for $G G G$ (read from the page image). The orthogonality conditions alone do not fix the polynomials in the three-particle case. The nucleon is treated in [../Chernyak:1984bm/nucleon-da-cz-model-and-moments.md](../Chernyak:1984bm/nucleon-da-cz-model-and-moments.md).

# Anomalous dimensions of the quark operators [@Chernyak:1983ej, Eq. (3.51)]

Operators $V_n=\bar\psi\gamma_\mu C_{n-1}^{3/2}\psi$ and $A_n=\bar\psi\gamma_\mu\gamma_5C_{n-1}^{3/2}\psi$ (helicity zero), $n\ge1$:
$$\gamma_n^{V}=\gamma_n^{A}=C_F\Big[1-\frac{2}{n(n+1)}+4\sum_{j=2}^{n}\frac1j\Big].$$
Tensor operators $T_n=\bar\psi\sigma_{\alpha\beta}C_{n-1}^{3/2}\psi$ (unit helicity, e.g. $\rho_\perp$): $\gamma_n^{T}=C_F\big[1+4\sum_{j=2}^n 1/j\big]$ [Eq. (3.51)].
Here the operator with $n-1$ derivatives corresponds to the polynomial $C_{n-1}^{3/2}$, so $n=1$ is the conserved axial current ($\gamma_1=0$) and $n=3$ gives the $\zeta^2$ moment. For $n=3$: $\gamma_3=C_F[1-\tfrac16+4(\tfrac12+\tfrac13)]=\tfrac43\cdot\tfrac{25}{6}=\tfrac{50}{9}$, which is the exponent $50/(9b_0)$ in the evolution of $A(\mu)$ for the model amplitude [@Chernyak:1983ej, Eq. (4.19a)] (see [meson-da-models-pion-rho.md](meson-da-models-pion-rho.md)). The consistency with Eq. (4.19a) is an arithmetic check made here. Anomalous dimensions are positive and increase with $n$, so all higher Gegenbauer terms die out and $\varphi\to\varphi_{\rm as}$ at $\mu\to\infty$, but extremely slowly [@Chernyak:1983ej, Sec. 1.4].

# Logarithmic evolution is slow in the experimental range

The source stresses that for $10\lesssim|q^2|\lesssim100$ GeV$^2$ the evolution of $\varphi(x_i,\mu)$ is very mild, so that the amplitude remains very unlike $\varphi_{\rm as}$; the true amplitude becomes close to $\varphi_{\rm as}$ only at extremely large $\mu$ [@Chernyak:1983ej, Sec. 1.4]. The scale $\bar\mu$ to be used is set by the internal momentum transfers of the process; see the example of $\chi_0\to\pi\pi$ in [quarkonium-two-meson-decays.md](quarkonium-two-meson-decays.md).

# Flavour-singlet mesons: two-gluon amplitudes [@Chernyak:1983ej, Sec. 3.7]

- A flavour-singlet meson ($\eta$, $\eta'$-type, glueball candidates) has a two-quark and a two-gluon leading-twist amplitude; for the form factor the additional diagrams of Fig. 3.14 contribute. Only mesons with $\lambda=0$ and $|\lambda|=2$ have a leading-twist two-gluon amplitude, because the gluons are transversely polarized.
- Definition for natural mesons with $\lambda=0$ [Eq. (3.47)]: matrix element of $G_{\mu\nu}(z)\exp\{\cdots\}G_{\nu\lambda}(-z)$ between vacuum and meson, with a constant of mass dimension analogous to $f_\pi$ (denoted $f_S^L$ in the source, as read) and a two-gluon amplitude $\varphi^{g}(\zeta)$; for unnatural mesons $G_{\mu\nu}$ is replaced by its dual. The two constants (for $\lambda=0$ and $|\lambda|=2$) and the shape of the gluon amplitude are unknown: QCD sum rules for gluon operators do not work well [@Chernyak:1983ej, Sec. 3.7].
- Asymptotic form of the two-gluon amplitude: $\varphi^g_{\rm as}(\zeta)\propto(1-\zeta^2)^2$ [Eq. (3.47) text and Eq. (B5c)].
- Quark and gluon operators of the same quantum numbers mix at higher order and only specific combinations renormalize multiplicatively [Eqs. (3.49), (3.50)]; the quark-gluon mixing matrix is analysed in Sec. 3.7 (not extracted).
