---
title: eta and eta' leading-twist DA shape parameters c_2, c_4 and mixing inputs at 1 GeV
status: literature
created: 2026-11-28
updated: 2026-11-28
bibtex_keys: [Agaev:2014wna, Feldmann:1998vh]
provenance: literature
---

Source: [@Agaev:2014wna] (arXiv 1409.4311); TeX in `memory/sources/Agaev:2014wna/tex/140914.tex`. All nonperturbative inputs refer to the scale $\mu_0=1$ GeV, with $n_f=4$ and two-loop $\alpha_s$, $\Lambda^{(4)}_{\rm QCD}=326$ MeV, $\alpha_s(\mu_0)=0.494$. Decay-constant normalization: $f_\pi=131$ MeV.

# Definitions

- Flavour-singlet and octet quark DAs [@Agaev:2014wna, Eq. (`phiq`)]: $\phi_M^{(1,8)}(u,\mu)=6u\bar u\big[1+\sum_{n=2,4,\dots}c^{(1,8)}_{n,M}(\mu)\,C_n^{3/2}(2u-1)\big]$, even $n$ only because of $C$ parity ($\phi(u)=\phi(\bar u)$).
- Gluon DA, $\phi_M^{(g)}(u,\mu)=30u^2\bar u^2\sum_{n=2,4,\dots}c^{(g)}_{n,M}(\mu)\,C_{n-1}^{5/2}(2u-1)$ [@Agaev:2014wna, Eq. (`phig`)], defined by $\langle0|G_{n\xi}\widetilde G^{n\xi}|M\rangle=\frac{C_F}{2\sqrt3}f_M^{(1)}(pn)^2\int du\,e^{-iz_{21}^u(pn)}\phi_M^{(g)}(u,\mu)$, antisymmetric in $u\leftrightarrow\bar u$. Octet coefficients renormalize multiplicatively at LO; singlet quark and gluon coefficients mix at LO.
- Singlet coupling runs through the axial anomaly: $f_M^{(1)}(\mu)=f_M^{(1)}(\mu_0)\{1+\frac{2n_f}{\pi\beta_0}[\alpha_s(\mu)-\alpha_s(\mu_0)]\}$ [@Agaev:2014wna, Eq. (`eq:anomaly`)].
- Exact $SU(3)$ limit: $\eta=\eta_8$, $\eta'=\eta_1$, $f_\eta^{(s)}=-\sqrt2f_\eta^{(q)}$, $f_{\eta'}^{(s)}=f_{\eta'}^{(q)}/\sqrt2$, $f_\eta^{(q)}=f_\pi$ [@Agaev:2014wna, Sec. 2].

# Mixing inputs (quark-flavour scheme, called the FKS scheme in the source)

- Default set, from [@Feldmann:1998vh]: $f_q=(1.07\pm0.02)f_\pi$, $f_s=(1.34\pm0.06)f_\pi$, $\varphi=39.3^\circ\pm1.0^\circ$ [@Agaev:2014wna, Eq. (`FKSvalues-old`)].
- Alternative from a later analysis of fewer processes: $f_q=(1.09\pm0.03)f_\pi$, $f_s=(1.66\pm0.06)f_\pi$, $\varphi=40.7^\circ\pm1.4^\circ$ [@Agaev:2014wna, Eq. (`FKSvalues-new`)]; the difference is treated as an intrinsic uncertainty of the scheme. The scheme is assumed valid at $\mu_0=1$ GeV.

# Sample shape-parameter sets at $\mu_0=1$ GeV

| Model | $c_2^{(q)}$ | $c_2^{(s)}$ | $c_4^{(q)}$ | $c_4^{(s)}$ | $c_2^{(g)}$ |
|---|---|---|---|---|---|
| I | 0.10 | 0.10 | 0.10 | 0.10 | $-0.26$ |
| II | 0.20 | 0.20 | 0.0 | 0.0 | $-0.31$ |
| III | 0.25 | 0.25 | $-0.10$ | $-0.10$ | $-0.25$ |

[@Agaev:2014wna, Table `tab:models`]. The quark coefficients are chosen to cover popular pion-DA models (Model I: the pion DA used in the source's earlier analysis of Belle data; II: a typical ansatz in $B\to\pi$ literature; III: negative $c_4$) and the gluon coefficient is fitted to the transition-form-factor data. The paper assumes $c_n^{(s)}=c_n^{(q)}$ ($SU(3)$ breaking neglected); setting $c_n^{(s)}=0$ would change $\gamma^*\gamma\to\eta$ by $+5$-$6\%$ and $\gamma^*\gamma\to\eta'$ by $-4$-$5\%$ for $Q^2>5$ GeV$^2$. These are model choices of the source, not measured values; the gluon DA mainly affects the $\eta'$.
- The source notes that the pion-DA shape parameters needed for $c_n^{(q)}$ are not settled (BaBar and Belle $\pi^0$ transition-form-factor data disagree) [@Agaev:2014wna, Sec. on parameters].
