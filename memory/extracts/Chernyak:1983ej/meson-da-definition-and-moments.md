---
title: Leading-twist meson distribution amplitude, definition, normalization and moments
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Chernyak:1983ej]
provenance: literature
---

Source: [@Chernyak:1983ej], Sec. 1.4 (Eqs. (1.10)-(1.13), (1.20)) and Sec. 4.1 (Eqs. (4.1)-(4.8)), printed pages 182-186 and 230-233. Equations (1.10), (1.11) checked on page image; the sum-rule equations (4.1)-(4.5) have garbled coefficients in the text layer and are not reproduced.

# Definition

Notation of [@Chernyak:1983ej]: $\zeta=x_1-x_2$ (relative longitudinal momentum fraction; $x_1$ for the quark, $x_2$ for the antiquark, $x_1+x_2=1$), $z^2=0$, $\overleftrightarrow{D}=\overrightarrow{D}-\overleftarrow{D}$. For the charged pion [@Chernyak:1983ej, Eq. (1.10)]:

$$\langle 0|\bar d(z)\,\hat z\gamma_5\,\exp\!\Big\{ig\!\int_{-z}^{z}\!d\sigma_\lambda B_\lambda(\sigma)\Big\}u(-z)|\pi^+(p)\rangle = i(zp)\,f_\pi\int_{-1}^{1}d\zeta\,e^{i\zeta(zp)}\,\varphi_\pi^{A}(\zeta),$$

with $f_\pi=133$ MeV (so $\langle 0|\bar d(0)\gamma_\mu\gamma_5u(0)|\pi(p)\rangle=ip_\mu f_\pi$, from $\pi\to\mu\nu$). This is the normalization where $f_\pi\simeq\sqrt2\times 93$ MeV; conversions to other conventions are not stated in the source.

Normalization [@Chernyak:1983ej, Eq. (1.11)]: $\langle\zeta^0\rangle\equiv\int_{-1}^1 d\zeta\,\varphi_\pi^A(\zeta)=1$.

# Moments

Local matrix elements $\langle 0|\bar d\gamma_\mu\gamma_5(i\overleftrightarrow{D})^n u|\pi\rangle\propto (zp)^{n+1}C_n$ define the moments [@Chernyak:1983ej, Eqs. (1.12)-(1.13)]:

$$\langle\zeta^n\rangle=\int_{-1}^1 d\zeta\,\zeta^n\varphi_\pi^A(\zeta)=C_n .$$

Odd moments vanish for the pion by isospin symmetry ($\varphi(\zeta)=\varphi(-\zeta)$); symmetric and antisymmetric pieces are discussed for kaons in [kaon-da-su3-breaking.md](kaon-da-su3-breaking.md).

# Sum-rule determination

- Method: QCD (SVZ) sum rules for correlators of the operators $\bar d\hat z\gamma_5(iz\overleftrightarrow D)^n u$ with $\bar u\hat{z}\gamma_5 d$; borel parameter $M^2$ varied so that power corrections are 5-35% of the perturbative term; resonance residues and duality intervals are fit [@Chernyak:1983ej, Secs. 1.4, 4.1]. Vacuum inputs [@Chernyak:1983ej, Eq. (1.19), checked on page image]: $\langle 0|(\alpha_s/\pi)G^a_{\mu\nu}G^a_{\mu\nu}|0\rangle\simeq1.2\times10^{-2}\ {\rm GeV}^4$ and $-\langle 0|\sqrt{\alpha_s}\,\bar uu|0\rangle=1.35\times10^{-2}\ {\rm GeV}^3$. The perturbative spectral density entering the sum rule is $\frac1\pi{\rm Im}\,I^{\rm pth}_{n0}(S)=3/[4\pi^2(n+1)(n+3)]$ [@Chernyak:1983ej, Eq. (1.18)].
- Results at an intermediate scale ($M^2\sim 1$-$1.5$ GeV$^2$) [@Chernyak:1983ej, Eqs. (4.6)-(4.8)]: $f_\pi=131$ MeV (experiment $133$ MeV); $\langle\zeta^2\rangle_\pi=0.40$; $\langle\zeta^4\rangle_\pi\approx 0.24$ (stated accuracy 15-20% for $\langle\zeta^2\rangle$, 20-25% for $\langle\zeta^4\rangle$). Asymptotic-form values for comparison: $\langle\zeta^2\rangle_{\rm as}=0.20$, $\langle\zeta^4\rangle_{\rm as}=0.086$ [@Chernyak:1983ej, Sec. 4.2].
- Interpretation: the moments of the true pion amplitude are larger than the asymptotic ones, so the distribution is wider (the nonperturbative terms favour configurations in which one quark carries most of the momentum) [@Chernyak:1983ej, Sec. 4.1].
- Duality argument for large $n$: the pion contribution must fill only its own duality interval, which gives $\langle\zeta^n\rangle_\pi\sim 1/n^2$ for $n\gg1$ (as for $\varphi_{\rm as}$), and hence $\varphi_\pi(\zeta)\sim(1-\zeta^2)$ at $\zeta\to\pm1$ [@Chernyak:1983ej, Eq. (1.20) and text after it]. The prefactor in the printed Eq. (1.20) was not legible and is not recorded.

# What is known about $\varphi_\pi$ (summary list of the source)

(a) normalization $\langle\zeta^0\rangle=1$; (b) behaviour $\sim(1-\zeta^2)$ at the end points; (c) first moments $\langle\zeta^2\rangle,\langle\zeta^4\rangle$ from sum rules [@Chernyak:1983ej, Sec. 1.4, end]. These constraints are used to build the model amplitude in [meson-da-models-pion-rho.md](meson-da-models-pion-rho.md).
