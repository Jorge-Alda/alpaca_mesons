---
title: ALPINIST meson-mixing and B-decay production prescription
status: literature
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Jerhot:2022chi]
provenance: literature
---

# ALPINIST meson-mixing and B-decay production prescription

Source: [@Jerhot:2022chi], arXiv source `ALPINIST.tex`; equation numbers from the arXiv PDF. The study is for beam dumps (70, 120, 400 GeV).

- $\theta_{aP}=\frac{f_\pi}{f_a}\frac{K_{aP}m_a^2+m_{aP}^2}{m_a^2-m_P^2}$ (Eq. (3.5)), valid for $|\theta_{aP}|^2\ll1$; $K$ and $m^2_{aP}$ use $\kappa_q=m_q^{-1}/{\rm Tr}\,m_q^{-1}$ (App. A.2), and the authors note the result is not rotation invariant. [@Jerhot:2022chi]
- Yield: $\frac{d^2N}{d\theta_a dE_a}=|F_{\rm VMD}(m_a)|^2\sum_P\frac{\hat\alpha_s^2(m_a)}{\hat\alpha_s^2(m_P)}|\theta_{aP}|^2\frac{d^2N_P}{d\theta_P dE_P}$ (Eq. (3.6)). [@Jerhot:2022chi]
- $F_{\rm VMD}=1$ ($m\le1.4$ GeV), cubic interpolation to 2 GeV, $(1.4/m)^4$ to 3 GeV, 0 above (Eq. (3.7)). $\hat\alpha_s=1$ ($m\le1$ GeV), interpolation to 1.5 GeV, one-loop form above (Eq. (3.8); the source prints $4\pi/7\log(m/0.34)^2$). [@Jerhot:2022chi]
- Meson spectra: PYTHIA 8.2 `SoftQCD:all`; the ALP keeps the meson three-momentum in the $pp$ CM frame, then is boosted to the lab (App. D). The fixed-energy alternative gives a significantly different distribution for small boosts. [@Jerhot:2022chi, Sec. 3.2, App. D]
- $B\to K^{(*)}a$: $\Gamma$ formulas and form factors in App. B (Eqs. (B.3)-(B.5)), with the two-loop gluon-induced $b\to s$ coupling (Eq. (A.9)). [@Jerhot:2022chi]
- The source states that the stronger high-mass suppression than in the DUNE study is chosen to be conservative. [@Jerhot:2022chi, Sec. 3.2]
