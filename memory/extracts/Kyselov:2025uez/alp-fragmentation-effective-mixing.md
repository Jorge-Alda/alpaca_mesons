---
title: ALP production in Lund-string hadronisation
status: literature
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Kyselov:2025uez]
provenance: literature
---

# ALP production in Lund-string hadronisation

Source: [@Kyselov:2025uez], arXiv source `main.tex`; equation numbers from the arXiv PDF.

- Lund fragmentation function used for a hadron or exotic state of mass $m_h$: $f_h(z)=\frac{(1-z)^a}{z}\exp[-\frac{b}{z}(m_h^2+p_T^2)]$. [@Kyselov:2025uez, Eq. (24)]
- Implementation: when PYTHIA8 creates $m^0$ during fragmentation it is replaced by $X$ with a seed probability of order 0.01, and the event is reweighted to $|\Theta_{m^0X}|^2$. Because the true $m_X$ is used, kinematics and yield depend on the mass without a meson-to-ALP momentum map. [@Kyselov:2025uez, Sec. V A]
- For ALPs $\Theta_{m^0a}=\theta_{m^0a}+\sum_{m^{0\prime}\neq m^0}c_{m^{0\prime}}\theta_{m^{0\prime}a}+\Delta(\kappa)$ (Eq. (26)); explicit forms are Eqs. (B3)-(B5). They are obtained from $\pi^0 m^0\to\pi^0 a$ and extrapolated to the fragmentation chain. [@Kyselov:2025uez, Sec. IV B, App. B]
- Mixing angles for general $c_u,c_d,c_s,c_G$ at first order in $f_\pi/f_a$ and in $\delta=(m_d-m_u)/(m_d+m_u)$: Eqs. (A6)-(A9), with $f_\pi\approx 93$ MeV and $\mathcal L\supset c_G\frac{\alpha_s}{4\pi}\frac{a}{f_a}G\tilde G$. [@Kyselov:2025uez, Eq. (8), App. A]
- Only ground states $\pi^0,\eta,\eta',\rho^0,\omega,\phi$ are included (Eq. (28)). Results for $m_X\gtrsim 1$ GeV are called conservative; the vicinities of $m_{\pi^0,\eta,\eta'}$ are excluded because the small-mixing expansion fails. [@Kyselov:2025uez, Secs. II, V A]
- LHC forward tune used for $\eta\geq 9$; the yield uncertainty from varying that tune, shown for dark photons, is mostly within 20% and stated to be very similar for the other models. [@Kyselov:2025uez, Sec. VII A]
