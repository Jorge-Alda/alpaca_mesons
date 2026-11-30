---
title: HMChPT non-resonant amplitude and its exponential extrapolation from the soft-meson region to the Dalitz plot
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Cheng:2007si]
provenance: literature
---

Source: [@Cheng:2007si] (arXiv:0704.1049), TeX in `memory/sources/Cheng:2007si/tex/Bnonres-cor.tex`, Abstract and Section on non-resonant contributions. Notation: $p_B$, $p_i$ momenta, $s_{ij}=(p_i+p_j)^2$ (dimensionful), $m_i$ meson masses.

# Soft-meson matching and its failure

- The non-resonant current-induced amplitude from $B\to P_1P_2$ is computed in heavy-meson chiral perturbation theory (HMChPT), which requires two final pseudoscalars to be soft, with momentum below the chiral symmetry breaking scale $\Lambda_\chi\approx0.83$ to $1.0$ GeV. For three-body charmless $B$ decays the phase space where chiral perturbation theory applies is only a small fraction of the Dalitz plot; no number is given [@Cheng:2007si].
- If the soft-meson result is used over the whole plot the rate is greatly overestimated: $\bar B^0\to K^+K^-\bar K^0$ from the current-induced process alone gives $77\times10^{-6}$ against the measured total $25\times10^{-6}$ [@Cheng:2007si]. In [@Cheng:2013dua] the non-resonant $B^-\to\pi^+\pi^-\pi^-$ from HMChPT is about $75\times10^{-6}$, against about $5.3\times10^{-6}$ measured by BaBar.

# Prescription

Soft-meson amplitude times an exponential [@Cheng:2007si, Eq. (`eq:ADalitz`)]:

$$
A_{\rm current\text{-}ind}=A^{\rm HMChPT}_{\rm current\text{-}ind}\;e^{-\alpha_{\rm NR}\,p_B\cdot(p_1+p_2)}\,e^{i\phi_{12}},
$$

so that HMChPT is recovered for $p_1,p_2\to0$. The parameter is fixed on the tree-dominated non-resonant $B^-\to\pi^+\pi^-\pi^-$ rate:
$$
\alpha_{\rm NR}=0.103^{+0.018}_{-0.011}\ {\rm GeV}^{-2},
$$
close to the dimensional estimate $\alpha_{\rm NR}\sim O(1/(2m_B\Lambda_\chi))$ [@Cheng:2007si, Eq. (`eq:alpha`)]. The phase $\phi_{12}$ is set to zero for simplicity. $\alpha_{\rm NR}$ is assumed universal and used to predict other modes.

# Other points

- The earlier approach, applying HMChPT only to the strong vertex with a pole form factor $F(s,m)=(\Lambda^2-m^2)/(\Lambda^2-s)$, $\Lambda=m+\Lambda_{\rm QCD}$, gave non-resonant rates that were too small; the authors call this form factor somewhat arbitrary [@Cheng:2007si].
- A second non-resonant source, the matrix elements of scalar densities such as $\langle K\bar K|\bar ss|0\rangle$, is fitted with a parameter $\sigma_{\rm NR}$ from $\bar B^0\to K_SK_SK_S$, with form factor $F^{KKK}(q^2)=1/(1-q^2/\Lambda_\chi^2)$, $\Lambda_\chi=0.83$ GeV for the chiral-limit relations [@Cheng:2007si].
- The approach is explicitly exploratory and model dependent. No quoted fraction of phase space is assigned to HMChPT versus extrapolation.
