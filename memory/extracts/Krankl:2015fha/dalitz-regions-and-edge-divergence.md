---
title: Dalitz-plot regions of B -> pi pi pi and divergence of the central-region amplitude at the edges
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Krankl:2015fha, Virto:2016fbw]
provenance: literature
---

Source: [@Krankl:2015fha] (arXiv:1505.04111), TeX in `memory/sources/Krankl:2015fha/tex/B2pipipiFINAL.tex`, Sections 2 and 3. Notation of the source: $B^+(p)\to\pi^+(k_1)\pi^-(k_2)\pi^+(k_3)$, massless pions, $s_{ij}=(k_i+k_j)^2/m_B^2$, so $s_{12}+s_{13}+s_{23}=1$ (dimensionless, normalized to $m_B^2$).

# Regions of the Dalitz plot [@Krankl:2015fha, Sec. 2, Fig. 1]

| region | condition | configuration |
|---|---|---|
| I (central) | $s_{++}\sim s_{+-}^{\rm low}\sim s_{+-}^{\rm high}\sim 1/3$ | all three pions energetic, none collinear to another |
| IIa, IIb (edges) | one $s_{ij}\sim 0$, the other two $\sim 1/2$ | two pions collinear, recoiling against the third |
| IIIa, IIIb (corners) | two $s_{ij}\sim 0$, one $\sim 1$ | one pion soft, the other two back to back |

- Region I dominates for very heavy $B$ because the condition $m_B^2s_{ij}\gg\Lambda_{\rm QCD}^2$ holds on most of the plot. Resonances sit at the edges, with masses $m_R$ that do not scale with $m_B$, so the width of regions II and III scales as $m_R/m_B$ [@Krankl:2015fha, Sec. 2].
- The central region is computed in QCD factorization with the single-pion distribution amplitudes. A singular behaviour $1/s_{+-}^{\rm low}$ of the factorized amplitude signals a resonance at the edge [@Krankl:2015fha, Sec. 2].

# Central-region factorization formula [@Krankl:2015fha, Eq. (`eq:FactCenter`)]

$$
\langle\pi^+\pi^-\pi^+|\mathcal O_i|B^+\rangle_{s_{ij}\sim1/3}=T_i^I\otimes F^{B\to\pi}\otimes\Phi_\pi\otimes\Phi_\pi+T_i^{II}\otimes\Phi_B\otimes\Phi_\pi\otimes\Phi_\pi\otimes\Phi_\pi .
$$

Only the first term at order $\alpha_s$ is kept (the hard-spectator term needs a hard virtuality of order $m_b$ for the spectator and is dropped). The convolutions of $T_i^I(u,v)$ with $F^{B\to\pi}$ and the pion distribution amplitudes converge, with no end-point singularity [@Krankl:2015fha, Sec. 3]. The kernels $T_i^I(u,v)$ already depend on the quark momentum fractions at leading order, contrary to two-body decays.

# Behaviour of the central-region rate towards the edges [@Krankl:2015fha, Sec. 3, Fig. 3]

With $\Gamma_0=G_F^2\alpha_s^2(m_b)f_\pi^4m_B|V_{ub}V_{ud}^*|^2/(32\pi)$ and $f_+$ the $B\to\pi$ form factor:

- Towards the edge of two same-charge pions, $s_{++}\to0$ with $s_{+-}\sim1/2$: the rate stays finite, $d\Gamma/(ds_{++}ds_{+-})\sim\Gamma_0f_+(m_B^2/2)^2$ up to a coefficient of order one. No propagator becomes soft. The perturbative result should describe the rate integrated (smeared) over a suitable interval, in the sense of parton-hadron duality (region IIa contains no resonances).
- Towards the edge of two opposite-charge pions, $s_{+-}\to0$ with $s_{++}\sim1/2$:
$$
\frac{d\Gamma}{ds_{++}ds_{+-}}\sim\frac{1}{s_{+-}^2}\,\Gamma_0f_+(m_B^2/2)^2+\text{(terms regular as }s_{+-}\to0),
$$
which is not integrable. This is the edge determined by hadronic resonances (mainly the $\rho$). The red propagators of the diagrams of the central region have virtuality of order $m_b$ and become soft as $m_{\pi^+\pi^-}^2\to\Lambda_{\rm QCD}^2$ [@Virto:2016fbw].

Interpretation (not stated in the source in these words): the $1/s_{+-}^2$ in the rate is the $1/s_{+-}$ of the amplitude squared, as in the amplitude of $a\to P_1P_2P_3$ at leading power. In [@Krankl:2015fha] the cure is a different factorization theorem at the edge, not a cut; see [edge-factorization-two-pion-da.md](edge-factorization-two-pion-da.md).
