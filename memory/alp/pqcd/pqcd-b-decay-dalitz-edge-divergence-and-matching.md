---
title: Central-region and edge formulas in three-body B decays, divergence at the edge and the scale where the pair stops factorizing
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Krankl:2015fha, Virto:2016fbw]
provenance: literature
---

Source-level detail: [Krankl:2015fha] (extracts under `memory/extracts/Krankl:2015fha/`). Notation of the source: $B^+\to\pi^+(k_1)\pi^-(k_2)\pi^+(k_3)$, massless pions, $s_{ij}=(k_i+k_j)^2/m_B^2$ (dimensionless), $s_{12}+s_{13}+s_{23}=1$. The $\alpha_s$ counting below refers to $B$ decays; the ALP case is discussed only in the last section.

# Statements in the source

1. **Regions.** The central region has all three $s_{ij}\sim1/3$. The edges have one $s_{ij}\sim0$ and the other two $\sim1/2$: two collinear mesons recoil against the third [Krankl:2015fha, Sec. 2].
2. **Central-region formula** (QCD factorization with single-meson distribution amplitudes):
$$
\langle\pi^+\pi^-\pi^+|\mathcal O_i|B^+\rangle_{s_{ij}\sim1/3}=T_i^I\otimes F^{B\to\pi}\otimes\Phi_\pi\otimes\Phi_\pi+T_i^{II}\otimes\Phi_B\otimes\Phi_\pi\otimes\Phi_\pi\otimes\Phi_\pi .
$$
Only the first term at order $\alpha_s$ is kept; its convolutions have no end-point singularity [Krankl:2015fha, Sec. 3].
3. **Edge formula** for $s_{ab}\ll1$, where the pair $(ab)$ replaces one meson of a two-body decay:
$$
\langle\pi^a\pi^b\pi^c|\mathcal O_i|B\rangle_{s_{ab}\ll1}=T_c^I\otimes F^{B\to\pi^c}\otimes\Phi_{\pi^a\pi^b}+T_{ab}^I\otimes F^{B\to\pi^a\pi^b}\otimes\Phi_{\pi^c}+T^{II}\otimes\Phi_B\otimes\Phi_{\pi^c}\otimes\Phi_{\pi^a\pi^b},
$$
with the two-pion distribution amplitude $\Phi_{\pi\pi}$ and the $B\to\pi\pi$ form factor $F^{B\to\pi\pi}$ as new inputs [Krankl:2015fha, Sec. 4]. See [pqcd-two-meson-da-and-timelike-form-factor.md](pqcd-two-meson-da-and-timelike-form-factor.md).
4. **Behaviour of the central-region rate towards the edges** [Krankl:2015fha, Sec. 3]:
   - same-charge pair, $s_{++}\to0$: the rate stays finite, $d\Gamma/(ds_{++}ds_{+-})\sim\Gamma_0f_+(m_B^2/2)^2$, since no propagator becomes soft;
   - opposite-charge pair, $s_{+-}\to0$:
$$
\frac{d\Gamma}{ds_{++}ds_{+-}}\sim\frac{1}{s_{+-}^2}\,\Gamma_0f_+(m_B^2/2)^2+\text{(terms regular as }s_{+-}\to0),
$$
which is not integrable. Here $\Gamma_0=G_F^2\alpha_s^2(m_b)f_\pi^4m_B|V_{ub}V_{ud}^*|^2/(32\pi)$ and $f_+$ is the $B\to\pi$ form factor. Propagators of virtuality of order $m_b$ become soft when $m_{\pi^+\pi^-}^2\to\Lambda_{\rm QCD}^2$ [Virto:2016fbw]. Resonances (mainly the $\rho$) sit at this edge.
5. **Overlap condition.** Both formulas are assumed to apply in an intermediate region $\Lambda_{\rm QCD}^2/m_B^2\ll s\ll1/3$, which exists only if $m_B$ is large enough. Replacing $\Phi_{\pi\pi}$ and $F^{B\to\pi\pi}$ in the edge formula by their perturbative limits reproduces analytically the leading-power central-region diagrams; the other central-region diagram classes correspond to power-suppressed terms at the edge [Krankl:2015fha, Sec. 5, Table 1].
6. **Scale below which the pair does not factorize.** The two-pion system is not expected to factorize into single pions as early as $m_B^2s_{+-}\sim8$ GeV$^2$ (the pair invariant mass squared; data on $F_\pi$ reach only about 3 GeV). For $m_B\sim20$ GeV the phase space is large enough for a perturbative central region. For the physical $m_B$ the overlap region does not seem to exist, and the source concludes that the central-region formula "might not be relevant in any region of the Dalitz plot" [Krankl:2015fha, Sec. 5, Fig. 7].
7. No fraction of phase space and no numerical cut in $s_{ij}$ are quoted in the source.

# Interpretation for $a\to3P$ (not a source statement)

- The $1/s_{+-}^2$ in the rate is the $1/s_{+-}$ of the amplitude squared. It has the same origin as the $m_a^2/s_{ij}$ pole of the leading-order amplitude for $a\to P_1P_2P_3$ in [pqcd-alp-da-convolution.md](pqcd-alp-da-convolution.md) and [pqcd-alp-three-pseudoscalar-hard-scattering.md](pqcd-alp-three-pseudoscalar-hard-scattering.md). Whether this pole occurs only for opposite-charge pairs in $a\to3P$ is a property of the ALP amplitude to be read from those records, not from [Krankl:2015fha].
- Using the $B$-decay prescription for $a\to3P$ means: (i) taking the pair $(ij)$ at small $s_{ij}$ as one object with a timelike form factor, (ii) separating the two descriptions where an overlap region exists, and (iii) calling the method unusable at $m_a$ below the value where no overlap region exists. All three are transfers made here, not statements of the source. The value $m_B^2s_{+-}\sim8$ GeV$^2$ is a property of the pion pair in $B$ decays; its use as a threshold in $s_{ij}$ for $a\to3P$ is an assumption, to be checked against the shares of the integral by $y_{\rm low}$ in [pqcd-alp-da-convolution.md](pqcd-alp-da-convolution.md).
- Related records: [pqcd-perturbative-fraction-criterion-and-soft-alternatives.md](pqcd-perturbative-fraction-criterion-and-soft-alternatives.md), [pqcd-kt-sudakov-resummation-scope.md](pqcd-kt-sudakov-resummation-scope.md).
