---
title: Matching of the central-region and edge factorization formulas, and its failure at the physical B mass
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Krankl:2015fha]
provenance: literature
---

Source: [@Krankl:2015fha] (arXiv:1505.04111), Section 5 (Discussion). QCDF$_{\rm I}$ denotes the central-region formula with single-pion inputs, QCDF$_{\rm II}$ the edge formula with two-pion inputs ([dalitz-regions-and-edge-divergence.md](dalitz-regions-and-edge-divergence.md), [edge-factorization-two-pion-da.md](edge-factorization-two-pion-da.md)).

# Overlap region and matching condition

- Assumption: there is an intermediate region $\Lambda_{\rm QCD}^2/m_B^2\ll s\ll1/3$ ($s\equiv s_{+-}^{\rm low}$) where both descriptions apply. It exists if $m_B$ is large enough [@Krankl:2015fha, Sec. 5].
- Prescription: take QCDF$_{\rm II}$, replace $\Phi_{\pi\pi}$ and $F^{B\to\pi\pi}$ by their perturbative limits at $s\gg\Lambda_{\rm QCD}^2/m_B^2$, and compare with QCDF$_{\rm I}$ [@Krankl:2015fha, Eqs. (`PhipipiFact`), (`FBpipiFact`)]:
$$
\Phi_{\pi\pi}\to f_\pi^2\int du\,dv\,T_\phi(u,v)\phi_\pi(u)\phi_\pi(v),\qquad
F^{B\to\pi\pi}\to f_\pi F^{B\to\pi}(0)\int du\,T_F(u,v)\phi_\pi(u)+\cdots .
$$
- Result: the leading-power edge contributions ($\Phi_{\pi\pi}$ with $F^{B\to\pi}$; $F^{B\to\pi\pi}$ with $\phi_\pi$) reproduce the corresponding central-region diagrams analytically (checked by the authors). The other four classes of central-region diagrams (a hard gluon that becomes collinear to the pair as $s\to0$, called non-factorizable, and six-quark-operator terms) correspond to power-suppressed terms at the edge. The diagram-by-diagram correspondence therefore exists but does not respect the power counting [@Krankl:2015fha, Table 1].

# Relative size of centre and edge

At the centre there are always two hard propagators, so the amplitude is power suppressed with respect to the edge, and also suppressed by $\alpha_s(m_b)$ because the gluon is hard there and soft at the edge [@Krankl:2015fha, Sec. 5].

# Numerical test of the matching [@Krankl:2015fha, Sec. 5, Fig. 7]

- The $2\pi$LCD contribution at large $m_B^2s_{+-}$ reproduces the central-region result by construction, since $F_\pi(s)$ is forced to its perturbative limit at large $s$. Data reach only about 3 GeV, and show that the perturbative regime might lie beyond 3 GeV.
- For $m_B\sim20$ GeV there is enough phase space to reach a perturbative regime in the central region. For the real $m_B$ there seems to be no perturbative regime: the Dalitz plot is dominated by the edges.
- The mismatch at large $m_B^2s_{+-}$ from the remaining central-region terms is of the order of the perturbative contribution itself, comparable to the neglected power corrections of QCDF$_{\rm II}$.
- Since the two-pion system is not expected to factorize into single pions as early as $m_B^2s_{+-}\sim8$ GeV$^2$, the conclusion is that QCDF$_{\rm I}$ "might not be relevant in any region of the Dalitz plot" for the real $b$ quark mass [@Krankl:2015fha, Sec. 5].

# Fraction of phase space

No fractions of phase space or numerical cut in $s_{ij}$ are quoted. The only quantitative statements are the $m_B\sim20$ GeV and $m_B^2s_{+-}\sim8$ GeV$^2$ values above.
