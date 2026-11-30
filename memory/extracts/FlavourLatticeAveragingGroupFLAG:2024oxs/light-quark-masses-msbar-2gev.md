---
title: FLAG 2024 light-quark masses m_u, m_d, m_s in MS-bar at 2 GeV
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [FlavourLatticeAveragingGroupFLAG:2024oxs]
provenance: literature
---

Source: [@FlavourLatticeAveragingGroupFLAG:2024oxs] (arXiv 2411.04268), TeX `memory/sources/FlavourLatticeAveragingGroupFLAG:2024oxs/tex/qmass/qmass_mudms.tex`, Secs. "Lattice determination of $m_s$ and $m_{ud}$" and "Lattice determination of $m_u$ and $m_d$".

Scheme and scale: $\overline{\rm MS}$ at $\mu=2$ GeV, the scale stated as standard in the section introduction and in the caption of the $m_u$, $m_d$ table. FLAG also gives renormalization-group-invariant values (not used here).

# Averages (MeV)

| Quantity | $N_f=2+1$ | $N_f=2+1+1$ | Reference in source |
|---|---|---|---|
| $m_u$ | $2.27(9)$ | $2.14(8)$ | Eq. (`eq:mumd`), Eq. (`eq:mumd 4 flavour`) |
| $m_d$ | $4.67(9)$ | $4.70(5)$ | same |
| $m_u/m_d$ | $0.485(19)$ | $0.465(24)$ | same |
| $m_{ud}=\tfrac12(m_u+m_d)$ | $3.387(39)$ | $3.427(51)$ | Eqs. (`eq:nf3msmud`), (`eq:nf4msmud`) |
| $m_s$ | $92.4(1.0)$ | $93.46(58)$ | same |
| $m_s/m_{ud}$ | not quoted here | $27.227(81)$ | Sec. "$m_s$ and $m_{ud}$" |

The $N_f=2+1$ individual $m_u$, $m_d$ rest on a single calculation. The $N_f=2+1+1$ values for $m_u$ and $m_d$ combine two collaborations; the source notes a $2.2\sigma$ difference for $m_u$ and a $1.7\sigma$ difference for $m_u/m_d$ between them.

# Isospin-breaking convention and cautions

- The averages for $m_u$ and $m_d$ come from calculations that include isospin-breaking effects (quark-mass difference and electromagnetism) without phenomenological input; every result used is electro-quenched (no electromagnetic effect on sea quarks). The source estimates a roughly $3\%$ effect on the quark masses from this, comparable to the quoted error.
- The source states that $m_u=0$ is excluded at $26$ standard deviations.
- The source defines its own $\epsilon$ as the violation of Dashen's theorem, $\epsilon=(\Delta M_K^2-\Delta M_\pi^2)_\gamma/\Delta M_\pi^2$ with FLAG averages $0.79(6)$ ($N_f=2+1+1$) and $0.73(17)$ ($N_f=2+1$). It is unrelated to the $\pi^0$-$\eta$ mixing angle of [@Gan:2020aco].
- The source notes that $\Delta M_\pi^2$ receives no $O(m_u-m_d)$ correction, by $G$-parity of the pion triplet.
