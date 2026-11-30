---
title: Leading-order pi0-eta-eta' mixing and flavour matrices of the neutral mesons
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Gan:2020aco]
provenance: literature
---

Source: [@Gan:2020aco] (arXiv 2007.00664), TeX `memory/sources/Gan:2020aco/tex/eta_tmp.tex`: Eqs. (`eq:goldstones-prime`), (`LOmixing`), (`pi0-eta-mixing-eps`), (`eq:GMOR`) and the generator list in the ALP section (around the definition of $T_{\pi^0}$, $T_\eta$, $T_{\eta'}$). All statements are leading order in the quark-mass expansion in $U(3)$ chiral perturbation theory with the $U(1)_A$ anomaly mass $M_0^2$ kept; the numerical value $\theta_P=\arcsin(-1/3)$ is an additional approximation, not a leading-order result.

# Fields and the two mixing angles

The pseudoscalar matrix is $\Phi$ with diagonal entries $\pi^0/\sqrt2+\eta_8/\sqrt6+\eta_0/\sqrt3$, $-\pi^0/\sqrt2+\eta_8/\sqrt6+\eta_0/\sqrt3$ and $-2\eta_8/\sqrt6+\eta_0/\sqrt3$ [@Gan:2020aco, Eq. (`eq:goldstones-prime`)].

Octet-singlet to physical $\eta$, $\eta'$ in the isospin limit [@Gan:2020aco, Eq. (`LOmixing`)]:

$$
\begin{pmatrix}\eta_8\\ \eta_0\end{pmatrix}=\begin{pmatrix}\cos\theta_P&\sin\theta_P\\-\sin\theta_P&\cos\theta_P\end{pmatrix}\begin{pmatrix}\eta\\ \eta'\end{pmatrix}.
$$

At leading order the angle $\theta_P$ is fixed by the diagonalization of the $(\eta_8,\eta_0)$ mass matrix of the leading-order Lagrangian, which contains $M_0^2$ and the quark masses [@Gan:2020aco, Eq. (`L0`)]; the source does not write the resulting expression for $\theta_P$, and so $\theta_P$ is not a fixed number at leading order. The general leading-order expression is recorded in [Leutwyler:1997yr](../Leutwyler:1997yr/large-nc-eta-etaprime-mixing-angles.md). The source uses the value $\theta_P=\arcsin(-1/3)\approx-19.5^\circ$ as a further, convenient approximation on top of the leading-order scheme (it calls it the "standard" and "simple single-angle" choice) in several of its formulas, for example in the ALP section and in the $\eta'\to\eta\pi\pi$ amplitude; it does not derive it from the masses. The source also states that the single-angle scheme is valid only at leading order, and that the modern treatment through decay constants (two angles) is the one used in [@Feldmann:1998vh].

Isospin-breaking $\pi^0$-$\eta$ mixing angle, leading order [@Gan:2020aco, Eq. (`pi0-eta-mixing-eps`)]:

$$
\epsilon=\frac{\sqrt3\,(m_d-m_u)}{4\,(m_s-\hat m)}\approx0.012,\qquad \hat m=\frac{m_u+m_d}{2}.
$$

Sign caveat: the same paper writes $\epsilon=(\sqrt3/4)(m_u-m_d)/(m_s-\hat m)$ in the $\eta'\to3\pi$ discussion, with the opposite sign. The definition above is the one that agrees with the mass formulas below and with the generators below. This symbol $\epsilon$ is not the Dashen-theorem parameter $\epsilon$ of [@FlavourLatticeAveragingGroupFLAG:2024oxs].

# Masses including the mixing

At leading order with the $\pi^0$-$\eta$ mixing and the first-order electromagnetic shifts $\Delta_{\rm em}^{\pi,K}$ [@Gan:2020aco, Eq. (`eq:GMOR`)]:

$$
m_{\pi^0}^2=B_0(m_u+m_d)+\frac{2\epsilon}{\sqrt3}B_0(m_u-m_d),\qquad m_{\pi^+}^2=B_0(m_u+m_d)+\Delta^\pi_{\rm em},
$$
$$
m_{K^0}^2=B_0(m_d+m_s),\qquad m_{K^+}^2=B_0(m_u+m_s)+\Delta^K_{\rm em},\qquad m_\eta^2=\tfrac13B_0(m_u+m_d+4m_s)-\frac{2\epsilon}{\sqrt3}B_0(m_u-m_d).
$$

# Flavour matrices of the physical states to first order in $\epsilon$

In the basis $(\pi^0,\eta_8,\eta_0)$ rotated to the physical states without ALP mixing, with the single-angle scheme and the additional approximation $\theta_P=\arcsin(-1/3)$ (not the general leading-order angle), the source gives the diagonal flavour matrices (generators) [@Gan:2020aco, ALP section, definition of $T_P$]:

$$
T_{\pi^0}=\operatorname{diag}\!\Big(\tfrac{1+\sqrt3\epsilon}{2},\,-\tfrac{1-\sqrt3\epsilon}{2},\,-\tfrac{\epsilon}{\sqrt3}\Big),\quad
T_{\eta}=\operatorname{diag}\!\Big(\tfrac1{\sqrt6}-\tfrac{2\sqrt2\epsilon}{3},\,\tfrac1{\sqrt6}+\tfrac{2\sqrt2\epsilon}{3},\,-\tfrac1{\sqrt6}\Big),
$$
$$
T_{\eta'}=\operatorname{diag}\!\Big(\tfrac{\sqrt3-\epsilon}{6},\,\tfrac{\sqrt3+\epsilon}{6},\,\tfrac1{\sqrt3}\Big).
$$

The source works to linear order in $\epsilon$. The $\pi^0$ acquires a strange component $-\epsilon/\sqrt3$ and a difference between its $u\bar u$ and $d\bar d$ weights, and the $\eta$ and $\eta'$ acquire a $u\bar u$-$d\bar d$ asymmetry. Normalization of $\Phi$ is the one of Eq. (`eq:goldstones-prime`) ($\operatorname{tr}T^2=1/2$ at $\epsilon=0$).

# Scope

These are statements about states and masses in the chiral Lagrangian. The source does not discuss what the mixing implies for the distribution amplitudes; that is not in [@Gan:2020aco].
