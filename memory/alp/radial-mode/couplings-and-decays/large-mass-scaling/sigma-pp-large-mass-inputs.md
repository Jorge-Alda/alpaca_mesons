---
title: Inputs for the large-mass behaviour of sigma -> P_i P_j in the only-up model
status: mixed
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [DiLuzio:2026poh, Murayama:2026ioh, Alda:2026nrd]
provenance: assumption
---

# Inputs for the large-$m_\sigma$ behaviour of $\Gamma(\sigma\to P_iP_j)$

This record lists the inputs used by the records of this folder. It adds no new result; each item points to the record where it is derived or to the stated assumption.

## Model and conventions

- Only-up model of DiLuzio:2026poh and Murayama:2026ioh, charges $(n_u,n_d,n_s)=(1,0,0)$, $f_a=f_\varphi$, $\theta=0$, CP-conserving vacuum, leading $U(3)$ chiral order, tree level: [radial-mode decay record](../finite-mixing/murayama-sigma-two-pseudoscalar-decays.md), section "Inputs and assumptions". Conventions of Alda:2026nrd ($U=\exp(i\Phi/f_\pi)$, $\langle\lambda_k\lambda_l\rangle=2\delta_{kl}$).
- Quark source $\widehat M=\operatorname{diag}[m_u(1+\sigma/f_a)e^{-ia/f_a},m_d,m_s]$ in the partonic convention $-\bar q_R\widehat Mq_L-\bar q_L\widehat M^\dagger q_R$, with $\widehat S_{10}=m_ue_1$, $\widehat P_{01}=\widehat P_{11}=-m_ue_1$, $\widehat S_{12}=-\tfrac{m_u}{2}e_1$, $e_1=\operatorname{diag}(1,0,0)$: same record, section "Dressed source and field expansion". Hence the only coupling of $\sigma$ to quarks without ALPs is $\mathcal L\supset-(m_u/f_a)\,\sigma\,\bar uu$.

## Vertex and width

- Width, for $m_\sigma>m_i+m_j$:
$$
\Gamma(\sigma\to P_iP_j)=\frac{|g_{ij}|^2}{16\pi m_\sigma^3(1+\delta_{ij})}\sqrt{[m_\sigma^2-(m_i+m_j)^2][m_\sigma^2-(m_i-m_j)^2]},
$$
  with $\mathcal L\supset-\tfrac12\sigma\sum_{ij}g_{ij}P_iP_j$: [radial-mode decay record](../finite-mixing/murayama-sigma-two-pseudoscalar-decays.md), section "Charged states, width and limits".
- Charged channels: $g_{\pi^+\pi^-}=g_{K^+K^-}=B_0m_u/f_a$, independent of momenta; $g_{K^0\bar K^0}=0$. Same section.
- Neutral channels (the four neutral poles $a,\pi^0,\eta,\eta'$, each with an ALP component): invariant polar vertex in terms of $\widehat S_{10}$, $\widehat P_{11}$, $\widehat S_{12}$, $\mathbb M_{m_r^2}^{-1}(\widehat P_{01})$ and the pole normalization $N(m_r^2)=1+\tfrac{2B_0^2f_\pi^2}{f_a^2}\langle\mathbb M_{m_r^2}^{-1}(\widehat P_{01})^2\rangle$; the term $m_\sigma^2-m_i^2-m_j^2$ is the on-shell contribution of $\sigma(\partial a)^2/f_a$. Same record, section "Polar vertex". In the only-up model this reduces to the closed form
$$
g_{ij}=\frac{m_\sigma^2-m_i^2-m_j^2+m_i^2m_j^2f_a^2/(B_0m_uf_\pi^2)}{f_a\sqrt{N(m_i^2)N(m_j^2)}},
$$
  checked numerically to $<10^{-8}$ relative (same record, Verification table). The Cartesian form of the same on-shell vertex is $g_{ij}=\{2\lambda f_a+\tfrac{2B_0^3f_\pi^2}{f_a^3}\langle\widehat S_{10}\{\mathbb M_{m_i^2}^{-1}(\widehat P_{01}),\mathbb M_{m_j^2}^{-1}(\widehat P_{01})\}\rangle\}/\sqrt{N(m_i^2)N(m_j^2)}$ (same record, section "Cartesian derivation").
- Pole masses $m_r$ and $N(m_r^2)$ come from the exact finite-mixing pole equation; at fixed $f_a$ they do not depend on $m_\sigma$ or on $\lambda$. Same record, section "Pole equation and ALP-dependent field change".

## Radial mass and couplings

- $m_\sigma^2=B_0m_uf_\pi^2/f_a^2+2\lambda f_a^2$ with $\lambda>0$ the quartic coupling: same record, section "Cartesian derivation".
- $f_a=\sqrt2\,m_u/\kappa_u$: [`only_up_inputs.py`](../../../../../scripts/implementation/only_up_inputs.py).
- Unitarity: primary tree-level bounds $\lambda\le2\pi$ from the $\{aa,\sigma\sigma\}$ channels, i.e. $m_\sigma^2\le4\pi f_a^2+B_0m_uf_\pi^2/f_a^2$ ([unitarity record](../murayama-alp-unitarity.md), part C), and $\kappa_u\le16\pi f_\pi/B_0$ from $aP_3\to P_3P_3$ ([implementation record](../only-up-unitarity-bounds-implementation.md)).

## Numerical constants

From [`only_up_inputs.py`](../../../../../scripts/implementation/only_up_inputs.py) (GeV): $m_{\pi^\pm}=0.13957061$, $f_\pi=0.0923$, $m_u=2.20\times10^{-3}$, $m_d=4.69\times10^{-3}$, $m_s=92.74\times10^{-3}$, $B_0=m_{\pi^\pm}^2/(m_u+m_d)$, $m_{\eta'}=0.95778$. The sources of these values are those stated in the [width implementation record](../finite-mixing/murayama-sigma-width-implementation.md) and its input module; no new physical input is introduced here.

## Assumption specific to this folder

**Assumption (large-mass limit).** "Large $m_\sigma$" means $m_\sigma\to\infty$ at fixed $f_a$ (fixed $\kappa_u$), with $m_\sigma$ varied through $\lambda$. Then $m_r$ and $N(m_r^2)$ are constants. The growth of $\lambda\simeq m_\sigma^2/(2f_a^2)$ eventually violates the unitarity bound above; results beyond that mass describe no consistent model at tree level.
