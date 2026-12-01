---
title: Neutral kaon decays to two neutral pions and an ALP at leading chiral order
status: derived
created: 2026-12-01
updated: 2026-12-01
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

# $K^0,\bar K^0,K_L\to\pi^0\pi^0a$ at LO

## Inputs and assumptions

Same scope and conventions as [the charged-kaon record](kplus-piplus-pi0-alp-lo.md): strong LO chiral Lagrangian, tree level, $O(1/f_a)$, no weak vertices, no-mixing parametrization of [Alda:2026nrd]. Generic neutral generator $\lambda_{\pi^0}=\operatorname{diag}(d_u,d_d,d_s)$, with generic diagonal plus $sd$/$ds$ source entries; $(c_q^{AP})_{ds}=(c_q^{AP})_{sd}^*$. Fields: $K^0=\sqrt2E_{ds}$ (annihilates incoming $K^0$), $\bar K^0=\sqrt2E_{sd}$. The two $\pi^0$ are labelled to get the full vertex, so no symmetry factor is in $\mathcal M$ (it appears in the width, $1/2$).

## Amplitudes

The trace selects $h_{sd}$ for $K^0$ and $h_{ds}$ for $\bar K^0$; diagonal (flavour-conserving) couplings give zero. $d_u$ drops out. With $p_{1,2}$ the pion momenta and $q=p_K-p_1-p_2$ the ALP momentum (not a CP-mixing parameter),

$$
F\equiv(d_d-d_s)^2\,q\cdot(p_1+p_2)-2d_dd_s\,m_a^2,
$$

$$
\boxed{\mathcal M(K^0)=\frac{m_{K^0}^2(c_q^{AP})_{sd}}{\sqrt2f_af_\pi(m_{K^0}^2-m_a^2)}F,\qquad
\mathcal M(\bar K^0)=\frac{m_{K^0}^2(c_q^{AP})_{ds}}{\sqrt2f_af_\pi(m_{K^0}^2-m_a^2)}F.}
$$

(using $q\cdot p=q\cdot(p_1+p_2)+m_a^2$ and $h_{sd}=-m_{K^0}^2c_{sd}/(m_{K^0}^2-m_a^2)$.) Ideal case $(d_d,d_s)=(-1,0)$: $F=q\cdot(p_1+p_2)$. A nonzero $d_s$ adds $-2d_dd_sm_a^2$ and modifies the coefficient; the soft limit $q\to0$, $m_a\to0$ still vanishes.

## $K_L$ with complex $\epsilon_K$

The chiral fields obey $CP\,K^0=-\bar K^0$ ($\Phi\to-\Phi^T$), so $K_2=(K^0+\bar K^0)/\sqrt2$ is CP-odd and (the same state as the PDG-convention $K_L$ with $\bar K^0_{\rm PDG}=-\bar K^0_\chi$)

$$
|K_L\rangle=\frac{(1+\epsilon_K)|K^0\rangle+(1-\epsilon_K)|\bar K^0\rangle}{\sqrt{2(1+|\epsilon_K|^2)}}.
$$

$$
\boxed{\mathcal M(K_L)=\frac{(1+\epsilon_K)(c_q^{AP})_{sd}+(1-\epsilon_K)(c_q^{AP})_{ds}}
{2\sqrt{1+|\epsilon_K|^2}}\;\frac{m_{K^0}^2}{f_af_\pi(m_{K^0}^2-m_a^2)}\,F.}
$$

With $c_{sd}=|c|e^{i\varphi}$: numerator $=2\operatorname{Re}c_{sd}+2i\epsilon_K\operatorname{Im}c_{sd}$. So for a CP-conserving (real) coupling $K_L$ has the unsuppressed $2\operatorname{Re}c_{sd}$ term and $\epsilon_K$ only normalizes; $\operatorname{Im}c_{sd}$ (CP-violating ALP coupling) enters multiplied by $\epsilon_K$. Caveat: $\epsilon_K$ is defined relative to the phase convention above; $m_{K^0}$ is the LO mass and $K_L$–$K_S$ mass splitting and weak amplitudes are ignored.

Verification: `.venv/bin/python scripts/derive_k0_pi0_pi0_alp.py [--test]`.
