---
title: Charged kaon decay to two pions and an ALP at leading chiral order
status: derived
created: 2026-11-27
updated: 2026-12-01
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

# Charged kaon decay to two pions and an ALP

## Inputs and assumptions

Use the one-ALP three-meson interactions and no-mixing prescription in [the leading-order derivation](alp-phi3-lo-chipt-derivation.md) and [the Appendix A extract](../../extracts/Alda:2026nrd/appendix-a-expansion.md) [@Alda:2026nrd]. The inverse mass map is specified in [the finite-mixing record](alp-finite-mixing-three-pion-amplitudes.md). Natural units, the mostly-minus metric, $S=1+iT$, and $u,d,s$ flavor order are used. Work at tree level and first order in $1/f_a$ in the strong leading-order chiral Lagrangian. Electromagnetic and nonleptonic weak interactions, resonances, loops, and higher chiral orders are omitted. In particular, this is not the complete weak kaon-decay amplitude. The neutral pion generator is kept generic, $\lambda_{\pi^0}=\operatorname{diag}(d_u,d_d,d_s)$ (rechecked 2026-12-01); the ideal case is $(1,-1,0)$. The perturbative no-mixing prescription requires separation from the neutral-kaon pole and sufficiently small ALP–meson mixing.

## Derivation

For $K^+(p)\to\pi^+(p_+)\pi^0(p_0)a(q)$, the incoming $K^+$ and outgoing $\pi^+$ correspond to $\sqrt2 E_{us}$ and $\sqrt2 E_{du}$ in the vertex. With $\mathbb M_a^{-1}(C)$ as defined in the input records, direct field differentiation of the axial kinetic and pseudoscalar mass terms gives

$$
\mathcal M=\frac{[\mathbb M_a^{-1}(C)]_{sd}}{f_af_\pi}\,q\cdot(p_+-p_0),
\qquad
[\mathbb M_a^{-1}(C)]_{sd}
=-\frac{B_0(m_s+m_d)(c_q^{AP})_{sd}}
{B_0(m_s+m_d)-m_a^2}.
$$

The pseudoscalar-source contact term vanishes for these generators. At one ALP and three mesons the vector and scalar sources vanish by meson-number parity in the leading strong chiral Lagrangian. Electric charge conservation permits $d$–$s$ entries, and this vertex selects the row-$s$, column-$d$ entry; Hermiticity relates it to the complex conjugate of the $ds$ entry.

Therefore, with $m_{K^0}^2=B_0(m_s+m_d)$ at leading order,

$$
\boxed{\mathcal M=-\frac{m_{K^0}^2(c_q^{AP})_{sd}}
{f_af_\pi(m_{K^0}^2-m_a^2)}\,q\cdot(p_+-p_0).}
$$

The result includes no terms proportional to $c_q^{VS}$ within the stated strong-interaction scope. Diagonal couplings can contribute through nonleptonic weak vertices, which are not specified by the strong chiral inputs used here.

## Verification

The deterministic SymPy derivation and unit tests are run with

```bash
.venv/bin/python scripts/derive_kplus_pi_pi_alp.py
.venv/bin/python scripts/derive_kplus_pi_pi_alp.py --test
```

The tests check flavor selection, the soft massless ALP limit and momentum conservation. The component calculation uses the same conjugate outgoing charged-state convention as [the flavor-changing two-meson record](../two-pseudoscalar/alp-flavour-violating-two-pseudoscalar-amplitudes.md). The expression has mass dimension zero.

## Recheck with a generic diagonal $\pi^0$ generator (2026-12-01)

Take $\lambda_{\pi^0}=\operatorname{diag}(d_u,d_d,d_s)$ and arbitrary sources: diagonal (flavour-conserving) entries plus $sd$ and $ds$ entries in both $\mathbb M_a^{-1}(C)$ and $c_q^{AP}$. The $K^+\pi^-$ matrices $E_{us},E_{du}$ multiply to $E_{ds}$, so every trace selects the $sd$ source entry.

- Flavour-conserving diagonal couplings give exactly zero, for any $d_i$. The $ds$ entry also drops.
- Kinetic coefficients ($\partial K^+$, $\partial\pi^-$, $\partial\pi^0$) are $-\tfrac{h_{sd}}{3f_af_\pi}(d_u+d_d-2d_s)$, $+\tfrac{h_{sd}}{3f_af_\pi}(2d_d-d_u-d_s)$, $-\tfrac{h_{sd}}{3f_af_\pi}(d_d+d_s-2d_u)$.
- The pseudoscalar-mass contact term is $\tfrac{B_0(m_d+m_s)(c_{sd}+h_{sd})}{3f_af_\pi}(d_u+d_d+d_s)$. It vanishes only for $\operatorname{tr}\lambda_{\pi^0}=0$, so it is not zero in general.
- With $h_{sd}=-m_{K^0}^2c_{sd}/(m_{K^0}^2-m_a^2)$ (no trace term for an off-diagonal entry) and $q\cdot p=q\cdot p_++q\cdot p_0+m_a^2$:

$$
\boxed{\mathcal M=\frac{m_{K^0}^2\,(c_q^{AP})_{sd}}{f_af_\pi(m_{K^0}^2-m_a^2)}
\Big[d_d\,q\cdot p_++d_u\,q\cdot p_0-d_s\,q\cdot p\Big].}
$$

For $(d_u,d_d,d_s)=(1,-1,0)$ this reduces to the previous boxed result. A nonzero $d_s$ (for example $\pi^0$–$\eta$ mixing) adds a term $\propto q\cdot p$; the amplitude still vanishes in the soft-ALP limit $q\to0$ for $m_a\to0$. Isospin breaking in $d_u\neq-d_d$ changes the $q\cdot(p_+-p_0)$ structure into $d_d\,q\cdot p_++d_u\,q\cdot p_0$. The width record assumes the ideal case and needs revision if these deviations are kept.

Checks: `.venv/bin/python scripts/derive_kplus_pi_pi_alp_generic_pi0.py [--test]` (diagonal-source cancellation, closed form, ideal limit).
