---
title: Pion and kaon distribution amplitude inputs: decay constants and Gegenbauer coefficients
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Ball:2006wn, RQCD:2019osh, Chernyak:1983ej]
provenance: literature
---

Definitions, expansion and conventions: [pqcd-meson-da-definition-and-normalization.md](pqcd-meson-da-definition-and-normalization.md). Decay constants here are in the $f_\pi\simeq131$ MeV convention unless stated.

# Sum rules and light-cone sum rules at $\mu=1$ and $2$ GeV [@Ball:2006wn, Table `tab:num`]

| Quantity | $\mu=1$ GeV | $\mu=2$ GeV | Comment |
|---|---|---|---|
| $a_1^K$ | $0.06\pm0.03$ | $0.05\pm0.02$ | sign for a kaon containing an $s$ quark; flips for $\bar K$ |
| $a_1^\pi$ | $0$ | $0$ | G-parity |
| $a_2^K$ | $0.25\pm0.15$ | $0.17\pm0.10$ | taken equal to $a_2^\pi$ |
| $a_2^\pi$ | $0.25\pm0.15$ | $0.17\pm0.10$ | average of sum rules, light-cone sum rules and lattice |

- Decay constant used for the kaon: $f_K=160$ MeV [@Ball:2006wn, Sec. 2].
- Evidence for $a_2^\pi(1\ \text{GeV})$ ranges from $0.19$ to $0.56$ among sum-rule and light-cone analyses, with the original Chernyak-Zhitnitsky model at $0.56$ after evolution and a two-flavour lattice value $0.364\pm0.126$ [@Ball:2006wn, Sec. 2]. An updated sum rule gives $a_2^K=0.30\pm0.15$ and $a_2^K/a_2^\pi=1.05\pm0.15$.
- Quark masses used in the same analysis: $\overline m_s=137\pm27$ MeV ($1$ GeV), $100\pm20$ MeV ($2$ GeV); $\overline m_q=5.6\pm1.6$ MeV ($1$ GeV), $4.1\pm1.1$ MeV ($2$ GeV) [@Ball:2006wn, Table `tab:num`].

# Lattice, $\overline{\rm MS}$ at $\mu=2$ GeV, continuum and physical-point limit [@RQCD:2019osh, addendum]

$$
a_2^\pi=0.116^{+19}_{-20},\qquad a_1^K=0.0525^{+31}_{-33},\qquad a_2^K=0.106^{+15}_{-16}.
$$

The values are smaller than the $\mu=2$ GeV values of [@Ball:2006wn]; the lattice $a_2^\pi$ is about four times smaller than the original model of [@Chernyak:1983ej] evolved to $2$ GeV [@RQCD:2019osh, discussion section]. The two sets bracket the range to be used when varying $a_2$. The second moment of the octet $\eta^8$ is inferred from chiral constraints with $a_2^{\eta^8}=0.103^{+10}_{-13}$ (N$^3$LO) and $0.087^{+10}_{-13}$ (NNLO), consistent with $\pi$ and $K$ within errors.

# Older model amplitudes (shape benchmark only)

[@Chernyak:1983ej] gives $\varphi_\pi^A(\zeta,\mu_0\simeq500\ \text{MeV})=\tfrac{15}{4}(1-\zeta^2)\zeta^2$ with $f_\pi=133$ MeV (equivalent to $a_2=2/3$ at $500$ MeV, an arithmetic identification also quoted in [@Ball:2006wn, Sec. 2]), and a kaon DA built with $\varphi_K^{(+)}=\tfrac{15}{4}(1-\zeta^2)(0.6\zeta^2+0.08)$, $f_K=(1.20\pm0.04)f_\pi$ and a first moment $\langle x_s-x_u\rangle_K=0.10\pm0.02$ [@Chernyak:1983ej, Eqs. (6.8), (6.11), (6.22)]. SU(3) breaking in the DA shape is $20$-$30\%$ in that source [@Chernyak:1983ej, Sec. 6.3]. These forms are wider than the sum-rule results above and are kept only to show the sensitivity of a width to the shape.

# Missing inputs

- No source in this set provides $a_4^{\pi}$ or $a_4^K$. [@Ball:2006wn] truncates at $n=2$ and finds hints of a negative $a_4^\pi$ that it regards as premature; [@RQCD:2019osh] states that $a_4$ cannot be extracted from the lattice moments, and gives $\langle\xi^4\rangle_\pi=0.109^{+5}_{-5}$ and $0.112^{+7}_{-6}$ for two model forms.
- Odd coefficients $a_3$ and higher for the kaon are not provided.
- The uncertainty from truncating the series must therefore be estimated by varying $a_2$ between the two sets above; it is not constrained by the sources.

Related: [pqcd-da-inputs-eta-etaprime.md](pqcd-da-inputs-eta-etaprime.md), [pqcd-da-inputs-vector-mesons.md](pqcd-da-inputs-vector-mesons.md).
