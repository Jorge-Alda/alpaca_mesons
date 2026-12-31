---
title: Tree-level production of an ALP with one parton
status: derived
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

# Tree-level production of an ALP with one parton

## Conventions, inputs and assumptions

- $\mathcal L=\frac{\alpha_sc_{GA}}{4\pi}\frac{a}{f_a}G\widetilde G$ from [the invariant operator](alp-production-operator.md); massless quarks, so the terms with $c_q^{AP}m_q$ and $c_q^{VS}m_q$ are absent. [@Alda:2026nrd]
- Lowest order in $\alpha_s$, exact in $m_a$. Averages over initial and sums over final spins and colours.
- $s=(p_1+p_2)^2$, $t=(p_1-k)^2$, $u=(p_2-k)^2$, with $k$ the ALP momentum and $s+t+u=m_a^2$.

## Result

$$
\overline{|\mathcal M|^2}(gg\to ag)=\frac{3\alpha_s^3c_{GA}^2}{8\pi f_a^2}\,\frac{s^4+t^4+u^4+m_a^8}{s\,t\,u},
$$
$$
\overline{|\mathcal M|^2}(q\bar q\to ag)=\frac{4\alpha_s^3c_{GA}^2}{9\pi f_a^2}\,\frac{t^2+u^2}{s},
$$
$$
\overline{|\mathcal M|^2}(q(p_1)g(p_2)\to aq)=\frac{\alpha_s^3c_{GA}^2}{6\pi f_a^2}\,\frac{s^2+t^2}{-u}.
$$
The last one also holds for antiquarks. Its denominator is the squared momentum transfer between the quarks, $(p_g-k)^2$; for $g(p_1)q(p_2)$ exchange $t$ and $u$. The cross section is $d\hat\sigma/dt=\overline{|\mathcal M|^2}/(16\pi s^2)$.

The singularities at $t,u\to0$ belong to the collinear splitting of an initial parton followed by $gg\to a$, with
$$
\hat\sigma(gg\to a)=\frac{\alpha_s^2|c_{gg}|^2m_a^2}{64\pi f_a^2}\,\delta(s-m_a^2).
$$
They are not singularities of ALP emission from a parton.

## Quarks that are not light

The invariant coefficient of two on-shell gluons is $c_{gg}=c_{GA}-\sum_qc_{qq}^{AP}\,[1-B_1(4m_q^2/m_a^2)]$, which is the expression of Alda:2026nrd rewritten. [@Alda:2026nrd] In a hard process the comparison is between $m_q$ and the hard scale, here $p_T$:

- $m_q\ll p_T$: the quark contributes to $c_{GA}$. Its coupling $c_{qq}^{AP}$ gives corrections suppressed by the quark mass.
- $m_q\gg p_T$: $B_1\to0$, and the quark contributes $c_{GA}-c_{qq}^{AP}\to c_G+c_{qq}^P$. Hence decoupled heavy quarks enter only through $c_G$ and $c_{qq}^P$, for flavour-diagonal couplings.
- $m_q\sim p_T$ (charm and bottom at a few GeV, top at a few hundred GeV): if $c_{qq}^{AP}\ne0$, the quark loop with an off-shell gluon and the tree emission from massive quarks are needed. They are not calculated here.
- For $c_q^{AP}=0$ for all flavours the coefficient is $c_{GA}$ at every scale. No threshold correction is needed at this order.

## Script and verification

- Calculation: [`scripts/derive_alp_parton_amplitudes.py`](../../../scripts/derive_alp_parton_amplitudes.py), with all Feynman diagrams, including the contact term of three gluons and the ALP, evaluated with explicit polarization vectors, spinors and colour matrices. Invocation: `.venv/bin/python scripts/derive_alp_parton_amplitudes.py`.
- Unit tests: [`scripts/test_alp_parton_amplitudes.py`](../../../scripts/test_alp_parton_amplitudes.py). Invocation: `.venv/bin/python scripts/test_alp_parton_amplitudes.py`.

The closed forms use the expected shapes; their coefficients and shapes are confirmed at 20 random points with $0<m_a/\sqrt s<0.95$ to a relative $10^{-8}$. The tests also check that replacing a gluon polarization by its momentum gives zero, and that for $t\to0$ the $gg$ and $qg$ results reduce to $\frac{\alpha_s}{2\pi|t|}P(z)$ times the $gg\to a$ cross section, with $z=m_a^2/s$. The normalization of $gg\to a$ is checked together with the LO $\Gamma(a\to gg)$ of Alda:2026nrd.
