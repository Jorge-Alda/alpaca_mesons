---
title: Emission of an ALP from an off-shell gluon
status: derived
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Alda:2026nrd, CODEX-b:2019jve]
provenance: analytical-derivation
---

# Emission of an ALP from an off-shell gluon

## Conventions, inputs and assumptions

- $\mathcal L=\frac{\alpha_sc_{GA}}{4\pi}\frac{a}{f_a}G\widetilde G$, the gluonic part of [the invariant operator](alp-production-operator.md). [@Alda:2026nrd]
- $g^*(t)\to g\,a$ with a massless final gluon, at tree level. $z$ is the light-cone momentum fraction of the ALP, $m_a^2/t<z<1$.
- Definition used for the probability: $dP=\frac{dt}{2\pi t^2}\,d\Phi_2\,\overline{|V|^2}$, i.e. the square of this single diagram divided by the rate without emission, for $t$ much smaller than the hard scale squared. This is an assumption about factorization; it is tested below and fails.

## Result

Averaging over the two helicities of the $g^*$, with $\hat z=\frac{z-m_a^2/t}{1-m_a^2/t}$,
$$
\frac{dP}{dt\,dz}=\frac{\alpha_s^2c_{GA}^2}{64\pi^4f_a^2}\left(1-\frac{m_a^2}{t}\right)^2\left[\hat z^2+(1-\hat z)^2\right],
\qquad
\frac{dP}{dt}=\frac23\,\frac{\alpha_s^2c_{GA}^2}{64\pi^4f_a^2}\left(1-\frac{m_a^2}{t}\right)^3 .
$$
If the polarization sum $-g_{\mu\nu}$ of the $g^*$ is divided by two, the bracket is replaced by 1 and the factor $2/3$ by 1. That sum contains three spin states, while the longitudinal one is suppressed at small $t$. The $z$-integrated result is therefore too large by $3/2$.

There is no $1/t$, so no collinear logarithm. For constant $\alpha_s$ and $m_a^2\ll t$ the probability is proportional to $t_{\max}$. A lower limit $Q_0^2$ on $t$ removes only the fraction $Q_0^2/t_{\max}$. The result is determined at the largest virtualities, where the approximation itself is least justified.

## The single-diagram picture does not factorize

Without a collinear singularity, emission from the other partons is of the same order even for $t\to0$. A complete case is the decay of a colour-singlet scalar $S$ coupled to $GG$, for $m_a=0$, relative to $S\to gg$:

- For $t\ll m_S^2$, the square of one diagram gives exactly the $dP/dt$ above with the factor $2/3$. This confirms the average over two helicities.
- In the same limit the complete $dP/dt$ is $5/2$ times larger.
- Integrated over phase space, the complete ratio is $\frac{5}{12}\frac{\alpha_s^2c_{GA}^2m_S^2}{64\pi^4f_a^2}$, and the sum of the two separate squares is $\frac13$ of the same unit. Two gluons with $t$ up to $m_S^2$ in $dP/dt$ would give $\frac43$, i.e. 3.2 times the complete result.

A parton-shower estimate is therefore an order-of-magnitude estimate. The size of the correction depends on the process. The fixed-order amplitudes in [the partonic amplitudes record](alp-parton-two-to-two-amplitudes.md) do not have this problem.

## Comparison with CODEX-b:2019jve

The source gives $P_{g\to ag}=\pi\alpha_sc_G^2\frac{t}{\Lambda^2}(1-\frac{m_a^2}{t})^2$ for the coupling $\frac{4\pi\alpha_sc_G}{\Lambda}aG\widetilde G$, without the measure ([extract](../../extracts/CODEX-b:2019jve/alp-parton-shower-production.md)). [@CODEX-b:2019jve] Equal couplings mean $\frac{c_G}{\Lambda}=\frac{c_{GA}}{16\pi^2f_a}$ (both $c_G$ and $\Lambda$ as defined there). Then:

- The dependence on $t$ and $m_a$ agrees with ours if the measure is proportional to $\frac{dt}{t}dz$.
- The form that is flat in $z$ would need $\frac{4\alpha_s}{\pi}\frac{dt}{t}dz$. This is not a usual measure.
- The usual $\frac{\alpha_s}{2\pi}\frac{dt}{t}dz$ gives $1/8$ of the flat form, and $3/16$ of the $z$-integrated two-helicity result.

The source does not contain enough information to decide whether the difference comes from its measure, its operator normalization or its formula. Its rate must not be used with an assumed measure.

## Script and verification

- Calculation: [`scripts/derive_alp_parton_amplitudes.py`](../../../scripts/derive_alp_parton_amplitudes.py). Invocation: `.venv/bin/python scripts/derive_alp_parton_amplitudes.py`.
- Unit tests: [`scripts/test_alp_parton_amplitudes.py`](../../../scripts/test_alp_parton_amplitudes.py). Invocation: `.venv/bin/python scripts/test_alp_parton_amplitudes.py`.

The closed forms are compared with explicit polarization vectors at several $t$, $z$, $m_a$. The vertex reproduces the LO $\Gamma(a\to gg)$ of Alda:2026nrd. The two-helicity form agrees with the exact $q\bar q\to g^*\to ag$ at $t=s$. The fractions $5/2$, $5/12$ and $1/3$ were identified from the numerical integrals (agreement to $10^{-4}$ for the first, which is taken at $t=10^{-6}m_S^2$, and $10^{-8}$ in absolute value for the others), not derived analytically.
