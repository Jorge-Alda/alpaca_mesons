---
title: Ratio of ALP to gluon emission in two-to-two scattering at large transverse momentum
status: derived
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Alda:2026nrd, NNPDF:2021njg]
provenance: analytical-derivation
---

# Ratio of ALP to gluon emission in two-to-two scattering at large transverse momentum

## Conventions, inputs and assumptions

- ALP amplitudes: [tree-level production with one parton](alp-parton-two-to-two-amplitudes.md), with $\mathcal L=\frac{\alpha_sc_{GA}}{4\pi}\frac{a}{f_a}G\widetilde G$ [@Alda:2026nrd]. QCD amplitudes: those tested against Feynman diagrams in the [record of the rates](alp-parton-production-rates.md).
- Approximations: lowest order in $\alpha_s$, massless quarks, and $m_a=0$ unless stated. The same $\alpha_s$ and PDFs are used for ALP and gluon.
- Partonic variables: $s=(p_1+p_2)^2$, $t=(p_1-k)^2$, $u=(p_2-k)^2$, where $k$ is the momentum of the ALP or of the gluon that it replaces. For $m_a=0$, $s+t+u=0$ and $tu=s\,p_T^2$, so $0<p_T^2/s\le1/4$.
- In step 3, $\sqrt S$ is the $pp$ collision energy and $s=x_1x_2S$.

## 1. Two gluons in the initial state

For $s+t+u=0$,
$$
s^4+t^4+u^4=\tfrac12(s^2+t^2+u^2)^2,\qquad
3-\frac{tu}{s^2}-\frac{su}{t^2}-\frac{st}{u^2}=\frac{(s^2+t^2+u^2)^3}{8s^2t^2u^2},\qquad
s^2+t^2+u^2=2s(s-p_T^2),
$$
and therefore
$$
\frac{\overline{|\mathcal M|^2}(gg\to ag)}{\overline{|\mathcal M|^2}(gg\to gg)}
=\frac{\alpha_sc_{GA}^2}{96\pi^3}\,\frac{p_T^2}{f_a^2}\,\frac{1}{1-p_T^2/s}.
$$
The numerical coefficient is between $1/(96\pi^3)$ and $1/(72\pi^3)$. The ratio is also that of the single-ALP to the single-gluon spectrum at fixed $x_1,x_2,p_T,y$: the factor $1/2$ for identical gluons cancels the two gluons counted.

**Finite $m_a$.** At fixed $s$ and $p_T$, with $s+t+u=m_a^2$ and still $tu=s\,p_T^2$,
$$
\frac{\overline{|\mathcal M|^2}(gg\to ag)}{\overline{|\mathcal M|^2}(gg\to ag)|_{m_a=0}}
=1-\frac{2m_a^2(s-2p_T^2)}{(s-p_T^2)^2}+O(m_a^4).
$$
The correction is of order $m_a^2/s$ and never larger than $\frac49\,m_a^2/p_T^2$ in size. In the hadronic spectrum, at fixed $p_T$ and $y$, the momentum fractions also change, because $\sqrt{p_T^2+m_a^2}$ replaces $p_T$ in the ALP energy. This gives a correction of order $m_a^2/p_T^2$ whose coefficient depends on the PDFs, on $y$ and on the choice of scale. At $y=0$, 13.6 TeV and $\mu=\sqrt{p_T^2+m_a^2}$ the coefficient is $+0.15$, $-0.28$ and $-0.51$ for $p_T=5$, 10 and 30 GeV.

## 2. Quarks in the initial state

**$q(p_1)g(p_2)\to a(k)\,q$ over $q(p_1)g(p_2)\to g(k)\,q$.** The ALP replaces the outgoing gluon and is accompanied by the quark. Here $u$ is the squared momentum transfer between the quarks:
$$
\frac{\overline{|\mathcal M|^2}(qg\to aq)}{\overline{|\mathcal M|^2}(qg\to gq)}
=\frac{\alpha_sc_{GA}^2}{96\pi^3f_a^2}\,\frac{-u}{1-\frac{4u^2}{9st}}
=\frac{\alpha_sc_{GA}^2}{96\pi^3}\,\frac{p_T^2}{f_a^2}\,\frac{1}{-\frac ts+\frac{4u^2}{9s^2}} .
$$
The last denominator decreases from 1 ($u\to0$) to $4/9$ ($t\to0$). It is not a function of $p_T^2/s$ alone, since $t$ and $u$ are not interchangeable. The result holds for antiquarks; for $g(p_1)q(p_2)$ exchange $t$ and $u$.

**$q\bar q\to a(k)\,g$ over $q\bar q\to g(k)\,g$.** The ALP replaces one gluon and is accompanied by the other:
$$
\frac{\overline{|\mathcal M|^2}(q\bar q\to ag)}{\overline{|\mathcal M|^2}(q\bar q\to gg)}
=\frac{\alpha_sc_{GA}^2}{96\pi^3}\,\frac{p_T^2}{f_a^2}\,\frac{1}{\frac49-p_T^2/s} .
$$
The denominator is between $7/36$ and $4/9$. The two identical gluons are treated as in step 1.

All three ratios grow as $p_T^2$ at fixed scattering angle, up to the running of $\alpha_s$. All three denominators are at most 1, so in every channel
$$
\frac{d\sigma(ij\to a+X)}{d\sigma(ij\to g+X)}\ \ge\ \frac{\alpha_sc_{GA}^2}{96\pi^3}\,\frac{p_T^2}{f_a^2}
\qquad(m_a=0,\ \text{same } p_T,y),
$$
where the gluon is the one replaced by the ALP. Mass corrections of $\overline{|\mathcal M|^2}$ at fixed $s$ and $p_T$ are of order $m_a^2/|t-u|$ for $qg$, with $1-2m_a^2/(s-2p_T^2)$ for $q\bar q$.

## 3. Hadronic spectrum for $m_a\ll p_T$

With $x_T=2p_T/\sqrt S$,
$$
\frac{d^2\sigma}{dp_T\,dy}=2p_T\sum_{ij}\int_{x_1^{\min}}^1dx_1\,f_i(x_1)f_j(x_2)\,
\frac{x_1x_2}{x_1-\frac{x_T}{2}e^{y}}\,\frac{d\hat\sigma_{ij}}{dt},\qquad
\frac{d\hat\sigma_{ij}}{dt}=\frac{\overline{|\mathcal M_{ij}|^2}}{16\pi s^2},
$$
$$
x_2=\frac{x_1x_Te^{-y}}{2x_1-x_Te^{y}},\qquad x_1^{\min}=\frac{x_Te^{y}}{2-x_Te^{-y}},\qquad
t=-x_1\sqrt S\,p_Te^{-y},\qquad u=-x_2\sqrt S\,p_Te^{y}.
$$
The sum is over ordered pairs, i.e. both $qg$ and $gq$, with $t$ and $u$ assigned as in step 2. The substitution $x_1=\frac{x_T}{2}(e^y+e^{y_r})$, with $y_r$ the rapidity of the recoiling parton, gives $dx_1/(x_1-\frac{x_T}{2}e^y)=dy_r$ and the form used in the script of the rates.

Values for $c_{GA}=1$, $f_a=1$ TeV, $\sqrt S=13.6$ TeV, $\mu=p_T$, NNPDF40_nnlo_as_01180 [@NNPDF:2021njg], in pb/GeV:

| $p_T$, $y$ | $gg$ | $qg$ | $q\bar q$ |
|---|---|---|---|
| 10 GeV, 0 | 1.836 | 0.497 | 3.21e-3 |
| 30 GeV, 3 | 7.19e-2 | 2.56e-2 | 2.91e-4 |

## 4. Comparison with the meson-pole estimate

**Assumption**, not a result: the [estimate from the meson poles](alp-neutral-meson-content.md) is
$$
d\sigma_a\big|_{\rm poles}=\left(\frac{f_\pi}{f_a}\right)^2\sum_P\left|\frac{\langle\mathcal C\lambda_P^\dagger\rangle}{m_P^2-m_a^2}\right|^2d\sigma_P ,
$$
without interference and with ALP and meson at the same $p_T$ and $y$.

Let $d\sigma_g$ be the single-gluon spectrum from $gg\to gg$ only. Since $p_T^2/s$ varies inside the integral over $x_1$, the factor $1/(1-p_T^2/s)$ must be averaged over this spectrum. Emission in $gg\to ag$ exceeds the pole estimate when
$$
p_T^2>\frac{96\pi^3f_\pi^2}{\alpha_sc_{GA}^2}\,
\left\langle\frac{1}{1-p_T^2/s}\right\rangle^{-1}
\sum_P\left|\frac{\langle\mathcal C\lambda_P^\dagger\rangle}{m_P^2-m_a^2}\right|^2\frac{d\sigma_P}{d\sigma_g},
\qquad 1<\left\langle\frac{1}{1-p_T^2/s}\right\rangle\le\frac43 .
$$
Setting the average to 1 gives a sufficient condition; setting it to $4/3$ gives a necessary one for this channel. The condition does not depend on $f_a$. For $c_q^{AP}=0$ it does not depend on $c_{GA}$ either, because $\mathcal C\propto c_{GA}$. It is implicit in $p_T$: $\alpha_s$ and $d\sigma_P/d\sigma_g$ depend on $p_T$.

By the inequality of step 2, the sufficient condition also holds for the sum of all channels if $d\sigma_g$ is the sum of the gluon spectra from $gg\to gg$, $qg\to gq$ and $q\bar q\to gg$.

Averages of the inverse denominators over the gluon spectra ($\sqrt S=13.6$ TeV, $\mu=p_T$), and the value of $f_\pi\sqrt{96\pi^3/(\alpha_s\langle\ldots\rangle)}$ in GeV for $gg$. The latter must be multiplied by the square root of the sum over $P$, with $c_{GA}=1$:

| $p_T$ [GeV] | $gg$, $y=0$ | all, $y=0$ | $gg$, $y=3$ | all, $y=3$ | scale, $y=0$ |
|---|---|---|---|---|---|
| 3 | 1.09 | 1.11 | 1.08 | 1.09 | 9.6 |
| 5 | 1.12 | 1.13 | 1.10 | 1.11 | 10.4 |
| 10 | 1.14 | 1.15 | 1.12 | 1.13 | 11.3 |
| 30 | 1.17 | 1.18 | 1.13 | 1.16 | 12.4 |
| 100 | 1.21 | 1.22 | 1.13 | 1.21 | 13.5 |

The comparison with measured spectra is in [a separate record](alp-parton-emission-vs-measured-mesons.md). LO is not reliable for $p_T$ of a few GeV.

## Script and verification

- Calculation: [`scripts/derive_alp_gluon_emission_ratio.py`](../../../scripts/derive_alp_gluon_emission_ratio.py), about 3 s. Invocation: `python3 scripts/derive_alp_gluon_emission_ratio.py`. The hadronic part needs the `parton` package, which is not in `.venv`.
- Unit tests: [`scripts/test_alp_gluon_emission_ratio.py`](../../../scripts/test_alp_gluon_emission_ratio.py), about 3 s. Invocation: `python3 scripts/test_alp_gluon_emission_ratio.py`. With `.venv/bin/python` the five hadronic tests are skipped.

The checks are:

1. all identities of steps 1–3 and the $gg$ and $q\bar q$ mass corrections symbolically with `sympy`;
2. the three ratios at three phase-space points, with the ALP amplitudes from Feynman diagrams (relative $10^{-8}$), and the ranges of the denominators;
3. the spectrum of step 3 against the script of the rates at the two points of the table ($10^{-3}$). Both use the same PDFs, amplitudes and equivalent integration points, so this tests the kinematics and the Jacobian; the convergence is tested separately ($2\times10^{-3}$);
4. the sum of the three gluon spectra against the gluon part of the existing LO jet spectrum;
5. the ranges of the averages, and the quadratic dependence of the hadronic correction on $m_a$ at $p_T=10$ GeV.
