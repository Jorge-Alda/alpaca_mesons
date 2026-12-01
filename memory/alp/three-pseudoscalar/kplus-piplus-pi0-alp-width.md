---
title: Charged kaon two-pion ALP decay width in the massless ALP limit
status: derived
created: 2026-11-27
updated: 2026-11-27
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

# Charged kaon two-pion ALP decay width

## Inputs and assumptions

Use the strong leading-order amplitude and its conventions from [the amplitude derivation](kplus-piplus-pi0-alp-lo.md), based on `Alda:2026nrd` [@Alda:2026nrd], and the three-body phase-space formula in [the decay-width record](alp-three-meson-amplitudes-widths.md). Use natural units, a massless ALP, equal pion masses, tree-level strong interactions, and first order in $1/f_a$. Weak decay terms and their interference are omitted. All final particles are distinct; there is no symmetry factor. Let $m_K>2m_\pi>0$.

## Derivation and result

With $s=(p_++p_0)^2$, $t=(p_++q)^2$, and $u=(p_0+q)^2$, the amplitude before taking equal pion masses is

$$
\mathcal M=-\frac{m_{K^0}^2(c_q^{AP})_{sd}}{2f_af_\pi(m_{K^0}^2-m_a^2)}(t-u-m_{\pi^+}^2+m_{\pi^0}^2).
$$

For the stated limits, $s+t+u=m_K^2+2m_\pi^2$, and the interval in $t$ at fixed $s$ has width $(m_K^2-s)\sqrt{1-4m_\pi^2/s}$. The $t$ integration gives

$$
\Gamma=\frac{|(c_q^{AP})_{sd}|^2}{3072\pi^3 f_a^2 f_\pi^2 m_K^3}\int_{4m_\pi^2}^{m_K^2}ds\,(m_K^2-s)^3\left(1-\frac{4m_\pi^2}{s}\right)^{3/2}.
$$

The pion speed in the dipion rest frame at $s=m_K^2$ is $\beta=\sqrt{1-4m_\pi^2/m_K^2}$. Substituting $z=\sqrt{1-4m_\pi^2/s}$ and integrating the resulting rational function gives

$$
\begin{aligned}
\Gamma={}&\frac{|(c_q^{AP})_{sd}|^2m_K^5}{3072\pi^3 f_a^2 f_\pi^2}\bigg[\frac{\beta(3\beta^6+13\beta^4-315\beta^2+315)}{64}\\
&+\frac{3(\beta^8+4\beta^6+30\beta^4-140\beta^2+105)}{128}\log\frac{1-\beta}{1+\beta}\bigg].
\end{aligned}
$$

The width is zero at and below threshold. The bracket approaches $1/4$ as $m_\pi\to0$; the closed form has numerical cancellation near threshold, where direct integration is preferable.

For $m_\pi=140\,\mathrm{MeV}$ and $m_K=494\,\mathrm{MeV}$, $\beta=0.8238543101$. The two terms in the bracket are $1.3918645386$ and $-1.3838332771$, giving $0.00803126146$. At the rounded value $\beta=0.82$, the bracket is $0.00753087755$. The positive integral above independently gives the same values.

## Verification

The deterministic [SymPy calculation](../../../scripts/derive_kplus_pi_pi_alp_width.py) integrates the transformed expression and prints its output. The unit tests compare it to numerical quadrature and check the angular integration and limiting values:

```bash
.venv/bin/python scripts/derive_kplus_pi_pi_alp_width.py
.venv/bin/python scripts/derive_kplus_pi_pi_alp_width.py --test
```
