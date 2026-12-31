---
title: Neutral-meson content of a light ALP
status: numerical
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Alda:2026nrd]
provenance: numerical-computation
---

# Neutral-meson content of a light ALP

## Conventions, inputs and assumptions

- Conventions of Alda:2026nrd: $\operatorname{tr}(\lambda_P\lambda_Q)=2\delta_{PQ}$, $f_\pi=93$ MeV, $N_f=3$, $c_{GA}=c_G+\operatorname{tr}c_q^A$ and $c_q^{AP}=c_q^A-c_q^P$. Masses are in GeV and the content is given in units of $f_\pi/f_a$. [@Alda:2026nrd]
- The central values $B_0m_{u,d,s}=(6568,11740,235921)\,\mathrm{MeV}^2$ and $m_0^2=0.67124\,\mathrm{GeV}^2$ come from the [neutral-generator record](../../extracts/Alda:2026nrd/neutral-meson-generators.md). The masses and generators are obtained again by diagonalization; the rounded generators are used only as a check. The errors of the fit are not propagated.
- The measured $m_\eta=547.862$ MeV is the value listed in the appendix `app:mesonmass` of Alda:2026nrd.
- Approximations: leading order in the chiral and $1/N_c$ expansion, first order in $f_\pi/f_a$, stable mesons (no widths), and flavour-diagonal couplings.
- For mixing beyond first order see [finite ALP-meson mixing](../shared/finite-alp-meson-mixing.md).

## Method

1. On diagonal matrices, the SM part of the LO mass term is $A\mapsto B_0\{m_q,A\}+\frac{m_0^2}{3}\operatorname{tr}(A)\,\mathbf 1$. Its eigenvalues are $m_P^2$ and its eigenvectors, normalized to $\operatorname{tr}\lambda_P^2=2$, are $\lambda_P$. The signs are those of Alda:2026nrd (positive $uu$ entry).
2. Construct $\mathcal C=-B_0\{m_q,c_q^{AP}\}-\frac{m_0^2}{3}c_{GA}\mathbf 1$.
3. Evaluate the invariant content
$$
\frac{f_\pi}{f_a}\operatorname{tr}\!\left(\mathbb M_a^{-1}(\mathcal C)\lambda_P^\dagger\right)=\frac{f_\pi}{f_a}\frac{\operatorname{tr}(\mathcal C\lambda_P^\dagger)}{m_P^2-m_a^2}.
$$
It equals $w_P^{(a)}$ in the parametrization with $c_q^A=0$. In any other parametrization, $w_P^{(a)}$ contains the additional term $\frac{f_\pi}{f_a}\operatorname{tr}(c_q^A\lambda_P^\dagger)$. [@Alda:2026nrd]

The diagonalization gives

| $P$ | $m_P$ [MeV] | $\lambda_P$ (uu, dd, ss) | $\operatorname{tr}\lambda_P$ |
|---|---|---|---|
| $\pi^0$ | 134.98 | (1.01707, −0.98257, −0.01140) | 0.02310 |
| $\eta$ | 494.10 | (0.79999, 0.83749, −0.81156) | 0.82592 |
| $\eta'$ | 957.78 | (0.57060, 0.57721, 1.15812) | 2.30593 |

## Gluonic benchmark: $c_{GA}=1$, $c_q^{AP}=0$

$$
\text{content}_P=-\frac{f_\pi}{f_a}\,\frac{m_0^2}{3}\,\frac{\operatorname{tr}\lambda_P}{m_P^2-m_a^2},
\qquad
\frac{m_0^2}{3}\operatorname{tr}\lambda_P=(0.005170,\ 0.18480,\ 0.51594)\ \mathrm{GeV}^2 .
$$

| $m_a$ [GeV] | $\pi^0$ | $\eta$ | $\eta'$ | $(\pi^0)^2$ | $(\eta)^2$ | $(\eta')^2$ |
|---|---|---|---|---|---|---|
| $\to0$ | −0.2838 | −0.7569 | −0.5624 | 0.0805 | 0.573 | 0.316 |
| 0.05 | −0.3289 | −0.7648 | −0.5640 | 0.108 | 0.585 | 0.318 |
| 0.25 | 0.1167 | −1.0174 | −0.6035 | 0.0136 | 1.035 | 0.364 |
| 0.4 | 0.03646 | −2.1964 | −0.6813 | 1.33e-3 | 4.82 | 0.464 |
| 0.65 | 0.01279 | 1.0361 | −1.0426 | 1.64e-4 | 1.07 | 1.09 |
| 0.85 | 0.00734 | 0.3863 | −2.6480 | 5.39e-5 | 0.149 | 7.01 |
| 1.0 | 0.00527 | 0.2445 | 6.2420 | 2.77e-5 | 0.0598 | 39.0 |
| 1.5 | 0.00232 | 0.0921 | 0.3871 | 5.37e-6 | 8.49e-3 | 0.150 |
| 2.0 | 0.00130 | 0.0492 | 0.1674 | 1.69e-6 | 2.42e-3 | 0.0280 |

The $\pi^0$ content is an isospin-breaking effect: $\operatorname{tr}\lambda_{\pi^0}=0$ for $m_u=m_d$.

The three contents never vanish at finite $m_a$; each one changes sign across its own pole. Their relative signs therefore depend on $m_a$. The sum over mesons gives the flavour entries, with $d_q=2B_0m_q-m_a^2$,
$$
\mathbb M_a^{-1}(\mathcal C)_{qq}=-\frac{1/d_q}{3/m_0^2+\sum_{k}1/d_k}.
$$
At $m_a^2=2B_0m_q$ this equals $-1$ for the flavour $q$ and zero for the two others. In particular, at $m_a=\sqrt{2B_0m_s}=687$ MeV the $uu$ and $dd$ entries of the $\eta$ and $\eta'$ contributions (together with the very small $\pi^0$ one) cancel exactly, and only $s\bar s$ remains. The other two points are $m_a=115$ MeV ($u\bar u$) and $153$ MeV ($d\bar d$). These are LO results; higher orders can move them.

## Quark couplings: $c_{GA}=0$

$$
\text{content}_P=-\frac{f_\pi}{f_a}\,\frac{2\sum_q B_0m_q\,c_{qq}^{AP}(\lambda_P)_{qq}}{m_P^2-m_a^2}.
$$

The result is linear: the content for general diagonal couplings is the sum of these columns and the gluonic one, weighted by the couplings. It must be summed before squaring.

| $m_a$ [GeV] | $c_{uu}^{AP}$: $\pi^0$ | $\eta$ | $\eta'$ | $c_{dd}^{AP}$: $\pi^0$ | $\eta$ | $\eta'$ | $c_{ss}^{AP}$: $\pi^0$ | $\eta$ | $\eta'$ |
|---|---|---|---|---|---|---|---|---|---|
| $\to0$ | −0.7333 | −0.0430 | −0.00817 | 1.2663 | −0.0805 | −0.0148 | 0.2951 | 1.5685 | −0.5957 |
| 0.05 | −0.8500 | −0.0435 | −0.00819 | 1.4677 | −0.0814 | −0.0148 | 0.3421 | 1.5847 | −0.5973 |
| 0.25 | 0.3017 | −0.0579 | −0.00877 | −0.5210 | −0.1083 | −0.0159 | −0.1214 | 2.1082 | −0.6392 |
| 0.4 | 0.0942 | −0.1249 | −0.00990 | −0.1627 | −0.2337 | −0.0179 | −0.0379 | 4.5513 | −0.7215 |
| 0.65 | 0.0330 | 0.0589 | −0.0151 | −0.0571 | 0.1103 | −0.0274 | −0.0133 | −2.1469 | −1.1043 |
| 0.85 | 0.0190 | 0.0220 | −0.0385 | −0.0328 | 0.0411 | −0.0696 | −0.00763 | −0.8005 | −2.8046 |
| 1.0 | 0.0136 | 0.0139 | 0.0907 | −0.0235 | 0.0260 | 0.1640 | −0.00548 | −0.5066 | 6.6111 |
| 1.5 | 0.00599 | 0.00524 | 0.00562 | −0.0103 | 0.00980 | 0.0102 | −0.00241 | −0.1909 | 0.4100 |
| 2.0 | 0.00336 | 0.00280 | 0.00243 | −0.00579 | 0.00524 | 0.00440 | −0.00135 | −0.1020 | 0.1773 |

The content of one meson $P$ vanishes at every $m_a$ for couplings that satisfy $\operatorname{tr}(\mathcal C\lambda_P)=0$. For example, with only $c_{GA}$ and $c_{ss}^{AP}$, the $\eta'$ content vanishes for $c_{ss}^{AP}=-0.944\,c_{GA}$ and the $\eta$ content for $c_{ss}^{AP}=0.483\,c_{GA}$.

## Limits in $m_a$

For any couplings, the ratio of the content to its $m_a\to0$ limit is $m_P^2/(m_P^2-m_a^2)$, and the ratio to the limit $-\mathcal C/m_a^2$ is $m_a^2/(m_a^2-m_P^2)$.

| $m_a$ [GeV] | to $m_a\to0$: $\pi^0$ | $\eta$ | $\eta'$ | to $-\mathcal C/m_a^2$: $\pi^0$ | $\eta$ | $\eta'$ |
|---|---|---|---|---|---|---|
| 0.05 | 1.159 | 1.010 | 1.003 | −0.159 | −0.010 | −0.003 |
| 0.25 | −0.411 | 1.344 | 1.073 | 1.411 | −0.344 | −0.073 |
| 0.4 | −0.129 | 2.902 | 1.211 | 1.129 | −1.902 | −0.211 |
| 0.65 | −0.045 | −1.369 | 1.854 | 1.045 | 2.369 | −0.854 |
| 0.85 | −0.026 | −0.510 | 4.708 | 1.026 | 1.510 | −3.708 |
| 1.0 | −0.019 | −0.323 | −11.10 | 1.019 | 1.323 | 12.10 |
| 1.5 | −0.008 | −0.122 | −0.688 | 1.008 | 1.122 | 1.688 |
| 2.0 | −0.005 | −0.065 | −0.298 | 1.005 | 1.065 | 1.298 |

The $m_a\to0$ limit is accurate to 10% only below 41, 149 and 289 MeV for $\pi^0$, $\eta$ and $\eta'$. The heavy limit is accurate to 10% only above 0.45, 1.64 and 3.18 GeV. Hence at 2 GeV the $\eta'$ content is still 30% larger than the heavy limit.

## Ranges of validity

**First order in $f_\pi/f_a$.** The condition $|m_a^2-m_P^2|\gg\frac{f_\pi}{f_a}|\operatorname{tr}(\mathcal C\lambda_P^\dagger)|$ [@Alda:2026nrd] means that each content, including the factor $f_\pi/f_a$, is much smaller than one. The choice of 0.1 as the largest acceptable content is ours. For the gluonic benchmark it excludes the following intervals of $m_a$ in MeV:

| $f_a$ | $\pi^0$ | $\eta$ (LO mass) | $\eta'$ |
|---|---|---|---|
| 10 GeV | 133.2–136.7 | 476–511 | 932–983 |
| 100 GeV | 134.80–135.16 | 492.4–495.8 | 955.3–960.3 |
| 1 TeV | 134.96–134.99 | 493.93–494.27 | 957.53–958.03 |

The width of each interval scales as $1/f_a$ for large $f_a$. At the masses of the first table the criterion holds for $f_a>5.8$ GeV; the strongest requirement comes from $m_a=1$ GeV. For very narrow intervals the widths of the mesons, neglected here, must also be compared with $|m_a-m_P|$.

**Chiral expansion.** LO ChPT has no controlled accuracy above about 1 GeV. The entries at 1.5 and 2 GeV are only the formal continuation of the LO expression, and those at 0.85 and 1 GeV are already at the limit of its applicability. Satisfying the condition on $f_\pi/f_a$ does not solve this. Resonances and heavier pseudoscalars are absent.

**Mass of the $\eta$.** The LO fit gives $m_\eta=494.10$ MeV, while the measured value is 547.862 MeV. Two variations of the gluonic benchmark show the sensitivity:

- (a) the measured $m_\eta$ is inserted in the denominator with $\operatorname{tr}(\mathcal C\lambda_\eta)$ fixed. This is not a consistent LO diagonalization, and it leaves $\pi^0$ and $\eta'$ unchanged;
- (b) $m_0^2$ is changed until the LO $m_\eta$ equals the measured one. This needs $m_0^2=2.355\,\mathrm{GeV}^2$ and gives $m_{\eta'}=1.595$ GeV, so LO cannot reproduce both masses. It is only a diagnostic of the LO limitation, not an alternative prediction.

| $m_a$ [GeV] | $\eta$: LO | $\eta$: (a) | $\eta$: (b) | $\eta'$: LO | $\eta'$: (b) |
|---|---|---|---|---|---|
| $\to0$ | −0.757 | −0.616 | −0.613 | −0.562 | −0.752 |
| 0.05 | −0.765 | −0.621 | −0.618 | −0.564 | −0.753 |
| 0.25 | −1.017 | −0.778 | −0.774 | −0.604 | −0.771 |
| 0.4 | −2.196 | −1.319 | −1.312 | −0.681 | −0.803 |
| 0.65 | 1.036 | 1.510 | 1.503 | −1.043 | −0.902 |
| 0.85 | 0.386 | 0.438 | 0.435 | −2.648 | −1.050 |
| 1.0 | 0.244 | 0.264 | 0.263 | 6.242 | −1.239 |
| 1.5 | 0.0921 | 0.0948 | 0.0943 | 0.387 | −6.492 |
| 2.0 | 0.0492 | 0.0499 | 0.0497 | 0.167 | 1.315 |

In (a), the $\eta$ content changes by −19% at low mass, −40% at 0.4 GeV and +46% at 0.65 GeV, for any couplings; its square changes by −34%, −64% and +113%. Between 494 and 548 MeV even its sign is not determined at LO. In (b), the $\eta'$ column at and above 0.85 GeV mainly reflects the unphysical position of the $\eta'$ pole.

## Use in a production estimate (assumption)

The following estimate is an assumption, **not a result of Alda:2026nrd**:
$$
\sigma(a)\sim\sum_{P=\pi^0,\eta,\eta'}\left|\text{content}_P\right|^2\,\sigma(P)\big|_{\text{same momentum}},
$$
where the content includes the factor $f_\pi/f_a$. No meson cross section or form factor is supplied here. Its limitations are:

- The amplitudes with $\pi^0$, $\eta$ and $\eta'$ add coherently, and their relative signs change with $m_a$. At $m_a=687$ MeV the gluonic ALP has no $u\bar u$ or $d\bar d$ component, whereas the sum of squares equals 2, almost entirely from $\eta$ and $\eta'$. The estimate cannot see this cancellation.
- The meson amplitudes are needed at $p^2=m_a^2$, not at $m_P^2$. The estimate neglects this difference and that of the phase space, so there is no unique meaning of "same momentum" for $m_a\neq m_P$ (three-momentum, transverse momentum and transverse mass give different answers).
- Direct emission of the ALP from its remaining couplings to hadrons, quarks and gluons is not included. The split into meson content and direct emission depends on the parametrization; the content above fixes the choice $c_q^A=0$, but the direct part must still be added to obtain an invariant amplitude.
- The estimate is not a statement independent of $m_a$: the content, the omitted terms and the interference all depend on $m_a$. It must not be used inside the excluded intervals, and it has no chiral justification above about 1 GeV.

## Script and verification

- Calculation: [`scripts/evaluate_alp_neutral_meson_content.py`](../../../scripts/evaluate_alp_neutral_meson_content.py). Invocation: `.venv/bin/python scripts/evaluate_alp_neutral_meson_content.py`. It prints the numbers in the tables. The 10% ranges, the coupling ratios with vanishing content and the relative changes in variation (a) follow from them with the formulas given in the text.
- Unit tests: [`scripts/test_alp_neutral_meson_content.py`](../../../scripts/test_alp_neutral_meson_content.py). Invocation: `.venv/bin/python scripts/test_alp_neutral_meson_content.py`.

The tests check:

1. the masses and generators quoted by Alda:2026nrd, and its mass matrix in the $(\pi_3,\eta_8,\eta_0)$ basis;
2. $\mathbb M_a(\mathbb M_a^{-1}(\mathcal C))=\mathcal C$, the closed form of the gluonic flavour entries (symbolically and numerically), and the three single-flavour points;
3. the light limit at finite $m_0$ and the heavy limit given by Alda:2026nrd;
4. agreement with the diagonalization of the $4\times4$ kinetic and mass matrices at $f_\pi/f_a=10^{-6}$ in three quark-field parametrizations, which verifies the sign, the normalization and the invariance;
5. the boundaries of the excluded intervals and the variation of $m_0^2$.
