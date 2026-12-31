---
title: Meson-pole terms of the ALP coupling to the proton
status: numerical
created: 2026-12-31
updated: 2026-12-31
bibtex_keys: [Alda:2026nrd, Blinov:2021say]
provenance: numerical-computation
---

# Meson-pole terms of the ALP coupling to the proton

The LO axial coupling $c^A_{pp}$ of the ALP to the proton is split into its $\pi^0$, $\eta$ and $\eta'$ pole terms and a term without a pole. The question is how much $|c^A_{pp}|^2$ differs from the sum of the squared pole terms, and what remains of proton bremsstrahlung when its own squared pole terms are subtracted.

## Conventions, inputs and assumptions

- Conventions of Alda:2026nrd: $\mathcal L=\frac{\partial_\mu a}{f_a}c^A_{pp}\,\bar p\gamma^\mu\gamma_5p$, $\operatorname{tr}(\lambda_P\lambda_Q)=2\delta_{PQ}$, $f_\pi=93$ MeV, $c_{GA}=c_G+\operatorname{tr}c_q^A$, $c_q^{AP}=c_q^A-c_q^P$ and $c_{GP}=c_{GA}-\operatorname{tr}c_q^{AP}$. [@Alda:2026nrd]
- General formula for the baryon couplings: [extract of Section V](../../extracts/Alda:2026nrd/baryon-couplings.md) and [finite-mixing record](../baryon/finite-mixing-baryon-couplings.md). The pole normalization of the latter differs from one only at second order in $f_\pi/f_a$ and is dropped.
- Meson masses, generators, $B_0m_q$, $m_0^2$ and the matrix $\mathcal C$: [neutral-meson content](alp-neutral-meson-content.md). The LO masses are $m_{\pi^0}=134.98$, $m_\eta=494.10$ and $m_{\eta'}=957.78$ MeV. The functions of its script are reused.
- $\Delta u=0.832(28)$, $\Delta d=-0.417(22)$, $\Delta s=-0.037(18)$ in $\overline{\rm MS}$ at 2 GeV (`eq:axial_charges_lattice`), with uncorrelated errors. $\widetilde S_B=0.025\pm0.062$, conservative, and $\pm0.031$, naïve (`eq:stilde_value`). [@Alda:2026nrd]
- $m_p=938.272$ MeV, the value already used in `scripts/sn_hyperon_alp_emissivity.py`, and $\sqrt s=13.6$ TeV.
- Bremsstrahlung formula: [extract of Blinov:2021say](../../extracts/Blinov:2021say/proton-bremsstrahlung.md). [@Blinov:2021say]
- Approximations: leading chiral order, first order in $f_\pi/f_a$, stable mesons, flavour-diagonal couplings, on-shell protons in $c^A_{pp}$. The errors of the meson fit are not propagated.

## Step 1. Coupling to the proton

In the octet matrix the proton is the entry (1,3), so $(\lambda_p)_{ij}=\delta_{i1}\delta_{j3}$. The traces in `eq:baryoncouplings` are then

$$
\operatorname{tr}(\lambda_p^\dagger\mathbb M_a^{-1}(\mathcal C)\lambda_p)=\mathbb M_a^{-1}(\mathcal C)_{uu},\qquad
\operatorname{tr}(\lambda_p^\dagger\lambda_p\mathbb M_a^{-1}(\mathcal C))=\mathbb M_a^{-1}(\mathcal C)_{ss},\qquad
\operatorname{tr}(\lambda_p^\dagger\lambda_p)=1 .
$$

With $\Delta u=D_B+F_B+S_B$, $\Delta d=S_B$ and $\Delta s=D_B-F_B+S_B$,

$$
\boxed{c^A_{pp}=-\sum_q\Delta q\,\mathbb M_a^{-1}(\mathcal C)_{qq}-\widetilde S_B\left[\operatorname{tr}\mathbb M_a^{-1}(\mathcal C)+c_{GA}\right].}
$$

Off-diagonal entries of $\mathbb M_a^{-1}(\mathcal C)$ do not contribute.

## Step 2. Pole terms

Insert $\mathbb M_a^{-1}(\mathcal C)=\frac12\sum_P\frac{\operatorname{tr}(\mathcal C\lambda_P)}{m_P^2-m_a^2}\lambda_P$:

$$
c^A_{pp}=\sum_{P=\pi^0,\eta,\eta'}c^A_{pp}\big|_P-\widetilde S_Bc_{GA},\qquad
c^A_{pp}\big|_P=\frac{\operatorname{tr}(\mathcal C\lambda_P)}{m_P^2-m_a^2}
\left\{-\frac12\left[\sum_q\Delta q(\lambda_P)_{qq}+\widetilde S_B\operatorname{tr}\lambda_P\right]\right\}.
$$

The first factor is the meson content in units of $f_\pi/f_a$. The factor in braces is the coupling of $P$ to the proton: it multiplies $\frac{\partial_\mu P}{f_\pi}\bar p\gamma^\mu\gamma_5p$. It equals $-0.6285$, $-0.1835$ and $-0.1244$ for $\pi^0$, $\eta$ and $\eta'$ at $\widetilde S_B=0.025$, and agrees with `eq:proton_meson_vertex` of Alda:2026nrd. Both factors and $\widetilde S_Bc_{GA}$ are independent of the parametrisation, so the split is too.

For the gluonic ALP ($c_{GA}=1$, $c_q^{AP}=0$), with $d_q=2B_0m_q-m_a^2$, the sum is

$$
c^A_{pp}=\frac{\sum_q\Delta q/d_q-3\widetilde S_B/m_0^2}{3/m_0^2+\sum_q1/d_q}.
$$

At $m_a^2=2B_0m_q$ it is equal to $\Delta q$ for any $\widetilde S_B$. In particular $c^A_{pp}=\Delta s=-0.037$ at $m_a=687$ MeV.

## Step 3. Results for the gluonic ALP

The ratio is $|c^A_{pp}|^2/\sum_P(c^A_{pp}|_P)^2$. Its error comes from $\Delta q$ only, to first order. The next column is the central 68% interval for Gaussian $\Delta q$; it is the better estimate when the ratio is close to zero. The last column is used in step 7.

$\widetilde S_B=0.025$:

| $m_a$ [GeV] | $\pi^0$ | $\eta$ | $\eta'$ | no pole | total | ratio | error | 68% interval | ratio − 1 |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.2067 | 0.1403 | 0.0702 | −0.025 | 0.3922 | 2.284 | 0.068 | 2.210–2.346 | 1.284 |
| 0.25 | −0.0734 | 0.1867 | 0.0751 | −0.025 | 0.1634 | 0.582 | 0.067 | 0.511–0.646 | −0.418 |
| 0.40 | −0.0229 | 0.4031 | 0.0848 | −0.025 | 0.4399 | 1.137 | 0.038 | 1.098–1.174 | 0.137 |
| 0.65 | −0.0080 | −0.1901 | 0.1297 | −0.025 | −0.0934 | 0.165 | 0.066 | 0.106–0.237 | −0.835 |
| 0.75 | −0.0060 | −0.1065 | 0.1809 | −0.025 | 0.0434 | 0.043 | 0.034 | 0.014–0.081 | −0.957 |
| 0.85 | −0.0046 | −0.0709 | 0.3295 | −0.025 | 0.2290 | 0.461 | 0.051 | 0.406–0.509 | −0.539 |
| 1.00 | −0.0033 | −0.0449 | −0.7767 | −0.025 | −0.8498 | 1.193 | 0.022 | 1.173–1.218 | 0.193 |

$\widetilde S_B=-0.037$:

| $m_a$ [GeV] | $\pi^0$ | $\eta$ | $\eta'$ | no pole | total | ratio | error | 68% interval | ratio − 1 |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.2065 | 0.1208 | 0.0299 | 0.037 | 0.3941 | 2.673 | 0.101 | 2.563–2.765 | 1.673 |
| 0.25 | −0.0733 | 0.1607 | 0.0320 | 0.037 | 0.1563 | 0.759 | 0.088 | 0.666–0.842 | −0.241 |
| 0.40 | −0.0229 | 0.3468 | 0.0361 | 0.037 | 0.3970 | 1.291 | 0.056 | 1.236–1.347 | 0.291 |
| 0.65 | −0.0080 | −0.1636 | 0.0552 | 0.037 | −0.0794 | 0.211 | 0.091 | 0.129–0.311 | −0.789 |
| 0.75 | −0.0060 | −0.0917 | 0.0770 | 0.037 | 0.0163 | 0.019 | 0.043 | 0.003–0.084 | −0.981 |
| 0.85 | −0.0046 | −0.0610 | 0.1402 | 0.037 | 0.1116 | 0.532 | 0.123 | 0.385–0.638 | −0.468 |
| 1.00 | −0.0033 | −0.0386 | −0.3304 | 0.037 | −0.3354 | 1.016 | 0.021 | 0.990–1.035 | 0.016 |

$\widetilde S_B=0.087$:

| $m_a$ [GeV] | $\pi^0$ | $\eta$ | $\eta'$ | no pole | total | ratio | error | 68% interval | ratio − 1 |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.2069 | 0.1599 | 0.1105 | −0.087 | 0.3903 | 1.890 | 0.052 | 1.833–1.938 | 0.890 |
| 0.25 | −0.0735 | 0.2128 | 0.1182 | −0.087 | 0.1705 | 0.450 | 0.055 | 0.392–0.503 | −0.550 |
| 0.40 | −0.0229 | 0.4593 | 0.1335 | −0.087 | 0.4828 | 1.017 | 0.032 | 0.983–1.047 | 0.017 |
| 0.65 | −0.0080 | −0.2167 | 0.2043 | −0.087 | −0.1074 | 0.130 | 0.047 | 0.088–0.181 | −0.870 |
| 0.75 | −0.0060 | −0.1214 | 0.2848 | −0.087 | 0.0705 | 0.052 | 0.025 | 0.029–0.078 | −0.948 |
| 0.85 | −0.0046 | −0.0808 | 0.5188 | −0.087 | 0.3464 | 0.435 | 0.033 | 0.401–0.467 | −0.565 |
| 1.00 | −0.0033 | −0.0511 | −1.2229 | −0.087 | −1.3643 | 1.243 | 0.018 | 1.226–1.262 | 0.243 |

The $\eta$ and $\eta'$ terms interfere destructively between their poles. Changing $\widetilde S_B$ does not remove this. Below $m_\pi$ all three terms have the same sign.

**Light limit.** Alda:2026nrd (`sec:light-ALP`) states that the dependence on $\widetilde S_B$ vanishes for $m_a\ll m_\pi$. That holds for $m_0^2\gg B_0m_q$. At finite $m_0$ and $m_a=0$,

$$
\frac{\partial c^A_{pp}}{\partial\widetilde S_B}=-c_{GP}\,\frac{6/m_0^2}{6/m_0^2+\operatorname{tr}(m_q^{-1})/B_0},
$$

which is $-0.036\,c_{GP}$ for the fitted masses, and $-0.030$ at $m_a=0.05$ GeV for the gluonic ALP. The individual $\eta$ and $\eta'$ terms still depend on $\widetilde S_B$: only their sum with the term without a pole does not. The ratio therefore varies between 1.9 and 2.7 at 0.05 GeV although the total is almost constant.

## Step 4. Masses where the coupling vanishes

$c^A_{pp}\prod_P(m_P^2-m_a^2)$ is a polynomial in $m_a^2$, of third degree at most. Its roots for the gluonic ALP are, in MeV:

| $\widetilde S_B$ | between $\pi^0$ and $\eta$ | between $\eta$ and $\eta'$ | above $\eta'$ (LO not applicable) |
|---|---|---|---|
| −0.037 | 184.2 | 729.1 | 1493 |
| −0.006 | 184.0 | 720.8 | 3749 |
| 0.025 | 183.8 | 715.4 | none |
| 0.056 | 183.6 | 711.6 | none |
| 0.087 | 183.4 | 708.7 | none |

At $\widetilde S_B=0.025$ the errors of $\Delta q$ move the two masses by 3.5 and 14.8 MeV. An increase of $\widetilde S_B$ by 0.01 moves them by −0.06 and −1.4 MeV. The second mass approaches 687 MeV for large $\widetilde S_B$, because the coupling there does not depend on $\widetilde S_B$.

## Step 5. Measured $\eta$ mass: a diagnostic of the LO limitation

The measured $m_\eta=547.862$ MeV replaces the LO mass in the denominator of the $\eta$ term, with the numerator fixed. **This is not a consistent LO evaluation and not an alternative prediction.** Gluonic ALP, $\widetilde S_B=0.025$:

| $m_a$ [GeV] | $\eta$: LO | $\eta$: changed | total: LO | total: changed | ratio: LO | ratio: changed |
|---|---|---|---|---|---|---|
| 0.05 | 0.1403 | 0.1139 | 0.3922 | 0.3658 | 2.284 | 2.207 |
| 0.25 | 0.1867 | 0.1427 | 0.1634 | 0.1194 | 0.582 | 0.454 |
| 0.40 | 0.4031 | 0.2420 | 0.4399 | 0.2788 | 1.137 | 1.173 |
| 0.65 | −0.1901 | −0.2772 | −0.0934 | −0.1805 | 0.165 | 0.348 |
| 0.75 | −0.1065 | −0.1293 | 0.0434 | 0.0207 | 0.043 | 0.009 |
| 0.85 | −0.0709 | −0.0803 | 0.2290 | 0.2196 | 0.461 | 0.419 |
| 1.00 | −0.0449 | −0.0485 | −0.8498 | −0.8534 | 1.193 | 1.203 |

The coupling then vanishes at 191 and 736 MeV instead of 184 and 715 MeV. At 0.65 and 0.75 GeV this change is as large as the errors from $\Delta q$ or larger. The replacement also spoils the light limit: $\partial c^A_{pp}/\partial\widetilde S_B$ at $m_a=0$ becomes −0.094 instead of −0.036.

## Step 6. Couplings to quarks

The couplings to $s$ quarks are zero. All tables have $\widetilde S_B=0.025$; the last column gives the ratio for $\widetilde S_B=-0.037$ and $0.087$. For $c_{GA}=0$ there is no term without a pole.

Isovector, $c_{GA}=0$, $c_q^{AP}=\operatorname{diag}(1,-1,0)$:

| $m_a$ [GeV] | $\pi^0$ | $\eta$ | $\eta'$ | total | ratio | error | 68% interval | ratio − 1 | ratio at the edges |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 1.4566 | −0.0070 | −0.0008 | 1.4488 | 0.989 | 0.001 | 0.988–0.990 | −0.011 | 0.991, 0.987 |
| 0.25 | −0.5170 | −0.0093 | −0.0009 | −0.5272 | 1.039 | 0.003 | 1.036–1.042 | 0.039 | 1.032, 1.046 |
| 0.40 | −0.1615 | −0.0200 | −0.0010 | −0.1825 | 1.257 | 0.021 | 1.236–1.278 | 0.257 | 1.216, 1.298 |
| 0.65 | −0.0566 | 0.0094 | −0.0015 | −0.0487 | 0.720 | 0.027 | 0.694–0.747 | −0.280 | 0.738, 0.701 |
| 0.75 | −0.0421 | 0.0053 | −0.0021 | −0.0389 | 0.840 | 0.022 | 0.819–0.862 | −0.160 | 0.824, 0.854 |
| 0.85 | −0.0325 | 0.0035 | −0.0039 | −0.0329 | 0.996 | 0.027 | 0.970–1.023 | −0.004 | 0.907, 1.078 |
| 1.00 | −0.0233 | 0.0022 | 0.0091 | −0.0120 | 0.227 | 0.050 | 0.181–0.280 | −0.773 | 0.546, 0.055 |

It vanishes at 512 and 975 MeV, close to the $\eta$ and $\eta'$ poles.

Isoscalar, $c_{GA}=0$, $c_q^{AP}=\operatorname{diag}(1,1,0)$. Here $c_{GP}=-2$, and the $\pi^0$ term comes from $m_u\neq m_d$:

| $m_a$ [GeV] | $\pi^0$ | $\eta$ | $\eta'$ | total | ratio | error | 68% interval | ratio − 1 | ratio at the edges |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | −0.3882 | 0.0229 | 0.0029 | −0.3625 | 0.869 | 0.011 | 0.858–0.879 | −0.131 | 0.893, 0.845 |
| 0.25 | 0.1378 | 0.0305 | 0.0031 | 0.1714 | 1.473 | 0.036 | 1.437–1.509 | 0.473 | 1.389, 1.555 |
| 0.40 | 0.0430 | 0.0658 | 0.0035 | 0.1123 | 2.036 | 0.039 | 1.997–2.073 | 1.036 | 2.021, 2.032 |
| 0.65 | 0.0151 | −0.0310 | 0.0053 | −0.0107 | 0.093 | 0.033 | 0.061–0.126 | −0.907 | 0.093, 0.092 |
| 0.75 | 0.0112 | −0.0174 | 0.0074 | 0.0012 | 0.003 | 0.008 | 0.000–0.017 | −0.997 | 0.001, 0.014 |
| 0.85 | 0.0087 | −0.0116 | 0.0134 | 0.0105 | 0.285 | 0.076 | 0.213–0.364 | −0.715 | 0.094, 0.398 |
| 1.00 | 0.0062 | −0.0073 | −0.0317 | −0.0328 | 0.981 | 0.035 | 0.943–1.013 | −0.019 | 0.709, 1.042 |

It vanishes at $736\pm18$ MeV (error from $\Delta q$), and between 762 and 724 MeV for the edges of $\widetilde S_B$.

Isoscalar with derivative couplings only ($c_G=0$, $c_q^P=0$), so $c_{GA}=2$, $c_q^{AP}=\operatorname{diag}(1,1,0)$ and $c_{GP}=0$. The term without a pole is −0.050:

| $m_a$ [GeV] | $\pi^0$ | $\eta$ | $\eta'$ | total | ratio | error | 68% interval | ratio − 1 | ratio at the edges |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.0251 | 0.3036 | 0.1432 | 0.4219 | 1.571 | 0.057 | 1.511–1.624 | 0.571 | 2.445, 1.043 |
| 0.25 | −0.0089 | 0.4039 | 0.1533 | 0.4982 | 1.330 | 0.054 | 1.273–1.381 | 0.330 | 1.825, 0.996 |
| 0.40 | −0.0028 | 0.8720 | 0.1730 | 0.9922 | 1.246 | 0.038 | 1.207–1.284 | 0.246 | 1.410, 1.118 |
| 0.65 | −0.0010 | −0.4113 | 0.2647 | −0.1975 | 0.163 | 0.063 | 0.106–0.232 | −0.837 | 0.205, 0.131 |
| 0.75 | −0.0007 | −0.2304 | 0.3692 | 0.0880 | 0.041 | 0.034 | 0.013–0.078 | −0.959 | 0.016, 0.051 |
| 0.85 | −0.0006 | −0.1534 | 0.6724 | 0.4685 | 0.461 | 0.052 | 0.406–0.510 | −0.539 | 0.522, 0.437 |
| 1.00 | −0.0004 | −0.0971 | −1.5850 | −1.7324 | 1.190 | 0.022 | 1.170–1.215 | 0.190 | 1.014, 1.239 |

It vanishes at 138 and 716 MeV. The couplings add linearly, but the ratio does not: it must be recalculated for each choice.

## Step 7. Bremsstrahlung with its squared pole terms subtracted

**Prescription to be tested (assumption).** Add to the rate that contains the squared meson poles the combination

$$
d\sigma_{\rm brem}(c^A_{pp})-\sum_Pd\sigma_{\rm brem}(c^A_{pp}|_P),
$$

with all terms at the same $z$, $p_T$ and at $m_a$. In Blinov:2021say, $d\sigma_{\rm brem}=w_a\,\sigma(s')\,dp_T^2dz$ times form factors, and $w_a\propto g_{pa}^2=(c^A_{pp}/f_a)^2$. All other factors are common, so relative to the sum of the squared pole terms the combination is **ratio − 1**, the column in the tables above. It is independent of $y$, $p_T$, $\Lambda$ and of the form factor $F_1(k^2)$, if the same $F_1$ is used for all terms.

**Limit at a pole [derived].** Single out one meson $P$. The rest of the coupling, $c^A_{pp}-c^A_{pp}|_P$, consists of the two other pole terms and $-\widetilde S_Bc_{GA}$, and is finite at $m_a=m_P$. Then

$$
\frac{|c^A_{pp}|^2-\sum_{P'}(c^A_{pp}|_{P'})^2}{(c^A_{pp}|_P)^2}
=\frac{2\left(c^A_{pp}-c^A_{pp}|_P\right)}{c^A_{pp}|_P}
+\frac{\left(c^A_{pp}-c^A_{pp}|_P\right)^2-\sum_{P'\neq P}(c^A_{pp}|_{P'})^2}{(c^A_{pp}|_P)^2}.
$$

Since $c^A_{pp}|_P$ grows as $1/(m_P^2-m_a^2)$, the first term vanishes linearly and the second quadratically with $m_P^2-m_a^2$. For $m_a\to m_P$ the ratio becomes

$$
-4m_P\left[\frac{c^A_{pp}-c^A_{pp}|_P}{(m_P^2-m_a^2)\,c^A_{pp}|_P}\right]_{m_a=m_P}(m_a-m_P).
$$

It vanishes linearly and changes sign at the pole. The combination itself does not vanish: it is the interference with the pole term and grows as $1/(m_a-m_P)$, one power less than the squared pole. For the gluonic ALP with $\widetilde S_B=0.025$:

| $m_a-m_P$ [MeV] | −20 | −10 | −5 | −1 | 1 | 5 | 10 | 20 | slope [1/MeV] |
|---|---|---|---|---|---|---|---|---|---|
| $\pi^0$ | 0.619 | 0.318 | 0.161 | 0.0326 | −0.0327 | −0.165 | −0.334 | −0.681 | −0.03266 |
| $\eta$ | 0.0573 | 0.0306 | 0.0158 | 0.0032 | −0.0033 | −0.0168 | −0.0347 | −0.0737 | −0.00326 |
| $\eta'$ | −0.0957 | −0.0475 | −0.0237 | −0.0047 | 0.0047 | 0.0235 | 0.0468 | 0.0931 | 0.00471 |

**Consequences.**

- For the gluonic ALP the combination is negative at most of the tabulated masses between the poles. Close to a zero of $c^A_{pp}$ it is minus the whole sum of the squared pole terms.
- The complete rate stays positive if the bremsstrahlung of each $P$ alone does not exceed the rate of $P$ to which it is added, at the same kinematics [derived from $|c^A_{pp}|^2\geq0$]. This must be checked with the numbers used for that rate.
- The interference between emission from the proton and other emission of the ALP in the same collision is not included.

## Step 8. Kinematics of bremsstrahlung

**Definition of $z$.** Blinov:2021say defines $z$ by $k_z=z\,p_p$, the longitudinal momentum fraction in the rest frame of the other proton. The light-cone fraction is $(E_a+k_z)/(E_p+p_z)=m_Te^y/\sqrt s$, with $m_T^2=m_a^2+p_T^2$ and up to corrections of order $m_p^2/s$. In that frame the ALP rapidity is $y+\ln(\sqrt s/m_p)=y+9.58$. The two definitions therefore agree within $2\times10^{-8}$ for every $y\geq0$, not only at large $y$. In the c.m. frame the longitudinal fraction is $2m_T\sinh y/\sqrt s$, which is smaller by $1-e^{-2y}$ and vanishes at $y=0$.

**Off-shellness.** For on-shell $p$ and $k$ and the light-cone fraction,

$$
(p-k)^2-m_p^2=-\frac Hz,\qquad H=p_T^2+z^2m_p^2+(1-z)m_a^2,\qquad
\frac Hz=\frac{m_T^2}{z}+zm_p^2-m_a^2 ,
$$

without further approximation. The minimum is at $z=m_T/m_p$, that is $y=\ln(\sqrt s/m_p)=9.58$, where the ALP moves with the rapidity of the beam:

$$
\left.\frac Hz\right|_{\min}=2m_Tm_p-m_a^2 .
$$

For $m_a=0.5$ GeV and $\sqrt s=13.6$ TeV, with $F_{pp^*}=\Lambda^4/[\Lambda^4+(H/z)^2]$:

| $p_T$ [GeV] | $y$ | $z$ | $H$ [GeV²] | $H/z$ [GeV²] | $F_{pp^*}^2$, $\Lambda=0.5$ GeV | $\Lambda=1$ GeV | $\Lambda=2$ GeV |
|---|---|---|---|---|---|---|---|
| 0.1 | 0 | 3.75e-5 | 0.2600 | 6934 | 1.7e-18 | 4.3e-16 | 1.1e-13 |
| 0.1 | 2 | 2.77e-4 | 0.2599 | 938 | 5.0e-15 | 1.3e-12 | 3.3e-10 |
| 0.1 | 4 | 2.05e-3 | 0.2595 | 127 | 1.5e-11 | 3.9e-9 | 9.9e-7 |
| 0.1 | 6 | 0.0151 | 0.2564 | 17.0 | 4.7e-8 | 1.2e-5 | 2.8e-3 |
| 0.1 | 7 | 0.0411 | 0.2512 | 6.11 | 2.8e-6 | 6.8e-4 | 0.090 |
| 0.1 | 8 | 0.112 | 0.2431 | 2.17 | 1.7e-4 | 0.030 | 0.60 |
| 0.1 | 9 | 0.304 | 0.2653 | 0.873 | 5.7e-3 | 0.32 | 0.91 |
| 0.1 | 10 | 0.826 | 0.6539 | 0.792 | 8.2e-3 | 0.38 | 0.93 |
| 0.5 | 0 | 5.20e-5 | 0.5000 | 9616 | 4.6e-19 | 1.2e-16 | 3.0e-14 |
| 0.5 | 2 | 3.84e-4 | 0.4999 | 1301 | 1.4e-15 | 3.5e-13 | 8.9e-11 |
| 0.5 | 4 | 2.84e-3 | 0.4993 | 176 | 4.1e-12 | 1.0e-9 | 2.7e-7 |
| 0.5 | 6 | 0.0210 | 0.4951 | 23.6 | 1.3e-8 | 3.2e-6 | 7.8e-4 |
| 0.5 | 7 | 0.0570 | 0.4886 | 8.57 | 7.2e-7 | 1.8e-4 | 0.032 |
| 0.5 | 8 | 0.155 | 0.4824 | 3.11 | 4.1e-5 | 8.8e-3 | 0.39 |
| 0.5 | 9 | 0.421 | 0.5509 | 1.31 | 1.2e-3 | 0.14 | 0.82 |
| 0.5 | 10 | 1.145 | – | – | not allowed | not allowed | not allowed |

The limit $z=1$ is reached at $y=10.19$ for $p_T=0.1$ GeV and at $y=9.86$ for $p_T=0.5$ GeV.

**Where the formula is usable.** The choice $H/z<1\,\mathrm{GeV}^2$, equal to $\Lambda^2$ for the $\Lambda=1$ GeV of Blinov:2021say, is ours. It corresponds to $F_{pp^*}^2>1/4$.

| $p_T$ [GeV] | smallest $H/z$ [GeV²] | $y$ for $H/z<1$ GeV² | $<2$ GeV² | $<4$ GeV² |
|---|---|---|---|---|
| 0.1 | 0.707 | $y>8.8$ | $y>8.1$ | $y>7.4$ |
| 0.5 | 1.077 | never | $y>8.5$ | $y>7.7$ |

At $m_a=0.5$ GeV the intermediate proton is never close to its mass shell: the smallest $H/z$ is not small compared with $m_p^2=0.88\,\mathrm{GeV}^2$. The formula is a model with a strong form-factor dependence even at its best point. At $y=9$ and $p_T=0.1$ GeV, $F_{pp^*}^2$ changes from 0.006 to 0.91 between $\Lambda=0.5$ and 2 GeV. Below $y\approx8$ the result is set by the assumed form factor, and for $|y|<4$ the formula has no meaning.

## What is not included

- The dependence of the vertex on $k^2=m_a^2$, that is $F_1(k^2)$ of Blinov:2021say. No data exist for timelike $k^2$. If the isoscalar and isovector form factors differ, or if the poles and the term without a pole have different ones, the cancellations and the ratio change.
- The dependence of the couplings on the virtuality of the intermediate proton, apart from the common factor $F_{pp^*}$. The split into poles was derived for on-shell protons.
- Excited pseudoscalars such as $\pi(1300)$ and $\eta(1295)$. They would add further poles above 1 GeV. We expect the largest effect at the upper end of the mass range and near the zeros of $c^A_{pp}$ [assumption; not calculated].
- Intermediate excited baryons, meson widths, mixing beyond first order in $f_\pi/f_a$ and higher chiral orders. Within the [excluded mass intervals](alp-neutral-meson-content.md) the pole terms cannot be used.
- The cross section $\sigma(s')$ and any absolute rate.

## Script and verification

- Calculation: [`scripts/evaluate_alp_proton_vertex_poles.py`](../../../scripts/evaluate_alp_proton_vertex_poles.py). Invocation: `.venv/bin/python scripts/evaluate_alp_proton_vertex_poles.py`. It prints all numbers of the tables.
- Unit tests: [`scripts/test_alp_proton_vertex_poles.py`](../../../scripts/test_alp_proton_vertex_poles.py). Invocation: `.venv/bin/python scripts/test_alp_proton_vertex_poles.py`.

The tests check:

1. the reduction of the general formula to the proton (symbolically), the quoted $D_B$, $F_B$, $S_B$, and the meson–proton couplings of Alda:2026nrd;
2. the sum of the pole terms against a direct solution of $\mathbb M_a(X)=\mathcal C$, and $c^A_{pp}=\Delta q$ at $m_a^2=2B_0m_q$;
3. the independence of the parametrisation: the direct coupling and the mixing are calculated separately for four choices of diagonal $\kappa$, with $c_q^{A,P}\to c_q^{A,P}+\kappa$ and $c_G\to c_G-\operatorname{tr}\kappa$; the parts change and the sum does not;
4. the light limit: the residual $\widetilde S_B$ dependence at finite $m_0$, its fall as $1/m_0^2$, and the light-ALP coupling of `eq:effcoupl_fc`;
5. the residues: near $m_P$ the total is the meson content times the coupling of $P$ to the proton, with the predicted linear correction;
6. the vanishing masses against a search for sign changes, and their derivatives and the error of the ratio against finite differences;
7. the off-shellness from explicit four-momenta, the two definitions of $z$, the minimum of $H/z$, and the limits in $y$;
8. the linear behaviour of step 7, symbolically with the full $w_a$ and numerically;
9. an independent first estimate made with $\Delta s=-0.036$: all totals and ratios agree within rounding. The value of Alda:2026nrd is −0.037, which changes the totals by at most 0.004 and the ratios by at most 0.004.
