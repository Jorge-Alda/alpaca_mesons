---
title: ALP emission from partons compared with the pole estimate from measured meson spectra at 13 TeV
status: numerical
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Alda:2026nrd, ALICE:2024vgi, ALICE:2017ryd, LHCb:2023iyw, Glimos:2026zko, NNPDF:2021njg, Co:2022bqq]
provenance: numerical-computation
---

# ALP emission from partons compared with the pole estimate from measured meson spectra at 13 TeV

## Conventions, inputs and assumptions

- $pp$ at $\sqrt s=13$ TeV, $c_{GA}=1$, $c_q^{AP}=0$, $f_a=1$ TeV. The ratio of the two contributions does not depend on $c_{GA}$ or $f_a$. [@Alda:2026nrd]
- **Emission from partons:** LO $pp\to a+$jet, with the amplitudes, PDFs and scale choice $\mu=\sqrt{p_T^2+m_a^2}$ (times 0.5 and 2, never below 1.65 GeV) of the [rates record](alp-parton-production-rates.md). For $p_T<3.3$ GeV the lower variation is incomplete.
- **Pole estimate:** $\left(\frac{f_\pi}{f_a}\right)^2\sum_P|\text{content}_P(m_a)|^2\frac{d^2\sigma_P}{dp_T\,dy}$ at equal $p_T$ and $y$, with the contents and limitations of the [content record](alp-neutral-meson-content.md). It is an assumption, not a result of Alda:2026nrd. "Measured $m_\eta$" means variation (a) of that record.
- **Data for $|y|<0.8$:** [$\eta$](../../extracts/ALICE:2024vgi/eta-cross-section-13tev.md) and [$\eta/\pi^0$](../../extracts/ALICE:2024vgi/eta-pi0-ratio-13tev.md) of ALICE:2024vgi. The $\eta'$ is from the thesis [Glimos:2026zko](../../extracts/Glimos:2026zko/etaprime-cross-section-13tev.md) ($|y|<0.85$; the difference in $y$ is neglected). Invariant cross sections are multiplied by $2\pi p_T$.
- **Data for $2.5<y<3.5$ and $3<y<4$** (one side): [$\eta$, $\eta'$](../../extracts/LHCb:2023iyw/eta-etaprime-cross-sections.md) of LHCb:2023iyw. The point-by-point [$\eta/\pi^0$](../../extracts/LHCb:2023iyw/eta-pi0-ratio.md) comes from Tables `tab:etapi0_forward` and `tab:etapi0_backward` of the source and is stored in the script.
- **Extrapolations.** Below the first $\eta'$ point (5 GeV for $|y|<0.8$, 3 GeV forward) $\eta'/\eta$ is kept at its value there: 0.30, 0.31 and 0.29 in the three windows. The $\eta'$ is not measured there. Forward spectra above 10 GeV and the $\eta$ below 0.4 GeV follow the fits described below.
- **Errors.** Statistical and systematic errors are added in quadrature for each spectrum, with 1.6% (ALICE:2024vgi) and 1.58% (Glimos:2026zko) for the normalisation. All spectra are then moved together, in the direction that changes the sum most. The errors of the content are not propagated.
- **Possible error of Glimos:2026zko.** The thesis quotes two values of ${\rm BR}(\eta\to\gamma\gamma)$. A factor $72.12/39.41=1.83$ on its $\eta'$ is carried as a separate variation.
- The data contain mesons from decays of heavier ones. No measured direct fraction exists, so the pole estimate is not lowered for this. This makes it larger, not smaller.

## Method

1. Each spectrum is a smooth fit times the interpolated ratio data/fit. The fits are those published for ALICE:2024vgi and Glimos:2026zko, and our Tsallis fits to the bin averages of LHCb:2023iyw ($\chi^2=1.6$ and 2.7 for 18 degrees of freedom, with correlated errors treated as independent). Points of wide bins are placed where the fit equals its bin average.
2. The emission is averaged over the same rapidity window. The PDF error is the standard deviation over the 100 replicas.
3. The crossing is the highest $p_T$ at which both contributions are equal.
4. The least favourable combination takes, at each $p_T$, the smallest ratio over the three scales, both $m_\eta$ choices and the factor 1 or 1.83, with the data raised and the PDFs lowered by $1\sigma$ (or $2\sigma$) at the same time.

![Both contributions](../../../plots/alp_parton_emission_vs_meson_poles.pdf)

The figure is [`plots/alp_parton_emission_vs_meson_poles.pdf`](../../../plots/alp_parton_emission_vs_meson_poles.pdf). The grey region is $p_T<3$ GeV.

## Spectra

$d^2\sigma/dp_T\,dy$ in pb/GeV. Emission: central ($\mu\times0.5$, $\mu\times2$); it is the same for both masses within about 2% from 3 GeV on, and 13% larger at 2 GeV for $m_a=0.65$ GeV. The ratio uses the central emission; its brackets give the change from the scale, then from the data at $\pm1\sigma$.

$|y|<0.8$:

| $p_T$ [GeV] | emission | poles, 0.25 GeV | ratio, 0.25 GeV | poles, 0.65 GeV | ratio, 0.65 GeV |
|---|---|---|---|---|---|
| 1.5 | 3.76 (3.76, 25.9) | 32.9 ± 3.2 | 0.11 (0.11–0.79) (0.10–0.13) | 38.4 ± 5.4 | 0.099 (0.099–0.73) (0.087–0.12) |
| 2 | 7.54 (2.93, 23.6) | 15.0 ± 1.3 | 0.50 (0.20–1.6) (0.46–0.55) | 17.7 ± 2.4 | 0.48 (0.17–1.4) (0.43–0.56) |
| 3 | 9.99 (2.06, 16.3) | 3.91 ± 0.32 | 2.6 (0.53–4.2) (2.4–2.8) | 4.64 ± 0.59 | 2.2 (0.44–3.5) (1.9–2.5) |
| 5 | 6.65 (3.97, 7.65) | 0.450 ± 0.037 | 15 (8.8–17) (14–16) | 0.535 ± 0.070 | 12 (7.5–14) (11–14) |
| 7 | 4.16 (3.37, 4.19) | 0.0997 ± 0.0080 | 42 (34–42) (39–45) | 0.121 ± 0.014 | 34 (28–35) (31–39) |
| 10 | 2.23 (2.07, 2.17) | 0.0181 ± 0.0013 | 123 (114–120) (115–133) | 0.0228 ± 0.0020 | 98 (91–95) (90–108) |
| 15 | 0.990 (0.855, 1.10) | 2.77e-3 ± 2.1e-4 | 357 (308–395) (331–387) | 3.56e-3 ± 3.5e-4 | 278 (240–308) (254–308) |
| 20 | 0.525 (0.437, 0.616) | 6.89e-4 ± 4.9e-5 | 762 (635–894) (711–820) | 8.67e-4 ± 7.2e-5 | 605 (504–710) (559–659) |
| 30 | 0.200 (0.160, 0.249) | 9.7e-5 ± 0.8e-5 | 2050 (1640–2550) (1890–2240) | 1.20e-4 ± 0.12e-4 | 1660 (1330–2060) (1510–1840) |
| 50 | 0.0529 (0.0409, 0.0692) | 8.2e-6 ± 1.4e-6 | 6450 (4990–8440) (5500–7780) | 1.01e-5 ± 0.20e-5 | 5230 (4040–6840) (4380–6500) |

$2.5<y<3.5$:

| $p_T$ [GeV] | emission | poles, 0.25 GeV | ratio, 0.25 GeV | poles, 0.65 GeV | ratio, 0.65 GeV |
|---|---|---|---|---|---|
| 1.6 | 5.87 (5.87, 23.0) | 34.3 ± 6.9 | 0.17 (0.17–0.67) (0.14–0.21) | 40.4 ± 8.4 | 0.17 (0.15–0.60) (0.14–0.22) |
| 2 | 8.38 (4.80, 20.0) | 15.5 ± 2.5 | 0.54 (0.31–1.3) (0.47–0.65) | 18.3 ± 3.3 | 0.50 (0.26–1.1) (0.42–0.61) |
| 3 | 8.87 (3.28, 12.8) | 3.43 ± 0.47 | 2.6 (0.96–3.7) (2.3–3.0) | 4.08 ± 0.65 | 2.2 (0.81–3.1) (1.9–2.6) |
| 5 | 5.14 (3.65, 5.51) | 0.344 ± 0.045 | 15 (11–16) (13–17) | 0.425 ± 0.065 | 12 (8.6–13) (11–14) |
| 7 | 2.97 (2.68, 2.83) | 0.0674 ± 0.0097 | 44 (40–42) (39–51) | 0.088 ± 0.014 | 34 (31–32) (29–41) |
| 9 | 1.82 (1.64, 1.83) | 0.0206 ± 0.0041 | 89 (80–89) (74–110) | 0.0271 ± 0.0057 | 67 (60–68) (55–85) |

$3<y<4$:

| $p_T$ [GeV] | emission | poles, 0.25 GeV | ratio, 0.25 GeV | poles, 0.65 GeV | ratio, 0.65 GeV |
|---|---|---|---|---|---|
| 1.6 | 6.53 (6.53, 21.8) | 29.8 ± 6.7 | 0.22 (0.22–0.73) (0.18–0.28) | 34.7 ± 7.9 | 0.22 (0.19–0.65) (0.18–0.28) |
| 2 | 8.47 (5.27, 18.6) | 12.9 ± 2.3 | 0.66 (0.41–1.5) (0.56–0.80) | 15.0 ± 2.9 | 0.61 (0.35–1.3) (0.51–0.75) |
| 3 | 8.31 (3.50, 11.5) | 2.59 ± 0.37 | 3.2 (1.4–4.5) (2.8–3.7) | 3.05 ± 0.50 | 2.8 (1.2–3.8) (2.4–3.3) |
| 5 | 4.55 (3.40, 4.77) | 0.252 ± 0.037 | 18 (14–19) (16–21) | 0.309 ± 0.053 | 15 (11–15) (13–18) |
| 7 | 2.54 (2.37, 2.38) | 0.0460 ± 0.0079 | 55 (51–52) (47–67) | 0.058 ± 0.011 | 44 (41) (37–53) |
| 9 | 1.52 (1.34, 1.57) | 0.0148 ± 0.0034 | 103 (91–106) (84–132) | 0.0185 ± 0.0042 | 82 (73–85) (67–106) |

- Between about 7 and 13 GeV the central value is close to a maximum in $\mu$. The scale variation is accidentally small there and does not measure missing higher orders.
- At $m_a=0.25$ GeV the $\eta$ gives 82–88% of the pole estimate, the $\eta'$ 9–16% and the $\pi^0$ 2–4%. At 0.65 GeV the $\eta$ gives 65–78% and the $\eta'$ 22–35%.
- With the measured $m_\eta$ the ratio is multiplied by about 1.55 at 0.25 GeV and 0.55 at 0.65 GeV.
- With $\eta$ only, in $|y|<0.8$, the ratio at 10 GeV is 145 (0.25 GeV) and 140 (0.65 GeV). With the $\eta'$ times 1.83 it is 112 and 78.

## Crossing

$p_T$ in GeV. Below 3 GeV the numbers are only formal, see the next section.

| window | $m_a$ [GeV] | central (scale) (data $\pm1\sigma$) | measured $m_\eta$ | $\eta$ only | $\eta'\times1.83$ | least favourable, $1\sigma$ | $2\sigma$ |
|---|---|---|---|---|---|---|---|
| $\lvert y\rvert<0.8$ | 0.05 | 2.26 (1.59–3.33) (2.21–2.31) | 2.15 | 2.00 | 2.30 | 3.58 | 3.84 |
| | 0.25 | 2.35 (1.64–3.43) (2.30–2.40) | 2.11 | 2.28 | 2.39 | 3.67 | 3.92 |
| | 0.4 | 3.44 (3.02–4.29) (3.39–3.50) | 2.63 | 3.42 | 3.46 | 4.52 | 4.70 |
| | 0.65 | 2.42 (1.70–3.48) (2.33–2.49) | 2.86 | 2.26 | 2.53 | 4.12 | 4.37 |
| | 0.85 | 2.72 (2.18–3.69) (2.40–2.99) | 2.73 | <1.5 | 3.23 | 4.51 | 4.84 |
| $2.5<y<3.5$ | 0.05 | 2.22 (1.77–2.85) (2.13–2.31) | 2.12 | 1.96 | – | 3.14 | 3.36 |
| | 0.25 | 2.29 (1.85–3.04) (2.21–2.40) | 2.08 | 2.22 | – | 3.28 | 3.43 |
| | 0.4 | 3.44 (3.14–4.05) (3.33–3.53) | 2.62 | 3.41 | – | 4.22 | 4.39 |
| | 0.65 | 2.40 (1.92–3.21) (2.26–2.53) | 2.86 | 2.22 | – | 3.72 | 3.89 |
| | 0.85 | 2.74 (2.29–3.49) (2.51–2.96) | 2.76 | <1.5 | – | 3.78 | 4.04 |
| $3<y<4$ | 0.05 | 2.12 (1.71–2.56) (2.02–2.23) | 2.03 | 1.88 | – | 2.83 | 3.09 |
| | 0.25 | 2.18 (1.78–2.73) (2.09–2.27) | 1.99 | 2.12 | – | 2.96 | 3.20 |
| | 0.4 | 3.27 (2.95–3.80) (3.12–3.37) | 2.46 | 3.24 | – | 3.97 | 4.13 |
| | 0.65 | 2.24 (1.83–2.88) (2.13–2.34) | 2.69 | 2.11 | – | 3.53 | 3.66 |
| | 0.85 | 2.53 (2.14–3.27) (2.26–2.74) | 2.55 | <1.5 | – | 3.51 | 3.78 |

**The position of the crossing is not a reliable prediction.** It lies at 2–3.5 GeV, where the scale is at or near the lowest value of the PDFs. At 3 GeV and $|y|<0.8$ the scale variation of the emission covers a factor of 8, and the PDF error is 8% at the central scale but 42% at $\mu\times0.5$. The data errors change the crossing by at most 0.35 GeV.

**Statement that does not need the LO rate at 3 GeV.** For all five masses and the least favourable combination, emission from partons is larger than the pole estimate above

- $p_T=4.6$ GeV ($1\sigma$) or 4.9 GeV ($2\sigma$) for $|y|<0.8$;
- 4.3 or 4.4 GeV for $2.5<y<3.5$;
- 4.0 or 4.2 GeV for $3<y<4$.

**Factor by which LO would have to be too large to change the conclusion** (central; least favourable $1\sigma$; $2\sigma$):

| window | $m_a$ [GeV] | 3 GeV | 5 GeV | 10 GeV (forward: 9 GeV) |
|---|---|---|---|---|
| $\lvert y\rvert<0.8$ | 0.05 | 3.2; 0.31; 0.08 | 19; 8.4; 6.8 | 159; 120; 109 |
| | 0.25 | 2.6; 0.26; 0.06 | 15; 6.7; 5.6 | 123; 95; 87 |
| | 0.4 | 0.61; 0.07; 0.02 | 3.5; 1.7; 1.5 | 30; 25; 23 |
| | 0.65 | 2.2; 0.11; 0.03 | 12; 3.0; 2.4 | 98; 41; 37 |
| | 0.85 | 1.4; 0.07; 0.01 | 7.8; 1.7; 1.2 | 48; 21; 18 |
| $2.5<y<3.5$ | 0.05 | 3.2; 0.86; 0.62 | 19; 11; 8.5 | 112; 78; 60 |
| | 0.25 | 2.6; 0.73; 0.55 | 15; 8.9; 7.5 | 89; 65; 55 |
| | 0.4 | 0.62; 0.18; 0.13 | 3.6; 2.2; 1.9 | 22; 17; 14 |
| | 0.65 | 2.2; 0.33; 0.25 | 12; 4.0; 3.4 | 67; 29; 24 |
| | 0.85 | 1.4; 0.32; 0.22 | 6.4; 3.4; 2.7 | 28; 20; 16 |
| $3<y<4$ | 0.05 | 3.9; 1.2; 0.90 | 22; 13; 10 | 130; 85; 61 |
| | 0.25 | 3.2; 1.1; 0.81 | 18; 11; 9.2 | 103; 73; 60 |
| | 0.4 | 0.76; 0.25; 0.20 | 4.3; 2.7; 2.3 | 25; 18; 15 |
| | 0.65 | 2.8; 0.47; 0.37 | 15; 5.0; 4.2 | 82; 33; 27 |
| | 0.85 | 1.8; 0.50; 0.35 | 8.0; 4.3; 3.3 | 41; 28; 23 |

A value below 1 means that the pole estimate is larger. At 3 GeV there is no conclusion. At 5 GeV the conclusion is weak for 0.4 and 0.85 GeV. At 10 GeV it holds for all five masses.

**Masses close to a meson.** The five masses do not represent all $m_a$, because the pole estimate grows without limit near $m_P$. For $|y|<0.8$ and central values, the pole estimate is larger in these intervals of $m_a$ (MeV):

| $p_T$ [GeV] | $\pi^0$ | $\eta$, LO $m_\eta$ | $\eta$, measured $m_\eta$ | $\eta'$ |
|---|---|---|---|---|
| 5 | 128–142 | 447–537 | 506–587 | 922–992 |
| 10 | 133–137 | 479–509 | 534–562 | 943–972 |
| 20 | 134.1–135.8 | 488–500 | 542–553 | 952–964 |

Between the LO and the measured $m_\eta$ the content is not determined at LO, so the whole range of both $\eta$ columns must be excluded.

## Integrated cross sections

In pb, in the full window (1.6 units of $y$ for $|y|<0.8$, one unit forward). The emission is the one at 0.25 GeV; at 0.65 GeV it differs by at most 1%.

| window | $p_T>$ [GeV] | emission (scale) | poles, 0.25 GeV | ratio | poles, 0.65 GeV | ratio |
|---|---|---|---|---|---|---|
| $\lvert y\rvert<0.8$ | 2 | 102 (72–124) | 19.0 ± 1.6 | 5.4 | 22.5 ± 2.9 | 4.6 |
| | 3 | 87.2 (68–93) | 5.79 ± 0.48 | 15 | 6.90 ± 0.88 | 13 |
| | 5 | 60.3 (57–58) | 1.01 ± 0.08 | 60 | 1.22 ± 0.15 | 49 |
| | 10 | 28.6 (24–33) | 0.080 ± 0.006 | 358 | 0.101 ± 0.009 | 282 |
| $2.5<y<3.5$ | 2 | 46.7 (35–55) | 10.7 ± 1.6 | 4.4 | 12.8 ± 2.1 | 3.7 |
| | 3 | 37.6 (31–39) | 2.93 ± 0.40 | 13 | 3.55 ± 0.57 | 11 |
| | 5 | 23.8 (22–24) | 0.44 ± 0.07 | 54 | 0.56 ± 0.09 | 42 |
| | 10 | 9.56 (7.9–11) | 0.027 (0.036) | 349 (268) | 0.036 (0.048) | 265 (200) |
| $3<y<4$ | 2 | 40.8 (31–47) | 8.2 ± 1.4 | 5.0 | 9.7 ± 1.8 | 4.3 |
| | 3 | 32.0 (27–33) | 2.15 ± 0.32 | 15 | 2.58 ± 0.44 | 12 |
| | 5 | 19.4 (17–20) | 0.31 ± 0.05 | 63 | 0.39 ± 0.07 | 50 |
| | 10 | 7.21 (5.9–8.7) | 0.020 (0.026) | 361 (282) | 0.025 (0.033) | 288 (222) |

The forward pole estimate above 10 GeV is **not measured**. The first number continues the Tsallis fit. The number in brackets takes the shape of the $|y|<0.8$ spectrum with the forward/central ratio at the last point. It is an upper estimate if that ratio does not grow with $p_T$; between 2 and 9 GeV the $\eta$ ratio falls from 1.03 to 0.68 ($2.5<y<3.5$) and from 0.86 to 0.51 ($3<y<4$). The emission above 2 and 3 GeV contains the unreliable region.

## Comparison with the crude inclusive estimate

- The [rates record](alp-parton-production-rates.md) uses 3.8 $\eta$ per collision [@Co:2022bqq] and an assumed 80 mb, i.e. 304 mb of $\eta$ and an inclusive pole estimate of 3.2 nb at 0.25 GeV.
- The measured $d\sigma_\eta/dy$ for $|y|<0.8$ is 10.8 mb between 0.4 and 60 GeV. Extrapolation to $p_T=0$ adds 3.0 mb (fit of ALICE:2024vgi) or 4.5 mb (fit quoted by Glimos:2026zko).
- 304 mb would need 22 units of rapidity at the central density (20 with the second fit). The full kinematic range is only 20 units, and the density falls towards its ends. **The $\eta$ yield used before is therefore too large**; for an effective width of 10–14 units (an assumption) the factor is about 1.4–2.2.
- With data, the pole estimate integrated over $p_T$ is 149 pb per unit of $y$ at 0.25 GeV and 166 pb at 0.65 GeV. The part below 2 GeV is 92%, the part below 3 GeV 97–98%. The second fit changes the $\eta$ part below 2 GeV from 91.6% to 92.4%.
- In $|y|<0.8$, emission with $p_T>3$ GeV is 37% (0.25 GeV) or 33% (0.65 GeV) of the pole estimate at all $p_T$. The 10–13% of the rates record is lower because of the large $\eta$ yield and the different rapidity region.

These numbers include the constant $\eta'/\eta$ and the extrapolation below 0.4 GeV.

## LO jets against measured mesons

Ratios to the LO jet spectrum with both partons counted. The last column is the mean fraction of parton momentum carried by $\pi^0+\eta+\eta'$ that LO needs to reproduce the data. It assumes $D(z)\propto(1-z)^b/z$ with $b=2$–4, equal for all partons. This shape is an illustration and does not come from a source.

| $p_T$ [GeV], $\lvert y\rvert<0.8$ | $\eta$/jet (scale) | $(\pi^0+\eta+\eta')$/jet | local power of the jets | momentum fraction |
|---|---|---|---|---|
| 2 | 0.057 (0.017–0.11) | 0.26 | 0.3 | 0.5–0.8 |
| 3 | 0.025 (0.013–0.10) | 0.096 | 2.1 | 0.4–0.7 |
| 5 | 0.011 (0.008–0.021) | 0.039 | 2.9 | 0.26–0.51 |
| 10 | 0.0043 (0.0041–0.0053) | 0.015 | 3.7 | 0.15–0.33 |
| 20 | 0.0025 (0.0024–0.0026) | 0.0081 | 4.1 | 0.10–0.25 |
| 50 | 0.0016 (0.0014–0.0018) | 0.0047 | 4.6 | 0.08–0.22 |

The forward windows give similar numbers from 5 GeV on. At 1.6–2 GeV the needed fraction there is 0.6–1.3.

- The momentum sum-rule bound is satisfied everywhere. Its derivation needs jets that fall faster than $p_T^{-2}$ at all higher $p_T$. This holds from 5 GeV for $\mu\times1$ and $\mu\times2$. For $\mu\times0.5$ it fails at 5 GeV for $|y|<0.8$ (local power 1.8) and holds from 6 GeV. Below, the bound has no meaning.
- From about 10 GeV the needed fraction is below 1/3, which is plausible for three of the many hadron species. At 2–3 GeV it is too large: LO jets are too few or independent fragmentation fails. The LO jet spectrum is almost flat at 2 GeV, which reflects the PDFs at their lowest scale.
- **What this supports:** order of magnitude of PDFs, $\alpha_s$, units and rapidity windows in the QCD part above about 5–10 GeV, and the conversion of the data.
- **What it does not support:** the normalisation of the $a+$jet amplitude, its higher orders (which can differ from those of jets), or the rate below 3–5 GeV. A quantitative test needs fragmentation functions or measured jets. Neither is used here.

## Check of the $\eta'$ normalisation

$\eta'/\eta$ from Glimos:2026zko and ALICE:2024vgi is 0.30 ± 0.12 at 5.5 GeV and 0.40 ± 0.08 at 8.9 GeV. From LHCb:2023iyw it is 0.43 ± 0.09 and 0.45 ± 0.10 at 5.8 GeV, and 0.56 ± 0.15 and 0.43 ± 0.12 at 8.2 GeV, in the two (overlapping) windows. Errors are those of the $\eta'$ only. The LHCb:2023iyw values differ from the thesis by $+0.4$ to $+1.0\,\sigma$ without the factor and by $-0.5$ to $-1.5\,\sigma$ with the factor 1.83. **The data do not decide between the two.** The comparison also assumes that $\eta'/\eta$ does not depend on $y$.

## Conclusions

- For $m_a=0.05$, 0.25 and 0.65 GeV the central crossing is at 2.1–2.4 GeV with the LO $m_\eta$ and at 2.0–2.9 GeV with the measured one. For 0.85 GeV it is 2.5–2.8 GeV, and for 0.4 GeV 3.3–3.4 GeV (2.5–2.6 GeV with the measured $m_\eta$).
- The ratio at 10 GeV for $|y|<0.8$ is 123 and 98 at 0.25 and 0.65 GeV, but 30 at 0.4 GeV and 48 at 0.85 GeV.
- This replaces the 13–14 GeV of the momentum sum-rule bound as the estimate of the crossing. The bound remains valid as a statement that needs no meson data.

## Limitations

- LO only. No higher orders of $a+$jet are calculated, and the scale variation is not an error estimate.
- The pole estimate adds the mesons incoherently. If their amplitudes added with the same phase in every final state, the sum could be larger by at most a factor of 3 (Cauchy-Schwarz inequality). Interference between poles and emission is not included either: both are parts of [one matrix element](alp-production-operator.md).
- $\sigma_P$ is taken at $k^2=m_P^2$ instead of $m_a^2$, and at equal $p_T$.
- The $\eta'$ below 5 GeV (3 GeV forward) is extrapolated. At 0.85 GeV it dominates the pole estimate, so the crossing there relies on the extrapolation.
- Only the gluonic coupling is considered. Other couplings change the contents and add emission terms proportional to the quark masses.

## Script and verification

- Calculation: [`scripts/evaluate_alp_measured_meson_comparison.py`](../../../scripts/evaluate_alp_measured_meson_comparison.py), about 65 s. Invocation, with an interpreter that provides the `parton` package and the PDF set (not available in `.venv`): `python3 scripts/evaluate_alp_measured_meson_comparison.py`.
- Unit tests: [`scripts/test_alp_measured_meson_comparison.py`](../../../scripts/test_alp_measured_meson_comparison.py). Invocation from `scripts/`: `python3 -m unittest test_alp_measured_meson_comparison`. The three test classes can run in parallel, each below 40 s.

The tests check:

1. the conversion of the data, the quoted data/fit ranges, the transcription of $\eta/\pi^0$ against the LHCb:2023iyw source (if downloaded), and the comparison with [8 TeV data](../../extracts/ALICE:2017ryd/eta-cross-section-8tev.md) of ALICE:2017ryd;
2. that the interpolated spectra reproduce the tabulated bin averages within 0.6 of the error of each bin (largest deviation 0.5; a fixed 3–5% is not met in a few bins because neighbouring points scatter);
3. the emission and the jets at 13 TeV against an adaptive integration over $x_1$ (0.3%), the convergence of the quadrature (0.4%) and the consistency with the 13.6 TeV intervals of the rates record;
4. the pole estimate against a calculation by hand, the independence of $f_a$ and $c_{GA}$, the crossings, the least favourable combination and the intervals around the $\eta$ pole;
5. the integrals against sums over the measured bins (3%), and the fragmentation integral for a power law;
6. the momentum sum-rule bound and the range in which its derivation applies.
