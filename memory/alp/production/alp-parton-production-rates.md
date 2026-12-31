---
title: LO rates of ALP emission from partons at 13.6 TeV
status: numerical
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Alda:2026nrd, Co:2022bqq, NNPDF:2021njg]
provenance: numerical-computation
---

# LO rates of ALP emission from partons at 13.6 TeV

## Conventions, inputs and assumptions

- $pp$ at $\sqrt s=13.6$ TeV, $c_{GA}=1$, $c_q^{AP}=0$, $f_a=1$ TeV. All rates scale as $c_{GA}^2/f_a^2$. [@Alda:2026nrd]
- Partonic input: [tree-level amplitudes](alp-parton-two-to-two-amplitudes.md). QCD $2\to2$ scattering is taken at LO.
- PDFs: NNPDF40_nnlo_as_01180 [@NNPDF:2021njg], central member, with its own $\alpha_s$ (0.331 at 1.65 GeV, 0.254 at 3 GeV, 0.116 at 100 GeV). Five massless flavours as given by the set. NNLO PDFs are used with LO cross sections. The PDF errors are not propagated.
- Scales: $\mu_R=\mu_F=\sqrt{p_T^2+m_a^2}$ ($m_a$ for $gg\to a$), varied by a factor of two. The scale is never below the minimum of the set, 1.65 GeV. The lower variation is therefore incomplete for $p_T<3.3$ GeV and $m_a<3.3$ GeV.
- $y_a$ is the ALP rapidity; $2<y_a<5$ is one side only. The recoiling parton is unrestricted. No hadronization, no ALP decay or lifetime.
- Meson yields per 14 TeV collision: 33 ($\pi^0$), 3.8 ($\eta$), 0.48 ($\eta'$) from the [extract](../../extracts/Co:2022bqq/meson-mixing-yields-and-caveats.md). [@Co:2022bqq] They are used at 13.6 TeV without correction.
- $\sigma_{\rm inel}=80$ mb is an assumption, used only to convert a yield per collision into a cross section.
- The pole estimate $\sum_P|\text{content}_P|^2\sigma(P)$ is itself an assumption; its limitations are listed in the [content record](alp-neutral-meson-content.md).

## $pp\to a+$jet

Cross sections in pb at $m_a=0.3$ GeV; in parentheses $\mu$ multiplied by 0.5 and 2.

| $p_T>$ [GeV] | $\lvert y_a\rvert<5$ | $2<y_a<5$ | $gg$ / $qg$ / $q\bar q$ |
|---|---|---|---|
| 3 | 413 (331, 432) | 98.5 (81.2, 101) | 0.78 / 0.22 / 0.002 |
| 5 | 270 (265, 250) | 60.7 (61.0, 55.0) | 0.78 / 0.22 / 0.002 |
| 10 | 117 (136, 97.9) | 23.5 (27.9, 19.3) | 0.76 / 0.24 / 0.002 |
| 20 | 39.6 (50.3, 31.2) | 6.77 (8.79, 5.25) | 0.74 / 0.26 / 0.003 |
| 30 | 19.0 (24.9, 14.6) | 2.86 (3.84, 2.17) | 0.72 / 0.28 / 0.003 |
| 50 | 6.73 (9.12, 5.07) | 0.831 (1.15, 0.615) | 0.69 / 0.31 / 0.004 |
| 100 | 1.35 (1.87, 0.989) | 0.113 (0.160, 0.0815) | 0.63 / 0.37 / 0.007 |

At $m_a=1$ GeV the central values differ by less than 0.5%, and from $m_a=0.05$ GeV by less than 1%. The rate depends on $m_a$ only through $m_a/p_T$ and the scale. The part from $p_T>1$ TeV is $4\times10^{-4}$ pb.

At 3 and 5 GeV the central value is close to a maximum in $\mu$, so the band does not measure the uncertainty there. Momentum fractions down to $1.5\times10^{-6}$ enter for $p_T=3$ GeV and $y_a=5$, where the gluon at low scales is poorly known. The cross section keeps growing towards smaller $p_T$; this calculation gives no total rate at $p_T\to0$.

## Inclusive $gg\to a$ at order $\alpha_s^2$

| $m_a$ [GeV] | all $y$ [pb] | $\lvert y\rvert<5$ | $2<y<5$ |
|---|---|---|---|
| 2 | 15.1 (3.28, 152) | 13.5 (2.66, 133) | 3.79 (0.833, 35.5) |
| 3 | 71.6 (3.59, 225) | 64.2 (3.09, 203) | 17.3 (0.931, 52.7) |
| 5 | 137 (38.1, 237) | 128 (35.3, 222) | 32.6 (9.39, 55.1) |

**These numbers are unreliable at 2 and 3 GeV.** The variation covers factors of 46 and 63, and still 6 at 5 GeV, because the gluon density at small $x$ falls strongly towards 1.65 GeV. The increase with $m_a$ reflects this and not the partonic cross section. These rates must not be added to the $a+$jet ones, which contain the same process with an additional parton.

## Comparison with mesons at equal $p_T$

The jet spectrum is LO, with both final partons counted and $|y|<5$ for the jet and the ALP. With one entry per event, in full acceptance, it would be half as large. The last two columns give the ratio of the direct $\eta$ to the jet spectrum below which emission from partons exceeds $\left(\frac{f_\pi}{f_a}\right)^2|\text{content}_\eta|^2\,d\sigma_\eta/dp_T$. They do not depend on $f_a$ or $c_{GA}$.

| $p_T$ [GeV] | $d\sigma_a/dp_T$ [pb/GeV] | $d\sigma_{\rm jet}/dp_T$ [pb/GeV] | ratio | $\eta$/jet, $m_a=0.25$ GeV | $\eta$/jet, $m_a=0.65$ GeV |
|---|---|---|---|---|---|
| 3 | 89.6 | 1.36e11 | 6.6 (6.8, 5.6) e-10 | 0.074 (0.076, 0.062) | 0.072 (0.073, 0.060) |
| 5 | 54.1 | 3.36e10 | 1.6 (1.9, 1.4) e-9 | 0.18 (0.21, 0.15) | 0.17 (0.21, 0.15) |
| 10 | 16.3 | 3.00e9 | 5.4 (6.4, 4.7) e-9 | 0.61 (0.72, 0.53) | 0.58 (0.69, 0.51) |
| 20 | 3.41 | 1.84e8 | 1.9 (2.1, 1.6) e-8 | 2.1 (2.4, 1.8) | 2.0 (2.3, 1.8) |
| 30 | 1.21 | 3.17e7 | 3.8 (4.4, 3.4) e-8 | 4.2 (4.9, 3.8) | 4.1 (4.7, 3.6) |
| 50 | 0.289 | 3.05e6 | 9.5 (11, 8.5) e-8 | 11 (12, 9.5) | 10 (12, 9.1) |
| 100 | 0.0338 | 1.03e5 | 3.3 (3.7, 3.0) e-7 | 37 (41, 33) | 35 (40, 32) |

For $2<y<5$ the critical ratios are smaller by at most 3% up to 5 GeV, 4% at 10 GeV, 10% at 30 GeV and 24% at 100 GeV.

The $\eta$ is the meson with the largest contribution to the crude inclusive estimate at both masses. At 0.65 GeV the squared $\eta'$ content (1.09) is as large as that of the $\eta$ (1.07), so the condition applies to the sum of the two spectra. With the measured $m_\eta$ (variation (a) of the content record) the squared $\eta$ content changes from 1.04 to 0.61 at 0.25 GeV and from 1.07 to 2.28 at 0.65 GeV. The critical ratios change by the inverse factors.

**Bound that needs no fragmentation function.** In LO collinear fragmentation the meson spectrum is $\sum_i\int\frac{dz}{z}D_i^P(z)\frac{d\sigma_i}{dp_T}(p_T/z)$. The LO gluon and quark spectra fall faster than $p_T^{-2}$ (tested from 8 GeV to 2 TeV), and $\sum_P\int dz\,z\,D_i^P\le1$. The summed spectrum of mesons that are not decay products of each other is therefore below the jet spectrum at equal $p_T$. Emission from partons then exceeds the pole estimate, for any fragmentation functions, above

| $m_a$ [GeV] | $\lvert y\rvert<5$ | $2<y<5$ |
|---|---|---|
| 0.25 | $p_T=13.3$ (12.1, 14.3) GeV | 13.7 (12.4, 14.8) GeV |
| 0.65 | 13.6 (12.5, 14.7) GeV | 14.1 (12.8, 15.2) GeV |

These values use the largest squared LO content of the three mesons, 1.04 and 1.09. The real crossing is at lower $p_T$, because mesons carry only a part of the parton momentum.

**Superseded as an estimate of the crossing.** With measured $\eta$, $\eta'$ and $\pi^0$ spectra at 13 TeV the [comparison with data](alp-parton-emission-vs-measured-mesons.md) gives a formal crossing at 2–3.5 GeV, where LO is not reliable. For $m_a=0.05$, 0.25, 0.4, 0.65 and 0.85 GeV, emission from partons is larger above 4.6 GeV ($|y|<0.8$) and above 4.3 GeV ($2.5<y<3.5$) for the least favourable combination of scale, $m_\eta$, $\eta'$ normalisation and $1\sigma$ errors. The bound above remains valid without any meson data.

## Comparison of total rates

| $m_a$ [GeV] | pole estimate per collision | times assumed 80 mb | $a+$jet, $p_T>3$ GeV, $\lvert y_a\rvert<5$ |
|---|---|---|---|
| 0.25 | 3.9e-8 | 3.2e3 pb | about 410 pb |
| 0.3 | 5.0e-8 | 4.0e3 pb | 413 pb |
| 0.65 | 4.0e-8 | 3.2e3 pb | about 410 pb |
| 1.0 | 1.6e-7 | 1.3e4 pb | 414 pb |

For $m_a=0.25$–$0.65$ GeV, emission with $p_T>3$ GeV is about 10–13% of the inclusive pole estimate, which is dominated by small $p_T$. At 10 GeV the $a+$jet part is 3–4%. The entry at 1 GeV is dominated by the nearby $\eta'$ pole and is at the limit of the LO chiral description.

The $\eta$ yield of 3.8 per collision with 80 mb is too large compared with the $\eta$ spectrum measured for $|y|<0.8$: it would need the central density over 20–22 units of rapidity, the full kinematic range. The inclusive pole estimates of the table are therefore probably too large, by a factor of about 1.4–2.2 for the $\eta$ part. About 92% of the pole estimate lies below $p_T=2$ GeV. See the [comparison with data](alp-parton-emission-vs-measured-mesons.md).

**One gluon with large virtuality.** Setting the probability of [$g^*\to ga$](alp-gluon-splitting.md) up to $t_{\max}$ equal to $\left(\frac{f_\pi}{f_a}\right)^2\sum_P N_P|\text{content}_P|^2$, with $N_P$ the yields above, gives for the flat form
$$\sqrt{t_{\max}}=\frac{8\pi^2f_\pi}{\alpha_s}\sqrt{\sum_PN_P|\text{content}_P|^2},$$
i.e. 142 GeV at $m_a=0.25$ GeV and 143 GeV at 0.65 GeV. With the two-helicity average the values are 179 and 180 GeV. This compares a hard event with the meson yield of an average collision. A hard event contains more mesons, and the single-diagram probability does not factorize, so the scale is only indicative.

## Script and verification

- Calculation: [`scripts/evaluate_alp_parton_production_rates.py`](../../../scripts/evaluate_alp_parton_production_rates.py), about 20 s. Invocation, with an interpreter that provides the `parton` package and the PDF set (not available in `.venv`): `python3 scripts/evaluate_alp_parton_production_rates.py`.
- Unit tests: [`scripts/test_alp_parton_production_rates.py`](../../../scripts/test_alp_parton_production_rates.py), about 25 s. Invocation: `python3 scripts/test_alp_parton_production_rates.py`.

The tests check:

1. the QCD squared amplitudes against Feynman diagrams or by crossing, and the flavour sum against an explicit enumeration of channels;
2. the PDF momentum sum rule (0.5%) and $\alpha_s(m_Z)$;
3. $\sigma(p_T>30\text{ GeV})$ in both rapidity regions against an independent quasi-random integration over $x_1$, $x_2$ and the scattering angle (1%), and $gg\to a$ against an integration over $x_1$ (0.2%);
4. convergence of the quadrature (0.3%) and independence of $m_a$ (1%);
5. the pole estimate, the closed form for $\sqrt{t_{\max}}$ and the slopes needed for the bound.
