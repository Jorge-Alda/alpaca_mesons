---
title: Forward eta production rate at 13 TeV (LHCf)
status: literature
created: 2026-12-31
updated: 2026-12-31
bibtex_keys: [Piparo:2023yam]
provenance: literature
---

# Forward eta production rate at 13 TeV (LHCf)

Source: [@Piparo:2023yam], arXiv:2305.06633 source `jhepexample.tex`. Table and figure numbers are those of the arXiv PDF.

## Measured quantity and range

- $\frac{1}{\sigma_{\rm inel}}x_F\frac{d\sigma}{dx_F}$ with $x_F=2p_z/\sqrt s$, integrated over $p_T<1.1$ GeV (Sec. 5). $\sigma_{\rm inel}=79.5\pm1.8$ mb.
- $pp$, $\sqrt s=13$ TeV, LHCf-Arm2 ($|\eta|>8.4$), $0.37<x_F<0.93$; no lower-$x_F$ point, no $p_T$ dependence.
- $\eta\to\gamma\gamma$ with one photon in each calorimeter tower, photon energy above 200 GeV; about 1500 candidates; $0.194+1.938$ nb$^{-1}$.
- The geometrical acceptance correction uses $(p_T,x_F)$ spectra of QGSJET II-04, EPOS-LHC, DPMJET 3.06 and SIBYLL 2.3, averaged; their spread is a systematic (Sec. 4.2, Fig. 5). Particles from decays with $c\tau<1$ cm are included in the model predictions.

## Data (Table 3; total uncertainty)

| $x_F$ | $(x_F/\sigma_{\rm inel})\,d\sigma/dx_F$ |
|---|---|
| 0.37-0.44 | $(1.26^{+0.33}_{-0.31})\times10^{-2}$ |
| 0.44-0.51 | $(0.79\pm0.11)\times10^{-2}$ |
| 0.51-0.58 | $(4.25\pm0.46)\times10^{-3}$ |
| 0.58-0.65 | $(2.64^{+0.40}_{-0.41})\times10^{-3}$ |
| 0.65-0.72 | $(1.21^{+0.17}_{-0.21})\times10^{-3}$ |
| 0.72-0.79 | $(3.30^{+0.96}_{-0.94})\times10^{-4}$ |
| 0.79-0.86 | $(1.15^{+0.60}_{-0.56})\times10^{-4}$ |
| 0.86-0.93 | $(0.49^{+0.23}_{-0.24})\times10^{-4}$ |

**HEPData disagrees with Table 3 in two bins** (record `ins2658888`, version 1): 0.79-0.86 is $(1.48^{+0.61}_{-0.56})\times10^{-4}$ and 0.86-0.93 is $(0.50^{+0.23}_{-0.24})\times10^{-4}$. Which value is right has not been established.

HEPData: <https://www.hepdata.net/record/ins2658888>, DOI `10.17182/hepdata.146532.v1`; local copy in `memory/sources/Piparo:2023yam/hepdata/`.

## Uncertainties (Fig. 6, read from the figure)

- Total systematic about 8-28% (smallest near $x_F\approx0.55$); statistical about 7% at intermediate $x_F$, rising to about 40% in the last bin.
- Energy scale dominates at high $x_F$; luminosity is 1.9%.

## Generators, model/data (Table 4)

| $x_F$ | QGSJET II-04 | EPOS-LHC | SIBYLL 2.3 | DPMJET 3.06 |
|---|---|---|---|---|
| 0.37-0.44 | 0.51 | 1.35 | 1.85 | 1.83 |
| 0.44-0.51 | 0.49 | 1.40 | 1.92 | 2.18 |
| 0.51-0.58 | 0.52 | 1.71 | 2.40 | 3.03 |
| 0.58-0.65 | 0.47 | 1.94 | 2.55 | 3.55 |
| 0.65-0.72 | 0.53 | 2.69 | 3.48 | 5.45 |
| 0.72-0.79 | 0.91 | 6.56 | 7.88 | 13.49 |
| 0.79-0.86 | 0.75 | 10.06 | 8.03 | 17.90 |
| 0.86-0.93 | 0.55 | 20.23 | 3.64 | 22.72 |

None of the models reproduces the spectrum over the whole range; QGSJET II-04 is closest, about a factor 2 low at lower $x_F$. PYTHIA is not compared in this paper.
