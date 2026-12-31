---
title: Inclusive eta cross section in pp at 8 TeV, midrapidity
status: literature
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [ALICE:2017ryd]
provenance: literature
---

# Inclusive $\eta$ cross section at 8 TeV [ALICE:2017ryd]

Data: [eta-invariant-xsec-8tev.csv](eta-invariant-xsec-8tev.csv), from HEPData Table 2 (version 2), DOI `10.17182/hepdata.79044.v2/t2`.

## Definition and normalisation

- $\sqrt s=8$ TeV, $|y|<0.8$ (PHOS: $|y|<0.12$), $0.5<p_T<35$ GeV/$c$.
- $E\,d^3\sigma/dp^3=\frac{1}{2\pi p_T}\frac{d^2\sigma}{dp_T\,dy}$ in pb GeV$^{-2}c^3$ (Eq. `eq:InvCrossSection`); $\eta\to\gamma\gamma$ with BR $39.31\pm0.20\%$ divided out.
- Described as inclusive $\eta$ production; the secondary (weak-decay) subtraction is applied to $\pi^0$ only.
- $\sigma_{\rm MB_{AND}}=55.80\pm1.45$ mb; the 2.6% normalisation uncertainty is not included in the HEPData systematics. $\sigma_{\rm INEL}=74.7\pm1.7$ mb is used only for integrated yields.
- Horizontal bin shifts are of order 1% or less.

## Fits (Table `tab:FitParam`)

TCM (Eq. `eq:Bylinkin`): $E\,d^3\sigma/dp^3=A_e e^{-(\sqrt{p_T^2+m^2}-m)/T_e}+A\,(1+p_T^2/(T^2n))^{-n}$, with $A_e=(1.62\pm4.35)\times10^9$, $T_e=0.229\pm0.203$, $A=(2.89\pm1.81)\times10^9$, $T=0.810\pm0.103$, $n=3.043\pm0.045$ (pb, GeV units), $\chi^2_{\rm red}=0.33$.

Tsallis (Eq. `eq:Tsallis`): $E\,d^3\sigma/dp^3=\frac{C}{2\pi}\frac{(n-1)(n-2)}{nT[nT+m(n-2)]}\left(1+\frac{m_T-m}{nT}\right)^{-n}$, with $C=(1.56\pm0.19)\times10^{10}$ pb, $T=0.221\pm0.012$ GeV, $n=6.560\pm0.113$, $\chi^2_{\rm red}=0.59$.

Numerical check of the transcription against the data: data/fit is 0.83-1.17 (TCM) and 0.67-1.22 (Tsallis).

Power law $p_T^{-n}$ for $p_T>3.5$ GeV/$c$: $n=5.930\pm0.029\pm0.044$.

## Sample values ($E\,d^3\sigma/dp^3$, pb GeV$^{-2}c^3$; value, stat, syst)

| $p_T$ bin (GeV/$c$) | value | stat | syst |
|---|---|---|---|
| 2.8-3.2 | $1.614\times10^7$ | $1.09\times10^6$ | $1.34\times10^6$ |
| 10-12 | 10339 | 672 | 1094 |
| 30-35 | 15.92 | 2.76 | 2.56 |

## Comparison with calculations

- NLO pQCD (CTEQ6M5 PDF, AESSS fragmentation) overestimates the data for all scale choices $0.5p_T<\mu<2p_T$.
- PYTHIA 8.210 (tunes 4C and Monash 2013) reproduces the $\eta$ spectrum within uncertainties for $p_T>1.5$ GeV/$c$, with some tension up to about 3.5 GeV/$c$, and fails below 1.5 GeV/$c$.
