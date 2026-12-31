---
title: Midrapidity eta-prime cross section in pp at 13 TeV (thesis result)
status: literature
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Glimos:2026zko]
provenance: literature
---

# Midrapidity $\eta'$ cross section at 13 TeV [Glimos:2026zko]

Data: [etaprime-invariant-xsec-13tev.csv](etaprime-invariant-xsec-13tev.csv), thesis Table C.3 (Appendix C.4). This is a University of Tennessee PhD thesis using ALICE data. It is not a journal publication and no HEPData record was found. Whether the numbers are approved by the ALICE collaboration was not established.

## Definition

- $\sqrt s=13$ TeV, $|y|<0.85$ (Table 6.1), $5<p_T<50$ GeV/$c$.
- $E\,d^3\sigma/dp^3$ in pb GeV$^{-2}c^3$, via $\eta'\to\pi^+\pi^-\eta$, $\eta\to\gamma\gamma$ (Eq. 6.2).
- No feed-down subtraction is described.
- Normalisation uncertainty 1.58%, shown separately and not included in the table. Table 4.1 gives $\sigma_{\rm MB_{AND}}=57.80\pm1.2$ mb at 13 TeV.
- Points are shifted horizontally with the fit below; the table lists bin ranges only.

## Unresolved inconsistencies in the thesis text

- The description of Eq. 6.2 gives ${\rm BR}(\eta\to\gamma\gamma)=72.12\pm0.34\%$, while Sections 2.2, 4 and 5 use $39.36\%$ and $39.41\%$. If $72.12\%$ entered the result, it would be low by a factor of about 1.83.
- The same description writes the rapidity range as "$|y|>0.75$, so $y=1.5$", while the selection and efficiency use $|y|<0.85$.

Neither can be settled from the thesis text. Check with the authors or a later ALICE publication before relying on the absolute normalisation.

## Fit (Table 7.1, Eq. 7.1)

$$E\frac{d^3\sigma}{dp^3}=\frac{C}{2\pi}\frac{(n-1)(n-2)}{nT[nT+m(n-2)]}\left(1+\frac{m_T-m}{nT}\right)^{-n}$$

$C=(1.44\pm1.54)\times10^9$ pb, $T=0.33\pm0.11$ GeV, $n=6.24\pm0.27$, $\chi^2/{\rm ndf}=0.928$, range 5-50 GeV/$c$, $m=957.78$ MeV. The thesis warns against using it below 5 GeV/$c$. At bin midpoints data/fit is 0.99-1.29.

The same table quotes Levy-Tsallis parameters for the [ALICE:2024vgi] $\eta$ spectrum, which that paper does not list: $C=(17.13\pm0.83)\times10^9$ pb, $T=0.219\pm0.005$ GeV, $n=6.22\pm0.04$ (data/fit against the HEPData points: 0.69-1.29).

## Sample values ($E\,d^3\sigma/dp^3$, pb GeV$^{-2}c^3$; value, stat, syst)

| $p_T$ bin (GeV/$c$) | value | stat | syst |
|---|---|---|---|
| 5-6 | 258847 | 51363 | 88072 |
| 10-12 | 7355.68 | 530.2 | 965.9 |
| 30-35 | 11.004 | 1.165 | 1.431 |
| 40-50 | 1.905 | 0.293 | 0.530 |

## Comparison with calculations (Section 7.1)

- PYTHIA8 Monash (default $\eta'$ suppression 0.12) is consistent at 5-8 GeV/$c$ and about 20% low at higher $p_T$; suppression 0.2 agrees above 10 GeV/$c$ and overshoots below.
- EPOS LHC agrees up to 16 GeV/$c$ and is about 30% high above.
- No NLO pQCD comparison is made.
