---
title: Inclusive eta cross section in pp at 13 TeV, midrapidity
status: literature
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [ALICE:2024vgi, Altenkamper:2017qot]
provenance: literature
---

# Inclusive $\eta$ cross section at 13 TeV [ALICE:2024vgi]

Data: [eta-invariant-xsec-13tev.csv](eta-invariant-xsec-13tev.csv), from HEPData Table 2, DOI `10.17182/hepdata.160597.v1/t2`.

## Definition (Eq. `eq:InvXsection` and Introduction)

- $\sqrt s=13$ TeV, $|y|<0.8$, inelastic pp collisions, $0.4<p_T<60$ GeV/$c$ (the Conclusion of the arXiv source says 50; the HEPData table and Results section reach 60).
- Quantity: $E\,d^3\sigma/dp^3=\frac{1}{2\pi p_T}\,\frac{d^2\sigma}{dp_T\,dy}$ in pb GeV$^{-2}c^3$, averaged over the rapidity window.
- Reconstructed in $\eta\to\gamma\gamma$ (BR $39.41\pm0.20\%$) and $\eta\to\gamma e^+e^-$ (BR $0.69\pm0.04\%$); branching ratios divided out.
- Primary $\eta$: includes feed-down from strong and electromagnetic decays (so includes $\eta'\to\eta\pi\pi$), excludes weak decays.
- Points are shifted horizontally within each bin using the fit below (correction below 2% for $p_T>0.8$ GeV/$c$, about 3.6% for the first point).

## Normalisation

- Minimum-bias luminosities $26.23\pm0.42$ and $10.05\pm0.16$ nb$^{-1}$ (1.6%), from the V0-based visible cross section. The visible cross section value is not quoted in the paper.
- The systematic-uncertainty table has no luminosity entry and the HEPData header does not say whether it is included. Treating the 1.6% as not included is an inference.

## Fit (Eq. `eq:TCM`, Table `tab:TCMParams`)

$$E\frac{d^3\sigma}{dp^3}=A_e\exp\!\left(-\frac{\sqrt{p_T^2+M^2}-M}{T_e}\right)+A\left(1+\frac{p_T^2}{T^2 n}\right)^{-n-m\,p_T}$$

For $\eta$ ($m$ not used): $A_e=(5.95\pm3.61)\times10^9$ pb GeV$^{-2}c^3$, $T_e=0.173\pm0.046$ GeV, $A=(3.15\pm0.56)\times10^9$ pb GeV$^{-2}c^3$, $T=0.81\pm0.03$ GeV, $n=2.93\pm0.01$. The table header writes "$A\times10^{-9}$"; the reading $A=\text{entry}\times10^9$ was checked against the data (data/fit between 0.86 and 1.10 with $M=0.547862$ GeV).

No Tsallis parameters are given in this paper for $\eta$.

## Sample values ($E\,d^3\sigma/dp^3$, pb GeV$^{-2}c^3$; value, stat, syst)

| $p_T$ bin (GeV/$c$) | value | stat | syst |
|---|---|---|---|
| 3-3.5 | $1.42698\times10^7$ | $2.754\times10^5$ | $5.964\times10^5$ |
| 10-12 | 16813.3 | 268.0 | 866.3 |
| 30-35 | 33.31 | 1.00 | 2.34 |
| 50-60 | 1.521 | 0.114 | 0.237 |

## Comparison with calculations (Results and Conclusion)

- NLO pQCD with CT18 PDF and AESSS $\eta$ fragmentation functions, scales varied over $0.5p_T<\mu<2p_T$, overestimates the data over the complete $p_T$ range.
- PYTHIA8 (Monash and Ropes) and EPOS LHC do not describe the shape and magnitude of the $\eta$ spectrum.
- $x_T$-scaling exponent for $\eta$: $n_{\rm eff}=4.91\pm0.06$.

## Feed-down fraction

No fraction of $\eta$ from decays is given. The paper quotes such a fraction only for $\pi^0$ (about 80% below 1 GeV/$c$, 40% above 10 GeV/$c$), citing [Altenkamper:2017qot]. A check of the arXiv source of [Altenkamper:2017qot] found a resonance feed-down study for charged pions and no $\eta$ fraction.
