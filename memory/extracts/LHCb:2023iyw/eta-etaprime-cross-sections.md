---
title: Forward eta and eta-prime cross sections in pp at 5.02 and 13 TeV
status: literature
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [LHCb:2023iyw]
provenance: literature
---

# Forward $\eta$ and $\eta'$ cross sections [LHCb:2023iyw]

Data (appendix tables of the arXiv v2 source; the paper has no HEPData record found):

- [eta, 5.02 TeV](eta-dsdpt-pp5tev.csv), Table `tab:eta_xsec_pp2510`.
- [eta, 13 TeV](eta-dsdpt-pp13tev.csv), Table `tab:eta_xsec_pp6500`.
- [eta-prime, 5.02 TeV](etaprime-dsdpt-pp5tev.csv), Table `tab:etap_xsec_pp2510`.
- [eta-prime, 13 TeV](etaprime-dsdpt-pp13tev.csv), Table `tab:etap_xsec_pp6500`.

## Definition

- Rapidity windows $2.5<y_{\rm cm}<3.5$ and $3.0<y_{\rm cm}<4.0$; in pp, $|y_{\rm cm}|=y_{\rm lab}$. The windows overlap. The tables give one forward hemisphere, not a sum over $\pm y$.
- $1.5<p_T<10$ GeV ($\eta$), $3<p_T<10$ GeV ($\eta'$).
- Quantity (Eq. `eqn:xsec`): $d\sigma/dp_T=N/({\cal L}\,{\cal B}\,\epsilon\,\Delta p_T)$ in mb/GeV. The windows have unit width, so this is numerically $d^2\sigma/dp_T\,dy$, and $E\,d^3\sigma/dp^3=(d\sigma/dp_T)/(2\pi p_T)$.
- $\eta\to\gamma\gamma$ with ${\cal B}=(39.36\pm0.18)\%$; $\eta'\to\pi^+\pi^-\eta$ with ${\cal B}=(42.5\pm0.5)\%$, the $\eta$ reconstructed in $\gamma\gamma$. The text does not say explicitly that the product of both branching ratios is used for $\eta'$.
- No prompt requirement or feed-down subtraction is described for $\eta$; $\eta'$ decay tracks must be consistent with the same primary vertex.
- Luminosity: $3.49\pm0.07$ nb$^{-1}$ (5.02 TeV), $6.86\pm0.14$ nb$^{-1}$ (13 TeV), 2%. It is part of the listed systematic uncertainty (Table `tab:sys`). No visible or inelastic cross section is involved.
- Systematics are approximately fully correlated in $p_T$; material budget is 8% ($\eta$) and 10.8% ($\eta'$).

No fit parameters are published.

## Sample values ($d\sigma/dp_T$, mb/GeV; value, stat, syst), $2.5<y<3.5$

| meson, $\sqrt s$ | $p_T$ (GeV) | value | stat | syst |
|---|---|---|---|---|
| $\eta$, 13 TeV | 1.5-1.6 | 3.76 | 0.19 | 0.76 |
| $\eta$, 13 TeV | 4.0-4.5 | 0.0704 | 0.0020 | 0.0075 |
| $\eta$, 13 TeV | 8-10 | 0.00201 | 0.00021 | 0.00029 |
| $\eta'$, 13 TeV | 3-4 | 0.057 | 0.009 | 0.015 |
| $\eta'$, 13 TeV | 7-10 | 0.00161 | 0.00016 | 0.00041 |
| $\eta'$, 5.02 TeV | 7-10 | 0.000375 | 0.000096 | 0.000085 |

## Comparison with generators (Results)

- PYTHIA8 describes $\eta$ at 5.02 TeV and at 13 TeV in the region the paper labels forward, and overestimates $\eta$ at 13 TeV in the region labelled backward ($3<y<4$ for pp).
- EPOS4 consistently overestimates $\eta$ in pp.
- $\eta'$ agrees with both within large uncertainties.
- No NLO pQCD comparison is made.
- No $\eta'/\eta$ cross-section ratio is published (only the ratio of nuclear modification factors).
