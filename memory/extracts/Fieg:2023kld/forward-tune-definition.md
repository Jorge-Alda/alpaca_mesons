---
title: Forward tune of PYTHIA 8: fitted parameters and uncertainty definition
status: literature
created: 2026-12-31
updated: 2026-12-31
bibtex_keys: [Fieg:2023kld]
provenance: literature
---

# Forward tune of PYTHIA 8: fitted parameters and uncertainty definition

Source: [@Fieg:2023kld], arXiv:2309.08604 source `main.tex`. Section, table and figure numbers are those of the arXiv PDF.

## Data used in the fit (Sec. III A)

LHCf only: neutrons at 7 and 13 TeV, $\pi^0$ at 7 TeV [@LHCf:2015rcj], photons at 13 TeV. The forward $\eta$ data [@Piparo:2023yam] are used for validation only. No kaon data, no $\eta'$.

## Model and parameters (Sec. II, Table I)

- Starting point: QCD-based colour reconnection (Mode 2). A Monash-based alternative agrees less well (Appendix, Table II).
- Set by hand: `dampPopcorn` $=0$ for the remnant diquark, a separate harder fragmentation function for a first-rank remnant baryon ($a_{\rm remn}=0.36$), $Q_{\rm half}=10$ GeV.
- Fitted: $b_{\rm remn}=1.69$ and one primordial-$k_T$ width $\sigma=\sigma_{\rm soft}=\sigma_{\rm remn}=0.58$ GeV.
- The four data sets get equal weight (each bin weighted by $1/N_{\rm bins}$ of its set).

## Uncertainty (Sec. III D)

- It is **not** a $\Delta\chi^2$ interval: correlations are unknown and the model is imperfect.
- Only $\sigma$ is varied, between $\sigma_-=0.26$ and $\sigma_+=1.27$ GeV: the band $(f\sigma_0,\sigma_0/f)$ is widened until it contains 68% of the data points, after removing 20 of 306 points that no value of $\sigma$ in $[0,1.5]$ describes.
- The kaon-to-pion ratio and the flavour composition are not varied; no forward strangeness data were used (Sec. IV A). The band therefore covers kinematics only.
