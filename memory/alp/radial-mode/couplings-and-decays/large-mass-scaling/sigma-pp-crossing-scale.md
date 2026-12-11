---
title: Indicative mass where the chiral and pQCD-like power laws of sigma -> P_i P_j coincide
status: mixed
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Lepage:1980fj, Cheng:2014rka, Chernyak:1983ej, ParticleDataGroup:2024cfk, Murayama:2026ioh, DiLuzio:2026poh]
provenance: conjecture
---

# Indicative crossing scale $m_\sigma^\times$

**This scale is indicative only.** It is the mass at which two asymptotic power laws are equal. It is not a validity boundary, not a matching or switching point, and not a prediction of the width. Neither power law describes the region around it, and this region is not modelled here; a description would need, for example, data-driven scalar form factors.

## Inputs

- Chiral asymptotics: charged $\Gamma_\chi\to B_0^2m_u^2/(16\pi f_a^2m_\sigma)$; neutral $\Gamma_\chi\to m_\sigma^3/(16\pi f_a^2N_iN_j(1+\delta_{ij}))$ ([chiral expansion record](sigma-pp-chiral-width-large-mass.md), derived).
- pQCD-like asymptotics with free $C$ and fixed $\alpha_s$: charged $\Gamma\to C^2\alpha_s^2B_0^2m_u^2f_\pi^4/(16\pi f_a^2m_\sigma^5)$ for alternative (i). The alternatives (i') and (iii), and the neutral prescription, are in the [pQCD-like scaling record](sigma-pp-pqcd-scaling.md) (inference and assumptions).
- Unitarity: $\lambda\le2\pi$, i.e. $m_\sigma^2\le4\pi f_a^2+B_0m_uf_\pi^2/f_a^2$, and $\kappa_u\le16\pi f_\pi/B_0$ ([inputs record](sigma-pp-large-mass-inputs.md)).

## Result

**Charged channels.** Equating the two asymptotic widths gives (derived from the stated power laws):

| alternative | $m_\sigma^\times$ | $C\to kC$ | $\Gamma_{\rm pQCD}/\Gamma_\chi$ |
|---|---|---|---|
| (i) | $(C\alpha_s)^{1/2}f_\pi$ | $k^{1/2}$ | $(m_\sigma^\times/m_\sigma)^4$ |
| (i') | $(C\alpha_sm_u/B_0)^{1/2}f_\pi$ | $k^{1/2}$ | $(m_\sigma^\times/m_\sigma)^4$ |
| (iii) | $(C\alpha_sm_uB_0f_\pi^2)^{1/4}$ | $k^{1/4}$ | $(m_\sigma^\times/m_\sigma)^8$ |

$m_\sigma^\times$ does not depend on $f_a$ or $\kappa_u$: both widths are proportional to $m_u^2/f_a^2$.

Numbers for $C=16\pi$ (reference value by analogy, not computed), $f_\pi=92.3$ MeV:

| alternative | $\alpha_s=0.118$ | $\alpha_s=0.3$ |
|---|---|---|
| (i) | 0.225 GeV | 0.358 GeV |
| (i') | 0.0063 GeV | 0.0100 GeV |
| (iii) ($C_4=16\pi$, illustrative) | 0.133 GeV | 0.168 GeV |

For (i), $m_\sigma^\times$ is close to the two-pion threshold, $2m_{\pi^\pm}=0.279$ GeV: below it for $\alpha_s=0.118$, above it for $\alpha_s=0.3$. An endpoint logarithm (alternative (ii)) would raise it by a slowly varying factor that is not quantified here. In every case the crossing lies at hadronic scales, of the order of $\Lambda_{\rm QCD}$ and in the region of the scalar resonances, where neither the leading-order chiral amplitude nor the hard-scattering description applies. A better summary of the comparison is the ratio $(m_\sigma^\times/m_\sigma)^4$ for (i). At large $m_\sigma$ the pQCD-like charged width lies far below the chiral one.

**Neutral channels.** Under assumption 3 of the pQCD-like record, only the $\widehat S_{10}$ term is rescaled. The leading $m_\sigma^3$ term comes from the Peccei–Quinn sector and is the same in both descriptions, so $\Gamma_{\rm pQCD}/\Gamma_\chi\to1$ and **no crossing exists** for the neutral channels. The pQCD-like modification changes only the first correction (derived; see the pQCD-like record). Below the validity mass of the neutral expansion, $m_\sigma^2\gg m_i^2m_j^2f_a^2/(B_0m_uf_\pi^2)$, the rescaled term can matter (e.g. $\eta\eta'$ at small $\kappa_u$).

**Unitarity context** (derived). The largest radial mass allowed by $\lambda\le2\pi$ at fixed $\kappa_u$ is $m_{\sigma,\max}^2=8\pi m_u^2/\kappa_u^2+B_0f_\pi^2\kappa_u^2/(2m_u)$:

| $\kappa_u$ | $10^{-3}$ | $10^{-2}$ | $10^{-1}$ | $1$ |
|---|---|---|---|---|
| $m_{\sigma,\max}$ [GeV] | 11.0 | 1.10 | 0.259 | 2.34 |

with $\kappa_u\le16\pi f_\pi/B_0=1.64$. Near $\kappa_u\sim0.1$, $m_{\sigma,\max}$ lies below $2m_{\pi^\pm}$, so with $\lambda\le2\pi$ the decay $\sigma\to\pi\pi$ is closed there. A pQCD-like regime $m_\sigma\gtrsim2$ GeV is reachable within the bound only at the small- and large-$\kappa_u$ ends of the table. The large-$m_\sigma$ limit at fixed $f_a$ leaves the tree-level unitarity bound at $m_{\sigma,\max}$.

## Verification

[`derive_sigma_pp_pqcd_scaling.py`](../../../../../scripts/derive_sigma_pp_pqcd_scaling.py), tests in [`test_derive_sigma_pp_pqcd_scaling.py`](../../../../../scripts/test_derive_sigma_pp_pqcd_scaling.py) (pass):

- each crossing formula, substituted back into the equality of the widths;
- the closed forms, the ratio as a fourth power, and the $k^{1/2}$ and $k^{1/4}$ sensitivities;
- the numbers in the table, $m_{\sigma,\max}$ and the $\kappa_u$ bound;
- the neutral limit $\Gamma_{\rm pQCD}/\Gamma_\chi\to1$.

```sh
.venv/bin/python -m unittest scripts.test_derive_sigma_pp_pqcd_scaling
```
