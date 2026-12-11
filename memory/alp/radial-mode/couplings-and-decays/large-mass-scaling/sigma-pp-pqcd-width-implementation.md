---
title: Implementation of the pQCD-like sigma -> P_i P_j width and its plot line
status: mixed
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Lepage:1980fj, Cheng:2014rka, ParticleDataGroup:2024cfk, DiLuzio:2026poh]
provenance: conjecture
---

# Implementation of the pQCD-like width and plot line

The functions below implement the **scaling estimate with unknown normalization** of the [pQCD-like scaling record](sigma-pp-pqcd-scaling.md) (alternative (i), and its assumptions 1–3). They are not a calculation of the width.

## Width functions

[`sigma_pqcd_scaling.py`](../../../../../scripts/implementation/sigma_pqcd_scaling.py) (GeV):

- `sigma_two_pseudoscalar_pqcd_width(kappa_u, quartic_coupling, mesons, normalization=16*math.pi, strong_coupling=0.1180)` evaluates the exact two-body width. For $\pi^+\pi^-$ and $K^+K^-$ it uses $g=(m_u/f_a)\,C\alpha_sB_0f_\pi^2/m_\sigma^2$. For neutral pairs it uses the Cartesian vertex of `sigma_two_pseudoscalar_width`, with only the $\widehat S_{10}$ term multiplied by $C\alpha_sf_\pi^2/m_\sigma^2$. All other pairs return zero.
- `charged_pqcd_asymptotic_width` gives the power law $C^2\alpha_s^2B_0^2m_u^2f_\pi^4/(16\pi f_a^2m_\sigma^5)$, without phase space.
- `radial_mass` gives $m_\sigma^2=B_0m_uf_\pi^2/f_a^2+2\lambda f_a^2$.
- `maximum_radial_mass` gives the bound from $\lambda\le2\pi$ ([crossing-scale record](sigma-pp-crossing-scale.md)).

Inputs come from `only_up_inputs.py`. $\alpha_s(m_Z)=0.1180$ [ParticleDataGroup:2024cfk] is fixed, with no running. The reference value $C=16\pi$ comes from the analogy with Lepage:1980fj, Eq. (4.5).

## Plot line

`sigma_PP(m_sigma, quartic_coupling=1e-3, pqcd_normalization=None, pqcd_strong_coupling=0.1180)` in [murayama.py](../../../../../scripts/implementation/murayama.py) returns its curves as a dictionary. For `pqcd_normalization=None` (the default) the figure and the saved file are unchanged.

For a given $C$ it adds one dashed black line, `charged_pqcd_asymptotic_width`, labelled "$\pi^+\pi^-, K^+K^-$: pQCD-like scaling, normalization not computed ($C=\dots$, $\alpha_s=\dots$)". Display choices:

- The line uses the asymptotic power law without phase space, so it is common to both channels. With the exact phase space $K^+K^-$ is about 13% lower at $m_\sigma=2$ GeV.
- It is drawn only where $m_\sigma\ge2$ GeV, i.e. $q^2\ge4$ GeV$^2$, inside the $1\le Q^2\le30$ GeV$^2$ range studied by Cheng:2014rka. This is a display choice, not a validity boundary.
- The line is not joined to the chiral curves. Under the key `'pqcd_charged'` it holds NaN below 2 GeV.

## Verification

- [`test_sigma_pqcd_scaling.py`](../../../../../scripts/implementation/test_sigma_pqcd_scaling.py) (5 tests, pass):
  - the width has dimension GeV and goes as $m_\sigma^{-5}$ (symbolic check);
  - setting the form-factor ratio to one reproduces `sigma_two_pseudoscalar_width`;
  - the charged pQCD-like width agrees with the asymptotic form;
  - the neutral width keeps its leading behaviour;
  - the maximum radial mass is checked.
- [`test_murayama_sigma_pqcd_plot.py`](../../../../../scripts/implementation/test_murayama_sigma_pqcd_plot.py) (2 tests, pass, Agg backend, `savefig` patched, 9-point $\kappa_u$ grid):
  - the default call returns curves identical to `sigma_two_pseudoscalar_width`, with no extra line;
  - the optional call adds the labelled dashed line, absent below 2 GeV.

```sh
.venv/bin/python -m unittest scripts.implementation.test_sigma_pqcd_scaling scripts.implementation.test_murayama_sigma_pqcd_plot
```
