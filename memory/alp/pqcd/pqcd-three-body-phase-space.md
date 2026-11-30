---
title: Phase-space integration of a supplied three-body amplitude
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Krankl:2015fha, Chen:2002th]
provenance: analytical-derivation
---

# Phase-space integration of a supplied three-body amplitude

## Inputs and scope

The hard amplitude and its low-invariant-mass poles are recorded in [the distribution-amplitude convolution](pqcd-alp-da-convolution.md). The [two-meson record](pqcd-two-meson-da-and-timelike-form-factor.md) gives the sourced pion form-factor inputs [@Chen:2002th] and explains that applying the $B$-decay description [@Krankl:2015fha] to ALP decay is an interpretation. That form factor alone does not determine the ALP amplitude for a bachelor meson recoiling against a two-meson state or its phase. The current integration code therefore requires a complete amplitude, already matched across the full physical Dalitz plane, as an explicit input. It does not claim to supply that amplitude, its edge matching, the treatment of overlapping edge regions, or a physical pQCD width.

## Method

The [script](../../../scripts/derive_alp_pqcd_three_body_width.py) reuses the physical Dalitz bounds and the adaptive one-dimensional integration from the repository's [three-meson width implementation](../../../scripts/implementation/three_meson_width.py), which follows the conventions of `Alda:2026nrd` [@Alda:2026nrd]. The input amplitude is a function of $s_{12}$ and $s_{23}$, with meson masses and the ALP mass in GeV and the invariant masses squared in GeV$^2$. The caller supplies the identical-particle factor; for example, three identical mesons require a factor of $3!$. The width in GeV is
$$
\Gamma=\frac{1}{256\pi^3m_a^3\sigma}\int ds_{12}\,ds_{23}\,|\mathcal M(s_{12},s_{23})|^2.
$$
The integrator returns zero at or below threshold. This formula requires an amplitude for which the integral is finite. In particular, passing the central-region hard amplitude alone is not a valid full-plane calculation because the existing convolution has poles at all three edges. No fitting parameter, unsourced form factor, or choice for simultaneous small-invariant-mass regions is introduced.

The separate input inventory checks each of the three meson pairs for a supplied ALP-to-bachelor/pair amplitude, a timelike form factor and its BibTeX key. It lists each missing item; a form-factor source alone is not treated as the complete edge amplitude. The inventory records declared sources but does not establish that a selected form factor or the transfer of the two-meson description is physically valid for the channel.

An optional integration accepts a caller-supplied classification of the phase space into disjoint regions and returns the width and fraction in each. This permits a hard-versus-edge comparison once the amplitudes and regions are known. The classification must include a treatment of simultaneous low-invariant-mass pairs; the code does not infer one. A zero total width has undefined fractions, which are reported as unavailable.

## Verification and remaining inputs

```sh
.venv/bin/python scripts/derive_alp_pqcd_three_body_width.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_three_body_width.py
```

The demonstration uses a constant synthetic dimensionless amplitude, unit ALP mass and massless daughters. Tests verify the analytic massless Dalitz area, a nonconstant amplitude, the identical-particle factor, threshold closure, simultaneous mass rescaling, the reporting of missing edge inputs and analytic region fractions in a synthetic example. The supplied amplitude must still combine the hard calculation with the appropriate two-meson amplitudes and sourced form factors for all relevant pairs, including regions where two invariants are simultaneously small. The source and validity of every form factor, the physical fraction of the integral in each region, the matching-scale conditions and an actual pQCD width remain to be established. The separate [four-body integrator](pqcd-four-body-phase-space.md) also requires a supplied complete amplitude. This record alone does not complete task 4.1.
