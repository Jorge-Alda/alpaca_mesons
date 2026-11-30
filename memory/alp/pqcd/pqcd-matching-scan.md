---
title: Supplied-input scan of ALP matching criteria
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Krankl:2015fha, Li:1994iu, Jakob:1993iw]
provenance: analytical-derivation
---

# Supplied-input scan of ALP matching criteria

## Inputs and assumptions

The [low-invariant-mass record](pqcd-b-decay-dalitz-edge-divergence-and-matching.md) gives the separation scale discussed in `Krankl:2015fha` [@Krankl:2015fha]; using it for an ALP decay is an interpretation, not a statement of the source. The [perturbative-fraction record](pqcd-perturbative-fraction-criterion-and-soft-alternatives.md) documents the strong-coupling criteria of `Li:1994iu` and `Jakob:1993iw` [@Li:1994iu; @Jakob:1993iw]. The [phase-space record](pqcd-three-body-phase-space.md) explains why a matched physical width is not yet available.

The [script](../../../scripts/derive_alp_pqcd_matching_scan.py) accepts a finite set of ALP masses, low-energy validity flags, low-energy and hard-width uncertainty bands, the smallest squared pair invariant in the declared hard region, the largest strong coupling there, and the fraction of the integral coming from strong coupling above $0.7$. Masses and width-band endpoints are in GeV, squared pair invariants and the supplied separation scale in GeV$^2$. The caller must compute and justify these inputs; the script supplies no physical values. The largest strong coupling and fraction must refer to the actual domain and matched integrand, not a single arbitrarily selected point.

## Method and limitations

At each tested mass, the code accepts an overlap only if the low-energy description is valid, the hard pair invariants satisfy the supplied scale bound, $\alpha_s<1$ throughout the declared hard region, less than half the integral comes from $\alpha_s>0.7$, and the two supplied width bands overlap. Missing input is returned as unavailable rather than as evidence for or against an overlap. The scan returns every tested classification and the lowest tested mass with overlap, or an unavailable lowest value if none was found. It does not locate an overlap between scan points and cannot infer a continuous threshold or declare one below the examined range.

Separate functions form weighted sums of supplied complex amplitudes or widths. The weight and its dependence on mass must be supplied by the caller. For a continuous weight that reaches zero and one at the ends of a chosen matching interval, the respective expression joins continuously to its endpoints; discontinuity and interference must otherwise be evaluated explicitly. Overlap of width bands does not establish agreement of complex amplitudes or their phases, nor does it establish validity of either description. The [uncertainty record](pqcd-width-uncertainty-variations.md) includes the independent cut-scan cross-check once physical variations are supplied.

## Verification and remaining work

```sh
.venv/bin/python scripts/derive_alp_pqcd_matching_scan.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_matching_scan.py
```

The demonstration uses synthetic points and is not a physical prediction. Tests independently exclude a point with each criterion, check unavailable data and the lowest tested overlap, and verify the end points and complex interference of the joining formulas. The actual low-energy and matched pQCD widths and uncertainties, strong-coupling integral fractions, matching mass range and $a\to3\pi$ discontinuity remain to be computed. This framework alone does not complete task 4.2.
