---
title: Independent variations of pQCD partial-width inputs
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Lepage:1979zb, Krankl:2015fha, Li:1994iu, Jakob:1993iw]
provenance: analytical-derivation
---

# Independent variations of pQCD partial-width inputs

## Inputs and limitations

The [distribution-amplitude inputs](pqcd-da-inputs-pseudoscalar-kaon.md), [isospin-breaking inputs](pqcd-isospin-breaking-inputs.md), [helicity rules](pqcd-alp-helicity-counting.md), and [low-invariant-mass description](pqcd-b-decay-dalitz-edge-divergence-and-matching.md) define the physical sources to vary. The [perturbative-fraction record](pqcd-perturbative-fraction-criterion-and-soft-alternatives.md) states the relevant validity checks [@Li:1994iu; @Jakob:1993iw]. The transfer of the two-meson description from $B$ decays to ALP decays remains an interpretation [@Krankl:2015fha]. Collinear factorization and its limitations are stated in [the factorization record](pqcd-collinear-factorization.md) [@Lepage:1979zb].

This record specifies an evaluator for width variations, not their physical sizes. It takes an existing width function, a central input mapping and explicitly provided variations. A validated width, renormalization-scale prescription, uncertainty ranges and matching calculation are not supplied by this script. If a physical input is unsourced, the relevant variation must be labelled as a conjecture and excluded from the central value, as stated in the isospin-breaking record. A zero amplitude or an unavailable calculation is not evidence that its uncertainty vanishes.

## Method

The [script](../../../scripts/derive_alp_pqcd_uncertainty_variations.py) evaluates the central width and then starts each variation from the same unmodified central inputs. It keeps six separate lines: distribution-amplitude parameters; isospin-breaking inputs; renormalization scale; helicity-violating and power corrections; endpoint and soft-overlap contributions; and the matching region. A source can contain several named parameter sets, including simultaneous variations when required by a supplied correlation. Its downward and upward values are the largest decreases and increases relative to the central width among those sets. No assumption of Gaussian distributions, independence between uncertainties, or quadrature combination is made.

The matching line is returned only when both matching-region variations and a cut scan are supplied; its envelope includes both. The cut scan is a cross-check of the two-meson description and is not a replacement for the physical central calculation. Each entirely missing line is returned as unavailable rather than zero. Parameter values and variation ranges, including scale factors and any correlation, must be justified by the caller; the script does not invent them. The caller must ensure the supplied width function observes the validity and edge prescriptions described in the linked records. Widths and variations use GeV; other input units follow those of the caller's width function.

## Verification and outstanding work

```sh
.venv/bin/python scripts/derive_alp_pqcd_uncertainty_variations.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_uncertainty_variations.py
```

The printed demonstration uses synthetic, dimensionless inputs and a synthetic width in GeV; it is not a physical prediction. Tests verify that each source starts from the same central inputs, that a cut scan enters the matching line, that missing lines remain unavailable, and that asymmetric variations are retained. The evaluator must still be connected to the phase-space and matching calculation and supplied with sourced physical variations before it can produce a complete uncertainty budget for a reported width.
