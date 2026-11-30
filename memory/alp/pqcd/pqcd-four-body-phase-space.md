---
title: Phase-space integration of a supplied four-pseudoscalar amplitude
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

# Phase-space integration of a supplied four-pseudoscalar amplitude

## Inputs and assumptions

The [script](../../../scripts/derive_alp_pqcd_four_body_width.py) integrates a caller-supplied parity-odd amplitude proportional to $\epsilon(p_1,p_2,p_3,p_4)$, using the existing [four-pseudoscalar integrator](../../../scripts/implementation/alp_four_pseudoscalar.py) and the conventions of `Alda:2026nrd` [@Alda:2026nrd]. The caller provides the scalar multiplying this tensor in GeV$^{-5}$, meson and ALP masses in GeV, and the identical-particle factor. The complete invariant amplitude has units GeV$^{-1}$. The six pair invariants supplied to the scalar have units GeV$^2$ and are ordered as $(12,13,14,23,24,34)$.

## Method and limitations

The wrapper reuses the existing five-dimensional map, exact tensor contraction, identical-particle factor and adaptive cubature. It returns the numerical cubature result together with the width in GeV, so the caller can inspect convergence and its estimated integration error. The amplitude must be valid and integrable over the full phase space. The wrapper does not construct a pQCD four-meson hard amplitude, any two-meson edge amplitude, or their matching. It therefore does not give a physical four-meson width by itself. No statement about the physical size of the omitted contributions follows from its synthetic example.

## Verification

```sh
.venv/bin/python scripts/derive_alp_pqcd_four_body_width.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_four_body_width.py
```

The demonstration uses a synthetic unit scalar coefficient in GeV$^{-5}$, a unit ALP mass in GeV, and massless distinguishable daughters. The test integrates the three angular variables analytically for this case and compares an independent two-dimensional integration over the pair invariants with the existing five-dimensional cubature. It also checks threshold closure. The successful test establishes the integration normalization for this synthetic amplitude; a full pQCD amplitude and its edge prescription remain outstanding.
