---
title: Exact distribution-amplitude reduction for one three-pseudoscalar diagram
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Ball:2006wn, Lepage:1980fj]
provenance: analytical-derivation
---

# Exact distribution-amplitude reduction for one three-pseudoscalar diagram

## Inputs and assumptions

The [hard-scattering derivation](pqcd-alp-three-pseudoscalar-hard-scattering.md) specifies the Feynman rules, field-redefinition invariants, flavour flows and lowest-order diagrams [@Alda:2026nrd]. In particular, $c_{GA}=c_G+\operatorname{tr}c_q^A$, $c_q^{AP}=c_q^A-c_q^P$, and $c_q^{VS}=c_q^V-c_q^S$; at the stated leading-twist order the calculated coefficient depends on $c_{GA}$. The [distribution-amplitude definition](pqcd-meson-da-definition-and-normalization.md) supplies its normalization and convention [@Ball:2006wn], and the [factorization record](pqcd-collinear-factorization.md) states the convolution assumption [@Lepage:1980fj].

Use massless collinear external partons, leading twist, tree-level hard scattering and the distribution-amplitude expansion truncated after the second Gegenbauer moment. Different mesons can have different first and second moments. This calculation addresses one ALP-three-gluon diagram, not the full hard-scattering sum.

## Derivation and result

The [convolution script](../../../scripts/derive_alp_pqcd_da_convolution.py) constructs the moment basis with SymPy, takes the diagram from the [hard-scattering script](../../../scripts/derive_alp_pqcd_three_pseudoscalar_hard_scattering.py) and integrates each of its three momentum fractions exactly. In the flow $(2,3,1)$ its result is
$$
\int[dx]\,\phi_1\phi_2\phi_3\,\frac{T_{(2,3,1)}}{c_{GA}}
=-\frac{48\pi\alpha_s^3(1+a_2^{(1)})(1+a_2^{(2)})(1+a_2^{(3)})(s_{12}s_{13}+s_{12}s_{23}+s_{13}s_{23})}{f_a s_{12}s_{13}s_{23}}.
$$
The first Gegenbauer moments do not enter this diagram: their corresponding polynomial is odd under $x\to1-x$, while the relevant integration weight is even. The script derives the polynomial integrals; the absence of odd moments here is not a general statement about the complete amplitude.

The [numerical convolution record](pqcd-alp-da-convolution.md) documents the remaining diagrams, quadrature, physical input sources, endpoint behavior and isospin-breaking checks. Its full result remains a numerical computation; this exact contribution does not turn the full convolution into an analytical result.

## Verification

```sh
.venv/bin/python scripts/derive_alp_pqcd_da_convolution.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_da_convolution.py
```

The tests compare the exact diagram with direct numerical integration and check its dependence on the second moments and independence from the first moments. The remaining partially reduced diagrams are checked against direct numerical integration as described in the numerical convolution record.
