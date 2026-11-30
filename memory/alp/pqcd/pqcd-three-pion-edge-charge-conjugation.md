---
title: Charge conjugation of the charged-pion pair at the three-pion edge
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Krankl:2015fha, Chen:2002th]
provenance: analytical-derivation
---

# Charge conjugation of the charged-pion pair at the three-pion edge

## Inputs and assumptions

Consider the $c_{GA}$ contribution to $a\to\pi^0(p_1)\pi^+(p_2)\pi^-(p_3)$ in the conventions of [the hard-scattering derivation](pqcd-alp-three-pseudoscalar-hard-scattering.md) [@Alda:2026nrd]. The ALP gluon operator and $\pi^0$ are $C$ even. Charge conjugation exchanges the charged pions, including their momenta. The [convolution record](pqcd-alp-da-convolution.md) and its executable tests find the corresponding symmetry of the $c_{GA}$ amplitude without imposing $m_u=m_d$.

The [two-meson record](pqcd-two-meson-da-and-timelike-form-factor.md) cites the timelike pion **vector** form factor used in the three-body $B$-decay description [@Krankl:2015fha; @Chen:2002th]. Its current matrix element is proportional to $(p_2-p_3)^\mu$ times a form factor depending on $(p_2+p_3)^2$. This check concerns an ansatz in which that current is multiplied by an ALP-to-bachelor/pair coefficient depending on the two-body momenta alone. It does not assume that all possible two-pion distribution amplitudes reduce to that vector current.

## Derivation

The [script](../../../scripts/derive_alp_pqcd_pion_pair_charge_conjugation.py) uses equal charged-pion masses and the repository's ordered Dalitz invariants. The pair momentum contracted with the vector-current momentum is zero; the bachelor momentum contraction is
$$
p_1\cdot(p_2-p_3)=\frac{s_{12}-s_{13}}2.
$$
An available Lorentz vector in a two-body coefficient can be built from $p_1$ and $p_2+p_3$. Thus the vector-current contribution is odd under $p_2\leftrightarrow p_3$. The $c_{GA}$ three-pion amplitude is even under the same interchange, so this single vector-current ansatz has a zero coefficient in that $C$-even channel. This is a symmetry statement; it does not set the $C$-even two-pion amplitude to zero and does not determine its normalization or phase.

The [existing hard-convolution result](pqcd-alp-da-convolution.md) reports a nonzero small-$s_{23}$ pole for $\pi^0\pi^+\pi^-$ with isospin-breaking inputs. The cited vector-current form factor alone therefore cannot supply the pole's $C$-even edge description under the stated two-body ansatz. A suitable $C$-even two-pion matrix element and the process-dependent ALP-to-bachelor/pair coefficient are required. The scalar form-factor model also listed in the two-meson record does not by itself determine that coefficient, its relative phase, or the treatment of regions where more than one pair invariant is small. The transfer of the $B$-decay description to an ALP is an interpretation, as stated in that record.

## Verification

```sh
.venv/bin/python scripts/derive_alp_pqcd_pion_pair_charge_conjugation.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_pion_pair_charge_conjugation.py
PYTHONPATH=scripts .venv/bin/python -m unittest test_alp_pqcd_da_convolution.AmplitudeTests.test_charge_conjugation_exchanges_charged_pion_momenta
```

The first test suite checks the contractions and their parity under charged-pion exchange. The last test independently checks the exchange symmetry of the existing hard convolution, including an explicitly varied odd charged-pion moment. Neither test supplies a physical edge amplitude or completes task 4.1.
