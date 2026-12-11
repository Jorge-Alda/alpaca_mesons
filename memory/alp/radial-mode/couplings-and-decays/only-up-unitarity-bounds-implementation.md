---
title: Only-up unitarity bounds implementation
status: derived
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Murayama:2026ioh, DiLuzio:2026poh, Lee:1977eg, Alda:2026nrd]
provenance: analytical-derivation
---

# Only-up unitarity bounds implementation

## Inputs and assumptions

The primary tree-level high-energy partial-wave bounds, their weak-mixing approximation, and the omission of coupled meson channels are specified in the [unitarity derivation](murayama-alp-unitarity.md). The input constants $B_0$, $m_u$ and $f_\pi$ are in GeV and follow [the only-up implementation](../../../../scripts/implementation/only_up_inputs.py). The scalar quartic coupling $\lambda$ and $\kappa_u$ are dimensionless. The field $P_3$ is the unmixed $\lambda_3$ field. The model requires $\lambda\geq0$.

## Method and result

1. Use $f_a=\sqrt2m_u/\kappa_u$ from the input implementation in the two meson bounds of the [unitarity derivation](murayama-alp-unitarity.md).
2. The resulting limits are
$$
\kappa_u\leq\frac{16\pi f_\pi}{B_0},\qquad
\kappa_u\leq\frac{24\sqrt2\pi f_\pi}{B_0}.
$$
3. The first and second limits correspond respectively to $aP_3\to P_3P_3$ and $aP_3\to\pi^+\pi^-$. The $a\sigma$ channel requires $\lambda\leq4\pi$, independently of $\kappa_u$. The function returns the individual limits and the combined limit; the latter is absent when the scalar condition fails.

## Verification

The unit tests substitute each limit into its partial wave and check saturation of $|\operatorname{Re}a_0|=1/2$, and check the scalar threshold. Run

```sh
.venv/bin/python -m unittest scripts.test_only_up_unitarity_bounds
```
