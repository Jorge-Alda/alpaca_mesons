---
title: Neutral-kaon mixing conventions and coupling dictionary
status: mixed
created: 2026-12-03
updated: 2026-12-03
bibtex_keys: [Alda:2026nrd, MartinCamalich:2020dfe, ParticleDataGroup:2024cfk]
provenance: analytical-derivation
---

# Neutral-kaon mixing conventions and coupling dictionary

## Inputs and assumptions

Use the three-flavour field and quark-source conventions of `Alda:2026nrd`, in natural units, with $u=\exp(i\Phi/(2f))$ and $\Phi_{ds}=\sqrt2K^0$. The linear source and mass-spurion definitions are given in [the Appendix A extract](../extracts/Alda:2026nrd/appendix-a-expansion.md) [@Alda:2026nrd]. The leading ALP-exchange calculation and its vacuum and operator assumptions are in [the LO derivation](lo-alp-kaon-mixing.md). The mixing correlator and phenomenological conventions used for comparison are in [the `MartinCamalich:2020dfe` extract](../extracts/MartinCamalich:2020dfe/kaon-mixing-chpt.md) [@MartinCamalich:2020dfe]. The neutral-kaon state projection and the distinction between mixing parameters and physical decay ratios are in [the projection record](neutral-kaon-amplitude-projection.md) [@ParticleDataGroup:2024cfk].

## Couplings and decay constants

Matching the vector and axial derivative quark currents after removing the scalar and pseudoscalar quark couplings gives

$$
\frac{(c_q^{VS})_{ds}}{f_a}=\frac{1}{F_{ds}^V},\qquad
\frac{(c_q^{AP})_{ds}}{f_a}=\frac{1}{F_{ds}^A}.
$$

The factor of two in the current definition of `MartinCamalich:2020dfe` is included in $F_{ds}^{V,A}$. Hermiticity relates the $sd$ coefficients to the complex conjugates of the $ds$ coefficients. The $K^0$ field coefficient in the chiral Lagrangian carries the $sd$ entry; the conjugate $\bar K^0$ field coefficient carries the $ds$ entry.

The decay-constant conversion for the charged quantity used by `MartinCamalich:2020dfe` is

$$
f_K^{\mathrm{MC}}=\sqrt2 f_{K^\pm}.
$$

At leading chiral order $f_{K^\pm}=f_{K^0}=f_\pi=f$. At next-to-leading order $f_{K^\pm}$ and $f_{K^0}$ need not agree for $m_u\ne m_d$; using the neutral constant in the conversion requires the isospin limit or an explicitly stated approximation.

## Phases and observables

For comparison with `MartinCamalich:2020dfe`, choose $CP|K^0\rangle=-|\bar K^0\rangle$. The projection record uses state coefficients that must be transformed together with any change of the flavour-state phase. Rephasing $|\bar K^0\rangle$ by $-1$ reverses the CP phase and the signs of both $M_{12}$ and $\Gamma_{12}$, while leaving the Hamiltonian eigenvalues invariant.

For the isospin-zero two-pion final state, take its CP eigenvalue to be positive. Neglecting direct CP violation, the two flavour decay amplitudes have opposite signs in the convention above. The ratio of the $K_L$ and $K_S$ isospin-zero decay amplitudes is invariant when the decay amplitudes and mixing coefficients are transformed together. The parameter constructed from $p$ and $q$ alone is convention dependent. The $K_L-K_S$ mass difference is obtained from the ordered eigenvalues; use the square-root branch with nonnegative real part. Approximate formulas for $\epsilon_K$ require the additional weak-CP and decay-phase assumptions stated in `MartinCamalich:2020dfe` and cannot be applied unchanged after rephasing.

## Verification

The source matching, external-state contractions, Hamiltonian eigenvalues and phase transformations are checked by `.venv/bin/python scripts/derive_alp_kaon_mixing_lo.py --test`; see [the script](../../scripts/derive_alp_kaon_mixing_lo.py) and [the LO derivation](lo-alp-kaon-mixing.md) for the calculation and its limits.
