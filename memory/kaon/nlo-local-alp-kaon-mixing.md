---
title: Neutral-kaon NLO quadratic operator projection
status: derived
created: 2026-12-03
updated: 2026-12-04
bibtex_keys: [Alda:2026nrd, Kaiser:1998ds]
provenance: analytical-derivation
---

## Inputs and assumptions

The retained $U(3)$ operators and field normalization are those of [the NLO Lagrangian](../nlo/lagrangian.md) and its [quadratic expansion](../nlo/quadratic-lagrangian.md). The quark mass matrix is diagonal, electromagnetic effects are omitted, and the full ALP-dependent spurion is retained in the underlying theory. This record currently treats only the zero-ALP neutral-kaon quadratic terms. Units are GeV.

## Operator projection

The script differentiates the previously derived quadratic Lagrangian twice with respect to the neutral-kaon field or its derivative. In the zero-ALP quadratic sector the result has no contribution from $L_7$, $L_{18}$, $L_{25}$, $\Lambda_1$ or $\Lambda_2$: the neutral-kaon generator and its product with the diagonal quark mass matrix have zero trace. The kinetic projection contains $L_4$ and $L_5$, while the mass projection contains $L_6$ and $L_8$. This result by itself does not establish their absence from the complete ALP-exchange amplitude.

The script also projects the local terms linear in the ALP and in a neutral-kaon field, retaining general axial, pseudoscalar, scalar and vector sources. In that projection $L_4$ and $L_5$ contribute through derivative axial-source terms, while $L_6$ and $L_8$ contribute through pseudoscalar-source terms. The five constants listed above vanish in this linear projection. The complex neutral-kaon normalization and conjugate source are checked against the [leading-order state convention](lo-alp-kaon-mixing.md).

For the neutral-kaon diagonal entries of the kinetic and squared-mass matrices, the local NLO corrections obtained by the projection are

$$
\delta K_{K^0}=\frac{8B_0}{f^2}\left(2L_4\operatorname{Tr}(m_q)+L_5\frac{1}{2}\operatorname{Tr}\!\left(m_q\{\lambda_{K^0},\lambda_{K^0}^\dagger\}\right)\right),
$$

$$
\delta M^2_{K^0}=\frac{16B_0^2}{f^2}\left(L_6\operatorname{Tr}(m_q)\operatorname{Tr}\!\left(m_q\{\lambda_{K^0},\lambda_{K^0}^\dagger\}\right)+\frac{L_8}{4}\left[\operatorname{Tr}\!\left(m_q\{\lambda_{K^0},\lambda_{K^0}^\dagger\}\right)\right]^2\right).
$$

The sign convention is that the quadratic inverse propagator has the form $p^2K-M^2$ before loop corrections. The variable printed as $f_\pi$ by the imported older script is the leading-order parameter $f$ in the present record.

The script also projects the axial-source part of the full-nonet [mixed ALP–meson tadpole](../nlo/loops/mixed-alp-meson-self-energy.md), divides it by the leading mixed vertex, and adds the neutral-kaon residue. It verifies symbolically that the resulting relative one-loop contribution equals the one in [the neutral-kaon decay constant](../nlo/pseudoscalar-decay-constants.md), whose explicit mass-logarithm expression gives this result. This comparison retains arbitrary neutral tadpole contractions and thus includes neutral mixing; it does not yet include pseudoscalar sources or the full exchange amplitude. A separate local axial-source projection, with the kaon kinetic residue, reproduces the local $f_{K^0}/f$ correction in the same record.

The local pseudoscalar projection with its kinetic residue satisfies the PCAC relation: its relative correction is the sum of those of the decay constant and the kaon squared mass. The full-nonet tadpole projection satisfies the corresponding one-loop relation with a general neutral propagator matrix. The complex source is constructed explicitly and compared to the leading-order state convention.

Expanding the squared ratio of the two locally corrected decay constants to strict NLO gives

$$
\left.\frac{f_{K^0}^2}{f_{\pi^\pm}^2}\right|_{\mathrm{local}}=1+\frac{4B_0L_5}{f^2}\left\langle m_q\left(\{\lambda_{K^0},\lambda_{K^0}^\dagger\}-\{\lambda_{\pi^\pm},\lambda_{\pi^\pm}^\dagger\}\right)\right\rangle.
$$

This verifies the cancellation of $L_4$ in that ratio, while $L_5$ remains. The full finite one-loop ratio follows from the mass logarithms in [the decay-constant record](../nlo/pseudoscalar-decay-constants.md).

The independently projected complex mixed source, kinetic residue, kaon pole-mass shift and tadpoles satisfy the PCAC relation. Expanding both vertices, relativistic external normalization and the ALP propagator to first NLO order gives the strict NLO expansion of

$$
M_{12}=\frac{f_{K^0}^2m_{K^0}^3}{m_{K^0}^2-m_a^2}\frac{[(c_q^{AP})_{ds}]^2}{f_a^2}.
$$

The script verifies the source identity, finite neutral-mixing substitution and pole-mass inversion as separate identities which together give this expression. The resulting 1PR term excludes independent local $\Delta S=2$ operators and 1PI ALP loops. The expansion requires nondegenerate ALP and kaon poles. Replacing the leading constant by $f_\pi$ leaves $L_5$ in the strict NLO decay-constant ratio, while $L_4$, $L_6$ and $L_8$ cancel from the explicit physical-parameter expression.

## Reproduction and limits

Run `.venv/bin/python scripts/derive_alp_kaon_mixing_nlo_local.py` to print the projected coefficients and append `--test` to check the operator selection, PCAC identities, complex-source orientation and parameter substitutions. The 1PI contributions and independent matching terms are outside this calculation.
