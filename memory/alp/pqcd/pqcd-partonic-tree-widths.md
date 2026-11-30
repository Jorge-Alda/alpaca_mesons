---
title: Conditional partonic tree widths and infrared limitation
status: derived
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Alda:2026nrd, Bauer:2020jbp, Balkin:2025enj]
provenance: analytical-derivation
---

# Conditional partonic tree widths and infrared limitation

## Inputs and assumptions

The partonic source conventions and invariant couplings are those of [the invariant-coupling record](../shared/alp-general-chiral-redefinition-invariants.md) and [the three-pseudoscalar hard-scattering record](pqcd-alp-three-pseudoscalar-hard-scattering.md), following `Alda:2026nrd` [@Alda:2026nrd]. Use a field representative with $c_q^A=c_q^V=0$, so $c_G=c_{GA}$, $c_q^P=-c_q^{AP}$ and $c_q^S=-c_q^{VS}$. Assume Hermitian source matrices and positive quark masses. Input masses and $f_a$ are in GeV and couplings are dimensionless. The following direct tree terms alone are not a complete inclusive rate: quark loops and QCD corrections are discussed separately below.

## Derivation

The executable [calculation](../../../scripts/derive_alp_pqcd_partonic_tree_width.py) starts from the pseudoscalar quark coupling $2m_qc_q^{AP}/f_a$ and the gluon vertex $\alpha_sc_{GA}/(\pi f_a)$. It evaluates the massive fermion spin trace and the Levi-Civita tensor contraction, multiplies by the colour sums and two-body phase space, and includes the identical-gluon factor. For an open quark flavour the results are
$$
\Gamma(a\to q\bar q)_{\rm tree}=\frac{3(c_q^{AP})^2m_q^2}{2\pi f_a^2}\sqrt{m_a^2-4m_q^2},\qquad
\Gamma(a\to gg)_{\rm tree}=\frac{\alpha_s^2c_{GA}^2m_a^3}{8\pi^3f_a^2}.
$$
For closed flavours the contribution vanishes. The gluon expression is the direct local-vertex contribution, not the square of the full gluonic amplitude.

For distinct flavours $i,j$, the same script evaluates the scalar, pseudoscalar and interference traces using on-shell momenta. Their couplings are proportional to $(m_i-m_j)(c_q^{VS})_{ij}/f_a$ and $(m_i+m_j)(c_q^{AP})_{ij}/f_a$. The scalar–pseudoscalar interference trace vanishes. The tree width for one charge assignment is
$$
\begin{aligned}
\Gamma(a\to q_i\bar q_j)_{\rm tree}={}&\frac{3\sqrt{[m_a^2-(m_i+m_j)^2][m_a^2-(m_i-m_j)^2]}}{8\pi m_a^3f_a^2}\\
&\times\left[|(c_q^{AP})_{ij}|^2(m_i+m_j)^2[m_a^2-(m_i-m_j)^2]
+|(c_q^{VS})_{ij}|^2(m_i-m_j)^2[m_a^2-(m_i+m_j)^2]\right].
\end{aligned}
$$
Hermiticity gives the same width for the charge-conjugate final state; the inclusive function counts both. The code accepts each unordered flavour pair once and sets closed channels to zero. This off-diagonal contribution has no QCD correction in the implementation.

## Approximate inclusive width

The function `inclusive_hadronic_width` implements the quark and gluon terms of [the inclusive-width source](../../extracts/Balkin:2025enj/partonic-inclusive-width.md) [@Balkin:2025enj], Eqs. (73)–(79), using the threshold factors above and the coherent gluon coefficient below. The operator conventions give $\widetilde c_g=-2c_{GA}$ and $\widetilde\beta_q=(c_q^{AP})_{qq}$ in the specified field representative; its flavour bracket is twice the ordinary trace. Hence its two leading rates reproduce the expressions in this record. The corrections multiply the diagonal quark and gluon terms by $1+5.67\alpha_s/\pi$ and $1+(97/4-7N_F/6)\alpha_s/\pi$, respectively. Off-diagonal pairs are included at tree level as above; their radiative corrections have not been calculated. **The approximation omits gluon–quark interference in $q\bar q(+g)$, which is not established to be negligible for generic couplings**; see [the real-emission diagnostic](pqcd-inclusive-real-interference-probe.md). The script requires all quark masses, couplings, $\alpha_s$ and the active-flavour count as input, at a common scale, conventionally $m_a$; it introduces no numerical physical inputs. The massless-quark correction factors are approximations and are not reliable close to a heavy-flavour threshold. The estimate is not a rigorous pointwise upper bound on an exclusive sum when quark-hadron duality is imperfect.

## Real emission and the duality comparison

The soft-gluon approximation for real emission from an open coloured quark pair contains an energy integral $\int dE/E$. The script integrates it with a lower energy regulator and shows the logarithmic divergence when the regulator vanishes. This is a diagnostic of the soft region, not a calculation of the full $a\to q\bar qg$ matrix element. A physical inclusive rate requires the virtual contributions and a common infrared prescription; the unregulated real width must not be added to the two-body widths as a finite number. The sourced inclusive approximation above instead uses the combined perturbative correction. The comparison function flags a strictly larger sum of exclusive widths, using a separately supplied inclusive width; it does not establish local quark-hadron duality.

## Quark-loop correction to the gluon amplitude

The [source extract](../../extracts/Bauer:2020jbp/gluon-decay-loop-width.md) gives the quark loop in the pseudoscalar-mass basis. Comparing its derivative current normalization with the source convention above gives $c_{qq}=2(c_q^{AP})_{qq}$, and its shifted gluon coefficient is $c_{GA}$. Thus the complex one-loop coefficient, including interference with the local contribution, is
$$
c_{GA}+\sum_q(c_q^{AP})_{qq}\left[B_1\!\left(\frac{4m_q^2}{m_a^2}\right)-1\right].
$$
The script evaluates this sourced function and the corresponding two-body rate, which has the tree gluon prefactor with the coefficient squared in absolute value. The positive-imaginary loop convention follows the cited source. The light-quark and heavy-quark limits and continuity through threshold are tested. This correction does not include the real and virtual terms required for the full inclusive rate and must not be combined blindly with an inclusive expression that already contains them.

## Verification

Run the symbolic derivation and its unit tests with:

```sh
.venv/bin/python scripts/derive_alp_pqcd_partonic_tree_width.py
.venv/bin/python -m unittest discover -s scripts -p test_alp_pqcd_partonic_tree_width.py
```

The tests check both contractions, the flavour-changing traces, thresholds and charge counting, gluon mass scaling, loop limits and interference, the sourced inclusive corrections, and an exclusive sum that exceeds the supplied inclusive width. The infrared cancellation is taken from the cited inclusive calculation rather than derived here. Higher-order flavour-changing corrections remain outside the implementation.
