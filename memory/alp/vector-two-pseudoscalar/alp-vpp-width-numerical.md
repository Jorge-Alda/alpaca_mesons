---
title: Numerical implementation of selected ALP vector-two-pseudoscalar widths
status: numerical
created: 2026-10-21
updated: 2026-12-21
bibtex_keys: [Alda:2026nrd, Ecker:1988te, Ecker:1989yg, Ruiz-Femenia:2003jdx]
provenance: numerical-computation
---

# Scope and inputs

The selected-channel calculator is
[`scripts/implementation/alp_vpp_width.py`](../../../scripts/implementation/alp_vpp_width.py).
It implements the amplitude and width in the [strong amplitude record](alp-vpp-amplitude.md)
and [invariant width derivation](alp-vpp-width.md), with flavor support from
the [selection-rule derivation](alp-vpp-selection-rules.md). Each call evaluates
one ordered state $(V,P_1,P_2)$, with $V=\omega$ or $\phi$, and returns a
partial width in GeV. Couplings $c_q^A$, $c_q^P$, and the optional $c_q^{VS}$
are supplied directly in the no-mixing basis. $m_a$, $f_a$, and $G_V$ are in
GeV; $G_V$ is required explicitly because the provisional odd-sector fit does
not determine it.

The original-eleven provisional fit supplies $d_1,d_2,d_3$, the fitted neutral
vector generators and masses, charged-vector mass parameters, and shared
total widths. The external vector uses its physical mass in phase space. The
pseudoscalar fields and generators now follow Alda:2026nrd directly:
$f_\pi=93\,\mathrm{MeV}$,
$\Phi=\sum_i\lambda_i\phi_i$,
$\operatorname{tr}(\lambda_i\lambda_j)=2\delta_{ij}$, and
$u=\exp(i\Phi/(2f_\pi))$. Consequently the charged and neutral external and
internal pseudoscalar generators passed to the amplitude all have the same
Alda normalization; the implementation does not divide the charged
generators by $\sqrt2$ or use the RChT-normalized $T_P=\lambda_P/\sqrt2$ as
though it were an Alda generator. Any conversion to the RChT vertex basis is
made explicitly in the vertex factors. Charged and neutral kaons share the
stated LO mass.

# Numerical method

The script builds coherent coefficients $F_{\rm odd},F_1,F_2$ for the
polarization-summed invariant amplitude recorded in [the width derivation](alp-vpp-width.md).
It evaluates the two-dimensional Dalitz integral with nested adaptive
quadrature, including internal vector-pole locations as integration
subdivision points. Identical pseudoscalars receive the $1/2!$ factor after
Bose-symmetric exchange terms have been assembled.

The internal vector denominators use the constant-width prescription
$r^2-M_R^2+iM_R\Gamma_R$. This is an implementation choice; the amplitude
record leaves the line shape to the calculation. No rescattering, loops,
electromagnetic conversion, or additional vector-mass-spurion interaction is
included. The external vector is treated as a narrow on-shell state.

Charge and threshold checks return zero before integration. Flavor terms that
share the same coefficient, invariant, pole mass, and width are combined
before quadrature. Their sum is set to zero only when it satisfies the
scale-relative $64\epsilon_{\rm mach}\sum_i|c_i|$ cancellation criterion
already used for the $\pi^0K_LK_S$ vector-width slowdown. This operates on the
coherent physical $K_S/K_L$ generators, so no channel-name-specific kaon
shortcut is used. $K_S$ and $K_L$ follow the repository's $\epsilon_K$
convention and equal-mass approximation.

# Alda normalization update (2026-10-22)

The width phase-space expression and polarization sum are unchanged. Their
amplitude input is now built with the corrected Alda-normalized pseudoscalar
generators and the outgoing source
$i\chi_-|_{P_i}=+\{\lambda_i^\dagger,\chi\}/f_\pi$ from the
[Appendix A derivation](../shared/chi-minus-meson-source-convention.md). This correction
changes the crossed odd-exchange mass-source terms as well as the generator
prefactors; it must be propagated through both the standalone implementation
and the library function. See the [strong amplitude record](alp-vpp-amplitude.md)
for the complete coefficients and the explicit RChT conversion.

# $s$-channel sign correction (2026-12-21)

The first-principles Wick-contraction and $\omega\to\pi^+\pi^-\pi^0$
crossing-symmetry audit in [the strong amplitude record](alp-vpp-amplitude.md)
identified an erroneous minus sign in the $s$-channel odd-exchange prefactor.
Both `scripts/implementation/alp_vpp_width.py` and
`alpaca_chiral/vector_two_pseudoscalar.py` have been updated to use
$+G_V/(\sqrt2f_\pi^2m_V)$ in the $s$-channel (giving the relative $(+1,+1,-1)$
channel signs).

# Verification and limits

All seven tests in `scripts/implementation/test_alp_vpp_width.py` pass under
`.venv/bin/python -m unittest -v scripts.implementation.test_alp_vpp_width`.
They verify that every external and internal pseudoscalar generator has trace
norm two, compare a pure crossed $d_2$ contribution against an independent
trace evaluation in both the standalone calculator and library, verify the
corrected $s$-channel sign and exact $s\leftrightarrow t\leftrightarrow u$
crossing symmetry for $\pi^0\to\omega\pi^+\pi^-$ (both for $d_1=d_3$ derivative
couplings and $d_2$ mass-source couplings) in both implementations, and check
complex $K_S/K_L$ mixing projections, forbidden equal-kaon channels, and
selection rules. When `gvar` is absent from `.venv`, the library tests load
`alpaca_chiral/vector_two_pseudoscalar.py` with lightweight LO stubs matching
`alpaca_chiral/three_pseudoscalar.py`. The invariant width derivation remains
unchanged. The result inherits the tree truncation and line-shape limitations
stated above.
