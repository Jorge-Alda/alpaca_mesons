---
title: Leading neutral-kaon ALP exchange
status: derived
created: 2026-12-03
updated: 2026-12-03
bibtex_keys: [Alda:2026nrd, MartinCamalich:2020dfe]
provenance: analytical-derivation
---

# Leading neutral-kaon ALP exchange

In natural units, use the leading decay constant $f$, $u=\exp(i\Phi/(2f))$, and the linear axial vielbein and source conventions in [kinetic-block alignment](../nlo/kinetic-block-alignment.md) and [the Appendix A extract](../extracts/Alda:2026nrd/appendix-a-expansion.md) [@Alda:2026nrd]. Assume a vacuum without one-point vertices and omit independent ALP-free local $\Delta S=2$ operators. The tree-level result uses the linear ALP–kaon sources, checked for general three-flavour source matrices, and is valid for a stable ALP away from $m_a=m_{K^0}$. The script also examines selected second-order vertices; their complete extraction is needed for the loop calculation.

The approved comparison dictionary identifies the charged decay constant used in `MartinCamalich:2020dfe` with $f_K^{\mathrm{MC}}=\sqrt2 f_{K^\pm}$ in the present normalization. Replacing $f_{K^\pm}$ by $f_{K^0}$ requires the isospin limit or an explicit approximation; it is not an identity for general $m_u\ne m_d$. At leading chiral order both equal $f$.

In the basis with vanishing scalar and pseudoscalar quark couplings, the derivative quark currents in `Alda:2026nrd` carry $(c_q^{VS})_{ds}/f_a$ and $(c_q^{AP})_{ds}/f_a$. The corresponding currents in `MartinCamalich:2020dfe` carry $1/F_{ds}^V$ and $1/F_{ds}^A$. This gives the two coupling dictionary entries by matching the coefficients of the vector and axial currents; their flavour indices and current signs agree in the cited Lagrangians.

For finite chiral rotations the derivative source itself acquires a term at order $a\partial_\mu a/f_a^2$. Expanding the conjugation of the original right- and left-handed derivative couplings by the rotation matrices gives, with the rotation orientation used in the test, the coefficients

$$
i[c_q^V\pm c_q^A,\delta\pm\kappa].
$$

The script verifies these commutators for noncommuting Hermitian matrices and prints the general rotated derivative-source coefficient for an arbitrary three-flavour generator and source. Its opposite rotation orientation reverses the displayed commutator. It proves the covariant-derivative transformation as a symbolic matrix identity for arbitrary left and right rotations and general three-flavour sources, including the derivative of each rotation, and checks a specific finite rotation explicitly. A separate general matrix identity verifies covariance of the mass-spurion trace. The script does not yet extract all induced second-order meson vertices or include independent short-distance terms. The all-orders-in-meson-field vielbein in the [Appendix A extract](../extracts/Alda:2026nrd/appendix-a-expansion.md) is given only at linear order in the ALP [@Alda:2026nrd].

At second order, applying a finite vector rotation to an exponential mass spurion cannot generally be represented by replacing $c_q^S$ with $c_q^S+\delta$ inside the same exponential. The script expands both ordered exponentials and finds a difference proportional to $[\delta,c_q^S]$ at order $a^2/f_a^2$. Thus the ordered product or its commutator correction must be retained for noncommuting matrices.

For general three-flavour matrices, the script also multiplies the left rotation, the original spurion through second order, and the right rotation, retaining every term of total order $a^2/f_a^2$. The printed coefficient includes the original second-order term, both products of a first-order rotation with the first-order spurion, and the three quadratic combinations of the rotation generators with the leading mass matrix. This provides the transformed mass spurion without assuming commuting matrices.

Squaring the term linear in the vector source and one meson in that vielbein gives the explicit interaction

$$
-\frac{[(c_q^V)_{sd}]^2}{f_a^2}(\partial_\mu a)(\partial^\mu a)(K^0)^2.
$$

This is a two-ALP vertex and does not by itself contribute to the two-kaon tree-level exchange without external ALPs. Its full second-order basis transformation has not yet been checked.

For a connected two-point graph with two external kaons, no one-point vertices and vertices of valence at least two, the loop number is one half of the sum over vertices of their valence minus two. A single four-field $a^2\Phi^2$ vertex therefore requires at least one loop, even if any number of bilinear mixing insertions is present. The test verifies this counting for bilinear, cubic and quartic vertices; higher-valence vertices can only increase the loop number. This limits the tree-level calculation without discarding the two-ALP vertices from the later loop calculation.

In the restricted $d,s$-off-diagonal source sector used by the script, the second-order mass spurion gives the additional vertex

$$
\frac{2B_0(m_d+m_s)}{f_a^2}(c_q^P)_{ds}(c_q^P)_{sd}\,a^2K^0\bar K^0.
$$

The coefficient of $a^2(K^0)^2$ from this mass term vanishes in this restricted source choice. These statements do not cover the complete nonet or general source matrices.

The mass term gives

$$
m_{K^0,\mathrm{LO}}^2=B_0(m_d+m_s).
$$

Combining its linear pseudoscalar vertex with the linear axial derivative vertex and evaluating at the kaon mass gives

$$
-\frac{\sqrt2 f}{f_a}m_{K^0,\mathrm{LO}}^2(c_q^{AP})_{sd}.
$$

Both coefficients follow from explicit flavour traces: for $\Phi_{ds}=\sqrt2K^0$, the trace selects the $sd$ entry of each source matrix.

The linear mass-source projection is also checked with arbitrary three-flavour scalar and pseudoscalar matrices. Only the $sd$ pseudoscalar entry contributes to the $K^0$ vertex; diagonal sources and the remaining off-diagonal entries do not enter that projection. The derivative projection is likewise checked for arbitrary three-flavour axial and vector matrices and selects only the $sd$ axial entry.

Expanding the derivative Lagrangian with vector and axial sources simultaneously yields the axial mixed bilinear and no vector mixed bilinear. The corresponding tree exchange therefore contains no axial-vector cross term. The script tests simultaneous shifts of the off-diagonal vector and scalar sources and finds the linear kaon source unchanged.

For the conjugate $\bar K^0$ vertex, the script checks the $ds$ coupling dictionary against the leading chiral vertex in `MartinCamalich:2020dfe`, after setting $f_K^{\mathrm{MC}}=\sqrt2 f$ at leading order. This comparison uses the on-shell kaon momentum; it does not rely on setting $m_a=0$.

The script independently projects the invariant mass-matrix source in `Alda:2026nrd` onto the $K^0$ field and obtains the same coefficient. The singlet term has zero off-diagonal projection.

Using the time-ordered definition in `MartinCamalich:2020dfe` [@MartinCamalich:2020dfe] and two external-leg contractions gives the relativistic normalization factor $1/(2m_{K^0,\mathrm{LO}})$ and the exchange expression

$$
\frac{f^2m_{K^0,\mathrm{LO}}^3}{m_{K^0,\mathrm{LO}}^2-m_a^2}\frac{[(c_q^{AP})_{sd}]^2}{f_a^2}.
$$

The displayed expression uses the coefficient of the $K^0$ field in the Lagrangian. Taking $K^0$ to annihilate a $K^0$ and create a $\bar K^0$, the script explicitly checks that $\langle K^0|(\bar K^0)^2|\bar K^0\rangle$ has two external-field contractions, while $\langle K^0|(K^0)^2|\bar K^0\rangle$ vanishes. Hence the transition with $\langle K^0|$ on the left uses the conjugate, $ds$, source coefficient. With the relativistically normalized correlator of `MartinCamalich:2020dfe`, its $-i/(4m_K)$ prefactor, the two contractions and the scalar Feynman propagator give the positive sign displayed above. The quadratic equal-time contact cancellation and the on-shell behavior under linear mixing redefinitions are checked below.

Under these conventions the script obtains

$$
M_{12}^{\mathrm{LO}}=\frac{f^2m_{K^0,\mathrm{LO}}^3}{m_{K^0,\mathrm{LO}}^2-m_a^2}\frac{[(c_q^{AP})_{ds}]^2}{f_a^2},\qquad
\Gamma_{12}^{\mathrm{LO}}=0.
$$

A separate canonical Legendre-transform test shows that a term linear in the ALP time derivative and a kaon field generates a quadratic kaon term in the Hamiltonian. The free canonical commutator gives an equal-time delta term in the time-ordered two-momentum correlator; the script verifies that this term cancels the Hamiltonian contact at second order in the mixing. The result is the covariant differentiated Feynman propagator. This check is for the quadratic derivative mixing and does not establish covariance of the full nonlinear chiral Lagrangian.

The ALP-dependent meson redefinition becomes the identity when $a=0$ and does not create an independent zero-ALP term in the Lagrangian. At quadratic field order, its change of the mixed inverse propagator is proportional to the inverse free kaon propagator and vanishes at the external kaon pole. The script additionally transforms the complete two-field propagator back to the original interpolating fields and verifies exact equality, including the induced quadratic ALP term. The general off-diagonal $\kappa$ and $\delta$ shifts are checked separately in the three-flavour linear sources.

For a stable ALP away from the pole, the tree-level exchange factor is real. Using the Hermitian conjugate flavour transition gives $\Gamma_{12}^{\mathrm{LO}}=0$ even when the flavour-changing coupling is complex. The pole itself requires a different treatment.

For arbitrary rephasing of the two flavour states, the script verifies invariance of the ratio of the two isospin-zero decay amplitudes when the state coefficients and decay amplitudes are both transformed. The parameter formed from $p$ and $q$ alone is not invariant under the same change of convention. In the convention $CP|K^0\rangle=-|\bar K^0\rangle$, for a CP-even isospin-zero final state and negligible direct CP violation, the two flavour decay amplitudes differ by a sign; transforming both the CP phase and the decay amplitudes preserves their physical ratio. The script inserts the derived $M_{12}^{\mathrm{LO}}$ and $\Gamma_{12}^{\mathrm{LO}}$ into a Hamiltonian with symbolic Standard Model components, extracts both off-diagonal components under antikaon sign rephasing, and verifies the mass-eigenvalue difference and physical decay ratio. The mass ordering uses the square-root branch with nonnegative real part.

Run `.venv/bin/python scripts/derive_alp_kaon_mixing_lo.py` for symbolic steps or append `--test` for thirty-five checks: the decay-constant and quark-current coupling dictionaries, the axial coupling substitution in the exchange expression and comparison with the cited paper's chiral vertex, source equality and independent projections with arbitrary three-flavour sources, axial shift invariance, scalar-source bilinear cancellation, combined axial and vector derivative sources and off-diagonal scalar-vector shifts, eigenvalues and phase covariance with fixed CP and decay conventions, the exchange algebra and its vanishing absorptive part away from the pole, external-state contractions and correlator normalization, the canonical Hamiltonian contact and its equal-time cancellation, tree-level graph counting, a generic linear two-field redefinition including its induced quadratic term, derivative-source and exponential-spurion commutators, covariance of the meson derivative and mass spurion under general chiral rotations, the transformed second-order mass spurion, and the displayed vector-source and restricted mass-spurion vertices. The matrix checks do not explicitly extract the complete second-order transformed Lagrangian; that is required for the loop calculation.
