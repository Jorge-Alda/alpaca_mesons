---
title: Neutral-kaon ALP loop vertices
status: derived
created: 2026-12-04
updated: 2026-12-04
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

## Scope and inputs

This is a partial calculation of vertices and loop contributions, not the complete one-loop mixing amplitude. It uses the $U(3)$ meson matrix and leading-order vertex in [vertices and topologies](../nlo/loops/vertices-and-topologies.md). Several checks restrict the source to a single off-diagonal direction; neutral generator fields are rotated to the mass basis where stated. The meson generators follow `Alda:2026nrd`, with $\operatorname{Tr}(\lambda_P\lambda_P^\dagger)=2$. Quadratic ALP terms and a scalar-spurion projection are included in restricted sectors; the complete spurion dependence has not been established.

## Result

The projected interaction is obtained from the matrix expression

$$
\mathcal{L}=\frac{i\,\partial_\mu a}{2f_a}\operatorname{Tr}\!\left(\Phi c_q^V\partial^\mu\Phi-\Phi\partial^\mu\Phi c_q^V\right).
$$

The singlet component of either meson field drops out of this commutator. The neutral pion, neutral octet and charged pion–kaon channels have nonzero projections. The result is independent of meson masses; neutral mixing must be applied before constructing amplitudes in the mass basis.

For a single off-diagonal source, the leading kinetic term also gives a two-ALP, two-antikaon derivative vertex. Its coefficient contains separate axial and vector squares, with no axial–vector cross term in this restricted configuration. This is a vertex projection only; it does not establish a basis-invariant loop contribution.

For the derivative ALP tadpole, dimensional regularization removes the scaleless term after the momentum numerator is divided by the ALP propagator denominator. The remaining integral is the ALP tadpole multiplied by the ALP squared mass. The vector-bubble numerator has likewise been reduced to scalar-bubble and ALP-tadpole integrals. The channel weights and relative bubble–tadpole sign are checked below; the complete diagram sum remains open.

For a neutral mass eigenstate the cut of the vector-source bubble has been compared with the product of the corresponding tree-level decay amplitudes and the two-body phase space. Under the scalar-bubble and state conventions specified below, that comparison also checks the sign and normalization of the selected neutral-vector-channel absorptive contribution. A separate restricted axial calculation uses an antikaon background, the ALP and neutral-kaon fluctuations. Its fluctuation determinant fixes relative signs among the axial seagull, axial cubic and strong quartic graph classes in that restricted sector. Extending that calculation to the complete nonet and establishing the loop and Wick conventions remain necessary before drawing a conclusion about the complete physical amplitude.

The full-nonet vertex expansion has also been differentiated twice with respect to the antikaon background and its derivative. For a general axial-source matrix, the projection of the axial cubic vertex with two undifferentiated antikaon backgrounds selects only its strangeness-changing entry and a neutral-kaon derivative. The corresponding strong quartic projections contain only neutral-kaon fields and derivatives. This establishes flavour selection for these particular projected vertices; it does not establish completeness of the full loop calculation for general sources or the on-shell loop amplitude.

The full $U(3)$ kinetic term gives the same source selection in the two-ALP derivative seagull with two antikaon backgrounds: its coefficient depends only on the squares of the relevant strangeness-changing axial and vector entries, with opposite signs and no axial–vector cross term. This check permits general diagonal and other off-diagonal entries in both source matrices.

For a neutral meson fluctuation and an ALP fluctuation, a quadratic fluctuation determinant has been expanded through second order in the antikaon background. Its off-diagonal entry is derived from the vector cubic Lagrangian with all momenta incoming, and its seagull entry from the independently expanded quadratic vertex. They give opposite relative signs for the bubble and seagull. Reversing all momenta leaves each cubic factor unchanged, and differentiating the Gaussian determinant twice in the identical external background cancels its factor of one half. The loop-to-self-energy and state conventions for the neutral vector channel are checked below; they do not establish the normalization of all other sectors.

With that relative sign, the sum of neutral vector bubbles and the ALP derivative tadpole has a vanishing ALP-tadpole coefficient at the leading kaon mass shell. The check uses the full leading neutral mass matrix and retains neutral mixing. It fixes a cancellation within the stated fluctuation convention, not the overall sign of the physical mixing amplitude.

After this cancellation, and using the loop and self-energy sign conventions of the channel check below, the finite sum of neutral vector bubbles is

$$
\begin{aligned}
\left.\Sigma_{12}(m_{K^0}^2)\right|_{\mathrm{finite}}^{V}={}&-\frac{1}{32\pi^2 f_a^2}\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\,c_q^{VS}\right)\right]^2\\
&\times\sum_{P=\pi^0,\eta,\eta'}\operatorname{Tr}\!\left(\lambda_P[\lambda_{K^0},\lambda_{\bar K^0}]/2\right)^2(m_{K^0}^2-m_P^2)^2\int_0^1dx\,\log\frac{x m_P^2+(1-x)m_a^2-x(1-x)m_{K^0}^2-i0}{\mu^2}.
\end{aligned}
$$

All masses in the loop are leading-order masses. The neutral mass-eigenstate generator $\lambda_P$ follows [Alda:2026nrd](../extracts/Alda:2026nrd/neutral-meson-generators.md). The script derives the weight of each state from the nonet vertex and checks its prefactor against the projected decay amplitude. The overall sign is conditional on the loop-to-self-energy convention and state normalization stated below; this expression does not establish basis invariance or completeness of the full one-loop amplitude.

Under the loop and self-energy sign conventions used in the channel check below, the remaining vector-bubble ultraviolet pole projects to

$$
\left.\Sigma_{12}(m_{K^0}^2)\right|_{\lambda}^{V}=\frac{4B_0^2\lambda(\mu)}{f_a^2}\left[\operatorname{Tr}\!\left(m_q\,[\lambda_{K^0},\lambda_{\bar K^0}]/2\right)\right]^2\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\,c_q^{VS}\right)\right]^2.
$$

The source projection in this expression follows the antikaon orientation of [the leading-order calculation](lo-alp-kaon-mixing.md). The mass-matrix identity is checked before diagonalizing the neutral sector. The overall loop-to-self-energy sign and the matching counterterms require independent review; this expression does not yet establish a renormalized amplitude.

The linear ALP–antikaon derivative source also selects that same strangeness-changing axial entry even for a general source matrix. Its orientation agrees with the antikaon projection in [the leading-order record](lo-alp-kaon-mixing.md). The complex-conjugate transition must be obtained from the conjugate source and state; the two transitions are not separately real for general complex couplings.

For two external antikaons, the two vector cubic vertices have also been contracted with a general symmetric neutral propagator and charge-conjugate charged propagators. The resulting source dependence selects the square of the relevant strangeness-changing vector entry, including the terms with derivatives on different fields. This selection uses flavour conservation in the propagators and retains general neutral mixing; it does not fix the loop normalization or establish chiral-basis invariance.

In the derivative-source basis with an ALP-independent mass spurion, the leading axial vertex with one ALP contains an odd number of meson fields, while the corresponding vector vertex contains an even number. Strong vertices contain an even number. A graph with one vertex of each type and two external mesons therefore leaves an odd number of meson fields for internal contractions and vanishes. The two-source derivative seagull has independently been checked to have no axial–vector cross term for the two-antikaon projection. This counting assumes the parity-even leading Lagrangian and does not replace a check after a general chiral field redefinition.

The leading topological term of [Alda:2026nrd](../extracts/Alda:2026nrd/lo-topological-action.md) contains ALP–singlet mixing even before a chiral redefinition. With $f$ for the leading decay constant and $\phi_0$ for the singlet field, its mixed term is

$$
\mathcal L_{TC}=-\frac{\sqrt6 f m_0^2 c_G}{3f_a}\,a\phi_0+\cdots.
$$

In the exponential parametrization, the trace of the meson matrix under the finite axial rotation and the accompanying coefficient shift satisfy

$$
\operatorname{Tr}(\Phi)\to\operatorname{Tr}(\Phi)+\frac{2fa}{f_a}\operatorname{Tr}(\kappa),\qquad
c_G\to c_G-\operatorname{Tr}(\kappa).
$$

These shifts leave $X_{TC}$ invariant. The first statement follows from the determinant of the rotated meson matrix; it does not assert that the full meson matrix transforms by a simple additive shift. The leading topological term depends only on the trace of $\Phi$ and has no direct antikaon vertex in this parametrization. The script checks the mixing coefficient, the trace-shift cancellation and the absence of the direct vertices. Singlet mixing can still affect propagators and other diagrams, and these checks do not establish loop-level basis invariance.

The singlet topological source carries no strangeness. With flavour violation confined to the ALP sources, a contribution with two external antikaons requires two flavour-changing source insertions. Thus a single flavour-changing source together with one topological source cannot produce this transition. In an expansion where each ALP source brings one inverse power of $f_a$, adding a separate topological mixing to two such flavour-changing insertions exceeds the order considered here. This counting does not establish invariance under a general chiral redefinition, which redistributes vertices and external-field contributions.

The redistribution can be seen explicitly for a singlet axial rotation, with $\kappa=\operatorname{Tr}(\kappa)\mathbb{1}/3$. The rotated mass spurion has an ALP-dependent phase. Expanding the leading mass term to two kaon fields and second order in the ALP and singlet fields gives the following quartic contribution:

$$
\mathcal L=\frac{B_0}{2}\operatorname{Tr}\!\left[m_q\,\{\lambda_{K^0},\lambda_{\bar K^0}\}/2\right]K^0\bar K^0\left(\frac{2a\operatorname{Tr}(\kappa)}{3f_a}-\sqrt{\frac23}\frac{\phi_0}{f}\right)^2+\cdots.
$$

It contains both a two-ALP kaon vertex and an ALP–singlet kaon vertex, even though neither is present in the unrotated mass spurion. The script differentiates the rotated mass term to check each coefficient. The combination is unchanged when the singlet field is transformed along with the spurion, as required by the finite rotation. This is a restricted vertex check: it does not yet include all derivative vertices, all one-loop contractions, or non-singlet rotations.

The script also contracts this mass vertex with the full mixed ALP–singlet propagator before and after the singlet rotation. The ALP, mixed, and singlet contractions combine to reproduce the unrotated singlet contraction exactly, including an arbitrary initial ALP–singlet mixing. This is a check for the displayed strangeness-conserving kaon bilinear; it is not the complete strangeness-changing mixing amplitude. Its cancellation illustrates why the induced vertices and the transformed propagator must be kept together.

For the same singlet rotation, the script checks the full nonet covariant derivative with arbitrary left and right sources. The shifted source and the derivative of the rotated meson matrix cancel, leaving the original covariant derivative multiplied by the singlet phase. Together with the rotated mass spurion and the invariant $X_{TC}$, this establishes invariance of the leading Lagrangian under this restricted rotation before expanding its vertices.

For the quadratic fluctuations consisting of the ALP, the singlet and the two neutral-kaon fields, a separate symbolic check transforms a general first- and second-order antikaon-background Hessian, including an arbitrary ALP–singlet mixed propagator. Both the single quadratic-background insertion and the pair of linear-background insertions give the same traces before and after the field shift. These contractions have the structure needed for the two-antikaon self-energy, and the check retains all entries of the restricted Hessian. It does not evaluate the individual diagrams, include the remaining nonet fluctuations, or prove invariance for a general non-singlet rotation; the field-shift Jacobian is unity in this restricted calculation.

For a general non-singlet vector rotation, the ALP-dependent mass spurion generates a further leading vertex. Its term with one ALP and two meson fields is

$$
\mathcal L=-\frac{iB_0a}{2f_a}\operatorname{Tr}\!\left([\delta,m_q]\Phi^2\right)+\cdots.
$$

The script obtains this term from the finite rotated mass spurion and the full nonet matrix, retaining a general rotation matrix. In particular, it contains an ALP–antikaon–singlet vertex when the quark masses differ, although the corresponding unrotated vector derivative vertex has no singlet component. The direct two-ALP, two-antikaon mass vertex vanishes in this expansion. The newly induced singlet vertex must be combined with the transformed derivative interactions and fields; this vertex calculation alone is not a one-loop basis-invariance check.

The cancellation can be checked for the one-ALP, one-antikaon and one-neutral-meson vertex induced by this rotation. The script differentiates the unrotated leading quadratic kinetic and mass terms after the field redefinition, and retains the complete neutral mass matrix. The mass-vertex coefficients equal the neutral mass matrix acting on the derivative-vertex coefficients, less the leading kaon mass squared times those coefficients. Consequently, after projecting onto any neutral mass eigenstate and putting the external kaon and neutral meson on shell, the change in their decay amplitude vanishes:

$$
\Delta\mathcal A(K^0\to Pa)=0,\qquad P\in\{\pi^0,\eta,\eta'\}.
$$

The difference denotes only the terms induced by the field redefinition. The induced mass vertex has a singlet component while its derivative counterpart has no direct singlet component; the full neutral mass matrix is needed for their cancellation after projection onto mass eigenstates. This establishes the on-shell one-vertex relation, not the complete one-loop determinant or its external-state contributions.

The same coefficient identity also applies when the neutral meson is internal and off shell. With the external kaon on its leading mass shell, the induced vertex is the neutral inverse-propagator matrix applied to the derivative-vertex coefficients. The script contracts it with the inverse of that matrix and verifies the cancellation with arbitrary neutral mixing. Thus an induced bubble insertion can reduce to a tadpole-type term rather than vanish inside a loop. The other induced vertices and their relative normalization must still be included before asserting cancellation of the complete determinant.

For the restricted case of a pure strangeness-changing vector field redefinition applied to source-free leading dynamics, the script combines two such induced vertices with the independently derived derivative seagull. After shifting the ALP-line loop momentum and discarding the odd term, their summed tadpole coefficient vanishes at the leading kaon mass shell with the full neutral mass matrix. This verifies a concrete on-shell one-loop cancellation for that pure rotation under the stated relative diagram sign. It does not cover an arbitrary pre-existing ALP source, general axial rotations, or the complete external-state and counterterm calculation.

For this vector rotation the exponential parametrization transforms by conjugating the complete meson matrix. The script constructs the induced transformation of all nine meson components and verifies that its Jacobian determinant is unity through second order in the ALP. The ALP field itself is unchanged, so the complete field-transformation Jacobian has the same determinant. This excludes a measure contribution at the checked order; it does not by itself prove invariance of an off-shell Hessian or of the complete on-shell amplitude, because the meson-field transformation depends on the ALP and the background fields.

The field dependence matters already for the leading quadratic meson mass term. For a rotation with only the strangeness-changing matrix entry selected and a pure antikaon background, the script differentiates the transformed mass term twice with respect to the ALP. The Hessian transformation contains both the ordinary product of first field derivatives and a term involving the meson equation of motion and the second field derivative. Each is nonzero and they cancel for two antikaon backgrounds, in agreement with the vanishing direct two-ALP, two-antikaon mass vertex above. Keeping only the ordinary Hessian congruence would therefore generate a spurious term. This is a mass-sector chain-rule check; external-state terms and the full loop determinant remain to be included.

The corresponding leading kinetic term gives a nonzero two-ALP derivative vertex:

$$
\mathcal L=-\frac{(\bar K^0)^2}{f_a^2}\,\partial_\mu a\,\partial^\mu a\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\,\delta\right)\right]^2+\cdots.
$$

The script obtains it by differentiating the finite vector-rotated meson field through second order. The first-derivative and second-derivative chain-rule terms separately contain derivatives of the antikaon background; those terms cancel in their sum. The remaining vertex agrees with the independently expanded vector-source seagull. This is a kinetic vertex check for the same selected rotation and background, not yet a complete determinant or external-state calculation.

At a pure antikaon background, the script also constructs the Jacobian of the full ALP-plus-nonet fluctuation transformation for that strangeness-changing vector rotation. The ALP fluctuation mixes with the neutral octet fluctuations in this Jacobian, while the singlet does not. Its deviation from the identity is nilpotent and the determinant is exactly one. This establishes the background-dependent linear fluctuation transformation for the selected rotation, including all nine meson components. The equation-of-motion contribution to the transformed Hessian remains necessary away from a stationary background, and the transformed determinant has not yet been evaluated with the full interacting Hessian.

An axial rotation is nonlinear in the exponential meson coordinates. To isolate one flavour-changing coefficient, the script expands the inverse rotation in the two-kaon subspace with only the corresponding matrix entry retained. The antikaon field in the original coordinates is

$$
\bar K^0_{\mathrm{old}}=\bar K^0_{\mathrm{new}}-\frac{\sqrt2\,a(\bar K^0_{\mathrm{new}})^2}{3ff_a}\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\,\kappa\right)+\cdots.
$$

The omitted terms contain other fields or higher total field order. The selected matrix entry is used to extract the indicated coefficient; a physical Hermitian rotation also contains its conjugate entry. This nonlinear term changes the external-field map at the order relevant to two-antikaon amplitudes, and cannot be inferred from the linear ALP–kaon shift alone. It is not yet a full-nonet or loop-level invariance result.

For this same restricted axial rotation, applying the nonlinear map to the leading kaon mass term gives

$$
\left.\frac{\partial^2\mathcal L_{\mathrm{mass}}}{\partial a^2}\right|_{a=K^0=0}
=-\frac{2m_{K^0}^2(\bar K^0)^2}{3f_a^2}\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\,\kappa\right)\right]^2.
$$

The ordinary product of first field derivatives gives twice this value. The term from the background equation of motion and the second field derivative supplies the difference. The script checks this chain rule using the explicit axial map; the calculation includes the quadratic kaon mass term only and does not establish the full kinetic or interacting determinant.

The leading mass Lagrangian also has a four-kaon interaction. Applying the same field map to that interaction generates a two-ALP, two-antikaon term equal in magnitude and opposite in sign to the term from the quadratic mass Lagrangian. Their sum therefore vanishes. The script derives this cancellation by expanding both contributions, rather than dropping the nonlinear field-map term. This is a check of the displayed mass vertex in the selected two-kaon subspace; it is not the full one-loop determinant.

Applying the same map to the leading kaon kinetic term and retaining two antikaon backgrounds gives

$$
\mathcal L=\frac{[\operatorname{Tr}(\frac{\lambda_{\bar K^0}}{\sqrt2}\,\kappa)]^2}{3f_a^2}\left[2(\bar K^0)^2\partial_\mu a\partial^\mu a+2a\bar K^0\partial_\mu a\partial^\mu\bar K^0-a^2\partial_\mu\bar K^0\partial^\mu\bar K^0\right]+\cdots.
$$

The terms with derivatives of the antikaon background are retained explicitly. This calculation is restricted to the two-kaon subspace and the selected axial entry. It does not include the remaining nonet fields, higher-order interaction vertices or their loop determinant.

The leading four-kaon kinetic interaction supplies additional terms after the same field transformation. Combining it with the quadratic kinetic contribution cancels the terms involving antikaon derivatives and leaves

$$
\mathcal L=\frac{(\bar K^0)^2}{f_a^2}\,\partial_\mu a\,\partial^\mu a\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\,\kappa\right)\right]^2+\cdots.
$$

The script derives the four-kaon term and checks that this result equals the independently expanded axial-source seagull. Together with the mass-term cancellation above, this checks the direct two-ALP, two-antikaon vertex for the selected axial rotation in the two-kaon subspace. Mixing insertions, the remaining nonet fluctuations and the full loop determinant are not included in this vertex comparison.

The script also constructs the quadratic fluctuation determinant for the ALP and the two kaon fields after this axial rotation, including the quadratic and four-kaon kinetic and mass terms and the ALP–kaon mixing. For a constant antikaon background, the coefficient of the selected rotation squared and of the antikaon background squared is proportional to the leading kaon mass squared and to the square of the inverse free kaon propagator. It is nonzero for a massive kaon at zero external momentum. This background is off shell; its nonzero result does not contradict invariance of an on-shell amplitude. Background-gradient terms, the other nonet fields and external-state contributions are needed before this determinant can test the physical amplitude.

In the same two-kaon truncation, the script checks that a pure antikaon background satisfying the leading free equation of motion also satisfies the interacting equations through the retained four-kaon terms. On such a stationary background, the Hessian transforms by the product of the field-map Jacobian and its transpose, without the background-equation-of-motion term. The Jacobian of the selected axial map has determinant one at this background, and a symbolic check with a general symmetric finite-dimensional fluctuation Hessian confirms equality of the two algebraic determinants. Extending that check to functional determinants requires accounting for derivatives acting on the position-dependent Jacobian and the regularized measure. It also does not evaluate the individual diagrams or establish the result for all nonet fields, general axial rotations, pre-existing ALP sources, or the complete external-state projection.

For a varying antikaon background, the script differentiates the explicit axial field map and verifies the product rule for the linearized fluctuation transformation. The derivative of the background-dependent Jacobian is nonzero and supplies a term proportional to the antikaon-background derivative. This makes explicit the term that a constant-Jacobian determinant comparison would miss. The check is restricted to the two-kaon field map and does not evaluate the functional determinant.

A separate two-site finite-dimensional calculation retains different background values at the two sites. The discrete derivative does not commute with the field-map Jacobian, while the determinant of the transformed test Hessian still agrees with the original determinant. This is a check of the ordering of the derivative and the field transformation in a finite model. It does not fix a continuum regulator or the functional measure, and does not establish invariance of the full one-loop amplitude.

The unit Jacobian stated above applies at the pure-antikaon background. The retained finite-order two-kaon coordinate map has a nonconstant determinant for general ALP and kaon fluctuations, as the script checks; it must not be identified with the measure of the exact full-nonet transformation. A local Jacobian contributes a coincident-point factor that is scaleless in dimensional regularization, but this observation alone does not establish the complete regulated functional determinant or settle the anomalous singlet sector.

For a pure singlet axial rotation, the identity generator commutes with the full meson matrix. The exponential-coordinate transformation therefore shifts only the singlet coordinate by a multiple of the ALP field and leaves the other eight coordinates unchanged. The script checks that the joint ALP–nonet coordinate Jacobian is one for arbitrary values of these fields. This exact singlet statement does not extend by itself to a non-singlet axial rotation or determine the anomalous source transformation.

As a preliminary full-nonet measure check, the script constructs the linear map that takes an arbitrary flavour matrix to its commutator with the meson matrix. Its trace vanishes, and the trace of its square is

$$
\operatorname{Tr}_{9}\!\left([\Phi,[\Phi,\cdot]]\right)=6\operatorname{Tr}(\Phi^2)-2\operatorname{Tr}(\Phi)^2.
$$

The trace on the left is over the nine-dimensional space of flavour matrices; those on the right are flavour traces. To obtain the exponential-coordinate Haar measure, differentiate $U=\exp(i\Phi/f)$ and multiply by $U^\dagger$. In a basis where the Hermitian meson matrix is diagonal, the differential is the identity on diagonal directions. On each pair of conjugate off-diagonal directions it has the determinant checked by the script from the integral of the Maurer–Cartan differential. Its small-field expansion and the trace identity above give

$$
\frac{d\mu_{\mathrm{Haar}}}{d^9\Phi}=1-\frac{6\operatorname{Tr}(\Phi^2)-2\operatorname{Tr}(\Phi)^2}{24f^2}+\mathcal O(\Phi^4).
$$

This local measure is normalized to one at vanishing meson field. The script checks, for general full-nonet matrices, cancellation between the variation of this density and the coordinate-map divergence under an infinitesimal non-singlet axial rotation at the order controlled by the displayed expansion. A separate exponential expansion checks the coordinate shift through quadratic meson order in a two-flavour subspace. This restricted-order check does not establish the full finite-rotation functional determinant, its anomaly, or the complete loop amplitude. In dimensional regularization the local measure contributes a coincident-point factor proportional to a scaleless integral, which vanishes in that prescription.

The meson Haar volume itself is invariant under a finite left and right chiral rotation. This follows directly from the Maurer–Cartan differential: a left multiplication leaves it unchanged, and a right multiplication conjugates it. Conjugation has unit determinant on the nine-dimensional flavour-matrix space. The script verifies this determinant for a general invertible triangular matrix; the result extends to arbitrary invertible matrices by the determinant of their conjugation map. Thus the exact Haar volume, including its nonconstant exponential-coordinate density, is unchanged for a fixed ALP background. The joint transformation also leaves the ALP coordinate unchanged, so its field dependence does not change this block-triangular Jacobian conclusion. This meson-measure statement is separate from the anomalous transformation of the underlying quark measure and does not prove invariance of the regulated loop amplitude or its source terms.

The script further compares the second variation of the interacting two-kaon Lagrangian after the nonlinear field map with the second variation obtained from the linearized map. Their difference is the leading antikaon equation of motion multiplied by the second-order field variation, plus a total derivative. This check retains derivatives of the antikaon background and the four-kaon terms. On a leading-order on-shell background, the equation-of-motion term vanishes; with boundary terms omitted, the restricted quadratic fluctuation operators are therefore related by the background-dependent Jacobian. This is a differential-operator check, not an evaluation of the functional determinant or a proof for the complete nonet and general sources.

In the restricted axial fluctuation calculation, the mixed field–derivative Hessian begins with one antikaon background and one background derivative. Its matrix trace with the inverse quadratic operator is nonzero when the background-independent ALP–kaon mixing is retained. The single-insertion trace carries one loop-momentum component multiplying a function of its square, so the corresponding integral vanishes in a symmetric dimensional-regularization prescription. The complete Minkowski derivative ordering and normalization still require verification. The term cannot be discarded solely because the mixed Hessian starts at second order in the background.

In that restricted quadratic fluctuation operator, neither the antikaon background nor its derivative appears at first order. Its one-loop determinant at second order in the background therefore has a single background insertion. The loop propagators in this particular trace carry the same loop momentum; this observation does not determine the overall Minkowski factor or establish completeness for general sources.

For the remaining field and gradient Hessians, the script combines their large-loop-momentum coefficients at the leading kaon mass shell. In this restricted calculation the explicit ALP-mass dependence cancels in that combination. Because the overall Minkowski normalization and the complete diagram content have not been established, this is a diagnostic of the ultraviolet coefficient rather than a result for the physical mixing amplitude.

Before the overall loop factor and the square of the selected axial coupling, the restricted field-and-gradient diagnostic gives the following rational loop-momentum dependence after substitution of the leading kaon mass. It is a derivative-expansion result and has not been established as the exact finite on-shell loop amplitude. The squared kaon mass is its leading-order value, and the partial fractions require nondegenerate masses:

$$
\frac{-2m_K^4 q^2}{f_a^2(m_a^2-q^2)(m_K^2-q^2)^2}=\frac{2m_K^6}{f_a^2(m_K^2-m_a^2)(m_K^2-q^2)^2}+\frac{2m_K^4m_a^2}{f_a^2(m_K^2-m_a^2)^2(m_K^2-q^2)}-\frac{2m_K^4m_a^2}{f_a^2(m_K^2-m_a^2)^2(m_a^2-q^2)}.
$$

The double pole comes from the kaon propagators with ALP–kaon mixing insertions. This expression is not yet a physical self-energy: its overall sign, loop normalization and relation to the full $U(3)$ calculation remain to be established.

If the integral of $i/(q^2-m^2+i0)$ is identified with the tadpole in [the subtraction record](../nlo/loops/loop-functions-and-subtraction.md), integration of the displayed rational expression gives

$$
\begin{aligned}
\int\!\frac{d^dq}{(2\pi)^d}\,\frac{-2i m_K^4 q^2}{f_a^2(m_a^2-q^2-i0)(m_K^2-q^2-i0)^2}
={}&\frac{4m_K^4\lambda(\mu)}{f_a^2}\\
&+\frac{m_K^4}{8\pi^2f_a^2}\frac{m_K^2(m_K^2-2m_a^2)\log(m_K^2/\mu^2)+m_a^4\log(m_a^2/\mu^2)+m_K^2(m_K^2-m_a^2)}{(m_K^2-m_a^2)^2}.
\end{aligned}
$$

The ultraviolet coefficient is independent of the ALP mass. This is the integral under the stated tadpole convention, before the Gaussian and external-field factors; the calibration below does not yet establish those factors for the mixed sector.

If the source-free normalization calibration extends to the mixed propagator, the Gaussian half and the two identical external-field differentiations cancel. The resulting restricted axial ultraviolet pole would then be

$$
\left.\Sigma_{12}(m_{K^0}^2)\right|_{\lambda}^{A}=\frac{4m_{K^0}^4\lambda(\mu)}{f_a^2}\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\,c_q^{AP}\right)\right]^2.
$$

This expression is conditional on that extension, the derivative-source basis with vanishing pseudoscalar source so that the axial coupling equals $c_q^{AP}$, and completion of the full topology and chiral-basis checks. It is not yet a result for the full renormalized amplitude.

A normalization check uses an independent source-free calculation with a kaon and an antikaon background and only neutral-kaon fluctuations. The residues of one half of its fluctuation log determinant agree with both the mass and kinetic neutral-kaon tadpole coefficients in the existing [meson self-energy](../nlo/loops/meson-self-energy.md), which uses the inverse-propagator convention recorded there. This checks both background-field and background-gradient terms in the source-free sector. Applying the same convention to the mixed ALP propagator still requires an explicit continuation and comparison.

Within the restricted quadratic matrix, the exact mixed ALP–kaon inverse propagator also agrees through second order in the axial source with its expansion in separate mixing insertions. This checks the algebraic relative signs of those insertions; it does not by itself fix the analytic continuation of the full loop result.

An independent expansion of the full-nonet leading Lagrangian reproduces the restricted Hessian entries from the derivative seagull, axial cubic and strong quartic vertices, including the factors from differentiating identical fluctuation fields and the squared loop momentum from paired Fourier derivatives. Its mixed quadratic entry also agrees with the antikaon source in [the leading-order calculation](lo-alp-kaon-mixing.md). This establishes their vertex correspondence; the complete diagrammatic Wick-sign comparison remains open.

With the Feynman prescription imposed in the real ALP quadratic entry and in both off-diagonal entries of the complex kaon quadratic form, the term with two axial mixing insertions in the corresponding inverse matrix has one ALP denominator and a squared kaon denominator. Both denominators have the positive infinitesimal in the form $q^2-m^2+i0$, and the two-insertion numerator has a positive sign. Differentiating the restricted Gaussian log determinant twice with respect to the identical external backgrounds cancels its factor of one half. With the convention $\exp(-ipx)$, derivatives of fields with opposite momenta give a positive squared momentum. These checks do not replace an independent diagrammatic comparison of the complete Minkowski result.

For the leading mass term, a background containing only the antikaon gives a nilpotent meson matrix whose square vanishes. Consequently there is no term quadratic in that background in the leading mass Lagrangian for an arbitrary full spurion and its adjoint. This includes, but is not limited to, its two-ALP expansion. It does not exclude mass-dependent graphs containing additional fluctuations or mixing insertions.

For example, the quartic meson expansion of the full spurion mass term can contain two antikaon backgrounds and two kaon fluctuations. The script checks the following generator identity for the ALP-dependent spurion, with the meson fields set to zero after differentiation:

$$
\left.\frac{\partial^4}{\partial(K^0)^2\partial(\bar K^0)^2}\operatorname{Tr}\!\left(\frac{\partial^2\bm\chi}{\partial a^2}\Phi^4\right)\right|_{\Phi=0}=4\operatorname{Tr}\!\left[\frac{\partial^2\bm\chi}{\partial a^2}\left(\lambda_{K^0}\lambda_{\bar K^0}\lambda_{K^0}\lambda_{\bar K^0}+\lambda_{\bar K^0}\lambda_{K^0}\lambda_{\bar K^0}\lambda_{K^0}\right)\right].
$$

This expression need not vanish for a general spurion. With no external ALPs, contracting both ALP fields and both kaon fluctuations at this single vertex produces two loops; this observation does not add a one-loop diagram or establish completeness of the one-loop calculation.

At cubic order in meson fields, the corresponding full-nonet projection instead gives

$$
\left.\frac{\partial^3}{\partial P\,\partial(\bar K^0)^2}\operatorname{Tr}\!\left(\frac{\partial\bm\chi}{\partial a}\Phi^3\right)\right|_{\Phi=0}=2\operatorname{Tr}\!\left(\frac{\partial\bm\chi}{\partial a}\lambda_{\bar K^0}\lambda_P\lambda_{\bar K^0}\right).
$$

Here $P$ denotes any nonet field and its generator has the normalization used throughout this record. The script checks the full nonet and finds that the right-hand side vanishes for every fluctuation except $K^0$, for an arbitrary spurion matrix. In a basis with ALP–meson mixing, the surviving vertex can enter a one-loop graph with a mixed propagator. This projection alone does not establish completeness of the one-loop graph sum.

For a selected off-diagonal axial rotation, the leading mass term gives the following two vertices, before adding the derivative-source terms:

$$
\mathcal L=\frac{\sqrt2\,m_{K^0}^2}{f_a}\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\kappa\right)\left(fa\bar K^0-\frac{a(\bar K^0)^2K^0}{3f}\right)+\cdots.
$$

The mass is the leading-order neutral-kaon mass. The script derives both coefficients by expanding the rotated spurion and the meson exponential; the ellipsis includes other fields and derivative vertices. These mass vertices provide an explicit contribution to the mixed-propagator graph, but they are insufficient to determine its loop integral or ultraviolet pole without the accompanying derivative mixing and other vertices.

For this same selected pure axial rotation, the script also derives the derivative mixing from the covariant kinetic term. Combining it with the mass mixing makes the mixed insertion proportional to the inverse leading kaon propagator. The product of that insertion, the displayed cubic mass coefficient and the two scalar propagator denominators reduces to

$$
\frac{2m_{K^0}^2}{3f_a^2}\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\kappa\right)\right]^2\frac{1}{q^2-m_a^2+i0}.
$$

This is the scalar momentum factor before the Gaussian, vertex-differentiation and overall loop factors. Its remaining propagator produces an ALP tadpole, whose pole is proportional to $m_a^2\lambda(\mu)$. The complete graph and its cancellation with the derivative vertices require their common sign and combinatorial factors; this reduction alone is not a physical self-energy.

For a constant antikaon background, the script also adds the cubic derivative-source vertex, retaining the convention that opposite-momentum derivatives contract to $q^2$. The corresponding sum of momentum factors becomes

$$
\frac{2(m_{K^0}^2+2q^2)}{3f_a^2}\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\kappa\right)\right]^2\frac{1}{q^2-m_a^2+i0}.
$$

With the tadpole convention in the subtraction record, symmetric dimensional integration removes the scaleless term and its ultraviolet pole before the common graph factors is

$$
\frac{4m_a^2(m_{K^0}^2+2m_a^2)}{3f_a^2}\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\kappa\right)\right]^2\lambda(\mu).
$$

For this cubic vertex the script also retains the term with a derivative on an external antikaon. After differentiating with respect to the two identical external fields, that term is proportional to the sum of their incoming momenta and vanishes in the two-point function, where these momenta are opposite. Thus the displayed scalar factor also applies to this individual topology at nonzero external momentum. The remaining topologies and the common Gaussian and loop factors have not been included, so it does not yet give the complete on-shell self-energy or demonstrate the required pole cancellation.

For a constant antikaon background, the script now combines the induced spurion and the kinetic source in the complete restricted ALP–kaon fluctuation matrix. It expands the determinant through the square of the background and of the selected rotation, retaining the seagull, mixed-propagator and strong-vertex insertions together. The Gaussian factor of one half cancels the factor from differentiating twice with respect to the identical backgrounds. In the tadpole convention used above, the ultraviolet part of the resulting scalar integral is

$$
\left.\int\!\frac{d^dq}{(2\pi)^d}\,\frac{2i m_{K^0}^2}{3f_a^2(m_a^2-q^2-i0)}\right|_{\lambda}=-\frac{4m_{K^0}^2m_a^2}{3f_a^2}\lambda(\mu).
$$

The result multiplies the square of the same generator trace as above. It is an off-shell, constant-background determinant in the selected two-kaon and ALP sector. Its overall relation to the physical self-energy, the background-gradient contributions and the full nonet and source sectors remain to be established; in particular this pole is not an on-shell cancellation test.

Retaining background gradients in the same restricted fluctuation matrix gives a further ultraviolet check. The coefficients of the background squared and of its gradient squared combine, at external squared momentum $p^2$, into the following coefficient of the logarithmically divergent large-loop-momentum term:

$$
\left.\frac{2m_a^2(p^2-m_{K^0}^2)}{3f_a^2}\left[\operatorname{Tr}\!\left(\frac{\lambda_{\bar K^0}}{\sqrt2}\kappa\right)\right]^2\right|_{p^2=m_{K^0}^2}=0.
$$

The script also checks that the single mixed field–derivative Hessian insertion is odd in the loop momentum in the symmetric dimensional prescription, including the induced mass mixing. This is a cancellation in the restricted pure-rotation ALP–kaon sector, before establishing full nonet and general-source completeness or the physical normalization. It does not establish cancellation in the complete one-loop amplitude.

For the pure axial rotation, a full-nonet Hessian check differentiates the strong four-meson vertex, the axial derivative cubic vertex and the rotated-spurion mass cubic vertex with respect to every pair of meson fields, meson derivatives, ALP field and ALP derivative. At a pure-antikaon background, none of these Hessian entries is linear in the background or its derivative. Hence pairs of single-background insertions from these three retained vertices do not contribute to the quadratic background determinant. At second order in the background and its derivative, the only nonzero blocks from these vertices involve ALP and $K^0$ fluctuations or their derivatives. The check allows an arbitrary matrix for the linear spurion term. It does not cover vector-source vertices, other orders of the spurion, anomalous terms, or the complete regulated functional determinant.

For the selected single off-diagonal axial component, the associated flavour generator is nilpotent and its product with the diagonal quark-mass matrix between two copies of that generator vanishes. The script checks that the induced mass spurion has no quadratic-ALP term for this component. It also checks that the meson trace does not depend on the antikaon background, so the leading singlet anomaly potential has no direct antikaon-background vertex. These statements refer to this selected component; they do not discard singlet mixing induced by other sources or establish a general-source cancellation.

With one antikaon background, the same full-nonet axial cubic vertex also contains pairs of neutral fluctuations with one derivative. A coincident tadpole formed from such a pair vanishes in dimensional regularization because its integrand is odd in the loop momentum. This remains true with neutral mixing, since the mixed propagator depends on the squared loop momentum. This statement concerns that single-vertex tadpole and does not remove graphs with mixing insertions.

For the finite scalar bubble in that convention, $s$ is the squared external momentum and $m_P$ is the mass of the meson in the loop. Above the two-particle threshold its imaginary part is

$$
\operatorname{Im}\!\left[-\frac{1}{16\pi^2}\int_0^1\!dx\,\log\frac{x m_P^2+(1-x)m_a^2-x(1-x)s-i0}{\mu^2}\right]=\frac{\sqrt{[s-(m_P+m_a)^2][s-(m_P-m_a)^2]}}{16\pi s}.
$$

This equality applies for $s>(m_P+m_a)^2$ with positive masses. It is the cut of one scalar integral, before the channel coefficients and the overall kaon-state normalization are supplied.

At zero external momentum, the finite bubble and the finite tadpole difference obey

$$
-\frac{1}{16\pi^2}\int_0^1\!dx\,\log\frac{x m_P^2+(1-x)m_a^2}{\mu^2}+\frac{m_P^2\log(m_P^2/\mu^2)-m_a^2\log(m_a^2/\mu^2)}{16\pi^2(m_P^2-m_a^2)}=\frac{1}{16\pi^2}.
$$

This relation fixes their relative finite sign and the subtraction constant for positive, nondegenerate masses. It does not determine the overall sign with which a diagram enters the physical self-energy.

In the inverse-propagator convention of [the meson self-energy](../nlo/loops/meson-self-energy.md), the first-order on-shell contribution of the off-diagonal self-energy to the effective Hamiltonian and its absorptive part obey

$$
H_{12}=-\frac{\Sigma_{12}(m_{K^0}^2)}{2m_{K^0}},\qquad
\Gamma_{12}=\frac{i}{2m_{K^0}}\left[\Sigma_{21}(m_{K^0}^2)^*-\Sigma_{12}(m_{K^0}^2)\right].
$$

The second relation uses both conjugate flavour transitions and remains valid for complex flavour couplings. It does not identify the absorptive mixing entry with the imaginary part of one complex transition alone. The quantities on the right are the contributions from the specified loop calculation, at first order in that contribution.

For the neutral vector bubble, a separate check tracks the factors of $i$ from the two vertices and propagators. The two neutral-pion vertices are also obtained directly by differentiating the cubic Lagrangian and applying the Fourier convention stated above; reversing every momentum gives the same vertex. Under the convention in which the scalar loop integral without propagator factors is $i$ times the scalar bubble displayed above, the bubble enters the self-energy with a minus sign multiplying the square of the tree-level vertex coefficient. This Fourier check still takes the regulated scalar-integral convention as an input. The two flavour decay amplitudes have been derived directly from the Hermitian source matrix with a general complex coupling. For a neutral mass eigenstate $P$ and an open channel, their interference gives

$$
\Gamma_{12}(Pa)=\mathcal A(K^0\to Pa)^*\mathcal A(\bar K^0\to Pa)\frac{\sqrt{[m_{K^0}^2-(m_P+m_a)^2][m_{K^0}^2-(m_P-m_a)^2]}}{16\pi m_{K^0}^3}.
$$

In the CP limit of the state projection in [the kaon projection record](neutral-kaon-amplitude-projection.md), the same amplitudes give

$$
\Gamma_L(Pa)-\Gamma_S(Pa)=-2\operatorname{Re}\Gamma_{12}(Pa).
$$

For a real coupling this becomes the relation without the real-part operation. The channel interference agrees with the scalar-bubble cut using the stated loop-integral convention. These checks cover the neutral vector channel and the CP-limit state projection, not the complete absorptive mixing amplitude in the presence of CP violation in mixing.

## Nonderivative quadratic spurion structures

For a general full mass spurion, three parity-even trace structures at quadratic order are linearly independent as functions of the chiral fields and spurion:

$$
\operatorname{rank}\!\left\{\operatorname{Tr}(\bm\chi U^\dagger)\operatorname{Tr}(\bm\chi^\dagger U),\ \operatorname{Tr}(\bm\chi U^\dagger)^2+\operatorname{Tr}(\bm\chi^\dagger U)^2,\ \operatorname{Tr}\!\left[(\bm\chi U^\dagger)^2+(\bm\chi^\dagger U)^2\right]\right\}=3.
$$

The middle structure contains squares of traces. The last contains traces of squared matrices. The script proves linear independence by exact evaluation on three admissible Hermitian-conjugate pairs. This is a classification of these three trace structures only: it does not establish a complete dynamical-ALP matching basis, independent coefficients after a particular flavour projection, or their beta functions. The spurion is the full ALP-dependent $\bm\chi$ throughout; no separate coupling spurion has been identified with it.

For two external antikaons, the middle and last structures have the same quadratic meson projection. The underlying generator identity, valid for an arbitrary flavour matrix in place of the spurion, is

$$
\operatorname{Tr}\!\left(\bm\chi\lambda_{\bar K^0}\bm\chi\lambda_{\bar K^0}\right)=\left[\operatorname{Tr}(\bm\chi\lambda_{\bar K^0})\right]^2.
$$

The script checks the equality after expanding both structures with the full spurion and its Hermitian conjugate. It also checks that the mixed trace product and either same-chirality structure remain linearly independent under this projection, so these three structures span two projected expressions for a general spurion. This projection does not make the two operators identical for other fields or remove the independent matching information needed for a general process.

The fourth-order meson expansion of the full mass spurion also contains a term with two antikaon backgrounds and mixed neutral-pion and kaon fluctuations. The script constructs its coefficient as a sum over all orderings of the corresponding meson generators and verifies that it need not vanish for an arbitrary spurion, but vanishes for a diagonal spurion. This is a vertex statement: whether it contributes to a particular loop depends on the propagator, the ALP order of the spurion and the remaining insertions. In particular, closing both an ALP pair and a meson pair from a single vertex gives two loops, not one.

As a step toward the combined loop sum, the script constructs the full nonet-plus-ALP second variation of the retained strong four-meson, axial and vector cubic, linear mass-spurion cubic, and selected quadratic derivative-source terms on an antikaon background. It retains separate field–field, field–derivative and derivative–derivative blocks, so derivatives on distinct fluctuations can subsequently be assigned their own momenta. The focused test checks the symmetric blocks and nonzero background-dependent entries, including the derivative-source seagull. This construction omits the free inverse propagator and other vertices quadratic in the ALP sources, and it has not been used to evaluate a regulated functional determinant; it is not the complete one-loop result.

The source-free leading inverse propagator is also constructed in the same nonet-plus-ALP field ordering. Its neutral block agrees with the full leading neutral-meson mass matrix, including the singlet mass, and its neutral-kaon and ALP entries reproduce their respective free propagators. A second construction adds the selected off-diagonal axial derivative mixing and the linear mass-spurion mixing; the latter uses the same mass-spurion coefficient as the cubic term. The focused test checks symmetry, recovery of the source-free propagator, and agreement of the axial antikaon mixing coefficient with the leading-order source. These source-dependent blocks have not yet been combined with the background-dependent blocks in a regulated determinant.

For a constant antikaon background, the retained field–derivative block vanishes. The script therefore constructs the Fourier insertion from the field–field and derivative–derivative blocks, with the scalar product of the two incoming fluctuation momenta kept explicit. A focused test checks its symmetry and its nonzero background and momentum dependence. This statement does not cover background gradients, which are needed for the nonzero external-momentum calculation.

At zero external momentum, the script combines these insertions with the source-free nonet–ALP inverse propagator and its linear source mixing. It expands the logarithmic determinant through two background fields and two selected strangeness-changing sources. The resulting integrand contains the quadratic derivative-source seagull, the mixing–cubic contribution, the vector bubble, and the strong vertex with two mixing insertions. Their relative determinant multiplicities are included; the common Gaussian and loop factors are not. A focused test finds no term proportional to the product of the selected axial and vector derivative sources. This is a combined integrand in a restricted source choice, not a regularized integral or a full basis-invariance or optical-theorem result.

The coefficient of the inverse fourth power of the loop momentum in this restricted integrand has also been extracted and tested symbolically. It contains terms proportional to the ALP mass squared in both derivative-source sectors at zero external momentum. These terms are not the ultraviolet pole of the physical on-shell amplitude: the background-gradient terms, common loop normalization, remaining sources and matching counterterms have not been included. In particular, this observation does not contradict or establish the requested on-shell cancellation.

With the meson generator normalization of `Alda:2026nrd`, the coefficient of $(\bar K^0)^2 K^0\pi^0$ in this trace is

$$
\left.\frac{1}{2}\frac{\partial^4}{\partial(\bar K^0)^2\partial K^0\partial\pi^0}\operatorname{Tr}(\bm\chi\Phi^4)\right|_{\Phi=0}=-4\operatorname{Tr}(\bm\chi\lambda_{\bar K^0}).
$$

For the scalar and pseudoscalar source matrices used in the matching comparison of `MartinCamalich:2020dfe`, an independent symbolic two-antikaon projection shows that the mixed trace product contains the sum of their squared strangeness-changing couplings, whereas the same-chirality structure contains their difference. No scalar–pseudoscalar cross term occurs in either projection. The calculation uses general complex couplings with Hermitian scalar and pseudoscalar source matrices. This algebraic result does not identify those paper-specific ALP-free matching sources with the full ALP-dependent spurion $\bm\chi$, and does not by itself determine their transformation under a field-dependent chiral rotation.

As a comparison only, imposing scale independence on the two quoted axial and vector expressions of `MartinCamalich:2020dfe`, with their masses and decay constants held fixed at the order displayed, requires

$$
\mu\frac{d\alpha_0}{d\mu}=\frac{1}{16\pi^2},\qquad
\mu\frac{d\alpha_1}{d\mu}=\frac{5}{6}\frac{1}{16\pi^2}.
$$

The script obtains these two conditions by differentiating the logarithms in the quoted amplitudes and solving the resulting axial and vector equations simultaneously. They are conditional on the operator definitions and amplitudes in [the source extract](../extracts/MartinCamalich:2020dfe/kaon-mixing-chpt.md); they are not the beta functions of a complete independently classified $U(3)$ matching basis and do not resolve the outstanding comparison of the loop calculations.

For a separate conditional check, the script projects the two matching structures of `MartinCamalich:2020dfe` onto two antikaons and combines them with the restricted axial and vector ultraviolet coefficients recorded above. If those two coefficients both enter the inverse propagator with the stated positive sign, if no additional operator contributes, and if the same subtraction convention is used, their simultaneous cancellation instead requires

$$
\mu\frac{d\alpha_0}{d\mu}=0,\qquad
\mu\frac{d\alpha_1}{d\mu}=\frac{1}{2}\frac{1}{16\pi^2}.
$$

This result differs from the running inferred from the paper's quoted amplitudes. It is an algebraic comparison under the stated assumptions, not an established discrepancy: the restricted axial pole, overall signs and normalization, completeness of the one-loop diagrams, and additional matching operators still require independent verification. If the third same-chirality trace structure is retained, the second condition constrains the sum of its coefficient and the coefficient of the single-trace structure in this particular projection.

For a pure antikaon background with external sources set to zero after differentiation, the singlet trace of the chiral vielbein obeys

$$
\left.\operatorname{Tr}(\bm u_\mu)\right|_{\Phi=\bar K^0\lambda_{\bar K^0}}=0.
$$

The script checks this directly using the nilpotence and tracelessness of the antikaon generator. Therefore an ALP-free local term containing this trace has no direct two-antikaon vertex in that source-free background. This selection statement does not eliminate the operator from the full $U(3)$ theory, exclude vertices with additional fields, or classify the independent matching operators and their beta functions.

## Fixed-basis derivative structures

In a fixed derivative-source basis, `Bauer:2021wjo` treats a left-handed derivative-coupling matrix as a left-adjoint spurion; see [the source extract](../extracts/Bauer:2021wjo/derivative-currents-and-weak-spurions.md). Using the left-handed combination of `Alda:2026nrd`, this implies the following invariant trace, with covariant derivatives and the coupling matrix transformed together:

$$
\operatorname{Tr}\!\left(c_q^L U^\dagger D_\mu U\right)\longrightarrow\operatorname{Tr}\!\left(c_q^L U^\dagger D_\mu U\right),\qquad c_q^L=c_q^V-c_q^A.
$$

Two candidate local structures at four-derivative/mass order and with two coupling insertions are the square of this trace multiplied by $\operatorname{Tr}(\bm\chi_+)$, and the contraction of two traces obtained by applying a covariant derivative to the matrix inside it. Each requires an overall factor with dimensions of $f^2/f_a^2$ and a dimensionless coefficient. With external sources turned off after selecting the coupling spurion, the first has an off-shell two-antikaon projection proportional to the momentum squared times $\operatorname{Tr}(m_q)$; the second has one proportional to the fourth power of the momentum. The script checks the leading current projection and the independence of these two polynomial dependences. Their projections also remain independent functions of the three quark masses after the leading kaon on-shell relation. This does not exclude relations involving additional operators or specializations of the masses.

These are candidates in a specified derivative-source basis, not a complete $U(3)$ matching basis. The transformation of their matching coefficients under ALP-dependent field redefinitions, singlet-source structures, integration-by-parts and equation-of-motion relations, and their ultraviolet running remain to be established. In particular, the current spurion is not identified with the full ALP-dependent mass spurion $\bm\chi$.

## Verification and limits

Run `.venv/bin/python scripts/derive_alp_kaon_mixing_nlo_loops.py --test` for the restricted projections, scalar-bubble cut and determinant checks. The complete bubble and tadpole sum, full spurion dependence, ultraviolet cancellation and optical-theorem relation remain to be calculated.
