---
title: ALP production in pp as the matrix element of one invariant operator
status: derived
created: 2026-12-24
updated: 2026-12-24
bibtex_keys: [Alda:2026nrd]
provenance: analytical-derivation
---

# ALP production in pp as the matrix element of one invariant operator

## Conventions, inputs and assumptions

- Lagrangian `eq:lagr_partons`, field redefinition `eq:shifts` and invariants $c_{GA}=c_G+\operatorname{tr}c_q^A$, $c_q^{AP}=c_q^A-c_q^P$, $c_q^{VS}=c_q^V-c_q^S$ of Alda:2026nrd. [@Alda:2026nrd]
- $\gamma_5=i\gamma^0\gamma^1\gamma^2\gamma^3$, metric $(+,-,-,-)$, $\widetilde G^{\mu\nu}=\frac12\epsilon^{\mu\nu\rho\sigma}G_{\rho\sigma}$.
- First order in $1/f_a$; only QCD and QED interactions. With weak interactions, removing the diagonal $c_q^V$ changes the charged currents. [@Alda:2026nrd]
- The renormalization of $G\widetilde G$ and of the singlet axial current, which first matters at higher order in $\alpha_s$, is neglected.
- The check with mesons uses the LO chiral Lagrangian `eq:PGBeftLO` with the masses and generators of the [neutral-meson content record](alp-neutral-meson-content.md).

## Derivation

1. Write the original fields as $q_{L,R}=g_{L,R}^\dagger q'_{L,R}$ with $g_{L,R}=\exp[\frac{ia}{f_a}(\delta\mp\kappa)]$. The kinetic term gives $i g\,\partial_\mu g^\dagger$ and the mass term $-g_Lm_qg_R^\dagger$. Their first-order parts reproduce `eq:shifts` for general Hermitian matrices. If instead $q\to g\,q$ is read as a literal substitution of the original field, all shifts change sign. The mass matrix $m_q(a)$ printed in Alda:2026nrd corresponds to the first reading. The invariants are the same in both.
2. The shift $c_G\to c_G-\operatorname{tr}\kappa$ requires, for each flavour,
$$\partial_\mu(\bar q\gamma^\mu\gamma_5q)=2im_q\,\bar q\gamma_5q-\frac{\alpha_s}{4\pi}G\widetilde G .$$
The script calculates $2im_q\langle\bar q\gamma_5q\rangle=+\frac{\alpha_s}{4\pi}G\widetilde G$ for a heavy quark. The divergence then vanishes for $m_q\to\infty$, as it must, if $\epsilon^{0123}=+1$. With $\epsilon^{0123}=-1$ the sign of $c_G$ relative to $\operatorname{tr}c_q^A$ would be the opposite. This fixes the gluon-dual orientation implied by `eq:shifts`.
3. Choose $\kappa=-c_q^A$ and $\delta=-c_q^V$. All derivative couplings vanish and the interaction is $\frac{a}{f_a}O_a$ with
$$O_a=\frac{\alpha_s}{4\pi}c_{GA}\,G\widetilde G-i\,\bar q\{c_q^{AP},m_q\}\gamma_5q+i\,\bar q[c_q^{VS},m_q]q .$$

## Result

Reducing the external ALP field gives, with all strong interactions included,
$$
\mathcal A(pp\to aX)=\frac{1}{f_a}\langle X|O_a|pp\rangle ,
$$
where $O_a$ carries away the ALP momentum $k$, $k^2=m_a^2$. Only $c_{GA}$, $c_q^{AP}$ and $c_q^{VS}$ appear. With QED included, the same redefinition also leaves the photon term $\frac{\alpha_{\rm em}}{4\pi}c_{\gamma A}F\widetilde F$ in $O_a$, with $c_{\gamma A}=c_\gamma+2N_c\operatorname{tr}(Q^2c_q^A)$ ([photon normalization](../../extracts/Alda:2026nrd/photon-anomaly-normalization.md)); it is suppressed by $\alpha_{\rm em}$ and omitted above. Hadronic mixing and emission from partons are two regimes of the same matrix element, not two independent processes.

**Poles.** $O_a$ creates $\pi^0$, $\eta$, $\eta'$. The amplitude therefore has poles in $k^2$, and at LO
$$
\lim_{m_a^2\to m_P^2}(m_P^2-m_a^2)\,\mathcal A(pp\to aX)=\frac{f_\pi}{f_a}\operatorname{tr}(\mathcal C\lambda_P^\dagger)\,\mathcal A(pp\to PX),
$$
with the meson phases for which `eq:mixmesons` holds. The residue is invariant.

**Regular part.** In a general parametrization $w_P^{(a)}$ contains the extra term $\frac{f_\pi}{f_a}\operatorname{tr}(c_q^A\lambda_P^\dagger)$. It has no pole and does not depend on $m_a^2$. A redefinition changes the mixing part by $\frac{f_\pi}{f_a}\sum_P\operatorname{tr}(\kappa\lambda_P^\dagger)\mathcal A_P$ and the direct part by the opposite amount. Here $\mathcal A_P$ is the meson amplitude with $k^2=m_a^2$, so the product still depends on $m_a^2$ through $\mathcal A_P$. Only the coefficient is constant.

**Limits of the separation.** Invariance fixes the residues, but not a unique division of the amplitude away from the poles. Replacing $\mathcal A_P(k^2=m_a^2)$ by $\mathcal A_P(k^2=m_P^2)$ also moves a regular term. A statement about emission from partons must therefore refer to a kinematic region. For $p_T\gg1$ GeV, $O_a$ acts at short distance, and its hard matrix elements are given in [the partonic amplitudes](alp-parton-two-to-two-amplitudes.md).

**Gluonic ALP.** For $c_q^{AP}=c_q^{VS}=0$, the LO chiral amplitude in the parametrization $c_q^A=0$ consists only of the $\pi^0,\eta,\eta'$ terms. The direct term is zero. Emission from partons is thus not part of the LO chiral result and cannot be read from it.

## Script and verification

- Calculation: [`scripts/derive_alp_production_operator.py`](../../../scripts/derive_alp_production_operator.py). Invocation: `.venv/bin/python scripts/derive_alp_production_operator.py`.
- Unit tests: [`scripts/test_alp_production_operator.py`](../../../scripts/test_alp_production_operator.py). Invocation: `.venv/bin/python scripts/test_alp_production_operator.py`.

The tests check the shifts and $O_a$ symbolically for general Hermitian $2\times2$ matrices; the anomaly sign for random gluon fields; $w_P^{(a)}$ of `eq:mixmesons`; and, for $P\pi^-\to a\pi^-$ with $P=\pi^0,\eta,\eta'$, the independence of the complete amplitude from $\kappa$, the opposite changes of its two parts, the pole residues and the vanishing direct term of the gluonic ALP.
