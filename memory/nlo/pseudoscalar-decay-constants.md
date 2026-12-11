---
title: Local charged-current contributions to pseudoscalar decay constants
status: derived
created: 2026-12-03
updated: 2026-12-03
bibtex_keys: [Alda:2026nrd, Kaiser:1998ds, Gasser:1984gg]
provenance: analytical-derivation
---

## Scope and inputs

This record gives local tree and one-loop contributions. The script checks scale independence and prints the separate local and one-loop terms. The calculation uses the [retained NLO Lagrangian](lagrangian.md), and the convention $u=\exp(i\Phi/(2f))$ with $f$ the leading-order decay constant. Earlier NLO records use $f_\pi$ for this same leading-order parameter. Masses and decay constants have units of GeV. Electromagnetic effects are omitted.

## Derivation

The quark-mass matrix $m_q$ is diagonal. The full spurion $\bm{\chi}$ includes the ALP dependence; for the following vacuum calculation it is evaluated at vanishing ALP field and external sources. For an off-diagonal generator the script differentiates the Lagrangian once with respect to the axial source and once with respect to the meson derivative. It differentiates twice with respect to the meson derivative to obtain the kinetic normalization. Expanding their ratio to first order in the NLO constants yields

$$
\left.\frac{f_\phi}{f}\right|_{\mathrm{local}}=1+\frac{2B_0}{f^2}\left(4L_4\langle m_q\rangle+L_5\langle m_q\{\lambda_\phi,\lambda_\phi^\dagger\}\rangle\right).
$$

This expression applies to the charged pion, charged kaon, and neutral kaon currents. The meson generator $\lambda_\phi$ follows `Alda:2026nrd` and obeys $\operatorname{Tr}(\lambda_\phi\lambda_\phi^\dagger)=2$. The one-loop contribution is given separately below. For these three currents the local expression gives

$$
\frac{f_{\pi^\pm}}{f}=1+\frac{2B_0}{f^2}\left(4L_4\operatorname{Tr}(m_q)+2L_5\frac{1}{2}\operatorname{Tr}\!\left(m_q\{\lambda_{\pi^+},\lambda_{\pi^+}^\dagger\}\right)\right),
$$

$$
\frac{f_{K^\pm}}{f}=1+\frac{2B_0}{f^2}\left(4L_4\operatorname{Tr}(m_q)+2L_5\frac{1}{2}\operatorname{Tr}\!\left(m_q\{\lambda_{K^+},\lambda_{K^+}^\dagger\}\right)\right),
$$

$$
\frac{f_{K^0}}{f}=1+\frac{2B_0}{f^2}\left(4L_4\operatorname{Tr}(m_q)+2L_5\frac{1}{2}\operatorname{Tr}\!\left(m_q\{\lambda_{K^0},\lambda_{K^0}^\dagger\}\right)\right).
$$

These are local contributions, not renormalized one-loop predictions. For these off-diagonal currents, the generator and its product with the diagonal mass spurion both have zero trace. The corresponding meson fields have the same property. Consequently the $L_{18}$ and $\Lambda_1$ operators give neither a direct current vertex nor an external-leg kinetic correction at tree level. Quark-flavour conservation also prevents these mesons from mixing with neutral singlet fields. This argument assumes a diagonal quark-mass matrix, vanishing flavour-changing background sources, and no electromagnetic effects; it does not establish a general loop-level statement.

The remaining retained strong operators are built from the mass spurion without an axial source or meson derivatives. Their direct axial-current and kinetic-residue contributions therefore vanish at tree level in this calculation. The script constructs their mass-spurion traces without those variables and differentiates them to check the resulting zero current and kinetic terms. The loop part instead follows from the leading-order axial current and leading-order meson Lagrangian.

## Reproduction and checks

Run `.venv/bin/python scripts/derive_nlo_meson_decay_constants.py` to print the expressions and add `--test` to run the symbolic checks. The checks verify all three local results, leading-order equality, charged and neutral kaon equality in the strong isospin limit, ultraviolet and scale cancellation, and the octet limit. The calculation follows the operator conventions of `Kaiser:1998ds` and `Alda:2026nrd`; the $SU(3)$ isospin-limit expressions and strict ratio are compared with `Gasser:1984gg`.

## One-loop contribution

The [one-loop calculation](loops/meson-self-energy.md) expands the axial current through cubic order and combines the resulting loop with the meson residue. The expressions below give its finite contribution in the subtraction scheme of [the loop calculation](loops/loop-functions-and-subtraction.md). All masses in these logarithms are leading-order masses; $\mu$ is the subtraction scale. The matrix $O$ is the orthogonal matrix already used in that calculation to diagonalize the leading-order neutral mass matrix. Its rows correspond to the neutral generator fields $\phi_3,\phi_8,\phi_0$, and its columns to the neutral mass eigenstates $\pi^0,\eta,\eta'$.

$$
\left.\frac{f_{\pi^\pm}}{f}\right|_{\mathrm{loop}}=-\frac{1}{64\pi^2 f^2}\left[m_{K^\pm}^2\log\frac{m_{K^\pm}^2}{\mu^2}+m_{K^0}^2\log\frac{m_{K^0}^2}{\mu^2}+2m_{\pi^\pm}^2\log\frac{m_{\pi^\pm}^2}{\mu^2}+2\sum_{P=\pi^0,\eta,\eta'} O_{3P}^2m_P^2\log\frac{m_P^2}{\mu^2}\right].
$$

$$
\left.\frac{f_{K^\pm}}{f}\right|_{\mathrm{loop}}=-\frac{1}{128\pi^2 f^2}\left[4m_{K^\pm}^2\log\frac{m_{K^\pm}^2}{\mu^2}+2m_{K^0}^2\log\frac{m_{K^0}^2}{\mu^2}+2m_{\pi^\pm}^2\log\frac{m_{\pi^\pm}^2}{\mu^2}+\sum_{P=\pi^0,\eta,\eta'}(O_{3P}+\sqrt3 O_{8P})^2m_P^2\log\frac{m_P^2}{\mu^2}\right].
$$

$$
\left.\frac{f_{K^0}}{f}\right|_{\mathrm{loop}}=-\frac{1}{128\pi^2 f^2}\left[2m_{K^\pm}^2\log\frac{m_{K^\pm}^2}{\mu^2}+4m_{K^0}^2\log\frac{m_{K^0}^2}{\mu^2}+2m_{\pi^\pm}^2\log\frac{m_{\pi^\pm}^2}{\mu^2}+\sum_{P=\pi^0,\eta,\eta'}(O_{3P}-\sqrt3 O_{8P})^2m_P^2\log\frac{m_P^2}{\mu^2}\right].
$$

Before subtraction, each logarithm originates from a loop integral with an ultraviolet pole. The poles cancel against the local counterterms. The local contribution must be expressed using $L_4^r(\mu)$ and $L_5^r(\mu)$; their scale dependence cancels that of these logarithms at this order. The neutral sums retain full leading-order $\pi^0$–$\eta$–$\eta'$ mixing, including unequal light-quark masses. The script checks pole and scale cancellation and compares the octet isospin limit and strict ratio with `Gasser:1984gg`.

The subtraction and running conventions are

$$
L_i=L_i^r(\mu)+\Gamma_i\lambda(\mu),\qquad
\mu\frac{dL_i^r}{d\mu}=-\frac{\Gamma_i}{16\pi^2},\qquad
\Gamma_4=\frac18,\qquad \Gamma_5=\frac38.
$$

The strict NLO ratio, with all products of NLO corrections omitted, is

$$
\frac{f_{K^0}}{f_{\pi^\pm}}=1+\frac{2B_0L_5^r(\mu)}{f^2}\left\langle m_q\left(\{\lambda_{K^0},\lambda_{K^0}^\dagger\}-\{\lambda_{\pi^\pm},\lambda_{\pi^\pm}^\dagger\}\right)\right\rangle+\left.\frac{f_{K^0}}{f}\right|_{\mathrm{loop}}-\left.\frac{f_{\pi^\pm}}{f}\right|_{\mathrm{loop}}.
$$

The scale check differentiates the finite logarithms, uses the spectral decomposition of the leading-order neutral mass matrix, and combines the result with the running of the local contributions for each current. A separate check applies the isospin and singlet-decoupling limit directly to the finite logarithms for the pion, neutral kaon and their ratio.

## Neutral octet-current qualification

The theory and both matrix fields remain $U(3)$-valued throughout: the meson matrix and the axial source can each have a singlet component. A current matrix element is selected by differentiating with respect to the corresponding component of the full source; selecting an off-diagonal or octet current does not remove the singlet fields or sources from the theory. In particular, $L_{18}$ is an allowed $U(3)$ operator and does not vanish in general.

The nonzero quantity is the coefficient of an axial-source–meson vertex, which enters a vacuum-to-meson axial-current matrix element at tree level. It is not a contribution to the charged pion or kaon decay constants above. In the conventions of [the NLO Lagrangian](lagrangian.md), the $L_{18}$ operator is

$$
\mathcal{L}_{18}=L_{18}\operatorname{Tr}(\bm{u_\mu})\operatorname{Tr}(\bm{u^\mu}\bm{\chi_+}).
$$

With the axial source represented by the matrix $\bm{a_\mu}$, expansion at vanishing ALP field to one source and one meson gives

$$
\mathcal{L}_{18}=-\frac{8B_0L_{18}}{f}\left[\operatorname{Tr}(\partial_\mu\Phi)\operatorname{Tr}(\bm{a^\mu}m_q)+\operatorname{Tr}(\bm{a_\mu})\operatorname{Tr}(\partial^\mu\Phi\,m_q)\right]+\cdots.
$$

A neutral octet source is traceless, but its product with the diagonal mass spurion need not have zero trace. The first term therefore couples that source to the singlet component of $\Phi$. Physical neutral mesons can contain a singlet component, so their neutral-octet axial-current matrix elements can receive this tree-level contribution. The script checks an explicit neutral-octet projection. The $\Lambda_1$ operator instead contains the square of the trace of $\bm{u_\mu}$: it has no direct neutral-octet source vertex, but changes singlet kinetic normalization and can thereby affect physical neutral-current matrix elements when neutral fields mix.

For an off-diagonal pion or kaon source, both the source trace and its trace with the diagonal spurion vanish. The same holds for the corresponding meson field, and flavour conservation prevents an external charged or neutral kaon or charged pion from mixing with the singlet. These properties explain the absence of both operators in the requested off-diagonal matrix elements at tree level. Neutral mixing remains relevant to loop contributions and is retained in the calculation.
