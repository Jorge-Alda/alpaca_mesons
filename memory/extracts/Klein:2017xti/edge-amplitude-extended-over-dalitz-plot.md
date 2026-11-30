---
title: Leading-order B -> pi pi pi amplitude from timelike form factors, extended over the whole Dalitz plot
status: literature
created: 2026-11-29
updated: 2026-11-29
bibtex_keys: [Klein:2017xti, Krankl:2015fha]
provenance: literature
---

Source: [@Klein:2017xti] (arXiv:1708.02047), TeX in `memory/sources/Klein:2017xti/tex/CPV_submit_FINALARXIV.tex`, Sections 1 to 5. Notation: $B^-(p_B)\to\pi^-(k_1)\pi^+(k_2)\pi^-(k_3)$, $s_{ij}=(k_i+k_j)^2/m_B^2$, $s_{12}+s_{13}+s_{23}=1$, $s_\pm^{\rm low}\equiv s_{12}<s_\pm^{\rm high}\equiv s_{23}$.

# Amplitude [@Klein:2017xti, Eq. (`eq:ampli`)]

At leading order in $\alpha_s$ and leading twist, valid for $s_\pm^{\rm low}\ll1$ [@Krankl:2015fha]:

$$
\mathcal A=\frac{G_F}{\sqrt2}\Big\{\big[\lambda_u(a_2-a_4^u)-\lambda_ca_4^c\big]m_B^2f_+(s_\pm^{\rm low})(1-s_\pm^{\rm low}-2s_\pm^{\rm high})F_\pi^{\rm em}(s_\pm^{\rm low})+\big[\lambda_u(a_1+a_4^u)+\lambda_ca_4^c\big]f_\pi m_\pi\big[F_t^{I=0}+F_t^{I=1}\big]\Big\},
$$

with $\lambda_p=V_{pb}V_{pd}^*$. It coincides with naive factorization of the matrix elements, Eqs. (`fact1`), (`fact2`): a $B\to\pi\pi$ matrix element times a pion decay constant, and a $B\to\pi$ form factor times the timelike pion form factor.

# Non-perturbative inputs [@Klein:2017xti, Sec. 3]

- $F_\pi^{\rm em}(k^2)$: fit to BaBar $e^+e^-\to\pi^+\pi^-(\gamma)$; the modulus is precise up to $k^2\sim3.5$ GeV$^2$, the phase is not.
- Scalar form factor $F_\pi^S(k^2)$ from a coupled-channel analysis, valid up to $k^2\simeq3$ GeV$^2$. Its shape near $f_0(500)$ is not a Breit-Wigner function.
- $F_t^{I=1}=2k_3\!\cdot\!\bar k\,F_\pi^{\rm em}A_0(m_\pi^2)/(f_\rho m_\pi)$ from $\rho$ dominance (Eq. (`eq:Ft1mod`)), $k_3\!\cdot\!\bar k=\tfrac{m_B^2}{2}(1-s^{\rm low}-2s^{\rm high})$; $F_t^{I=0}=m_B^2\beta e^{i\phi}F_\pi^S/(m_\pi f_\pi)$ (Eq. (`eq:Ft0mod`)), with two parameters $\beta$, $\phi$ fitted to data.

# Prescription for the full Dalitz plot

- The formula is applied over the whole plot, without a cut in $s_{ij}$ and without a matching to a central-region formula. The authors state that the model can only be expected to work where the final-state interaction of the opposite-sign pair dominates, i.e. at the corresponding edges [@Klein:2017xti, Sec. 5].
- They note that extrapolating the form factors to large invariant mass fixes the phases to about $180^\circ$ and gives no structure there; the observed local CP asymmetries at large $s_{+-}^{\rm low}$ would need subleading effects (modelled by a charm-threshold Breit-Wigner term in $T_c$).
- The source says that the formalism "may be extrapolated to the more central parts" of the plot [@Klein:2017xti, Sec. 1], and cites [@Krankl:2015fha] for the statement that the bottom quark mass is too small for a complete factorization in the central region.
- No fraction of phase space treated by each side is quoted.
