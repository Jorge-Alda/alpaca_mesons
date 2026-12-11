---
title: Chernyak:1983ej counting rule, helicity rule, and general power law for meson form factors
status: literature
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Chernyak:1983ej]
provenance: literature
---

# Counting rule and selection rules (Chernyak:1983ej)

Page and equation numbers are those of Phys. Rept. 112 (1984) 173; source files `memory/sources/Chernyak:1983ej/text.txt` (OCR) and `fulltext.pdf`.

## Counting rule

- Meson form factor: $|\langle p_2|J_\mu|p_1\rangle|\sim{\rm const}/|q^2|\,(p_2+p_1)_\mu$ [Chernyak:1983ej, Eq. (1.1), p. 177]; for any hadron $F_H(q^2)\sim{\rm const}/(q^2)^{n-1}$, $n=2$ for mesons, $n=3$ for baryons [Eq. (1.3), p. 178]. Large-angle scattering $d\sigma/dt\sim s^{2-n_{\rm tot}}$ [Eq. (1.4)].
- Origin as stated in Sect. 1.2: each external quark line contributes a factor from the spinor normalization, one hard gluon propagator $\sim1/q^2$ and one quark propagator $\sim1/|q|$ turn the spectator; the rules rest on the absence of any scale except $q^2$ and hold for any theory with dimensionless couplings, up to loop logarithms [Chernyak:1983ej, p. 178]. See also [Brodsky:1973kr], [Matveev:1973ra].

## General power law with helicities

- $|\langle p_2,J_2,\lambda_2|J_\Lambda(0)|p_1,J_1,\lambda_1\rangle|\sim\left(1/\sqrt{|q^2|}\right)^{|\lambda_1-\lambda_2|+2n-3}$, with $n=2$ for a meson and $\Lambda=\lambda_1+\lambda_2$ [Chernyak:1983ej, Eq. (2.6), p. 189] (verified on the page image). For $\lambda_1=\lambda_2=0$ this is $1/\sqrt{|q^2|}$ for the matrix element, i.e. the form factor $\sim1/|q^2|$ after removing $(p_1+p_2)_\mu\sim\sqrt{|q^2|}$, consistent with Eq. (1.1). Each unit of $|\lambda_1-\lambda_2|$ costs one power of $m/|q|$.
- The rule is said to hold also when the electromagnetic current is replaced by a vector or axial current [Chernyak:1983ej, text after Eq. (2.6)]. Scalar currents are not mentioned there.
- Higher-twist operators (three-particle $\bar\psi\psi G$) do not change Eq. (2.6): a transverse gluon gives a factor $q$ but the extra twist gives $1/q$ [same page].

## Helicity selection rules (Sect. 2.2.1, p. 192)

- (a) At $|q^2|\to\infty$ quark helicity equals the spin projection on the hadron momentum, up to $k_\perp/q$; (b) states with $L_z\neq0$ are power suppressed; (c) the QCD interaction is of vector nature and conserves quark helicity at the quark-gluon vertex, up to $m/q$.
- Consequence: the sum of hadron helicities is conserved in hard exclusive processes, $(\sum\lambda)_{\rm in}=(\sum\lambda)_{\rm out}$ [Chernyak:1983ej, Sect. 2.2.1]; for meson form factors the leading one has $\lambda_1=\lambda_2=0$. For $e^+e^-\to H_1H_2$ mesons with $\lambda=0$ have angular distribution $\sim\sin^2\theta$ [same section].
- For a (pseudo)scalar rather than vector gluon, "the quark helicity turns over at the (pseudo)scalar gluon vertex" and the quoted form factors change [Chernyak:1983ej, Sect. 2.3.2 (the $\rho$-meson form factors), paragraph following Fig. 2.14; a footnote on p. 196 says the sign of the pion form factor is opposite for a (pseudo)scalar gluon]. This statement is about the gluon, not about an external scalar current.

## Scalar mesons (vector current)

- For a scalar meson the leading contribution to the vector-current form factor comes from the twist-2 operator $\bar d\gamma_\mu u$ [Chernyak:1983ej, Eqs. (2.1)-(2.3), p. 187]; its asymptotic form coincides with the pion one with different wave function. This is the vector current and not the scalar current $\bar uu$.

## Gap

- No statement on the matrix element $\langle PP|\bar uu|0\rangle$ (scalar current) or on its power of $q^2$ was found in this review (searched for "scalar form", "scalar current", chirality). The closest material is the twist-3 power correction in [Chernyak:1983ej] Sect. 9.3, see `twist3-power-correction-pion-form-factor.md`.
