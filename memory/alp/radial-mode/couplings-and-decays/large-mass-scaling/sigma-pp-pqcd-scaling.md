---
title: pQCD-like large-mass scaling of sigma -> P_i P_j from the scalar form factor
status: mixed
created: 2026-12-02
updated: 2026-12-02
bibtex_keys: [Brodsky:1973kr, Matveev:1973ra, Lepage:1980fj, Farrar:1979aw, Efremov:1979qk, Chernyak:1983ej, Cheng:2014rka, Beneke:1999br, Braun:1989iv, ParticleDataGroup:2024cfk]
provenance: conjecture
---

# pQCD-like scaling of $\sigma\to P_iP_j$ at large $m_\sigma$

**Status.** The dimension counting below is derived. The power of $q^2$ of the scalar form factor is an **inference** from the cited sources, not a result stated by any of them; it is labelled as such throughout. The normalization is unknown.

## Inputs

- Only coupling of $\sigma$ to quarks without ALPs: $\mathcal L\supset-(m_u/f_a)\,\sigma\,\bar uu$, from $\widehat S_{10}=m_ue_1$ ([inputs record](sigma-pp-large-mass-inputs.md)).
- Leading-order chiral charged vertex $g_{\pi^+\pi^-}=B_0m_u/f_a$ and its large-$m_\sigma$ width ([chiral expansion record](sigma-pp-chiral-width-large-mass.md)).
- Counting rule: a meson form factor falls as $1/q^2$, the hard scattering of a quark–antiquark pair with one hard gluon [Brodsky:1973kr; Matveev:1973ra] ([extract](../../../../extracts/Brodsky:1973kr/counting-rule.md)); $F_\pi(Q^2)\to16\pi\alpha_s(Q^2)f_\pi^2/Q^2$ with $f_\pi\simeq93$ MeV [Lepage:1980fj, Eq. (4.5)] ([extract](../../../../extracts/Lepage:1980fj/pion-form-factor-factorization.md)); see also [Farrar:1979aw; Efremov:1979qk].
- Helicity rules: quark helicity is conserved at the quark–gluon vertex up to $m/q$ [Chernyak:1983ej, Sect. 2.2.1] ([extract](../../../../extracts/Chernyak:1983ej/counting-rule-and-helicity-selection.md)); the general power law for meson matrix elements [Chernyak:1983ej, Eq. (2.6)] covers vector and axial currents, not the scalar current.
- Spacelike scalar pion form factor in $k_T$ factorization: only products of a twist-2 and a twist-3 distribution amplitude enter at leading order, "because of the nature of the scalar current", with an overall chiral mass $m_{0\pi}$ [Cheng:2014rka, Eq. (12) and item 1 after Eq. (20)] ([extract](../../../../extracts/Cheng:2014rka/scalar-form-factor-lo-spacelike.md)). The source plots $Q^2F$ but states no power law ([extract](../../../../extracts/Cheng:2014rka/scalar-form-factor-large-q2.md)); the timelike continuation is $Q^2\to-M^2-i\epsilon$ ([extract](../../../../extracts/Cheng:2014rka/timelike-continuation.md)).
- $m_{0\pi}=m_\pi^2/(m_u+m_d)$, which equals $B_0$ at leading chiral order; the twist-3 amplitude $\phi^P$ tends to a nonzero constant at the endpoints [Chernyak:1983ej, Sect. 9.3; Braun:1989iv] ([extract](../../../../extracts/Braun:1989iv/twist3-pion-das.md)). The same chirally enhanced twist-3 structure with endpoint-divergent integrals appears in two-body $B$ decays [Beneke:1999br] ([extract](../../../../extracts/Beneke:1999br/chirally-enhanced-twist3.md)).
- $\alpha_s(m_Z)=0.1180$ [ParticleDataGroup:2024cfk], used at fixed value without running.

## Assumptions

1. **(Assumption)** At the order considered, $\sigma$ couples to QCD only through $\widehat S_{10}$, so $\mathcal M(\sigma\to P_iP_j)=(m_u/f_a)\,\langle P_iP_j|\bar uu|0\rangle$ at $q^2=m_\sigma^2$ for the charged pairs. With this definition the leading-order chiral value is $\langle\pi^+\pi^-|\bar uu|0\rangle=B_0$.
2. **(Assumption)** For $m_\sigma\gg\Lambda_{\rm QCD}$ the matrix element is described by collinear hard scattering with one hard gluon, the same as for $F_\pi$. The timelike value has the same power of $q^2$ as the spacelike one, as in the continuation used by Cheng:2014rka; the phase and $\pi^2$ terms of the continuation are absorbed in the unknown constant.
3. **(Assumption)** Only the $\widehat S_{10}$ part of the neutral-channel vertex is a QCD scalar form factor. The $\sigma(\partial a)^2/f_a$ term (polar fields) or the $2\lambda f_a$ vertex (Cartesian fields), and the $\widehat P_{11}$, $\widehat S_{12}$ terms, belong to the Peccei–Quinn sector and are left unchanged.

## Derivation

1. **Chirality (inference).** A massless hard kernel with vector gluon couplings preserves quark chirality [Chernyak:1983ej, Sect. 2.2.1]. The scalar vertex $\bar uu$ flips it once. A nonzero amplitude therefore needs one chirality-odd distribution amplitude: twist 2 for one meson and twist 3 for the other. Twist 2 × twist 2 is absent for massless quarks. This agrees with the structure found by Cheng:2014rka, which gives no chirality argument itself.
2. **Dimension counting** (script). Write $F(q^2)\equiv\langle PP|\bar uu|0\rangle\to C\,\alpha_s\,X/q^{n}$, where $[F]=1$, $C$ is dimensionless and $X$ is the product of the decay constants and chiral factors of the contributing amplitudes. Then $n=[X]-1$, and with $g=(m_u/f_a)F$ the width falls as $m_\sigma^{-(1+2n)}$.
3. **Alternatives.** The script evaluates each one:

| label | content | $X$ | $n$ | $\Gamma\propto$ | status |
|---|---|---|---|---|---|
| (i) | twist 2 × twist 3 | $B_0f_\pi^2$ | 2 | $m_\sigma^{-5}$ | inference, used below |
| (ii) | (i) with an endpoint logarithm | $B_0f_\pi^2\times$ log | 2 | $m_\sigma^{-5}\times\log^2$ | inference, not implemented |
| (i') | twist 2 × twist 2 with one $m_u$ insertion | $m_uf_\pi^2$ | 2 | $m_\sigma^{-5}$ | fallback if (i) were absent; smaller by $m_u/B_0$ |
| (iii) | twist 3 × twist 3 with one more chirality flip | $m_uB_0^2f_\pi^2$ | 4 | $m_\sigma^{-9}$ | subleading to (i) and (i') |

   (ii): with a constant $\phi^P$ the collinear convolution diverges logarithmically at the endpoints [Cheng:2014rka, Eq. (13); Chernyak:1983ej, Eq. (9.29)]. Sudakov and threshold resummation regulate it [Cheng:2014rka, Eq. (14); Chernyak:1983ej, Eq. (9.30)]. The result is a logarithm of $m_\sigma$ over a hadronic scale that the sources do not fix, softened by the resummation. It changes the crossing scale only by a slowly varying factor and is not implemented.

   Three-particle twist-3 amplitudes contribute at the same power as (i) [Chernyak:1983ej, p. 189]. They change only $C$.

   No source fixes the power of $q^2$ for the scalar current. In every alternative the leading power is $n=2$, set by the counting rule. The alternatives differ in the chiral factor, $B_0$ or $m_u$. The choice of (i) is labelled an inference.
4. **Cross-check.** $B_0$ times the vector law $16\pi\alpha_sf_\pi^2/q^2$ of Lepage:1980fj has the form (i) with $C=16\pi$ and dimension 1. **Reference value (analogy, not a calculation):** $C=16\pi$. Our $f_\pi=92.3$ MeV matches the Lepage:1980fj normalization. Cheng:2014rka uses $f_\pi=0.13$ GeV, which changes $f_\pi^2$ by a factor 2; that factor is absorbed in $C$. The Cheng:2014rka values of $Q^2F$ cannot fix $C$, because the normalization issue noted in its extract is unresolved.

## Result

**pQCD-like charged width** (alternative (i), scaling estimate with unknown normalization):
$$
F(m_\sigma^2)\to C\,\alpha_s\,\frac{B_0f_\pi^2}{m_\sigma^2},\qquad
\Gamma(\sigma\to P^+P^-)\to\frac{C^2\alpha_s^2B_0^2m_u^2f_\pi^4}{16\pi f_a^2\,m_\sigma^5}=\frac{C^2\alpha_s^2B_0^2f_\pi^4\kappa_u^2}{32\pi\,m_\sigma^5},
$$
for $P=\pi,K$. The same $f_\pi$ is used for $K^+K^-$ because no $f_K$ input exists; $(f_K/f_\pi)^4\approx2$ lies within the uncertainty of $C$. Only the product $C\alpha_s$ enters. $\alpha_s$ is fixed at $\alpha_s(m_Z)=0.1180$. Using $\alpha_s(2\,{\rm GeV})\approx0.3$ instead is equivalent to a factor of about 2.5 in $C$. $B_0$ is kept at its leading-order value, with no running.

**Neutral channels** (assumption 3): the pQCD-like vertex multiplies only the $\widehat S_{10}$ term by $C\alpha_sf_\pi^2/m_\sigma^2$. In the only-up model that term, times $f_a\sqrt{N_iN_j}$, is
$$
\frac{(B_0m_uf_\pi^2-f_a^2m_i^2)(B_0m_uf_\pi^2-f_a^2m_j^2)}{B_0m_uf_\pi^2f_a^2},
$$
derived from the pole equation; adding $2\lambda f_a^2$ reproduces the closed form of the vertex. The term does not depend on $m_\sigma$, and it is the same in the polar and Cartesian forms (numerically, below). The leading neutral width $m_\sigma^3/(16\pi f_a^2N_iN_j(1+\delta_{ij}))$ is therefore unchanged. The first relative correction becomes $r_1^{\rm pQCD}=-2B_0m_uf_\pi^2/f_a^2-m_i^2-m_j^2$, compared with the chiral $r_1$ of the [chiral expansion record](sigma-pp-chiral-width-large-mass.md). At small $\kappa_u$, below the validity mass of the neutral expansion, the $\widehat S_{10}$ term can dominate (e.g. $\eta\eta'$), and there the replacement does change the width.

## Verification

[`derive_sigma_pp_pqcd_scaling.py`](../../../../../scripts/derive_sigma_pp_pqcd_scaling.py), tests in [`test_derive_sigma_pp_pqcd_scaling.py`](../../../../../scripts/test_derive_sigma_pp_pqcd_scaling.py) (13 tests, pass):

- the mass dimension and $n$ for (i), (i'), (iii), with width powers $-5,-5,-9$; (i') equals (i) times $m_u/B_0$; the vector-law cross-check;
- the asymptotic charged width agrees with the expansion of the exact two-body width;
- the $\widehat S_{10}$ term plus $2\lambda f_a$ reproduces the closed form; the neutral leading term is unchanged and $\Gamma_{\rm pQCD}/\Gamma_\chi\to1$;
- at $\kappa_u=0.1$, for $aa$, $a\pi^0$, $\pi^0\eta$ and $\eta\eta'$, the $\widehat S_{10}$ term of the polar vertex ([radial-mode decay record](../finite-mixing/murayama-sigma-two-pseudoscalar-decays.md), "Polar vertex", first term), the Cartesian term and the closed form agree to $10^{-9}$ relative ($10^{-8}$ for the closed form); the angular component equals $1/\sqrt N$ to $10^{-13}$.

```sh
.venv/bin/python scripts/derive_sigma_pp_pqcd_scaling.py
.venv/bin/python -m unittest scripts.test_derive_sigma_pp_pqcd_scaling
```

The width function and the plot line are described in the [implementation record](sigma-pp-pqcd-width-implementation.md); the comparison with the chiral width is in the [crossing-scale record](sigma-pp-crossing-scale.md).
